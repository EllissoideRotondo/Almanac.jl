# Ephemeris tables: the position of one body relative to another on a fixed interval, as a
# flat array of Chebyshev coefficients on equal intervals. A query needs no kernel set.

# The sizes agree, `length(coef) == k * ncoef * nint` tested without a product that can
# wrap, and the span from `t0` to `t0 + nint * dt` is finite.
function _table_check(coef::AbstractVector, t0::Real, dt::Real, nint::Integer, ncoef::Integer, k::Int)
    _plain_epoch(t0, "table")
    _plain_epoch(dt, "table")
    (nint >= 1 && ncoef >= 1 && isfinite(t0) && isfinite(dt) && dt > 0) || return false
    n = length(coef)
    (n % k == 0 && (n ÷ k) % ncoef == 0 && (n ÷ k) ÷ ncoef == nint) || return false
    return isfinite(Float64(t0) + Float64(nint) * Float64(dt))
end

"""
    EphemerisTable{T,A<:AbstractVector{T}}
    EphemerisTable(coef, t0, dt, nint, ncoef, target, observer, frame, maxerr)
    EphemerisTable{T}(tab) -> EphemerisTable{T,Vector{T}}

Position of one body relative to another on a fixed span of time, as piecewise
Chebyshev polynomials that need no kernel to evaluate. [`ephemeris_table`](@ref)
makes one; the constructor with nine arguments takes the fields of the table below.

An evaluation does no segment search and follows no chain of bodies, so it suits the
inner loop of an optimizer. With Adapt.jl loaded, `adapt` moves the coefficients to another
array type; the table is then an `isbits` value on a GPU.

| Field              | Meaning                                                              |
|:-------------------|:---------------------------------------------------------------------|
| `target`, `observer`, `frame` | NAIF IDs of the bodies and ID of the frame                |
| `t0`, `dt`, `nint` | the table covers `0 <= et - t0 <= nint * dt`, seconds past J2000 TDB |
| `ncoef`            | Chebyshev coefficients for each component and interval               |
| `coef`             | the coefficients, km                                                 |
| `maxerr`           | largest difference from `spkpos` that `ephemeris_table` measured, km   |

Interval `i` (from 0) covers `t0 + i dt` to `t0 + (i + 1) dt`. It holds `ncoef`
coefficients for each of x, y and z, in this order, from index `3 ncoef i + 1` of
`coef`: the layout of a record of SPK type 2 without its first two numbers.

`EphemerisTable{T}(tab)` returns a copy with coefficients of type `T` on the CPU. With
`Float32` the position keeps about seven digits (15 km at one astronomical unit);
`maxerr` is not measured again.

Throws `SpiceError(:badarg)` if the constructor gets `dt <= 0`, `nint < 1`,
`ncoef < 1`, `length(coef) != 3 * ncoef * nint`, a span `t0` to `t0 + nint * dt` that
is not finite or an ID outside the 32-bit range.
Throws `ArgumentError` if the indices of `coef` do not start at 1.

# Examples
```jldoctest
julia> coef = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0];    # nint = 1 interval, ncoef = 2

julia> tab = EphemerisTable(coef, 0.0, 10.0, 1, 2, 301, 399, 1, 0.0);

julia> table_span(tab)
(0.0, 10.0)

julia> table_state(tab, 7.5)    # x = 1 + 2s, y = 3 + 4s, z = 5 + 6s at s = 0.5
6-element StaticArraysCore.SVector{6, Float64} with indices SOneTo(6):
 2.0
 5.0
 8.0
 0.4
 0.8
 1.2
```

See also [`table_position`](@ref), [`table_state`](@ref), [`table_jet`](@ref),
[`table_to_spk`](@ref), [`RotationTable`](@ref).
"""
struct EphemerisTable{T <: AbstractFloat, A <: AbstractVector{T}}
    coef::A
    t0::Float64
    dt::Float64
    nint::Int
    ncoef::Int
    target::Int32
    observer::Int32
    frame::Int32
    maxerr::Float64
    function EphemerisTable(
            coef::A, t0::Real, dt::Real, nint::Integer, ncoef::Integer,
            target::Integer, observer::Integer, frame::Integer, maxerr::Real
        ) where {T <: AbstractFloat, A <: AbstractVector{T}}
        Base.require_one_based_indexing(coef)
        _table_check(coef, t0, dt, nint, ncoef, 3) ||
            throw(SpiceError(:badarg, "EphemerisTable: the sizes do not agree or the span is not finite"))
        return new{T, A}(
            coef, t0, dt, nint, ncoef, _int32_arg(target, "target ID"),
            _int32_arg(observer, "observer ID"), _int32_arg(frame, "frame ID"), maxerr
        )
    end
end

EphemerisTable{T}(tab::EphemerisTable) where {T <: AbstractFloat} =
    EphemerisTable(
    Vector{T}(tab.coef), tab.t0, tab.dt, tab.nint, tab.ncoef, tab.target,
    tab.observer, tab.frame, tab.maxerr
)

"""
    table_span(tab) -> (first, last)

Return the first and the last epoch of the table `tab`, in seconds past J2000 TDB.

`tab` is an [`EphemerisTable`](@ref) or a [`RotationTable`](@ref). An evaluation is valid
for `first <= et <= last`. A table that [`ephemeris_table`](@ref) or
[`rotation_table`](@ref) made covers at least the requested `t0` to `t1`; one made from
the records of the kernels covers whole records, so its span can be wider.

`last` is the last epoch with `et - first <= nint * dt`, which can differ from
`first + nint * dt` by a few units of rounding.
"""
@inline table_span(tab::EphemerisTable) = (tab.t0, _tab_last(tab.t0, tab.nint * tab.dt))

# A query at `et` is in the table if `0 <= et - t0 <= nint * dt`; the test is on the
# difference because `t0 + nint * dt` can round below `t1`.
@inline _tab_inside(t0::Float64, len::Float64, t::Float64) = 0.0 <= t - t0 <= len

# The last epoch `et` with `et - t0 <= len`, the end of the span. `et - t0` rounded is
# monotonic in `et`, so a bisection on the doubles finds it; a walk by ulps takes too long.
function _tab_last(t0::Float64, len::Float64)
    @assert len >= 0.0
    stop = t0 + len
    stop - t0 <= len && !(nextfloat(stop) - t0 <= len) && return stop
    # t0 is inside; if stop is inside too, step up until a point is outside.
    lo, hi = stop - t0 <= len ? (_tab_ord(stop), _tab_ord(stop)) : (_tab_ord(t0), _tab_ord(stop))
    step = max(abs(stop - t0), floatmin())
    while _tab_unord(hi) - t0 <= len           # invariant: lo is inside; ends at Inf at most
        lo = hi
        hi = _tab_ord(_tab_unord(hi) + step)
        step *= 2
    end
    # Int128: across 0 the distance of the ordered integers passes typemax(Int64).
    while Int128(hi) - lo > 1                  # invariant: lo inside, hi outside
        m = Int64((Int128(lo) + hi) >> 1)
        _tab_unord(m) - t0 <= len ? (lo = m) : (hi = m)
    end
    return _tab_unord(lo)
end

# The doubles as integers in the same order, and back (-0.0 goes to 0.0)
_tab_ord(x::Float64) = (i = reinterpret(Int64, x); i < 0 ? -(i & typemax(Int64)) : i)
_tab_unord(i::Int64) = i < 0 ? -reinterpret(Float64, -i) : reinterpret(Float64, i)

Base.show(io::IO, tab::EphemerisTable{T}) where {T} = print(
    io, "EphemerisTable{", T, "}(",
    tab.target, " relative to ", tab.observer, ", frame ", tab.frame, ", ET ", tab.t0,
    " to ", table_span(tab)[2], ", ", tab.nint, " intervals of ", tab.dt, " s, ",
    tab.ncoef, " coefficients, largest error ", tab.maxerr, " km)"
)

@noinline _throw_table_range() =
    throw(SpiceError(:spkinsuffdata, "the epoch is outside the ephemeris table"))

@inline _tab_arg(::Type{T}, s::AbstractFloat) where {T} = T(s)
@inline _tab_arg(::Type, s::Real) = s

"""
    table_jet(tab, et, Val(N)) -> NTuple{N+1,SVector{3}}
    table_jet(tab, ets::AbstractArray, Val(N)) -> array of NTuple{N+1,SVector{3}}

Return the position from the ephemeris table `tab` at `et`, in km, and its time
derivatives to order `N`.

The method on an array of epochs checks the range once, from the smallest and the
largest epoch, and then evaluates each epoch without the bounds check, also on a GPU.
It returns an array of the same type as `ets`, such as a `CuArray` for a `CuArray`.

Element `k + 1` is the derivative of order `k`, in km/s^k; every order is a
derivative of the position polynomial. `et` is in seconds past J2000 TDB and is a
plain number or a dual number. A plain epoch is used as `Float64` also when the
coefficients are `Float32`. The call reads no kernel and does not allocate.

Throws `SpiceError(:badarg)` unless `N` is a nonnegative `Int` no larger than the largest
supported order, which the error message gives. Throws
`SpiceError(:spkinsuffdata)` if an epoch is outside [`table_span`](@ref)`(tab)`, and
returns an empty array for an empty `ets`. For one epoch the check is a bounds check:
under `@inbounds`, as in a GPU kernel, it is removed, and an epoch outside the table
gives the extrapolation of the nearest interval.

See also [`table_position`](@ref), [`table_state`](@ref).
"""
Base.@propagate_inbounds function table_jet(tab::EphemerisTable, et::Real, v::Val{N}) where {N}
    _check_jet_order(N, "table_jet")
    @boundscheck _tab_inside(tab.t0, tab.nint * tab.dt, primal(et)) || _throw_table_range()
    return _table_jet(tab, et, v)
end

# The evaluation without checks, which the batch methods broadcast
@inline function _table_jet(tab::EphemerisTable{T}, et::Real, v::Val) where {T}
    t = primal(et)
    i = clamp(unsafe_trunc(Int, (t - tab.t0) / tab.dt), 0, tab.nint - 1)
    radius = tab.dt / 2
    s = (et - (tab.t0 + radius + i * tab.dt)) / radius
    return _cheb3(
        tab.coef, 3 * tab.ncoef * i + 1, tab.ncoef, _tab_arg(T, s),
        _tab_arg(T, radius), v
    )
end

"""
    table_position(tab, et) -> SVector{3}
    table_position(tab, ets::AbstractArray) -> array of SVector{3}

Return the position from the ephemeris table `tab` at `et`, in km, or at each epoch of
`ets`.

`et` is in seconds past J2000 TDB. The bodies and the frame are `tab.target`,
`tab.observer` and `tab.frame`. The rules for the epoch, for `@inbounds` and for the
number types are those of [`table_jet`](@ref).

Throws `SpiceError(:spkinsuffdata)` if `et` is outside the table.
"""
Base.@propagate_inbounds table_position(tab::EphemerisTable, et::Real) = table_jet(tab, et, Val(0))[1]

"""
    table_state(tab, et) -> SVector{6}
    table_state(tab, ets::AbstractArray) -> array of SVector{6}

Return the position (km) and the velocity (km/s) from the ephemeris table `tab` at
`et`, or at each epoch of `ets`.

The velocity is the derivative of the position polynomial. For SPK data whose
velocity is the derivative of the position, such as type 2, it is therefore order 1 of
[`spkder`](@ref) to the accuracy of the table; with an `LT` correction, or in a frame
whose `sxform` rate follows the rates of CSPICE (the table of [`pxder`](@ref)), that
differs from the velocity of [`spkezr`](@ref). The rules for the epoch, for `@inbounds`,
for the number types and for an array of epochs are those of [`table_jet`](@ref).

Throws `SpiceError(:spkinsuffdata)` if an epoch is outside the table.
"""
Base.@propagate_inbounds function table_state(tab::EphemerisTable, et::Real)
    r, v = table_jet(tab, et, Val(1))
    return vcat(r, v)
end

# Batch evaluation: one range check from the extremes, then a broadcast with no check,
# also under --check-bounds=yes. The `Ref` lets `adapt` move the table to the device.
@inline _tab_position_nb(tab, et) = _table_jet(tab, et, Val(0))[1]
@inline _tab_state_nb(tab, et) = (jet = _table_jet(tab, et, Val(1)); vcat(jet[1], jet[2]))
@inline _tab_rotation_nb(tab, et) = _table_rotation_jet(tab, et, Val(0))[1]
struct _TabJetNB{N} end
@inline (::_TabJetNB{N})(tab, et) where {N} = _table_jet(tab, et, Val(N))
struct _TabRotJetNB{N} end
@inline (::_TabRotJetNB{N})(tab, et) where {N} = _table_rotation_jet(tab, et, Val(N))

function _tab_batch(f, tab, ets::AbstractArray)
    if !isempty(ets)
        len = tab.nint * tab.dt
        lo, hi = minimum(primal, ets), maximum(primal, ets)
        (_tab_inside(tab.t0, len, lo) && _tab_inside(tab.t0, len, hi)) || _throw_table_range()
    end
    return broadcast(f, Ref(tab), ets)
end

table_jet(tab::EphemerisTable, ets::AbstractArray, ::Val{N}) where {N} =
    (_check_jet_order(N, "table_jet"); _tab_batch(_TabJetNB{N}(), tab, ets))
table_position(tab::EphemerisTable, ets::AbstractArray) =
    _tab_batch(_tab_position_nb, tab, ets)
table_state(tab::EphemerisTable, ets::AbstractArray) = _tab_batch(_tab_state_nb, tab, ets)

# --- Construction ---

"Return the segments from `body` to the root of its chain at `t`, or `nothing` if the chain is too long."
function _tab_up(ks::KernelSet, body::Int32, t::Float64)
    list = Segment[]
    while true     # invariant: `list` is the chain from the first body to `body`
        segs = get(ks.spk, body, nothing)
        segs === nothing && return list
        i = find_segment(segs, t)
        i == 0 && return list
        length(list) == MAXCHAIN && return nothing
        push!(list, segs[i])
        body = segs[i].center
    end
    return
end

"""
    _tab_chain(ks, targ, obs, t) -> Union{Nothing,Vector{Segment}}

Return the segments that `spk_jet` adds and subtracts for `targ` relative to `obs` at `t`,
or `nothing` if the two bodies are not connected at `t`.
"""
function _tab_chain(ks::KernelSet, targ::Int32, obs::Int32, t::Float64)
    a, b = _tab_up(ks, targ, t), _tab_up(ks, obs, t)
    (a === nothing || b === nothing) && return nothing
    root(list, body) = isempty(list) ? body : last(list).center
    root(a, targ) == root(b, obs) || return nothing
    # invariant: the tails removed are equal
    while !isempty(a) && !isempty(b) && last(a) == last(b)
        pop!(a)
        pop!(b)
    end
    return append!(a, b)
end

"""
    _tab_shadowed(ks, body, seg, lo, hi) -> Bool

Return whether a segment of `body` that comes before `seg` in the search order has data
in `lo` to `hi`, so that `find_segment` gives another segment than `seg` at some epoch
there. With `seg === nothing`, every segment of `body` counts.
"""
function _tab_shadowed(ks::KernelSet, body::Int32, seg::Union{Nothing, Segment}, lo::Float64, hi::Float64)
    segs = get(ks.spk, body, nothing)
    segs === nothing && return false
    for s in segs              # invariant: no segment before `s` has data in `lo` to `hi`
        s === seg && return false
        (s.t0 <= hi && s.t1 >= lo) && return true
    end
    return false
end

"""
    _tab_bounds(ks, bodies, t0, t1) -> Vector{Float64}

Return the epochs strictly between `t0` and `t1` at which a segment starts or ends, each
with its two neighbors: the SPK segments of `bodies` and of the bodies that their
segments lead to, every binary PCK segment, and every CK segment whose clock converts.
The source can jump there from one segment to the next.
"""
function _tab_bounds(ks::KernelSet, bodies::Vector{Int32}, t0::Float64, t1::Float64)
    out = Float64[]
    add!(e) = t0 < e < t1 && append!(out, (prevfloat(e), e, nextfloat(e)))
    k = 1
    while k <= length(bodies)   # invariant: the bounds of `bodies[1:k-1]` are in `out`
        segs = get(ks.spk, bodies[k], nothing)
        k += 1
        segs === nothing && continue
        for s in segs
            (s.t0 <= t1 && s.t1 >= t0) || continue
            s.center in bodies || push!(bodies, s.center)
            add!(s.t0), add!(s.t1)
        end
    end
    for segs in values(ks.pck), s in segs
        add!(s.t0), add!(s.t1)
    end
    for (inst, segs) in ks.ck
        clock = get(ks.sclk, _ck_sclkid(ks, inst), nothing)
        clock === nothing && continue
        for s in segs, tick in (s.t0, s.t1)
            # A bound that the clock cannot convert (no LSK, out of range) is skipped.
            e = try
                _sct2e(ks, clock, tick)
            catch err
                err isa SpiceError || rethrow()
                continue
            end
            add!(e)
        end
    end
    return unique!(sort!(out))
end

"""
    _tab_native_grid(ks, targ, ref, obs, t0, t1) -> Union{Nothing,Tuple{Float64,Float64,Int,Int}}

Return `(start, dt, nint, ncoef)` of the grid on which the position of `targ` relative to
`obs` in frame `ref` is one polynomial of degree `ncoef - 1` for each interval, or
`nothing` if there is no such grid. A grid exists when `ref` is inertial, every
segment of the chain is SPK type 2 in an inertial frame, the record boundaries of
all segments fall on the boundaries of the shortest record, and the same segments
serve the whole of `start` to `start + nint * dt`, which contains `t0` to `t1`: each
covers that span, and no segment ahead of it in the search order has data there.
`ncoef` is at least 2, the least number of coefficients of a fit.
"""
function _tab_native_grid(ks::KernelSet, targ::Int32, ref::Int32, obs::Int32, t0::Float64, t1::Float64)
    _is_inertial(ks, ref) || return nothing
    mid = (t0 + t1) / 2
    chain = _tab_chain(ks, targ, obs, mid)
    (chain === nothing || isempty(chain)) && return nothing
    all(s -> s.dtype == Int32(2) && _is_inertial(ks, s.frame), chain) || return nothing
    short = chain[argmin(map(s -> s.intlen, chain))]
    dt, origin = short.intlen, short.init
    whole(x) = abs(x - round(x)) <= 1.0e-9
    all(s -> whole((s.init - origin) / dt) && whole(s.intlen / dt), chain) || return nothing
    q0, q1 = (t0 - origin) / dt, (t1 - origin) / dt
    # A directory word that does not fit the records (INTLEN of 1e-20) gives no grid.
    (isfinite(q0) && isfinite(q1) && abs(q0) < 2.0^52 && abs(q1) < 2.0^52) || return nothing
    i0 = floor(Int, q0)
    i1 = max(i0 + 1, ceil(Int, q1))
    # The quotients are rounded: move the ends until the span holds t0 and t1 exactly,
    # with the test of `_tab_inside`.
    while origin + i0 * dt > t0     # invariant: i0 moves down, at most a few steps
        i0 -= 1
    end
    while !(t1 - (origin + i0 * dt) <= (i1 - i0) * dt)
        i1 += 1
    end
    start, nint = origin + i0 * dt, i1 - i0
    nint <= Int(short.nrec) + 1 || return nothing
    stop = start + nint * dt
    slack = 1.0e-9 * dt
    # The chains of both bodies up to their common root, which `_tab_chain` cuts.
    for (body, up) in ((targ, _tab_up(ks, targ, mid)), (obs, _tab_up(ks, obs, mid)))
        for s in up            # invariant: the segments before `s` serve the whole span
            (s.t0 <= start + slack && s.t1 >= stop - slack) || return nothing
            _tab_shadowed(ks, body, s, start, stop) && return nothing
            body = s.center
        end
        _tab_shadowed(ks, body, nothing, start, stop) && return nothing    # the root
    end
    ncoef = max(2, maximum(s -> (Int(s.rsize) - 2) ÷ 3, chain))
    return start, dt, nint, ncoef
end

"""
    _tab_fit(f, start, dt, nint, ncoef) -> (coef::Vector{Float64}, maxerr, scale, velerr)

Return the Chebyshev coefficients of `f(et)::SVector{3}` on `nint` intervals of length `dt` from
`start`: interpolation at the `ncoef` zeros of the Chebyshev polynomial of degree
`ncoef`. An epoch near 1e9 s has a resolution of 1e-7 s, so a zero is not an exact
epoch; the function solves the interpolation conditions at the normalized times of
the epochs that `f` received, which keeps a polynomial `f` exact to rounding.
`maxerr` is the largest norm of the difference between `f` and the interpolant at the
`ncoef - 1` points between the zeros (the points where the error of the interpolation
is largest); `scale` is the largest norm of `f` at the zeros.
"""
_tab_fit(f::F, start::Float64, dt::Float64, nint::Int, ncoef::Int) where {F} =
    _tab_fit(f, start, dt, nint, ncoef, Val(1))

"Return the value at `s` of the `C` vector series of one record of `n` coefficients from index `a`, as one vector."
@inline function _tab_value(coef, a::Int, n::Int, s, radius, ::Val{C}) where {C}
    cols = ntuple(c -> _cheb3(coef, a + 3 * n * (c - 1), n, s, radius, Val(0))[1], Val(C))
    return vcat(cols...)
end

"""
    _tab_fit(f, start, dt, nint, ncoef, Val(C); split=false) -> (coef, maxerr, scale, velerr)

The fit above for a function `f(et)` of `3C` components (for `C = 3`, the columns of a
matrix one after the other): a record holds `ncoef` coefficients for each component,
in the order of the components, and the two norms are norms of all `3C` components.
With `split` (`C = 2`, a position and a velocity), `maxerr` and `scale` are norms of the
first three components and `velerr` is the error of the last three; else `velerr` is
`NaN`. The errors are measured also at the epochs `extra`.
"""
function _tab_fit(
        f::F, start::Float64, dt::Float64, nint::Int, ncoef::Int, vc::Val{C};
        split::Bool = false, extra::Vector{Float64} = Float64[]
    ) where {F, C}
    @assert !split || C == 2
    @assert dt > 0 && nint >= 1 && ncoef >= 2
    n = ncoef
    x = [cospi((j - 0.5) / n) for j in 1:n]
    xc = [cospi(j / n) for j in 1:(n - 1)]
    w = 3 * C * n                       # numbers in one record
    coef = zeros(w * nint)
    vals = Matrix{Float64}(undef, n, 3 * C)
    basis = Matrix{Float64}(undef, n, n)
    radius = dt / 2
    scale = 0.0
    for i in 0:(nint - 1)  # invariant: the coefficients of the intervals before `i` are set
        mid = start + radius + i * dt
        for j in 1:n
            et = mid + radius * x[j]
            s = (et - mid) / radius
            r = f(et)
            vals[j, :] .= r
            scale = max(scale, split ? norm(view(r, 1:3)) : norm(r))
            basis[j, 1] = 1.0
            basis[j, 2] = s
            for k in 3:n  # invariant: basis[j, m] is the polynomial of degree m - 1 at s
                basis[j, k] = 2 * s * basis[j, k - 1] - basis[j, k - 2]
            end
        end
        coef[(w * i + 1):(w * (i + 1))] .= vec(basis \ vals)
    end
    maxerr = 0.0
    velerr = split ? 0.0 : NaN
    checks = Iterators.flatten(
        (
            ((i, start + radius + i * dt + radius * sc) for i in 0:(nint - 1) for sc in xc),
            ((clamp(floor(Int, (et - start) / dt), 0, nint - 1), et) for et in extra),
        )
    )
    for (i, et) in checks
        mid = start + radius + i * dt
        d = _tab_value(coef, w * i + 1, n, (et - mid) / radius, radius, vc) - f(et)
        if split
            maxerr = max(maxerr, norm(view(d, 1:3)))
            velerr = max(velerr, norm(view(d, 4:6)))
        else
            maxerr = max(maxerr, norm(d))
        end
    end
    @assert length(coef) == w * nint
    return coef, maxerr, scale, velerr
end

"Whether the `n` node epochs of `_tab_fit` in the first and the last of `nint` intervals are distinct."
function _tab_nodes_distinct(start::Float64, dt::Float64, nint::Int, n::Int)
    radius = dt / 2
    for i in (0, nint - 1)
        mid = start + radius + i * dt
        prev = Inf
        for j in 1:n    # invariant: the nodes before `j` decrease strictly
            et = mid + radius * cospi((j - 0.5) / n)
            et < prev || return false
            prev = et
        end
    end
    return true
end

"Default of the `maxintervals` keyword of the fits: the largest number of intervals."
const _TAB_MAXINTERVALS = 65536

"""
    _tab_checks(who, t0, t1, ncoef, tol, maxintervals, maxcoef = typemax(Int)) -> (a, b)

The argument checks of a fit, in this order: finite epochs `t0 < t1` with a finite
difference, `2 <= ncoef <= maxcoef`, a positive `tol` or `nothing`, `maxintervals >= 1`,
and `ncoef` distinct node epochs on `t0` to `t1`. Return the epochs as
`Float64`; throw `SpiceError(:badarg)` for the first check that fails.
"""
function _tab_checks(
        who::AbstractString, t0::Real, t1::Real, ncoef::Integer, tol, maxintervals::Integer,
        maxcoef::Int = typemax(Int)
    )
    a, b = Float64(_plain_epoch(t0, who)), Float64(_plain_epoch(t1, who))
    (isfinite(a) && isfinite(b) && a < b && isfinite(b - a)) ||
        throw(SpiceError(:badarg, "$who: the epochs must be finite, with t0 < t1"))
    2 <= ncoef <= maxcoef || throw(
        SpiceError(
            :badarg, "$who: ncoef is $ncoef; it must be " *
                (maxcoef == typemax(Int) ? "at least 2" : "in 2:$maxcoef")
        )
    )
    (tol === nothing || tol > 0) || throw(SpiceError(:badarg, "$who: tol must be positive"))
    maxintervals >= 1 || throw(SpiceError(:badarg, "$who: maxintervals must be at least 1"))
    _tab_nodes_distinct(a, b - a, 1, Int(ncoef)) ||
        throw(SpiceError(:badarg, "$who: the span is too short for $ncoef distinct nodes"))
    return a, b
end

"""
    _tab_refine(f, a, b, tol, ncoef, maxintervals, Val(C), who, unit; split=false)
        -> (coef, dt, nint, maxerr, velerr)

Fit `f` on `a` to `b` with `_tab_fit` and double the number of intervals until the
measured error is at most `tol`. Without `tol` (`nothing`) the goal is `1e-12` times
the largest norm of `f`, and the loop stops also when the error is small and one more
doubling did not divide it by four: the source then limits the accuracy. `split` is that
and `extra` are those of `_tab_fit`: the goal is then on the position, and `velerr` is
the velocity error of the accepted fit. Throws `SpiceError(:noconvergence)` if `maxintervals` intervals do not
reach the goal.
"""
function _tab_refine(
        f::F, a::Float64, b::Float64, tol::Union{Nothing, Real}, ncoef::Int,
        maxintervals::Integer, vc::Val{C}, who::AbstractString, unit::AbstractString;
        split::Bool = false, extra::Vector{Float64} = Float64[]
    ) where {F, C}
    nint, previous = 1, Inf
    while true     # invariant: no number of intervals below `nint` was accepted
        dt = (b - a) / nint
        _tab_nodes_distinct(a, dt, nint, ncoef) || throw(
            SpiceError(:noconvergence, "$who: $nint intervals are too short for distinct nodes")
        )
        coef, maxerr, scale, velerr = _tab_fit(f, a, dt, nint, ncoef, vc; split = split, extra = extra)
        goal = tol === nothing ? 1.0e-12 * scale : Float64(tol)
        floor_reached = tol === nothing && maxerr <= 1.0e-6 * scale && maxerr > previous / 4
        (maxerr <= goal || floor_reached) && return coef, dt, nint, maxerr, velerr
        2 * nint > maxintervals && throw(
            SpiceError(
                :noconvergence,
                "$who: $nint intervals give an error of $maxerr$unit, above the tolerance of $goal$unit"
            )
        )
        nint, previous = 2 * nint, maxerr
    end
    return
end

"""
    ephemeris_table([ctx,] targ, t0, t1, ref, abcorr, obs;
                    tol=nothing, ncoef=16, maxintervals=65536) -> EphemerisTable

Return a table of the position of `targ` relative to `obs` in frame `ref` for
`t0 <= et <= t1`, which [`table_position`](@ref), [`table_state`](@ref) and
[`table_jet`](@ref) evaluate without the kernels. This call has no CSPICE counterpart.

`t0` and `t1` are in seconds past J2000 TDB. `targ`, `ref`, `abcorr` and `obs` are as
for [`spkpos`](@ref). The table is a snapshot: a later change of the kernels does not
change it. The result is an `EphemerisTable{Float64,Vector{Float64}}`, and its field
`maxerr` is the measured error in km.

Two methods give the coefficients:

- **Records of the kernels.** If `abcorr` is `"NONE"`, `ref` is inertial, every
  segment between the two bodies is SPK type 2 in an inertial frame with record
  boundaries on one common grid, and the same segments serve the whole span, the table
  takes the record length and the degree of the kernels. It then agrees with `spkpos`
  to rounding, and `tol`, `ncoef` and `maxintervals` are not used. The table covers
  whole records of the shortest record length, at least `t0` to `t1`: it can start up
  to one record before `t0` and end up to one record after `t1`, and an evaluation in
  that margin does not throw.
- **Interpolation.** In all other cases the call interpolates on `t0` to `t1` with
  `ncoef` coefficients for each interval, and it doubles the number of intervals
  until the measured error is at most `tol` (km). With `tol`, the result has
  `maxerr <= tol` or the call throws. Without `tol` the goal is `1e-12` times the
  largest distance in the table, and the call also stops when the error is below
  `1e-6` times that distance and one more doubling does not divide it by four.
  `spkpos` then limits the accuracy: rounding of a rotation angle of many turns, or the
  small steps of an aberration-corrected position at the record boundaries. The
  error is measured between the interpolation epochs and at the bounds of the SPK, CK
  and binary PCK segments inside the span, where the data can jump from one segment
  to the next.

Throws `SpiceError(:badarg)` if `t0` or `t1` is not finite, if `t0 >= t1`, if
`t1 - t0` is too short for `ncoef` distinct epochs or overflows, if `ncoef < 2`,
`tol <= 0` or `maxintervals < 1`. Throws `SpiceError(:noconvergence)` if
`maxintervals` intervals, or the shortest intervals with distinct epochs, do not reach
the goal, and the errors of [`spkpos`](@ref) if
the kernels do not cover `t0` to `t1`.

# Examples
```julia
furnsh("naif0012.tls"); furnsh("de440s.bsp")
t0, t1 = str2et("2025-01-01"), str2et("2026-01-01")
tab = ephemeris_table("MARS BARYCENTER", t0, t1, "ECLIPJ2000", "NONE", "SUN")
tab.maxerr                              # km
r = table_position(tab, t0 + 86400.0)   # km, no kernel access
x = table_state(tab, t0 + 86400.0)      # km, km/s
tab32 = EphemerisTable{Float32}(tab)    # smaller, about seven digits
```

See also [`EphemerisTable`](@ref), [`rotation_table`](@ref), [`table_to_spk`](@ref).
"""
function ephemeris_table(
        ks::KernelSet, targ::NameOrID, t0::Real, t1::Real, ref::NameOrID,
        abcorr::Union{AbstractString, Aberration}, obs::NameOrID;
        tol::Union{Nothing, Real} = nothing, ncoef::Integer = 16,
        maxintervals::Integer = _TAB_MAXINTERVALS
    )
    a, b = _tab_checks("ephemeris_table", t0, t1, ncoef, tol, maxintervals)
    t, f, o = body_code(ks, targ), frame_id(ks, ref), body_code(ks, obs)
    corr = Aberration(abcorr)
    source = corr.geometric ? (et -> spk_jet(ks, t, et, f, o, Val(0))[1]) :
        (et -> abcorr_position(ks, t, et, f, corr, o)[1])
    source(a), source(b)       # data at both ends, or the error of the SPK layer
    grid = corr.geometric ? _tab_native_grid(ks, t, f, o, a, b) : nothing
    if grid !== nothing
        start, dt, nint, n = grid
        coef, maxerr, _ = _tab_fit(source, start, dt, nint, n)
        tab = EphemerisTable(coef, start, dt, nint, n, t, o, f, maxerr)
    else
        coef, dt, nint, maxerr = _tab_refine(
            source, a, b, tol, Int(ncoef), maxintervals, Val(1),
            "ephemeris_table", " km"; extra = _tab_bounds(ks, [t, o], a, b)
        )
        tab = EphemerisTable(coef, a, dt, nint, ncoef, t, o, f, maxerr)
    end
    lo, hi = table_span(tab)
    @assert lo <= a && b <= hi "the table does not cover the request"
    return tab
end
@_context_forms ephemeris_table(
    targ::NameOrID, t0::Real, t1::Real, ref::NameOrID,
    abcorr::Union{AbstractString, Aberration}, obs::NameOrID; kw...
)

# --- Export of a table as an SPK segment ---

"""
    table_to_spk([ctx,] handle, tab, segid; first=table_span(tab)[1],
                 last=table_span(tab)[2]) -> Nothing

Add the ephemeris table `tab` to the SPK file `handle` as one segment of type 2.

The records of the table are the records of the segment. [`spkpos`](@ref) on the new
file therefore gives the position of the table to rounding, and the velocity is its
derivative. `handle` comes from [`spkopn`](@ref), [`spkopa`](@ref) or [`spkops`](@ref); `segid` is the
segment identifier; `first` and `last` are the bounds of the segment in seconds past
J2000 TDB. The segment is for `tab.target` relative to `tab.observer` in the frame
`tab.frame`, which must be a frame known in `ctx` (default: the default context; see
[`frinfo`](@ref)). The coefficients are written as `Float64`; a table on a GPU is copied
to the CPU.

A segment has no aberration correction. Write only a table that was made with
`abcorr = "NONE"`; the call cannot check this.

Throws `SpiceError(:invalidrefframe)` if `tab.frame` is not a frame of `ctx`, as
`spkw02_c` for an unknown frame, and the other errors of [`spkw02`](@ref). Among its
conditions: `tab.ncoef <= 28`, and `first` and `last` inside the table.

# Examples
```julia
tab = ephemeris_table("MOON", t0, t1, "J2000", "NONE", "EARTH")
h = spkopn("moon.bsp", "moon.bsp", 0)
table_to_spk(h, tab, "Moon from table")
spkcls(h)
```

# References

- [NAIF documentation of `spkw02_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/spkw02_c.html)
"""
function table_to_spk(
        ctx::SegContext, h::DAFHandle, tab::EphemerisTable,
        segid::AbstractString; first::Real = table_span(tab)[1], last::Real = table_span(tab)[2]
    )
    frinfo(_seg_ks(ctx), tab.frame) === nothing && throw(
        SpiceError(
            :invalidrefframe,
            "table_to_spk: the reference frame $(tab.frame) of the table is not known"
        )
    )
    cdata = reshape(Vector{Float64}(Array(tab.coef)), 3 * tab.ncoef, tab.nint)
    spkw02(
        ctx, h, tab.target, tab.observer, Int(tab.frame), first, last, segid, tab.dt,
        cdata, tab.t0
    )
    return nothing
end
@_default_context_form table_to_spk(
    h::DAFHandle, tab::EphemerisTable, segid::AbstractString;
    first::Real = table_span(tab)[1], last::Real = table_span(tab)[2]
)

# --- Rotation tables ---

"""
    RotationTable{T,A<:AbstractVector{T}}
    RotationTable{T}(tab) -> RotationTable{T,Vector{T}}

Rotation matrix from one frame to another on a fixed span of time, as piecewise
Chebyshev polynomials that need no kernel to evaluate: the counterpart of
[`EphemerisTable`](@ref) for [`pxform`](@ref). [`rotation_table`](@ref) makes one.

| Field              | Meaning                                                              |
|:-------------------|:---------------------------------------------------------------------|
| `from`, `to`       | frame IDs; the matrix rotates a vector from `from` to `to`           |
| `t0`, `dt`, `nint` | the table covers `0 <= et - t0 <= nint * dt`, seconds past J2000 TDB |
| `ncoef`            | Chebyshev coefficients for each matrix element and interval          |
| `coef`             | the coefficients                                                     |
| `maxerr`           | largest Frobenius norm of the difference from `pxform` that `rotation_table` measured   |

Interval `i` (from 0) holds `ncoef` coefficients for each of the nine elements of the
matrix, column after column, from index `9 ncoef i + 1` of `coef`. A matrix of the
table is orthogonal to the accuracy `maxerr`; it is not made orthogonal again. An evaluation
outside the table throws `SpiceError(:spkinsuffdata)`, as for an `EphemerisTable`.

`RotationTable{T}(tab)` returns a copy with coefficients of type `T` on the CPU;
`maxerr` is not measured again.

Throws `SpiceError(:badarg)` if the constructor gets `dt <= 0`, `nint < 1`,
`ncoef < 1`, `length(coef) != 9 * ncoef * nint`, a span `t0` to `t0 + nint * dt` that
is not finite or an ID outside the 32-bit range.
Throws `ArgumentError` if the indices of `coef` do not start at 1.

See also [`table_rotation`](@ref), [`table_rotation_jet`](@ref), [`table_span`](@ref).
"""
struct RotationTable{T <: AbstractFloat, A <: AbstractVector{T}}
    coef::A
    t0::Float64
    dt::Float64
    nint::Int
    ncoef::Int
    from::Int32
    to::Int32
    maxerr::Float64
    function RotationTable(
            coef::A, t0::Real, dt::Real, nint::Integer, ncoef::Integer,
            from::Integer, to::Integer, maxerr::Real
        ) where {T <: AbstractFloat, A <: AbstractVector{T}}
        Base.require_one_based_indexing(coef)
        _table_check(coef, t0, dt, nint, ncoef, 9) ||
            throw(SpiceError(:badarg, "RotationTable: the sizes do not agree or the span is not finite"))
        return new{T, A}(
            coef, t0, dt, nint, ncoef, _int32_arg(from, "frame ID"),
            _int32_arg(to, "frame ID"), maxerr
        )
    end
end

RotationTable{T}(tab::RotationTable) where {T <: AbstractFloat} =
    RotationTable(
    Vector{T}(tab.coef), tab.t0, tab.dt, tab.nint, tab.ncoef, tab.from, tab.to,
    tab.maxerr
)

@inline table_span(tab::RotationTable) = (tab.t0, _tab_last(tab.t0, tab.nint * tab.dt))

Base.show(io::IO, tab::RotationTable{T}) where {T} = print(
    io, "RotationTable{", T, "}(frame ",
    tab.from, " to frame ", tab.to, ", ET ", tab.t0, " to ", table_span(tab)[2], ", ", tab.nint,
    " intervals of ", tab.dt, " s, ", tab.ncoef, " coefficients, largest error ", tab.maxerr, ")"
)

"""
    table_rotation_jet(tab, et, Val(N)) -> NTuple{N+1,SMatrix{3,3}}
    table_rotation_jet(tab, ets::AbstractArray, Val(N)) -> array of NTuple{N+1,SMatrix{3,3}}

Return the rotation matrix from the rotation table `tab` at `et` and its time
derivatives to order `N`, or at each epoch of `ets`.

Element `k + 1` is the derivative of order `k`, in 1/s^k; every order is a derivative
of the polynomials of the table. Order 1 thus follows order 1 of [`pxder`](@ref), which
lists the frame classes for which the derivative block of [`sxform`](@ref) differs.
`et` is in seconds past J2000 TDB. The rules for the
epoch, for `@inbounds`, for the number types and for an array of epochs are those of
[`table_jet`](@ref). The call on one epoch reads no kernel and does not allocate.

Throws `SpiceError(:badarg)` unless `N` is a nonnegative `Int` no larger than the largest
supported order, which the error message gives, and
`SpiceError(:spkinsuffdata)` if an epoch is outside [`table_span`](@ref)`(tab)`.
"""
Base.@propagate_inbounds function table_rotation_jet(tab::RotationTable, et::Real, v::Val{N}) where {N}
    _check_jet_order(N, "table_rotation_jet")
    @boundscheck _tab_inside(tab.t0, tab.nint * tab.dt, primal(et)) || _throw_table_range()
    return _table_rotation_jet(tab, et, v)
end

@inline function _table_rotation_jet(tab::RotationTable{T}, et::Real, v::Val{N}) where {T, N}
    t = primal(et)
    i = clamp(unsafe_trunc(Int, (t - tab.t0) / tab.dt), 0, tab.nint - 1)
    radius = tab.dt / 2
    s = _tab_arg(T, (et - (tab.t0 + radius + i * tab.dt)) / radius)
    r = _tab_arg(T, radius)
    a = 9 * tab.ncoef * i + 1
    c1 = _cheb3(tab.coef, a, tab.ncoef, s, r, v)
    c2 = _cheb3(tab.coef, a + 3 * tab.ncoef, tab.ncoef, s, r, v)
    c3 = _cheb3(tab.coef, a + 6 * tab.ncoef, tab.ncoef, s, r, v)
    return ntuple(k -> hcat(c1[k], c2[k], c3[k]), Val(N + 1))
end

"""
    table_rotation(tab, et) -> SMatrix{3,3}
    table_rotation(tab, ets::AbstractArray) -> array of SMatrix{3,3}

Return the rotation matrix from frame `tab.from` to frame `tab.to` at `et`, or at each
epoch of `ets`, from the rotation table `tab`.

`et` is in seconds past J2000 TDB. The rules for the epoch, for `@inbounds`, for the
number types and for an array of epochs are those of [`table_jet`](@ref).

Throws `SpiceError(:spkinsuffdata)` if an epoch is outside the table.
"""
Base.@propagate_inbounds table_rotation(tab::RotationTable, et::Real) =
    table_rotation_jet(tab, et, Val(0))[1]

table_rotation_jet(tab::RotationTable, ets::AbstractArray, ::Val{N}) where {N} =
    (_check_jet_order(N, "table_rotation_jet"); _tab_batch(_TabRotJetNB{N}(), tab, ets))
table_rotation(tab::RotationTable, ets::AbstractArray) =
    _tab_batch(_tab_rotation_nb, tab, ets)

"""
    rotation_table([ctx,] from, to, t0, t1; tol=nothing, ncoef=16, maxintervals=65536)
        -> RotationTable

Return a table of the rotation from frame `from` to frame `to` for `t0 <= et <= t1`,
which [`table_rotation`](@ref) and [`table_rotation_jet`](@ref) evaluate without the
kernels. This call has no CSPICE counterpart.

`t0` and `t1` are in seconds past J2000 TDB; the frames are as for [`pxform`](@ref).
The result is a `RotationTable{Float64,Vector{Float64}}` with
`table_span(result) == (t0, t1)` to rounding, and its field `maxerr` is the measured
error.

The call interpolates the nine elements of the matrix with `ncoef` coefficients for
each interval, and it doubles the number of intervals until the measured error
(Frobenius norm, no unit) is at most `tol`. The error is measured between the
interpolation epochs and at the bounds of the CK and binary PCK segments inside the
span. With `tol`, the result has
`maxerr <= tol` or the call throws. Without `tol` the goal is `1.7e-12`, and the call
also stops when the error is below `1.7e-6` and one more doubling does not divide it
by four. `pxform` then limits the accuracy: the rotation angle of many turns has a
rounding error above the goal. Read `maxerr` for the error that was reached.

Throws `SpiceError(:badarg)` if `t0` or `t1` is not finite, if `t0 >= t1`, if
`t1 - t0` is too short for `ncoef` distinct epochs or overflows, if `ncoef < 2`,
`tol <= 0` or `maxintervals < 1`. Throws `SpiceError(:noconvergence)` if
`maxintervals` intervals, or the shortest intervals with distinct epochs, do not reach
the goal, and the errors of [`pxform`](@ref) if
the kernels do not cover `t0` to `t1`.

# Examples
```julia
furnsh("naif0012.tls"); furnsh("pck00011.tpc")
t0, t1 = str2et("2025-01-01"), str2et("2025-02-01")
tab = rotation_table("J2000", "IAU_MARS", t0, t1)
R = table_rotation(tab, t0 + 3600.0)
```

See also [`RotationTable`](@ref), [`ephemeris_table`](@ref).
"""
function rotation_table(
        ks::KernelSet, from::NameOrID, to::NameOrID, t0::Real, t1::Real;
        tol::Union{Nothing, Real} = nothing, ncoef::Integer = 16,
        maxintervals::Integer = _TAB_MAXINTERVALS
    )
    a, b = _tab_checks("rotation_table", t0, t1, ncoef, tol, maxintervals)
    f, t = frame_id(ks, from), frame_id(ks, to)
    source = et -> SVector{9, Float64}(frame_rotation(ks, f, t, et))
    source(a), source(b)       # data at both ends, or the error of the frame layer
    coef, dt, nint, maxerr = _tab_refine(
        source, a, b, tol, Int(ncoef), maxintervals, Val(3),
        "rotation_table", ""; extra = _tab_bounds(ks, Int32[], a, b)
    )
    tab = RotationTable(coef, a, dt, nint, ncoef, f, t, maxerr)
    @assert table_span(tab)[1] == a && abs(table_span(tab)[2] - b) <= 1.0e-9 * (b - a)
    return tab
end
@_context_forms rotation_table(from::NameOrID, to::NameOrID, t0::Real, t1::Real; kw...)
