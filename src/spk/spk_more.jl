# Evaluation of the SPK types other than the Chebyshev types 2 and 3 (type 10 is in
# `types/type10.jl`), as the `spkrNN`/`spkeNN` pairs of CSPICE: `state(data, seg, et::T) ->
# (pos, vel)`, with higher jet orders from a truncated Taylor series (`_state_jet`). Types
# other than 2, 3 and 20 read and check their directory at each call.

"""
    _lstltd(data, base, n, x) -> Int
    _lstled(data, base, n, x) -> Int

Number of elements of the ascending range `data[base+1:base+n]` that are less than
`x` (`_lstltd`), or less than or equal to `x` (`_lstled`): the index of the last such
element, as `lstltd` and `lstled` of CSPICE. Requires `n >= 0` and the range inside
`data` (not checked).
"""
@inline _lstltd(data::Vector{Float64}, base::Int, n::Int, x::Float64) = _lstcount(<, data, base, n, x)
@inline _lstled(data::Vector{Float64}, base::Int, n::Int, x::Float64) = _lstcount(<=, data, base, n, x)

@inline function _lstcount(below::F, data::Vector{Float64}, base::Int, n::Int, x::Float64) where {F}
    lo, hi = 0, n
    # invariant: below(data[base+i], x) for 1 <= i <= lo, and not for i > hi
    @inbounds while lo < hi
        mid = (lo + hi + 1) >>> 1
        if below(data[base + mid], x)
            lo = mid
        else
            hi = mid - 1
        end
    end
    return lo
end

"Whole part of `x` as an `Int`, with `x` limited to a range that cannot overflow."
@inline _trunc_index(x::Float64) = unsafe_trunc(Int, clamp(x, -1.0e15, 1.0e15))

"Three consecutive doubles `data[a:a+2]` as a vector; requires the range inside `data` (not checked)."
@inline _vec3(data::Vector{Float64}, a::Int) = @inbounds Vec3{Float64}(data[a], data[a + 1], data[a + 2])

include("types/numeric.jl")     # Taylor extras, implicit derivatives
include("types/interp.jl")      # types 8, 9, 12, 13, 18, 19
include("types/mda.jl")         # types 1, 21
include("types/chebyshev.jl")   # types 14, 20
include("types/conic.jl")       # types 5, 15, 17

"""
    _spk_state(data, seg, et::T) -> (pos::Vec3{T}, vel::Vec3{T})

Position (km) and velocity (km/s) of a segment of one of the types of this file at
`et`, by the algorithm of CSPICE; other types throw `SpiceError(:spktypenotsupp)`.
With a `Taylor` epoch both results are series of the CSPICE functions of the record
or window that `primal(et)` selects.
"""
function _spk_state(data::Vector{Float64}, seg::Segment, et::T) where {T <: Real}
    dtype = seg.dtype
    if dtype == 9 || dtype == 13
        return _spk_unequal(data, seg, et)
    elseif dtype == 8 || dtype == 12
        return _spk_equal(data, seg, et)
    elseif dtype == 18
        return _spk18(data, seg, et)
    elseif dtype == 19
        return _spk19(data, seg, et)
    elseif dtype == 1 || dtype == 21
        return _spk_mda(data, seg, et)
    elseif dtype == 14
        return _spk14(data, seg, et)
    elseif dtype == 20
        return _spk20(data, seg, et)
    elseif dtype == 5
        return _spk5(data, seg, et)
    elseif dtype == 15
        return _spk15(data, seg, et)
    elseif dtype == 17
        return _spk17(data, seg, et)
    elseif dtype == 10
        _t10_needs_lsk(seg)     # type 10 needs a kernel set: spk/types/type10.jl
    else
        _unsupported("SPK", dtype)
    end
end

@inline _values(x::Vec3{Taylor{M, T}}) where {M, T} = Vec3{T}(x[1].v, x[2].v, x[3].v)

"Tuple of the ordinary derivatives of orders 0 to M of `x`, as vectors."
@inline function _vec_derivatives(x::Vec3{Taylor{M, T}}) where {M, T}
    dx, dy, dz = derivatives(x[1]), derivatives(x[2]), derivatives(x[3])
    return ntuple(k -> Vec3{T}(dx[k], dy[k], dz[k]), Val(M + 1))
end

"""
    _spk_more(data, seg, et::T, ::Val{N}) -> NTuple{N+1,Vec3{T}}

`spk_eval` for the types of this file: order 0 is the CSPICE position, order 1 the
CSPICE velocity, and order k >= 2 is derivative k-1 of the CSPICE velocity function.
"""
@inline _spk_more(data::Vector{Float64}, seg::Segment, et::T, ::Val{0}) where {T <: Real} =
    (_spk_state(data, seg, et)[1],)
@inline _spk_more(data::Vector{Float64}, seg::Segment, et::T, ::Val{1}) where {T <: Real} =
    _spk_state(data, seg, et)
@inline function _spk_more(data::Vector{Float64}, seg::Segment, et::T, ::Val{N}) where {T <: Real, N}
    p, v = _spk_state(data, seg, taylor_var(et, Val(N - 1)))
    return (_values(p), _vec_derivatives(v)...)
end
