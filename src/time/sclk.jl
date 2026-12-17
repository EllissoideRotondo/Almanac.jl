# Spacecraft clocks (SCLK), type 1, as `sc01.f`. An encoded value ("ticks") counts ticks
# from the start of the first partition; a piecewise linear function gives TDB or TDT.

"Delimiters that separate the fields of a clock string on input (`sctk01`)."
const _SCLK_DELIMS = ".:-, "
"Output delimiters by code 1 to 5 (`SCLK01_OUTPUT_DELIM`)."
const _SCLK_OUTPUT_DELIM = ('.', ':', '-', ',', ' ')
"Largest number of clock fields (`MXNFLD`)."
const _SCLK_MXNFLD = 10

"""
    _sclk_fault(pool, sc) -> Union{SpiceError,Nothing}

The error of the first fault of the type 1 data of the clock `sc` in the
pool, or `nothing` if the data are complete and valid. The checks are those of
`zzscad01`, `scli01` and `scld01`, in their order: the field count (1 to 10), the output
delimiter code (1 to 5) and the time system code (1 or 2, optional) are single integers;
the coefficients, the partition bounds, the offsets and the moduli are present; the
partition lists have the same length; the coefficient count is a multiple of three; the
counts of the offsets and of the moduli equal the field count; each modulus is at least 1.
"""
function _sclk_fault(pool::AbstractDict, sc::Integer)
    suffix = "_$(-Int(sc))"
    notfound(name) = SpiceError(
        :kernelvarnotfound, "the kernel variable $name$suffix of the spacecraft clock " *
            "$sc is absent or malformed",
    )
    outofrange(name, v) = SpiceError(
        :valueoutofrange,
        "the value $v of the kernel variable $name$suffix is out of range",
    )
    # The integer items, read by `scli01_` (`gipool_`, one value each)
    ivals = Int32[]
    for (name, lo, hi) in (
            ("SCLK01_N_FIELDS", 1, _SCLK_MXNFLD), ("SCLK01_OUTPUT_DELIM", 1, 5),
            ("SCLK01_TIME_SYSTEM", 1, 2),
        )
        v = get(pool, name * suffix, nothing)
        # the time system is optional and defaults to 1 (TDB)
        v === nothing && name == "SCLK01_TIME_SYSTEM" && break
        x = v isa Vector{Float64} && length(v) == 1 ? _gipool_first(v, ""; strict = false) : nothing
        x === nothing && return notfound(name)
        lo <= x <= hi || return outofrange(name, x)
        push!(ivals, x)
    end
    nfield = Int(ivals[1])
    # The d.p. items, in the order of `zzscad01`
    names = (
        "SCLK01_COEFFICIENTS", "SCLK_PARTITION_START", "SCLK_PARTITION_END",
        "SCLK01_OFFSETS", "SCLK01_MODULI",
    )
    for name in names
        _pool_numbers(pool, name * suffix) === nothing && return notfound(name)
    end
    coef, pstart, pstop, offsets, moduli = map(n -> _pool_numbers(pool, n * suffix), names)
    length(pstart) == length(pstop) || return SpiceError(
        :numpartsunequal, "the clock $sc has $(length(pstart)) partition start " *
            "times and $(length(pstop)) partition end times",
    )
    length(coef) % 3 == 0 || return SpiceError(
        :invalidsize, "coefficient count for SCLK01_COEFFICIENTS$suffix must be a " *
            "multiple of 3 but was $(length(coef))",
    )
    length(offsets) == nfield || return SpiceError(
        :invalidsize, "offset count $(length(offsets)) does not match field count " *
            "$nfield for SCLK $sc",
    )
    for m in moduli
        m < 1.0 && return outofrange("SCLK01_MODULI", m)
    end
    length(moduli) == nfield || return SpiceError(
        :invalidsize, "modulus count $(length(moduli)) does not match field count " *
            "$nfield for SCLK $sc",
    )
    return nothing
end

"""
    _sclk_build(pool, sc) -> Union{SclkType1,Nothing}

Data of the type 1 clock `sc` from the pool variables with the suffix `_<-sc>`, or
`nothing` if [`_sclk_fault`](@ref) finds a fault in them. `SCLK01_TIME_SYSTEM` is
optional and defaults to 1 (TDB), as in `zzscad01`.
"""
function _sclk_build(pool::AbstractDict, sc::Integer)
    _sclk_fault(pool, sc) === nothing || return nothing
    suffix = "_$(-Int(sc))"
    num(name) = _pool_numbers(pool, name * suffix)::Vector{Float64}
    coef = num("SCLK01_COEFFICIENTS")
    pstart = num("SCLK_PARTITION_START")
    pstop = num("SCLK_PARTITION_END")
    moduli = num("SCLK01_MODULI")
    offsets = num("SCLK01_OFFSETS")
    nfield = Int(_gipool_first(num("SCLK01_N_FIELDS"), "")::Int32)
    delcde = _gipool_first(num("SCLK01_OUTPUT_DELIM"), "")::Int32
    ts = _pool_numbers(pool, "SCLK01_TIME_SYSTEM" * suffix)
    timsys = ts === nothing ? Int32(1) : _gipool_first(ts, "")::Int32
    tikmsc = 1.0
    for i in nfield:-1:2              # invariant: tikmsc = product of moduli[i+1:nfield]
        tikmsc *= moduli[i]
    end
    mxtick = 0.0
    for i in eachindex(pstart)  # invariant: mxtick = rounded length of partitions 1:i-1
        mxtick = _dnint(pstop[i] - pstart[i] + mxtick)
    end
    return SclkType1(
        Int32(sc), coef, pstart, pstop, moduli, offsets, Int32(nfield),
        delcde, timsys, tikmsc, mxtick
    )
end

"""
    build_sclk(pool) -> Dict{Int32,SclkType1}

Type 1 clocks of the pool, by clock ID: one for each variable `SCLK_DATA_TYPE_<n>` whose
first value rounds to 1 (the clock ID is `-n`) and whose `SCLK01_*` data are complete
and valid. A clock with
incomplete data is left out, so that loading a kernel never fails; a conversion with
that clock then throws `SpiceError`.
"""
function build_sclk(pool::AbstractDict)
    out = Dict{Int32, SclkType1}()
    prefix = "SCLK_DATA_TYPE_"
    for (name, value) in pool
        startswith(name, prefix) || continue
        s = SubString(name, ncodeunits(prefix) + 1)
        n = tryparse(Int32, s)
        # `scty01_` reads only SCLK_DATA_TYPE_<n>, so SCLK_DATA_TYPE_077 is not clock -77.
        (n === nothing || string(n) != s) && continue
        # The type is the first value, rounded, as `gipool_(name, 1, 1, ...)` of `scty01_`.
        _gipool_first(value, name; strict = false) == 1 || continue
        clock = _sclk_build(pool, -n)
        clock === nothing || (out[-n] = clock)
    end
    return out
end

"""
    sctype([ctx,] sc) -> Int

Return the data type of the spacecraft clock `sc`, as
`sctype` of SPICELIB.

`sc` is the NAIF ID of the spacecraft, a negative number. The value is the one of
`SCLK_DATA_TYPE_<-sc>`. The conversion calls support only type 1.

Throws `SpiceError(:kernelvarnotfound)` if no SCLK kernel for `sc` is loaded. For a
type 1 clock, the call also checks the data of the clock as `scty01` does, and throws
the SCLK kernel errors of [`sct2e`](@ref).

# References

- [NAIF documentation of `sctype`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/FORTRAN/spicelib/sctype.html)
"""
function sctype(ks::KernelSet, sc::Integer)
    id = _int32_arg(sc)
    t = _sctype_value(ks, id)
    # `scty01` loads a type 1 clock through `zzscup01`, which signals on bad data
    (t == 1 && !haskey(ks.sclk, id)) && _sclk_missing(ks, id)
    return t
end

function _sctype_value(ks::KernelSet, sc::Integer)
    name = "SCLK_DATA_TYPE_$(-Int(sc))"
    v = _pool_numbers(ks.pool, name)
    (v === nothing || isempty(v)) && throw(
        SpiceError(
            :kernelvarnotfound,
            "kernel variable $name was not found in the kernel pool; no SCLK kernel is " *
                "loaded for the clock $sc"
        )
    )
    return Int(_gipool_first(v, name)::Int32)
end

"Throw the error that tells why the clock `sc` has no data in `ks.sclk`."
@noinline function _sclk_missing(ks::KernelSet, sc::Integer)
    t = _sctype_value(ks, sc)
    t == 1 || throw(SpiceError(:notsupported, "clock type $t of the clock $sc is not supported"))
    fault = _sclk_fault(ks.pool, sc)
    fault === nothing && throw(SpiceError(:bug, "the clock $sc has valid data but was not built"))
    throw(fault)
end

"""
    _sclk(ks, sc) -> SclkType1

Data of the type 1 clock `sc`. Throws `SpiceError` with kind `:notsupported` (a clock
type other than 1) or the kind of the fault that [`_sclk_fault`](@ref) finds in the
data.
"""
@inline function _sclk(ks::KernelSet, sc::Integer)
    clock = get(ks.sclk, _int32_arg(sc), nothing)
    clock === nothing && _sclk_missing(ks, sc)
    return clock
end

@noinline _sclk_range(sc, what) = throw(
    SpiceError(
        :valueoutofrange,
        "$what of the spacecraft clock $sc is outside the range of the SCLK kernel"
    )
)
@noinline _sclk_badrate(sc) = throw(
    SpiceError(
        :valueoutofrange,
        "invalid SCLK rate (not positive) for the spacecraft clock $sc"
    )
)
@noinline _sclk_badsys(sc, sys) = throw(
    SpiceError(
        :valueoutofrange,
        "invalid time system code $sys was found for the spacecraft clock $sc"
    )
)
@noinline _sclk_nolsk() = throw(
    SpiceError(
        :missingtimeinfo,
        "a spacecraft clock with parallel time system TDT needs a leap-second kernel"
    )
)

"""
    _sclk_record(coef, col, x) -> Int

Index of the coefficient record to use for the value `x` of column `col` (1 ticks,
2 parallel time): the last record whose value is `<= x`, and the first record if `x` is
before all, found with the bisection of `scte01`. Requires `length(coef) >= 3`.
"""
@inline function _sclk_record(coef::Vector{Float64}, col::Int, x::Float64)
    n = length(coef) ÷ 3
    @inbounds x < coef[3 * (n - 1) + col] || return n
    lower, upper = 1, n
    # invariant: record `lower` is <= x or lower == 1; record `upper` is > x
    while lower < upper - 1
        middle = (lower + upper) ÷ 2
        if @inbounds x < coef[3 * (middle - 1) + col]
            upper = middle
        else
            lower = middle
        end
    end
    return lower
end

"`x` converted by `unitim_` from `insys` to `outsys` if the parallel time of `clock` is TDT (2); `x` as it is for TDB (1)."
@inline function _sclk_unitim(ks::KernelSet, clock::SclkType1, x::Real, insys, outsys)
    clock.timsys == 1 && return x
    clock.timsys == 2 || _sclk_badsys(clock.id, clock.timsys)
    l = ks.lsk
    l === nothing && _sclk_nolsk()
    return _unitim(l, x, insys, outsys)
end

"TDB seconds past J2000 of the parallel time `partim` of `clock` (`unitim_`), generic over the number type."
@inline _sclk_to_tdb(ks::KernelSet, clock::SclkType1, partim::Real) =
    _sclk_unitim(ks, clock, partim, _US_TDT, _US_TDB)

"Parallel time of `clock` for the TDB epoch `et` (`unitim_`, three fixed-point steps), generic over the number type."
@inline _sclk_from_tdb(ks::KernelSet, clock::SclkType1, et::Real) =
    _sclk_unitim(ks, clock, et, _US_TDB, _US_TDT)

"""
    _sct2e(ks, clock, sclkdp::T) -> T

ET of the encoded SCLK `sclkdp` (`scte01`). The function is piecewise linear, so a
`Taylor` or dual number passes through; the record is chosen with `primal`. Throws
`SpiceError(:valueoutofrange)` for ticks outside the clock range.
"""
@inline function _sct2e(ks::KernelSet, clock::SclkType1, sclkdp::T) where {T <: Real}
    coef = clock.coef
    p = primal(sclkdp)
    (p < coef[1] || p > clock.mxtick || isnan(p)) && _sclk_range(clock.id, "the encoded SCLK $p")
    k = 3 * (_sclk_record(coef, 1, p) - 1)
    @inbounds c1, c2, c3 = coef[k + 1], coef[k + 2], coef[k + 3]
    c3 <= 0.0 && _sclk_badrate(clock.id)
    rate = c3 / clock.tikmsc
    return _sclk_to_tdb(ks, clock, c2 + rate * (sclkdp - c1))
end

"""
    _sce2c(ks, clock, et::T) -> T

Continuous encoded SCLK of the ET `et` (`scec01`), piecewise linear and generic over the
number type as `_sct2e`. Throws `SpiceError(:valueoutofrange)` for an epoch outside the
clock range.
"""
@inline function _sce2c(ks::KernelSet, clock::SclkType1, et::T) where {T <: Real}
    coef = clock.coef
    partim = _sclk_from_tdb(ks, clock, et)
    p = primal(partim)
    (p < coef[2] || isnan(p)) && _sclk_range(clock.id, "the epoch $(primal(et))")
    k = 3 * (_sclk_record(coef, 2, p) - 1)
    @inbounds c1, c2, c3 = coef[k + 1], coef[k + 2], coef[k + 3]
    c3 <= 0.0 && _sclk_badrate(clock.id)
    rate = 1.0 / (c3 / clock.tikmsc)
    sclkdp = c1 + rate * (partim - c2)
    primal(sclkdp) > clock.mxtick && _sclk_range(clock.id, "the epoch $(primal(et))")
    return sclkdp
end

"""
    _sce2t(ks, clock, et) -> Float64

Discrete encoded SCLK of the ET `et` (`scet01`): the first record is extended to
epochs before it and the last record to epochs after it, and the result is rounded to
whole ticks.
Throws `SpiceError(:valueoutofrange)` if the rounded value is outside the clock range.
"""
@inline function _sce2t(ks::KernelSet, clock::SclkType1, et::Float64)
    coef = clock.coef
    partim = _sclk_from_tdb(ks, clock, et)
    lower = partim < coef[2] ? 1 : _sclk_record(coef, 2, partim)
    k = 3 * (lower - 1)
    @inbounds c1, c2, c3 = coef[k + 1], coef[k + 2], coef[k + 3]
    c3 <= 0.0 && _sclk_badrate(clock.id)
    rate = 1.0 / (c3 / clock.tikmsc)
    sclkdp = _dnint(_dnint(c1 + rate * (partim - c2)))    # twice, as `scet01_`: +0.0, not -0.0
    (sclkdp < _dnint(coef[1]) || sclkdp > clock.mxtick || isnan(sclkdp)) &&
        _sclk_range(clock.id, "the epoch $et")
    return sclkdp
end

# --- numeric interface ------------------------------------------------------------------

"""
    sct2e([ctx,] sc, sclkdp) -> Real

Return the epoch, in seconds past J2000 TDB, of the encoded spacecraft clock value
`sclkdp` of the clock `sc`, as
`sct2e_c`.

`sc` is the NAIF ID of the spacecraft. `sclkdp` is in ticks, the counts of the last
field of the clock, from the start of the first partition; [`scencd`](@ref) makes it
from a clock string. A partition is a span on which the clock counts without a reset
or a jump. An SCLK kernel for `sc` must be loaded, and a leap-second kernel if the
parallel time system of the clock, the time scale to which the kernel relates the
ticks, is TDT (`SCLK01_TIME_SYSTEM_<-sc> = 2`). The result has the number type of
`sclkdp` (`Float64` for an integer), so a dual number keeps its derivative. The call
does not allocate.

Throws `SpiceError`:
- `:kernelvarnotfound` if no SCLK kernel for `sc` is loaded or its data are incomplete;
- `:numpartsunequal` if its partition start and end lists differ in length;
- `:notsupported` if the clock is not of type 1;
- `:valueoutofrange` if the field count, the delimiter code, the time system code or a
  modulus of the kernel is out of range;
- `:invalidsize` if a count of its values is wrong;
- `:valueoutofrange` if `sclkdp` is outside the range of the kernel, or if the rate of
  the coefficient record that applies is not positive;
- `:missingtimeinfo` if a leap-second kernel is needed and not loaded.

# Examples
```julia
furnsh("naif0012.tls")
furnsh("mission.tsc")
et = sct2e(-77, scencd(-77, "1/0123456789:123"))
et = scs2e(-77, "1/0123456789:123")      # the same in one call
```

See also [`sce2c`](@ref), [`scs2e`](@ref).

# References

- [NAIF documentation of `sct2e_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/sct2e_c.html)
"""
sct2e(ks::KernelSet, sc::Integer, sclkdp::Real) =
    _sct2e(ks, _sclk(ks, sc), _m_f(sclkdp))

"""
    sce2c([ctx,] sc, et) -> Real

Return the continuous encoded spacecraft clock value of the clock `sc` at `et`, as
`sce2c_c`.

`et` is in seconds past J2000 TDB. The result is in ticks from the start of the first
partition and can have a fraction, which makes it continuous; [`sce2t`](@ref) gives
the discrete value, rounded to whole ticks. [`ckgp`](@ref) takes this form. The result
has the number type of `et`, and the call does not allocate.

Throws the errors of [`sct2e`](@ref), with `et` in the place of `sclkdp`.

# Examples
A clock of 256 ticks per second of TDB that reads zero at J2000 (clock ID -77):
```jldoctest
julia> ctx = SpiceContext();

julia> lmpool(ctx, [
           "SCLK_KERNEL_ID = ( @2000-01-01 )", "SCLK_DATA_TYPE_77 = ( 1 )",
           "SCLK01_TIME_SYSTEM_77 = ( 1 )", "SCLK01_N_FIELDS_77 = ( 2 )",
           "SCLK01_MODULI_77 = ( 1000000000 256 )", "SCLK01_OFFSETS_77 = ( 0 0 )",
           "SCLK01_OUTPUT_DELIM_77 = ( 1 )", "SCLK_PARTITION_START_77 = ( 0 )",
           "SCLK_PARTITION_END_77 = ( 2.56D11 )", "SCLK01_COEFFICIENTS_77 = ( 0 0 1 )",
       ])

julia> sce2c(ctx, -77, 1.5)
384.0
```

# References

- [NAIF documentation of `sce2c_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/sce2c_c.html)
"""
sce2c(ks::KernelSet, sc::Integer, et::Real) = _sce2c(ks, _sclk(ks, sc), _m_f(et))

"""
    sce2t([ctx,] sc, et) -> Float64

Return the discrete encoded spacecraft clock value of the clock `sc` at `et`, in
whole ticks, as
`sce2t_c`.

`et` is in seconds past J2000 TDB. A dual-number `et` is taken at its plain value: the
result is a step function and has no derivative.

Throws the errors of [`sce2c`](@ref).

# References

- [NAIF documentation of `sce2t_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/sce2t_c.html)
"""
sce2t(ks::KernelSet, sc::Integer, et::Real) = _sce2t(ks, _sclk(ks, sc), primal(et))

"""
    scpart([ctx,] sc) -> (pstart::Vector{Float64}, pstop::Vector{Float64})

Return the start and stop times of the partitions of the clock `sc`, in ticks, as
`scpart_c`.

The two vectors are new and have one element for each partition; their length takes
the place of the `nparts` result of CSPICE. [`sct2e`](@ref) says what a partition is.

Throws the SCLK kernel errors of [`sct2e`](@ref).

# References

- [NAIF documentation of `scpart_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/scpart_c.html)
"""
function scpart(ks::KernelSet, sc::Integer)
    clock = _sclk(ks, sc)
    return copy(clock.pstart), copy(clock.pstop)
end

# --- strings ----------------------------------------------------------------------------

"""
    _lparsm(list, delims, nmax) -> Vector{SubString{String}}

Items of `list` separated by any character of `delims`, at most `nmax`, as `lparsm_`:
leading blanks of an item are dropped, two delimiters in a row give a blank item, and a
list that ends with a delimiter has a last blank item. A blank list has one blank item.
A blank is a delimiter only if `delims` holds one; then a run of blanks counts as one
delimiter and joins a non-blank delimiter next to it. Without a blank in `delims` an
item keeps the blanks before the delimiter that ends it, as the item of `lparsm_` does.
"""
function _lparsm(list::AbstractString, delims::AbstractString, nmax::Int)
    s = String(rstrip(list, ' '))
    items = SubString{String}[]
    isempty(s) && return push!(items, SubString(s, 1, 0))
    c = codeunits(s)
    isdelim(k) = Char(c[k]) in delims
    eol = length(c)
    b = 1
    while b <= eol
        # invariant: `items` holds the items that end before position b
        while b <= eol && c[b] == UInt8(' ')
            b += 1
        end
        e = b
        while e <= eol && !isdelim(e)
            e += 1
        end
        stop = e - 1                     # last character of the item
        if e <= eol && c[e] == UInt8(' ')
            while e <= eol && c[e] == UInt8(' ')
                e += 1
            end
            e <= eol && !isdelim(e) && (e -= 1)
        end
        # `stop` is the last byte of the item; a character of several bytes ends there
        # when the text is not ASCII, and a string index is the first byte of a character.
        push!(items, SubString(s, b, stop < b ? stop : thisind(s, stop)))
        length(items) < nmax || return items
        b = e + 1
    end
    Char(c[eol]) in delims && length(items) < nmax && push!(items, SubString(s, 1, 0))
    return items
end

"Ticks of one count of each of the `nfield` fields of `clock` (`CMPTKS` of `sc01`)."
function _sclk_cmptks(clock::SclkType1)
    nfield = Int(clock.nfield)
    cmptks = ones(nfield)
    for i in (nfield - 1):-1:1          # invariant: cmptks[i+1:nfield] are final
        cmptks[i] = cmptks[i + 1] * clock.moduli[i + 1]
    end
    return cmptks
end

"""
    sctiks([ctx,] sc, clkstr) -> Float64

Return the tick count of the clock string `clkstr` of the clock `sc`, as
`sctiks_c`.

`clkstr` has no partition number. Its fields are given most significant first and are
separated by `.`, `:`, `-`, `,` or blanks. Each field counts from its offset, the
value of `SCLK01_OFFSETS` in the SCLK kernel (the value of the field when the count is
zero). A blank field counts as its offset. Only the first 30 characters of a field are
read, as in CSPICE. The result is a count inside one partition,
not an encoded clock value; see [`scencd`](@ref).

Throws `SpiceError(:emptystring)` if `clkstr` is empty, and
`SpiceError(:invalidsclkstring)` if it is blank, has too many fields, has a field that
is not a number, or has a field below its offset.
Also throws the SCLK kernel errors of [`sct2e`](@ref).

!!! warning "Difference from CSPICE"
    A blank field, as in `","` or `".9"`, counts as its offset. CSPICE N0067 throws
    `SPICE(INVALIDSCLKSTRING)` for it in a new process and, after other clock calls,
    gives a value that depends on them.

See also [`scfmt`](@ref).

# References

- [NAIF documentation of `sctiks_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/sctiks_c.html)
"""
function sctiks(ks::KernelSet, sc::Integer, clkstr::AbstractString)
    _chkfstr("sctiks", "string `clkstr`", clkstr)       # CHKFSTR of sctiks_c
    ticks, msg = _sclk_ticks(_sclk(ks, sc), clkstr)
    isempty(msg) || throw(SpiceError(:invalidsclkstring, msg))
    return ticks
end

"""
    _sclk_ticks(clock, clkstr) -> (ticks, errmsg)

Tick count of the clock string `clkstr` (no partition number) of `clock`, and `""`; or
0 and the message of `scps01_` for a string that is blank, has too many fields, has a
field that is not a number or a field below its offset. A field is cut to 30 bytes, and
only the blank counts as white space, as in `scps01_`. [`sctiks`](@ref) and the time
values of EK queries share it.
"""
function _sclk_ticks(clock::SclkType1, clkstr::AbstractString)
    _isblank(clkstr) &&
        return 0.0, "Non partition part of the input clock string is blank."
    cmptks = _sclk_cmptks(clock)
    items = _lparsm(clkstr, _SCLK_DELIMS, _SCLK_MXNFLD)
    n = length(items)
    n > clock.nfield && return 0.0, _repmc(
            _repmc(
                _repmc(
                    "Input clock string # has # fields; maximum for this spacecraft clock is #.",
                    clkstr
                ), n
            ), Int(clock.nfield)
        )
    ticks = 0.0
    for (i, field) in enumerate(items)      # invariant: ticks = sum over the fields 1:i-1
        item = _cut_bytes(field, 30)         # `scps01_` reads items of 30 characters
        value = clock.offsets[i]
        if !_isblank(item)
            x = isascii(item) ? _try_nparsd(strip(item, ' ')) : nothing
            x === nothing && return 0.0, _repmc(
                    _repmc("Could not parse SCLK component # from # as a number.", item),
                    clkstr
                )
            value = x
        end
        value -= clock.offsets[i]
        _dnint(value) < 0 && return 0.0, _repmc(
                _repmc(
                    _repmc("Component number #, # in the SCLK string  # is invalid.", i),
                    item
                ), clkstr
            )
        ticks += value * cmptks[i]
    end
    return ticks, ""
end

"""
    scfmt([ctx,] sc, ticks) -> String

Return the clock string of the tick count `ticks` of the clock `sc`, without a
partition number, as
`scfmt_c`.

`ticks` is rounded to a whole number and split into the fields of the clock. Each
field is written with leading zeros to the width of its largest value (a field of
1e14 or more with its first 14 significant digits only, as in CSPICE), with the
output delimiter of the clock between the fields: the character `.`, `:`, `-`, `,` or
blank that `SCLK01_OUTPUT_DELIM_<-sc>` selects with 1 to 5. This is the inverse of
[`sctiks`](@ref).

Throws `SpiceError(:valueoutofrange)` if `ticks` is negative, or if the moduli and
offsets of the clock give a field no finite width.
Also throws the SCLK kernel errors of [`sct2e`](@ref).

# References

- [NAIF documentation of `scfmt_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/scfmt_c.html)
"""
function scfmt(ks::KernelSet, sc::Integer, ticks::Real)
    clock = _sclk(ks, sc)
    nfield = Int(clock.nfield)
    cmptks = _sclk_cmptks(clock)
    rem = _dnint(Float64(_plain_epoch(ticks, "scfmt")))
    (rem < 0 || !isfinite(rem)) && throw(
        SpiceError(
            :valueoutofrange,
            "negative or non-finite value for SCLK ticks: $ticks"
        )
    )
    1 <= clock.delim <= 5 || throw(
        SpiceError(
            :valueoutofrange,
            "output delimiter code $(clock.delim) of the clock $sc is not in 1:5"
        )
    )
    delim = _SCLK_OUTPUT_DELIM[clock.delim]
    io = IOBuffer()
    for i in 1:nfield       # invariant: fields 1:i-1 are written, rem is what they leave
        span = clock.moduli[i] + clock.offsets[i] - 1.0 + 0.5
        # The product of the moduli or the logarithm of the width is out of range
        (isfinite(cmptks[i]) && isfinite(span) && span > 0.0) || throw(
            SpiceError(
                :valueoutofrange,
                "the moduli and offsets of the clock $sc give field $i no finite width"
            )
        )
        value = if i < nfield
            v = trunc(rem / cmptks[i]) + clock.offsets[i]
            # `DMOD`: where rem / cmptks rounds up to a whole number, this is negative,
            # and its magnitude is printed, as by `scfm01`; the exact remainder is not
            rem = f2c_dmod(rem, cmptks[i])
            v
        else
            rem + clock.offsets[i]
        end
        width = trunc(Int, log10(span)) + 1
        i > 1 && print(io, delim)
        print(io, lpad(_sclk_field_digits(value), width, '0'))
    end
    return String(take!(io))
end

"""
    _sclk_field_digits(value) -> String

The digits that `scfm01` writes for a field: the characters before the decimal point of
`dpstrf_(value, 30, 'F')` without its sign. `dpstrf` keeps at most 14 significant
digits, so a field of 1e14 or more is rounded to them and ends in zeros.
"""
function _sclk_field_digits(value::Float64)
    abs(value) < 1.0e14 && return string(trunc(Int, abs(value)))    # all digits are exact
    s = String(_inline(_dpstrf(_ByteBuf(), value, 30)))
    dot = something(findfirst(==('.'), s), ncodeunits(s) + 1)
    return s[2:(dot - 1)]
end

"""
    _sclk_partitions(clock, rounded = true) -> (pstart, pstop, ptotls)

Partition bounds of `clock` and the rounded running totals of the partition lengths.
`rounded` rounds the bounds to whole ticks first, as `scencd_` does; `scdecd_` and
`scpars_` take them as they are.
"""
function _sclk_partitions(clock::SclkType1, rounded::Bool = true)
    pstart = rounded ? _dnint.(clock.pstart) : copy(clock.pstart)
    pstop = rounded ? _dnint.(clock.pstop) : copy(clock.pstop)
    ptotls = similar(pstart)
    acc = 0.0
    for i in eachindex(pstart)      # invariant: acc = rounded length of partitions 1:i-1
        acc = _dnint(acc + pstop[i] - pstart[i])
        ptotls[i] = acc
    end
    return pstart, pstop, ptotls
end

"""
    scencd([ctx,] sc, sclkch) -> Float64

Return the encoded spacecraft clock value of the clock string `sclkch` of the clock
`sc`, as
`scencd_c`.

`sclkch` has the form `"partition/fields"`, such as `"1/0123456789:123"`; the
partition number is optional. The result is in ticks from the start of the first
partition. Without a partition number, the first partition that holds the count is
taken.

Throws `SpiceError`:
- `:emptystring` if `sclkch` is empty;
- `:badpartnumber` if the partition number cannot be read or is not the number of a
  partition;
- `:notinpart` if the count is not inside the given partition;
- `:nopartition` if no partition holds the count;
- `:invalidsclkstring` if the fields cannot be read (see [`sctiks`](@ref)).

Also throws the SCLK kernel errors of [`sct2e`](@ref).

!!! warning "Difference from CSPICE"
    A blank field counts as its offset, as in [`sctiks`](@ref), where CSPICE N0067
    throws or gives a value that depends on earlier calls.

See also [`scdecd`](@ref), [`scs2e`](@ref).

# References

- [NAIF documentation of `scencd_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/scencd_c.html)
"""
function scencd(ks::KernelSet, sc::Integer, sclkch::AbstractString)
    _chkfstr("scencd", "string `sclkch`", sclkch)       # CHKFSTR of scencd_c
    sclkdp, kind, msg = _sclk_encode(_sclk(ks, sc), sc, sclkch, true)
    isempty(msg) || throw(SpiceError(kind, msg))
    return sclkdp
end

"""
    _sclk_encode(clock, sc, sclkch, scencd) -> (sclkdp, kind, errmsg)

Encoded clock value of the clock string `sclkch` (`"partition/fields"`, the partition
optional) of `clock`, the clock of the spacecraft `sc`, with `:none` and `""`; or 0, the error kind of `scencd_` and the
message of `scpars_`. The fields are read before the partition number, which is cut
toward zero (`nparsi_`). With `scencd` true the count and the partition bounds are
rounded to whole ticks, as in `scencd_`; with `scencd` false they are not, and a blank
string is an error of its own, as in `scpars_`, which the time values of EK queries use.
"""
function _sclk_encode(clock::SclkType1, sc::Integer, sclkch::AbstractString, scencd::Bool)
    pstart, pstop, ptotls = _sclk_partitions(clock, scencd)
    nparts = length(pstart)
    !scencd && _isblank(sclkch) &&
        return 0.0, :invalidsclkstring, "Input spacecraft clock string is blank."
    pos = something(findfirst('/', sclkch), 0)
    badpart = "Unable to parse the partition number from SCLK string #."
    kind = :badpartnumber    # the kinds are named by `kind = ...` for the registry test
    pos == 1 && return 0.0, kind, _repmc(badpart, sclkch)
    fields = SubString(sclkch, pos == 0 ? 1 : nextind(sclkch, pos))
    ticks, msg = _sclk_ticks(clock, fields)
    isempty(msg) || return 0.0, :invalidsclkstring, msg
    scencd && (ticks = _dnint(ticks))
    part = 1
    if pos > 1
        part = _try_nparsi(SubString(sclkch, 1, prevind(sclkch, pos)))
        part === nothing && return 0.0, kind, _repmc(badpart, sclkch)
        (part <= 0 || part > nparts) && return 0.0, kind, _repmc(
                _repmc(
                    _repmc(
                        "Partition number # taken from SCLK string # is not in acceptable " *
                        "range 1 to #.", part
                    ), sclkch
                ), nparts
            )
        kind = :notinpart
        (ticks < pstart[part] || ticks > pstop[part]) && return 0.0, kind, _repmc(
                _repmc(
                    "SCLK count from # does not fall in the boundaries of partition number #.",
                    fields
                ), part
            )
    else
        while part <= nparts && (ticks < pstart[part] || ticks > pstop[part])
            part += 1                # invariant: partitions 1:part-1 do not hold `ticks`
        end
        kind = :nopartition
        part > nparts && return 0.0, kind, _repmc(
                _repmc(
                    "SCLK count # does not fall in the boundaries of any of the partitions " *
                    "for spacecraft #.", fields
                ), Int(sc)
            )
    end
    sclkdp = part > 1 ? ticks - pstart[part] + ptotls[part - 1] : ticks - pstart[part]
    return sclkdp, :none, ""
end

"""
    scdecd([ctx,] sc, sclkdp) -> String

Return the clock string `"partition/fields"` of the encoded spacecraft clock value
`sclkdp` of the clock `sc`, as
`scdecd_c`.

`sclkdp` is in ticks from the start of the first partition and is rounded to whole
ticks. This is the inverse of [`scencd`](@ref).

Throws `SpiceError(:valueoutofrange)` if the ticks are not inside a partition.
Also throws the SCLK kernel errors of [`sct2e`](@ref).

# References

- [NAIF documentation of `scdecd_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/scdecd_c.html)
"""
function scdecd(ks::KernelSet, sc::Integer, sclkdp::Real)
    clock = _sclk(ks, sc)
    pstart, _, ptotls = _sclk_partitions(clock, false)
    nparts = length(pstart)
    ticks = _dnint(Float64(_plain_epoch(sclkdp, "scdecd")))
    part = ticks == ptotls[nparts] ? nparts : searchsortedlast(ptotls, ticks) + 1
    (ticks < 0 || part > nparts || isnan(ticks)) && throw(
        SpiceError(
            :valueoutofrange,
            "value for ticks, $ticks, is not inside any partition of the spacecraft clock $sc"
        )
    )
    ticks = part == 1 ? ticks + pstart[1] : ticks + pstart[part] - ptotls[part - 1]
    return string(part, '/', scfmt(ks, sc, ticks))
end

"""
    sce2s([ctx,] sc, et) -> String

Return the clock string `"partition/fields"` of the clock `sc` at `et` (seconds past
J2000 TDB), as
`sce2s_c`.

The result is [`scdecd`](@ref) of [`sce2t`](@ref), and the errors are theirs.

See also [`scs2e`](@ref).

# References

- [NAIF documentation of `sce2s_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/sce2s_c.html)
"""
sce2s(ks::KernelSet, sc::Integer, et::Real) = scdecd(ks, sc, sce2t(ks, sc, et))

"""
    scs2e([ctx,] sc, sclkch) -> Float64

Return the epoch, in seconds past J2000 TDB, of the clock string `sclkch` of the
clock `sc`, as
`scs2e_c`.

The result is [`sct2e`](@ref) of [`scencd`](@ref), and the errors are theirs.

See also [`sce2s`](@ref).

# References

- [NAIF documentation of `scs2e_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/scs2e_c.html)
"""
function scs2e(ks::KernelSet, sc::Integer, sclkch::AbstractString)
    _chkfstr("scs2e", "string `sclkch`", sclkch)       # CHKFSTR of scs2e_c
    return sct2e(ks, sc, scencd(ks, sc, sclkch))
end

# --- forms on a context and on the default context ---------------------------------------

for f in (:sct2e, :sce2c, :sce2t, :sce2s, :scdecd, :scfmt)
    @eval @_context_forms $f(sc::Integer, x::Real)
end
for f in (:scs2e, :scencd, :sctiks)
    @eval @_context_forms $f(sc::Integer, s::AbstractString)
end
for f in (:scpart, :sctype)
    @eval @_context_forms $f(sc::Integer)
end
