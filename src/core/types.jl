# Shared data types. Every type here is immutable: a `KernelSet` is a snapshot that
# queries read without a lock, and `furnsh`/`unload` replace it as a whole.

const Vec3{T} = SVector{3, T}

"""
    _vec_of(T, x, f=identity) -> Vector{T}

Return a `Vector{T}` of `f(v)` for the elements `v` of the iterable `x`, in linear
order. Over a static vector, a typed comprehension would give a `SizedVector`.
"""
function _vec_of(::Type{T}, x, f = identity) where {T}
    out = Vector{T}(undef, length(x))
    for (i, v) in enumerate(x)
        @inbounds out[i] = f(v)
    end
    return out
end
const Mat3{T} = SMatrix{3, 3, T, 9}

"""
    Segment

Plain-bits descriptor of one DAF segment (SPK or binary PCK).

For an SPK segment `target` moves relative to `center` and the data are in frame
`frame`. For a binary PCK segment `target` is the frame class ID of the body frame,
`frame` is the inertial reference frame and `center` is zero.

`baddr:eaddr` are 1-based DAF double-precision addresses into the data array of file
number `file` of the owning `KernelSet` (`file == 0` until the segment is placed in a
set). `init`, `intlen`, `rsize` and `nrec` are the four directory values that end a
segment of the fixed-interval Chebyshev types (SPK 2, 3, 20 and PCK 2), and are zero
for the other types. `layout` is the layout of an SPK type 10, 14 or 19 or a binary PCK
type 3 segment, checked once at load (`_segment_layout`, in `spk/spk_layout.jl`); it is
zero for the other types, for a segment that fails the checks, and for a segment of
the constructor without `layout`, whose evaluator then checks the meta data at each
call.
"""
struct Segment
    target::Int32
    center::Int32
    frame::Int32
    dtype::Int32
    t0::Float64
    t1::Float64
    file::Int32
    baddr::Int
    eaddr::Int
    init::Float64
    intlen::Float64
    rsize::Int32
    nrec::Int32
    layout::NTuple{6, Int32}
end

Segment(target, center, frame, dtype, t0, t1, file, baddr, eaddr, init, intlen, rsize, nrec) =
    Segment(
    target, center, frame, dtype, t0, t1, file, baddr, eaddr, init, intlen, rsize, nrec,
    ntuple(_ -> Int32(0), Val(6))
)

withfile(s::Segment, file::Integer) = Segment(
    s.target, s.center, s.frame, s.dtype, s.t0,
    s.t1, Int32(file), s.baddr, s.eaddr, s.init, s.intlen, s.rsize, s.nrec, s.layout
)

"Segments of one body below which `SegmentList` keeps no index: a linear scan is faster."
const _SEGMENT_INDEX_MIN = 16

"""
    SegmentList(segs::Vector{S}) -> SegmentList{S}

The segments (`Segment` or `CKSegment`) of one body (SPK), frame class (binary PCK) or
instrument (CK), in priority order, with
an index for `find_segment`. Read it as the vector `segs`. With `_SEGMENT_INDEX_MIN`
segments or more, `bounds` holds the distinct segment bounds in increasing order
(`-0.0` stored as `0.0`; a segment with `t0 > t1` or a NaN bound covers no epoch and
adds none), and `win` the first covering segment of each piece of the line: `win[2j-1]`
at `bounds[j]`, `win[2j]` between `bounds[j]` and `bounds[j+1]`, 0 for none. Otherwise
both are empty and the search scans `segs`.
"""
struct SegmentList{S} <: AbstractVector{S}
    segs::Vector{S}
    bounds::Vector{Float64}
    win::Vector{Int32}
end

Base.size(l::SegmentList) = size(l.segs)
Base.@propagate_inbounds Base.getindex(l::SegmentList, i::Int) = l.segs[i]
Base.IndexStyle(::Type{<:SegmentList}) = IndexLinear()

function SegmentList(segs::Vector{S}) where {S}
    length(segs) < _SEGMENT_INDEX_MIN && return SegmentList(segs, Float64[], Int32[])
    covers(s) = s.t0 <= s.t1                       # false for a NaN bound
    bounds = Float64[]
    for s in segs
        covers(s) && push!(bounds, s.t0 + 0.0, s.t1 + 0.0)   # `+ 0.0`: -0.0 becomes 0.0
    end
    unique!(sort!(bounds))
    isempty(bounds) && return SegmentList(segs, bounds, Int32[])
    npiece = 2 * length(bounds) - 1
    win = zeros(Int32, npiece)
    # Segments in priority order each take the pieces of their range that no earlier
    # segment took. `next[p]` leads to the first piece at or after `p` not yet taken
    # (`npiece + 1` for none); the paths are compressed, so the fill is nearly linear.
    next = collect(1:(npiece + 1))
    function free(p)
        r = p
        while next[r] != r
            r = next[r]
        end
        while next[p] != r                         # compress the path to `r`
            q = next[p]
            next[p] = r
            p = q
        end
        return r
    end
    for (i, s) in enumerate(segs)
        covers(s) || continue
        lo = 2 * searchsortedfirst(bounds, s.t0 + 0.0) - 1
        hi = 2 * searchsortedfirst(bounds, s.t1 + 0.0) - 1
        p = free(lo)
        while p <= hi                              # invariant: pieces lo:p-1 are taken
            win[p] = i
            next[p] = p + 1
            p = free(p + 1)
        end
    end
    return SegmentList(segs, bounds, win)
end

"""
    CKSegment

Plain-bits descriptor of one segment of a CK (orientation) kernel: the orientation of
the structure `inst` relative to the frame `frame`, as data type `dtype`, for the
encoded spacecraft clock times `t0 <= sclk <= t1` (ticks). `avflag` tells whether the
segment holds angular velocity. `baddr:eaddr` and `file` have the meaning that they
have in `Segment`.
"""
struct CKSegment
    inst::Int32
    frame::Int32
    dtype::Int32
    avflag::Bool
    t0::Float64
    t1::Float64
    file::Int32
    baddr::Int
    eaddr::Int
end

withfile(s::CKSegment, file::Integer) = CKSegment(
    s.inst, s.frame, s.dtype, s.avflag,
    s.t0, s.t1, Int32(file), s.baddr, s.eaddr
)

"""
    DAF

One opened binary DAF kernel. `data[a]` is the double at DAF address `a` (the whole
file viewed as doubles, memory-mapped when the byte order is native and converted
into an owned array when it is not). `kind` is `:SPK`, `:PCK` or `:CK`. `segments`
(SPK and PCK) and `cksegments` (CK) are in file order, so a later segment has priority
over an earlier one; the vector that does not fit `kind` is empty. `names[k]` is the
name of array `k` (`dafgn`), in the same order. `bodies` are the body names of a kernel
loaded from memory (`furnsh` of a `DAFHandle`), empty for a file.
"""
struct DAF
    path::String
    kind::Symbol
    data::Vector{Float64}
    segments::Vector{Segment}
    cksegments::Vector{CKSegment}
    names::Vector{String}
    bodies::Vector{Tuple{String, Int32}}   # body names of the kernel (in memory only)
end

DAF(path, kind, data, segments::Vector{Segment}, cksegments::Vector{CKSegment}, names::Vector{String}) =
    DAF(path, kind, data, segments, cksegments, names, Tuple{String, Int32}[])

"Value of a kernel-pool variable: numeric or character, always a vector."
const PoolValue = Union{Vector{Float64}, Vector{String}}

"One assignment of a text kernel: `name = value` or, if `append`, `name += value`."
struct Assignment
    name::String
    append::Bool
    value::PoolValue
end

"One parsed text kernel: its assignments in file order."
struct TextKernel
    path::String
    assignments::Vector{Assignment}
end

"""
    EphemerisProvider

A body whose state comes from a function of the program instead of a file: `f(et)`
returns the state (km, km/s) of `body` relative to `center` in frame `frame` for
`t0 <= et <= t1`. It enters the load list as a file with one SPK segment (`kind` is
`:SPK`), so the rules of priority and of `unload` are those of a file.
"""
struct EphemerisProvider
    name::String
    body::Int32
    center::Int32
    frame::Int32
    t0::Float64
    t1::Float64
    f::Any
    kind::Symbol
    bodies::Vector{Tuple{String, Int32}}   # body names that come and go with the provider
    ftype::Any                             # the type of `f` that `add_ephemeris!` saw; it selects the C pointers
end

"""
    FrameProvider

A frame whose orientation comes from a function of the program: `f(et)` returns the
3x3 matrix that takes vectors from frame `id` (named `name`, centered on `center`) to
frame `relative`. It enters the load list as a file (`kind` is `:TEXT`, as a frame
kernel), and the frame table gives it class `FRAME_PROVIDER_CLASS` with its index in
the load list as the class ID.
"""
struct FrameProvider
    name::String
    path::String
    id::Int32
    center::Int32
    relative::Int32
    f::Any
    kind::Symbol
    ftype::Any                             # the type of `f` that `add_frame!` saw; it selects the C pointers
end

"Frame class of a `FrameProvider` (CSPICE uses 1 to 6)."
const FRAME_PROVIDER_CLASS = Int32(7)

"Data type of the SPK segment of an `EphemerisProvider` (`baddr` is its index in the load list)."
const PROVIDER_DTYPE = Int32(-1)

"""
    Loaded

One entry of the load list of a `KernelSet`, in load order. `source` is the path of
the meta-kernel that caused the load, or `""` for a kernel loaded directly.
"""
struct Loaded
    path::String
    source::String
    content::Union{DAF, TextKernel, DSKFile, EKFile, EphemerisProvider, FrameProvider}
end

"""
    FrameDef

Definition of a reference frame. `class` is the SPICE frame class: 1 inertial,
2 PCK body-fixed, 3 CK, 4 fixed offset (TK), 5 dynamic. `classid` is the ID inside
the class (for class 2 the body or binary PCK frame class ID; for class 4 the ID used
in the `TKFRAME_<classid>_*` variables). `center` is the body at the frame origin.
"""
struct FrameDef
    id::Int32
    name::String
    class::Int32
    classid::Int32
    center::Int32
end

"""
    TKFrame

Fixed-offset frame: `rot` rotates vectors from this frame to frame `relative`
(the meaning of `TKFRAME_*_MATRIX`).
"""
struct TKFrame
    relative::Int32
    rot::Mat3{Float64}
end

"""
    BodyRot

Orientation constants of one body from a text PCK (`BODY<id>_POLE_RA` and so on), as
`tisbod` of CSPICE uses them. Angles are in degrees as stored. `pole_ra`, `pole_dec`
are polynomials in Julian centuries, `pm` is a polynomial in days, the `nut_prec_*`
vectors are the trigonometric amplitudes and `nut_prec_angles` holds the (offset,
rate per century) pairs of the body system, flattened as stored. `ref` is the
inertial reference frame (`BODY<id>_CONSTS_REF_FRAME`, default 1 = J2000) and
`jed_epoch` the reference epoch (`BODY<id>_CONSTS_JED_EPOCH`, default 2451545.0).
`phase_degree` is the polynomial degree of the nutation-precession angles of the body
system (`BODY<sys>_MAX_PHASE_DEGREE`, default 1), stored as given: the evaluation
rejects a value outside 1:3. `specerr` is `:none`, or `:competingepochspec` or
`:competingframespec` if the pool holds both forms of the epoch or frame variable of the
system, or `:intoutofrange` if the frame is not a 32-bit integer (`ref` is then 1): the
evaluation throws it, as `tisbod_` does.
"""
struct BodyRot
    pole_ra::Vector{Float64}
    pole_dec::Vector{Float64}
    pm::Vector{Float64}
    nut_prec_ra::Vector{Float64}
    nut_prec_dec::Vector{Float64}
    nut_prec_pm::Vector{Float64}
    nut_prec_angles::Vector{Float64}
    ref::Int32
    jed_epoch::Float64
    phase_degree::Int32
    specerr::Symbol
end

"""
    LeapSeconds

Contents of a leap-second kernel: `DELTET/DELTA_T_A`, `K`, `EB`, `M` (two values) and
the `DELTET/DELTA_AT` table as (TAI−UTC seconds, epoch in TDB-like seconds past
J2000 of the UTC day start as the kernel `@date` gives it) pairs, flattened as stored.
"""
struct LeapSeconds
    delta_t_a::Float64
    k::Float64
    eb::Float64
    m::NTuple{2, Float64}
    delta_at::Vector{Float64}
end

"""
    SclkType1

Data of one type 1 spacecraft clock (`SCLK01_*` and `SCLK_PARTITION_*` variables of
clock `id`), as `sc01` of CSPICE uses them; built once by `build_sclk` and never
modified.

- `coef`: the coefficient records, flattened: encoded SCLK (ticks), parallel time
  (seconds past J2000 in the time system `timsys`), rate (seconds per most
  significant count), for each record.
- `pstart`, `pstop`: partition start and stop times, in ticks, as stored.
- `moduli`, `offsets`: modulus and offset of each of the `nfield` clock fields.
- `delim`: code of the output delimiter, 1 to 5 for `.`, `:`, `-`, `,` and blank.
- `timsys`: parallel time system, 1 for TDB and 2 for TDT.
- `tikmsc`: ticks in one count of the most significant field.
- `mxtick`: largest encoded SCLK, the rounded sum of the partition lengths.
"""
struct SclkType1
    id::Int32
    coef::Vector{Float64}
    pstart::Vector{Float64}
    pstop::Vector{Float64}
    moduli::Vector{Float64}
    offsets::Vector{Float64}
    nfield::Int32
    delim::Int32
    timsys::Int32
    tikmsc::Float64
    mxtick::Float64
end

"""
    NameTable <: AbstractDict{String,Int32}

Table of names normalized with `normalize_name` and their codes, for the body and frame
names of `KernelSet` and of the built-in tables. Open addressing: `slots` (length a power
of two, at most half full) holds 0 or an index into `keys`, `vals` and `hashes`. A
lookup normalizes the name while it hashes and compares it (`names.jl`), so it allocates
nothing for an ASCII name. Built once and never modified.
"""
struct NameTable <: AbstractDict{String, Int32}
    keys::Vector{String}
    vals::Vector{Int32}
    hashes::Vector{UInt64}
    slots::Vector{Int32}
end

# Immutable snapshot of everything loaded. Built by `build_kernelset` from the load
# list; never modified afterwards. Declared `mutable` with `const` fields only so that
# it lives behind one pointer: the atomic reference in `SpiceContext` is then one word,
# and readers on many threads do not contend.
#
# - `loaded`: the load list, in load order.
# - `daf`: data arrays of the DAF files; `Segment.file` indexes this vector.
# - `spk`: SPK segments by target body, highest priority first (later file first, and
#   inside a file later segment first), which is the search order of CSPICE, each list
#   with the index of `find_segment` (`SegmentList`).
# - `pck`: binary PCK segments by frame class ID, in the same priority order and form.
# - `pool`: kernel-pool variables after all assignments, in load order.
# - `name2code`, `code2name`: body names defined in the pool (`NAIF_BODY_NAME` and
#   `NAIF_BODY_CODE`); keys of `name2code` are normalized with `normalize_name`. The
#   built-in table is consulted after these.
# - `frames`, `framename2id`: frames defined in the pool; the built-in table is
#   consulted before these, as in CSPICE. Keys of `framename2id` are normalized.
# - `tk`: fixed-offset frames by frame ID.
# - `bodyrot`: text-PCK orientation constants by body ID.
# - `lsk`: leap-second data, or `nothing` if no leap-second kernel is loaded.
# - `ck`: CK segments by instrument ID, in the priority order and form of `spk`.
# - `sclk`: type 1 spacecraft clocks by clock ID (the spacecraft ID, a negative number).
# - `ckmeta`: the pair (`CK_<id>_SCLK`, `CK_<id>_SPK`) for each CK ID that has one of
#   these variables in the pool; a missing one of the two holds the default of `ckmeta`.
# - `dyn`, `switch`: definitions of the dynamic frames (class 5) and of the switch frames
#   (class 6) by frame ID, parsed from the pool (`dynframes.jl`, `switchframes.jl`).
# - `inner`: the snapshot with the same data that the evaluation of a dynamic frame of
#   this snapshot uses, or `nothing` at the recursion limit of CSPICE (`dynframes.jl`).
# - `pooledited`: true if `pool` holds direct edits (`pdpool`, `lmpool`, ...), so that it
#   is not the result of the text kernels of `loaded` alone (`pool_write.jl`).
# - `bodydefs`: the name and code pairs of `boddef`, oldest first.
# - `dskfiles`: the loaded DSK files, in load order; `DSKSegment.file` indexes this vector.
# - `dsk`: DSK segments by center body ID, in the search order of CSPICE (later file
#   first, and inside a file later segment first).
# - `ekfiles`: the loaded EK files, in load order (a file that is loaded twice is here once).
# - `ektables`: the tables of the loaded EK files, in load order; `EKTable.segs` indexes
#   `ekfiles` (`ek/file.jl`).

"""
    KernelSet(ctx::SpiceContext = default_context())

Return the current snapshot of the kernels loaded in `ctx`, read atomically.

Every call that reads kernel data takes a `KernelSet` in place of the context, whether
its signature is written `f([ctx,] ...)` or `f([ctx | ks,] ...)`. A snapshot never
changes: `furnsh`, `unload`, `kclear` and the pool edits of a context make a new one,
and a snapshot taken before them keeps the kernels it had. A snapshot holds no settings
of the context, such as those of [`timdef`](@ref), [`dskstl`](@ref) or
[`gfstol`](@ref): a call on a snapshot uses their defaults. The fields are internal.

# Examples
```jldoctest
julia> ctx = SpiceContext();

julia> pdpool(ctx, "MY_VALUES", [1.0]);

julia> ks = KernelSet(ctx);

julia> pdpool(ctx, "MY_VALUES", [1.0, 2.0]);

julia> gdpool(ks, "MY_VALUES")
1-element Vector{Float64}:
 1.0
```
"""
mutable struct KernelSet
    const loaded::Vector{Loaded}
    const daf::Vector{Vector{Float64}}
    const spk::Dict{Int32, SegmentList{Segment}}
    const pck::Dict{Int32, SegmentList{Segment}}
    const pool::Dict{String, PoolValue}
    const name2code::NameTable
    const code2name::Dict{Int32, String}
    const frames::Dict{Int32, FrameDef}
    const framename2id::NameTable
    const tk::Dict{Int32, TKFrame}
    const bodyrot::Dict{Int32, BodyRot}
    const lsk::Union{Nothing, LeapSeconds}
    const ck::Dict{Int32, SegmentList{CKSegment}}
    const sclk::Dict{Int32, SclkType1}
    const ckmeta::Dict{Int32, NTuple{2, Int32}}
    const dyn::Dict{Int32, DynFrame}
    const switch::Dict{Int32, SwitchFrame}
    const inner::Union{Nothing, DynLevel{KernelSet}}
    const pooledited::Bool
    const bodydefs::Vector{Tuple{String, Int32}}
    const dskfiles::Vector{DSKFile}
    const dsk::Dict{Int32, Vector{DSKSegment}}
    const ekfiles::Vector{EKFile}
    const ektables::Vector{EKTable}
end

"""
    TimeDefaults

Immutable snapshot of the three defaults of `timdef`: `calendar` is `"GREGORIAN"`,
`"JULIAN"` or `"MIXED"`; `system` is `"UTC"`, `"TDB"`, `"TDT"`, `"TT"` or `""`; `zone`
is `""` or an offset such as `"UTC-7"`. At most one of `system` and `zone` is not
empty. `yearbound` is the first year of the 100 years that a year of two digits
abbreviates (`tsetyr`; 1969 at start, so 69 is 1969 and 68 is 2068). `check` is the
range check of the components of a time string (`tparch`; off at start). Declared
`mutable` with `const` fields only so that it lives behind one pointer, as `KernelSet`
does.
"""
mutable struct TimeDefaults
    const calendar::String
    const system::String
    const zone::String
    const yearbound::Int
    const check::Bool
    function TimeDefaults(calendar, system, zone, yearbound::Integer = 1969, check::Bool = false)
        @assert yearbound > 0 "the first year of the interval of abbreviated years is positive"
        return new(calendar, system, zone, yearbound, check)
    end
end

"The defaults of CSPICE at start: Gregorian calendar, UTC, no time zone."
TimeDefaults() = TimeDefaults("GREGORIAN", "UTC", "")

"""
    SpiceContext()

Create an empty kernel context: the loaded kernels and the settings that the queries read.

Every call that reads kernels takes a context as an optional first argument. Without
it the call uses [`default_context`](@ref), one context for the whole process.
Contexts are independent: [`furnsh`](@ref) on one context does not change another.

A context holds:

- the loaded kernels and the kernel pool ([`furnsh`](@ref), [`unload`](@ref),
  [`kclear`](@ref), [`pdpool`](@ref), [`boddef`](@ref));
- the time defaults of [`timdef`](@ref), [`tsetyr`](@ref) and [`tparch`](@ref);
- the pool watchers of [`swpool`](@ref);
- the DSK tolerances of [`dskstl`](@ref) and the search tolerance of [`gfstol`](@ref).

A context can be shared between threads. A query takes no lock. A call that changes
the context (a load, an unload, an edit of the pool or of a setting, a [`cvpool`](@ref)
that clears an update) is atomic: a query
that runs at the same time sees the context before the change or after it, never a part
of it. Two changes on two threads are applied one after the other.

# Examples
```jldoctest
julia> ctx = SpiceContext();

julia> ktotal(ctx)
0

julia> pdpool(ctx, "MY_VALUES", [1.0, 2.0]);

julia> gdpool(ctx, "MY_VALUES")
2-element Vector{Float64}:
 1.0
 2.0

julia> expool("MY_VALUES")    # the default context is not changed
false
```

See also [`default_context`](@ref), [`furnsh`](@ref).
"""
mutable struct SpiceContext
    @atomic ks::KernelSet
    const lock::ReentrantLock
    @atomic timedefs::TimeDefaults
    const watch::PoolWatch
    @atomic dsktols::DSKTolerances
    @atomic gftol::Float64
    SpiceContext(ks::KernelSet, lock::ReentrantLock) =
        new(ks, lock, TimeDefaults(), PoolWatch(), DSKTolerances(), 1.0e-6)
end

"""
    @_context_forms f(args...; kws...) [where {...}]
    @_context_forms begin ... end

Define the forms of `f` on a context and on the default context, which forward to the
method of `f` on a `KernelSet`:

    f(ctx::SpiceContext, args...; kws...) = f(KernelSet(ctx), args...; kws...)
    f(args...; kw...) = f(default_context(), args...; kw...)

The positional arguments keep their types and default values, and a `where` clause
applies to both forms. The keywords as written belong to the form on a context, where a
default value may use `ctx`; the form on the default context passes its keywords on as
`kw...`. A block defines the forms of each signature in it. A docstring above the macro
call documents the form on the default context. The arguments must not be named `ctx`
or `kw`.
"""
macro _context_forms(ex)
    return esc(_context_forms_expr(ex, __source__, true))
end

"""
    @_default_context_form f(args...; kws...) [where {...}]
    @_default_context_form begin ... end

Define `f(args...; kws...) = f(default_context(), args...; kws...)`: the form on the
default context of a call whose form on a context is written by hand. The signature,
keywords included, is the one written.
"""
macro _default_context_form(ex)
    return esc(_context_forms_expr(ex, __source__, false))
end

# The names that a call forwards: `x` for `x`, `x::T` and `x::T = v`; `x...` for a
# vararg; `k = k` for a keyword `k`.
function _forwarded_name(a)
    a isa Expr && a.head === :kw && (a = a.args[1])
    vararg = a isa Expr && a.head === :...
    vararg && (a = a.args[1])
    a isa Expr && a.head === :(::) && length(a.args) == 2 && (a = a.args[1])
    a isa Symbol || throw(ArgumentError("call forms: unnamed argument in the signature"))
    return vararg ? Expr(:..., a) : a
end
_forwarded_keyword(a) = (n = _forwarded_name(a); n isa Symbol ? Expr(:kw, n, n) : n)

function _context_forms_expr(ex, line, both::Bool)
    if ex isa Expr && ex.head === :block
        block = Expr(:block)
        for e in ex.args
            e isa LineNumberNode && (line = e)
            push!(block.args, e isa LineNumberNode ? e : _context_forms_expr(e, line, both))
        end
        return block
    end
    call, wheres = ex, Any[]
    while call isa Expr && call.head === :where
        append!(wheres, call.args[2:end])
        call = call.args[1]
    end
    call isa Expr && call.head === :call ||
        throw(ArgumentError("call forms: expected a signature, got $ex"))
    f, args = call.args[1], call.args[2:end]
    kws = !isempty(args) && args[1] isa Expr && args[1].head === :parameters ?
        popfirst!(args).args : Any[]
    names = map(_forwarded_name, args)
    @assert !any(n -> n in (:ctx, :kw, :(ctx...), :(kw...)), names) "call forms: the \
        argument names `ctx` and `kw` are reserved"
    forms = Expr(:block)
    signed(c) = isempty(wheres) ? c : Expr(:where, c, wheres...)
    define(sig, body) = push!(forms.args, Expr(:(=), signed(sig), Expr(:block, line, body)))
    params = isempty(kws) ? () : (Expr(:parameters, kws...),)
    passed = isempty(kws) ? () : (Expr(:parameters, map(_forwarded_keyword, kws)...),)
    if both
        ks = Expr(:call, GlobalRef(@__MODULE__, :KernelSet), :ctx)
        define(
            Expr(:call, f, params..., :(ctx::$SpiceContext), args...),
            Expr(:call, f, passed..., ks, names...)
        )
        params = passed = isempty(kws) ? () : (Expr(:parameters, Expr(:..., :kw)),)
    end
    dc = Expr(:call, GlobalRef(@__MODULE__, :default_context))
    define(Expr(:call, f, params..., args...), Expr(:call, f, passed..., dc, names...))
    # A docstring written above the macro call documents the form on the default context.
    doc = GlobalRef(Base, Symbol("@__doc__"))
    forms.args[end] = Expr(:macrocall, doc, line, forms.args[end])
    return forms
end
