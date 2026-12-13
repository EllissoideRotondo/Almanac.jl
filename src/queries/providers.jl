# Bodies whose states come from functions of the program (ephemeris providers). A provider
# enters the load list as a file with one SPK segment of data type `PROVIDER_DTYPE`.

# A provider function is stored as `Any`; `add_ephemeris!` and `add_frame!` make C function
# pointers for `Float64` epochs, valid in one process (`__init__` empties the tables).
const _PROVIDER_JETS = (
    (Float64, 0), (Float64, 1), (Float64, 2), (Float64, 3),
    (Taylor{0, Float64}, 0), (Taylor{1, Float64}, 0), (Taylor{1, Float64}, 1),
    (Taylor{2, Float64}, 0), (Taylor{3, Float64}, 0),
)
const _PROVIDER_ROTATIONS = (
    Float64, Taylor{0, Float64}, Taylor{1, Float64}, Taylor{2, Float64}, Taylor{3, Float64},
    Taylor{1, Taylor{1, Float64}},
)

const _PROVIDER_JET_POINTERS = _PointerTable{NTuple{length(_PROVIDER_JETS), Ptr{Cvoid}}}()
const _PROVIDER_ROTATION_POINTERS = _PointerTable{NTuple{length(_PROVIDER_ROTATIONS), Ptr{Cvoid}}}()

"""
Empty the tables of C function pointers: those of an earlier process are not valid in a
loaded package image. Keep the memory maps at exit (`_EXITING`).
"""
function __init__()
    _pointers_reset!(_DYN_POINTERS)
    _pointers_reset!(_PROVIDER_JET_POINTERS)
    _pointers_reset!(_PROVIDER_ROTATION_POINTERS)
    _EXITING[] = false
    atexit(() -> (_EXITING[] = true))      # before the finalizers run at exit
    return nothing
end

"The pointers of `_provider_jet(p, f::F, et::T, Val(N))` for the pairs of `_PROVIDER_JETS`."
@generated function _provider_jet_pointers(::Type{F}) where {F}
    ptrs = map(_PROVIDER_JETS) do (T, N)
        :(
            @cfunction(
                _provider_jet, $(NTuple{N + 1, Vec3{T}}),
                (Ref{EphemerisProvider}, Ref{$F}, $T, Ref{Val{$N}})
            )
        )
    end
    return Expr(:tuple, ptrs...)
end

"The pointers of `_provider_rotation(p, f::F, et::T)` for the types of `_PROVIDER_ROTATIONS`."
@generated function _provider_rotation_pointers(::Type{F}) where {F}
    ptrs = map(_PROVIDER_ROTATIONS) do T
        :(@cfunction(_provider_rotation, $(Mat3{T}), (Ref{FrameProvider}, Ref{$F}, $T)))
    end
    return Expr(:tuple, ptrs...)
end

"""
Enter the pointers of the function type `F` in the tables, with the types known: the path of
`add_ephemeris!` and `add_frame!`.
"""
_provider_register_jets(::Type{F}) where {F} =
    (_pointers_put!(_PROVIDER_JET_POINTERS, F, _provider_jet_pointers(F)); nothing)
_provider_register_rotations(::Type{F}) where {F} =
    (_pointers_put!(_PROVIDER_ROTATION_POINTERS, F, _provider_rotation_pointers(F)); nothing)

"""
The pointers of the provider `p` in the table `t` of this process, made by `make(p.ftype)`
on first use (see above).
"""
@inline function _provider_pointers(t::_PointerTable, make::M, p::Union{EphemerisProvider, FrameProvider}) where {M}
    ptrs = _pointers_get(t, p.ftype)
    return _pointers_found(ptrs) ? ptrs : _provider_pointers_slow(t, make, p)
end

@noinline function _provider_pointers_slow(t::_PointerTable{V}, make::M, p) where {V, M}
    ptrs = try
        _dynamic_call(make, p.ftype)::V
    catch e
        _dynamic_missing(e, make) || rethrow()
        throw(
            SpiceError(
                :notsupported,
                "the C functions of the provider '$(p.name)' cannot be compiled in this " *
                    "process; in a program compiled with juliac --trim, add the provider " *
                    "when the program runs"
            )
        )
    end
    return _pointers_put!(t, p.ftype, ptrs)
end

"`provider_jet` through the pointer of `(T, N)`, or `nothing` without one."
@generated function _provider_jet_ccall(p::EphemerisProvider, et::T, ::Val{N}) where {T, N}
    i = findfirst(==((T, N)), _PROVIDER_JETS)
    i === nothing && return :(nothing)
    return :(
        ccall(
            _provider_pointers(_PROVIDER_JET_POINTERS, _provider_jet_pointers, p)[$i], $(NTuple{N + 1, Vec3{T}}),
            (Any, Any, $T, Any), p, p.f, et, Val($N)
        )
    )
end

"`provider_rotation` through the pointer of `T`, or `nothing` without one."
@generated function _provider_rotation_ccall(p::FrameProvider, et::T) where {T}
    i = findfirst(==(T), _PROVIDER_ROTATIONS)
    i === nothing && return :(nothing)
    return :(
        ccall(
            _provider_pointers(_PROVIDER_ROTATION_POINTERS, _provider_rotation_pointers, p)[$i], $(Mat3{T}),
            (Any, Any, $T), p, p.f, et
        )
    )
end

"""
    provider_jet(p::EphemerisProvider, et, ::Val{N}) -> NTuple{N+1,Vec3}

Return the jet of the position of `p.body` relative to `p.center` in `p.frame`. Orders 0
and 1 come from the state `p.f(et)`; order `k >= 2` is derivative `k-1` of its velocity,
from `p.f` called on a Taylor number. Throws `SpiceError(:badarraysize)` if `p.f` does
not return six numbers.
"""
@noinline function provider_jet(p::EphemerisProvider, et::T, v::Val{N}) where {T <: Real, N}
    # `@noinline` keeps this branch out of the inlined `segment_jet_native`.
    jet = _provider_jet_ccall(p, et, v)
    jet === nothing || return jet
    return _provider_jet(p, p.f, et, v)::NTuple{N + 1, Vec3{T}}
end

# The jet of `provider_jet` with the function `f` of `p`. Where the type of `f` is not
# inferred, every value is converted to `T` with an assertion, for a concrete jet type.
function _provider_jet(p::EphemerisProvider, f::F, et::T, ::Val{N}) where {F, T <: Real, N}
    if N <= 1
        s = f(et)
        _provider_check(p, s, et)
        b = firstindex(s) - 1          # an offset vector reads from its first index
        r = Vec3{T}(_tc(T, s[b + 1]), _tc(T, s[b + 2]), _tc(T, s[b + 3]))
        v = Vec3{T}(_tc(T, s[b + 4]), _tc(T, s[b + 5]), _tc(T, s[b + 6]))
        return ntuple(k -> k == 1 ? r : v, Val(N + 1))::NTuple{N + 1, Vec3{T}}
    end
    s = f(taylor_var(et, Val(N - 1)))
    _provider_check(p, s, et)
    b = firstindex(s) - 1
    # a name of its own: a variable that both branches assign is boxed in the closures
    r0 = Vec3{T}(_tc(T, _tvalue(s[b + 1])), _tc(T, _tvalue(s[b + 2])), _tc(T, _tvalue(s[b + 3])))
    dx = _tderivs(T, s[b + 4], Val(N - 1))
    dy = _tderivs(T, s[b + 5], Val(N - 1))
    dz = _tderivs(T, s[b + 6], Val(N - 1))
    return ntuple(k -> k == 1 ? r0 : Vec3{T}(dx[k - 1], dy[k - 1], dz[k - 1]), Val(N + 1))::NTuple{N + 1, Vec3{T}}
end

@inline _tc(::Type{T}, x) where {T} = convert(T, x)::T
_tvalue(x::Taylor) = x.v
_tvalue(x) = x
_tderivs(::Type{T}, x::Taylor, ::Val{M}) where {T, M} = map(y -> _tc(T, y), derivatives(x))::NTuple{M + 1, T}
_tderivs(::Type{T}, x, ::Val{M}) where {T, M} = ntuple(k -> k == 1 ? _tc(T, x) : zero(T), Val(M + 1))

"Describe the value `x` of a provider for a message, by its `length` or its `size`."
function _provider_shape(x, measure::Union{typeof(length), typeof(size)})
    name = measure === length ? "length" : "size"
    applicable(measure, x) || return "a value without a $name"
    return measure === length ? "$(length(x)) numbers" : "an array of size $(join(size(x), " x "))"
end

@noinline function _provider_check(p::EphemerisProvider, s, et)
    (applicable(length, s) && length(s) == 6) || throw(
        SpiceError(
            :badarraysize,
            "the provider '$(p.name)' of body $(p.body) returned $(_provider_shape(s, length)) at ET " *
                "$(primal(et)) s; it must return the six numbers of a state"
        )
    )
    return nothing
end

"""
    _kernel_bodies(who, bodies) -> Vector{Tuple{String,Int32}}

Return the pairs `name => code` of the iterable `bodies` as a vector of name and code,
with the blanks around each name removed. Throws `SpiceError(:badarg)` for a blank name
and for a code that is not a 32-bit integer.
"""
function _kernel_bodies(who::AbstractString, bodies)
    out = Tuple{String, Int32}[]
    for p in bodies
        first(p) isa AbstractString ||
            throw(SpiceError(:badarg, "$who: the name of a pair of `bodies` is not a string"))
        nm = String(strip(first(p)))
        isempty(nm) && throw(SpiceError(:badarg, "$who: a body name of `bodies` is blank"))
        code = last(p)
        code isa Integer ||
            throw(SpiceError(:badarg, "$who: the code of the body name \"$nm\" is not an integer"))
        push!(out, (nm, _int32_arg(code, "body code")))
    end
    return out
end

"""
    _resolve_body(ks, x, bodies) -> Int32

Return the code of the body `x`: a name of the kernel pool (`NAIF_BODY_NAME`), else a
name of the pairs `bodies` (the later pair first), else the code that `body_code` gives
in `ks`. This is the rank of the names of a loaded kernel.
"""
function _resolve_body(ks::KernelSet, x::NameOrID, bodies::Vector{Tuple{String, Int32}})
    if x isa AbstractString
        pool2code = build_names(_pool_x_namepool(ks.pool, true))[1]
        c = _pool_name_lookup(pool2code, ncodeunits(x) > _BODY_MAXL ? _body_norm(x) : x)
        c === nothing || return c
        n = normalize_name(x)
        for i in length(bodies):-1:1
            normalize_name(bodies[i][1]) == n && return bodies[i][2]
        end
    end
    return body_code(ks, x)
end

"The name `base`, or `base` followed by \" (k)\" with the smallest `k >= 2`, that no loaded kernel of `ks` has."
function _default_provider_name(ks::KernelSet, base::String)
    taken(n) = any(e -> e.path == n, ks.loaded)
    taken(base) || return base
    k = 2
    while taken("$base ($k)")   # invariant: the names with 2:k-1 are taken
        k += 1
    end
    return "$base ($k)"
end

"""
    add_ephemeris!([ctx,] f, body, center, frame, t0, t1; name="", bodies=()) -> Nothing
    add_ephemeris!([ctx,] body, center, frame, t0, t1; name="", bodies=()) do et ... end

Make `body` a body whose state relative to `center` in `frame` is `f(et)` for
`t0 <= et <= t1` (ET, seconds past J2000 TDB). `f` returns six numbers: the position
(km) and the velocity (km/s).

The body is then available to every call that reads SPK data. It enters the list of loaded
kernels as a file named `name` with one SPK segment, so the rules of a file hold: it has
priority over the files loaded before it, outside `[t0, t1]` the files that cover the body
apply, and [`unload`](@ref) with `name` removes it. An empty `name` stands for
`"ephemeris of body <code>"`, with the NAIF code of `body`, followed by `" (2)"`,
`" (3)"`, ... when that name is loaded.

`bodies`, pairs such as `["MYSAT" => -1001]`, are body names that hold while the
body is loaded, as for [`furnsh`](@ref) of a handle; `body` and `center` may be
one of them.

`f` can run on several threads at once, so it must not change shared data. It receives the
epoch type of the call that reaches it: `Float64`, or a
[Taylor number](@ref "Epoch types and thread safety") of this package from
[`spkder`](@ref) for a derivative of order 1 or more or with an aberration correction, and from a call that an AD package
such as ForwardDiff differentiates. On a Taylor number `f` may use
arithmetic, powers, `abs`, `sqrt`, `cbrt`, `hypot`, `exp`, `log` and their variants
(`exp2`, `expm1`, `log10`, ...), the trigonometric (in radians) and hyperbolic
functions and their inverses, and `<`, `<=` and `isless`, which compare the value, so
that an interpolation or an ODE solution can serve as `f`. Where `f` changes branch, the
derivative is that of the branch taken. Rounding (`floor`, `round`, `Int`) is not defined.
`f` may make calls on `ctx` for other bodies. A call for `body` at an epoch in `[t0, t1]`
calls `f` again without end, and so ends in a `StackOverflowError`.

A program compiled with `juliac --trim=safe` may call `add_ephemeris!`. If such a
program asks [`spkder`](@ref) for order 4 or more, or for order 2 or more with an
aberration correction, `juliac` refuses to build the program, because `f` is then called
dynamically; see
[Programs compiled with `--trim`](@ref "Programs compiled with --trim").

`body` and `center` are NAIF codes or names, and `frame` a frame name or code, all
known to `ctx` at the call. This call has no CSPICE counterpart.

Throws `SpiceError`:

- `:badarg` if `body`, `center` or `frame` is an integer that is not a 32-bit integer,
  or if a kernel named `name` is loaded;
- `:idcodenotfound` for an unknown body or center name;
- `:unknownframe` for an unknown frame;
- `:baddescrtimes` if `t1 < t0`;
- `:barycenterephem` if `body` is the solar system barycenter (0);
- `:bodyandcentersame` if `body` and `center` are the same body.

A call that reaches the body throws `SpiceError(:badarraysize)` if `f` returns
something other than six numbers.

# Examples
```jldoctest
julia> ctx = SpiceContext();

julia> add_ephemeris!(ctx, -1000, 399, "J2000", 0.0, 3600.0) do et
           [7000.0 + 0.001et, 0.0, 0.0, 0.001, 0.0, 0.0]
       end

julia> spkezr(ctx, -1000, 60.0, "J2000", "NONE", 399)[1] ≈ [7000.06, 0, 0, 0.001, 0, 0]
true
```

See also [`unload`](@ref), [`ephemeris_table`](@ref).
"""
function add_ephemeris!(
        ctx::SpiceContext, f::F, body::NameOrID, center::NameOrID,
        frame::NameOrID, t0::Real, t1::Real; name::AbstractString = "", bodies = ()
    ) where {F}
    t0 <= t1 || throw(
        SpiceError(
            :baddescrtimes,
            "add_ephemeris!: the interval [$t0, $t1] ends before it starts"
        )
    )
    _seg_int32(body => "body", center => "center", frame => "frame")
    kb = _kernel_bodies("add_ephemeris!", bodies)
    lock(ctx.lock) do
        ks = KernelSet(ctx)
        b, c = _resolve_body(ks, body, kb), _resolve_body(ks, center, kb)
        fr = frame_id(ks, frame)
        # The checks of an SPK segment in `spkpds`.
        b == 0 && throw(
            SpiceError(
                :barycenterephem,
                "add_ephemeris!: the solar system barycenter cannot have an ephemeris"
            )
        )
        b == c && throw(
            SpiceError(
                :bodyandcentersame,
                "add_ephemeris!: body $b cannot be its own center"
            )
        )
        n = isempty(name) ? _default_provider_name(ks, "ephemeris of body $b") : String(name)
        isempty(name) || _check_new_name(ks, "add_ephemeris!", n)
        _provider_register_jets(F)
        p = EphemerisProvider(n, b, c, fr, Float64(t0), Float64(t1), f, :SPK, kb, F)
        list = copy(ks.loaded)
        push!(list, Loaded(n, "", p, true))
        _pool_x_swap_loaded!(ctx, list, Loaded[])
    end
    return nothing
end
# The form of a `do` block, and the call with two contexts, which would be ambiguous.
add_ephemeris!(
    f, ctx::SpiceContext, body::NameOrID, center::NameOrID, frame::NameOrID, t0::Real,
    t1::Real; kw...
) = add_ephemeris!(ctx, f, body, center, frame, t0, t1; kw...)
add_ephemeris!(
    ctx::SpiceContext, f::SpiceContext, body::NameOrID, center::NameOrID, frame::NameOrID,
    t0::Real, t1::Real; kw...
) = invoke(add_ephemeris!, Tuple{SpiceContext, Any, NameOrID, NameOrID, NameOrID, Real, Real}, ctx, f, body, center, frame, t0, t1; kw...)
add_ephemeris!(
    f, body::NameOrID, center::NameOrID, frame::NameOrID, t0::Real, t1::Real;
    kw...
) = add_ephemeris!(default_context(), f, body, center, frame, t0, t1; kw...)

# --- Frames ---

"""
    frame_provider(ks, fd::FrameDef) -> Union{Nothing,FrameProvider}

Return the provider of the class 7 frame `fd`, or `nothing` if `fd` comes from the
kernel pool (a frame kernel may give any class).
"""
@inline function frame_provider(ks::KernelSet, fd::FrameDef)
    i = fd.classid
    1 <= i <= length(ks.loaded) || return nothing
    c = ks.loaded[i].content
    return (c isa FrameProvider && c.id == fd.id) ? c : nothing
end

"""
    provider_rotation(p::FrameProvider, et::T) -> Mat3{T}

Return the matrix from frame `p.id` to frame `p.relative` that `p.f(et)` gives. Throws
`SpiceError(:badarraysize)` if it does not have 3 x 3 elements.
"""
@inline function provider_rotation(p::FrameProvider, et::T) where {T <: Real}
    m = _provider_rotation_ccall(p, et)
    m === nothing || return m
    return _provider_rotation(p, p.f, et)::Mat3{T}
end

function _provider_rotation(p::FrameProvider, f::F, et::T) where {F, T <: Real}
    m = f(et)
    (applicable(size, m) && size(m) == (3, 3)) || throw(
        SpiceError(
            :badarraysize,
            "the provider of frame '$(p.name)' returned $(_provider_shape(m, size)) at ET $(primal(et)) s; " *
                "it must return a 3 x 3 rotation matrix"
        )
    )
    return Mat3{T}(ntuple(k -> _tc(T, m[k]), Val(9))...)::Mat3{T}
end

"""
    add_frame!([ctx,] f, name, id, center, relative; path="") -> Nothing
    add_frame!([ctx,] name, id, center, relative; path="") do et ... end

Define the frame `name` with the frame ID `id`, centered on the body `center`, whose
orientation relative to the frame `relative` is `f(et)`: `f` returns the 3 x 3 matrix
that takes the coordinates of a vector in frame `name` to its coordinates in frame
`relative` at `et` (ET, seconds past J2000 TDB), the direction of the matrix of
[`pxform`](@ref)`(name, relative, et)`.

The frame is then available to every call that takes a frame; [`frinfo`](@ref) gives it
class 7, a class that CSPICE does not have. It enters the list of loaded kernels as a frame
kernel named `path`, which [`unload`](@ref) takes. An empty `path` stands for
`"frame <name>"`, followed by `" (2)"`, `" (3)"`, ... when that name is loaded. A frame of
a text kernel with the same name or ID loses to it, whatever the load order; of two
frames of this call, the later one wins.

`f` can run on several threads at once, so it must not change shared data. It receives
the epoch type of the call that reaches it: `Float64`, or a Taylor number of this package
for the derivative of the matrix that [`sxform`](@ref) and corrected states in the frame
need and in a call that an AD package such as ForwardDiff differentiates. On a Taylor
number `f` may use arithmetic, powers, `abs`, `sqrt`, `cbrt`, `hypot`, `exp`, `log` and
their variants (`exp2`, `expm1`, `log10`, ...), and the trigonometric (in radians) and
hyperbolic functions and their inverses, and `<`, `<=` and `isless`, which compare the
value; rounding is not defined. The matrix is used as returned; it is not
made orthogonal. `f` may make calls on `ctx` for other frames and bodies, but not for this
frame.

A program compiled with `juliac --trim=safe` may call `add_frame!`. If such a program
asks [`pxder`](@ref) for order 4 or more, `juliac` refuses to build the program,
because `f` is then called dynamically; see
[Programs compiled with `--trim`](@ref "Programs compiled with --trim").

`center` is a NAIF code or name and `relative` a frame name or ID, known to `ctx` at
the call. This call has no CSPICE counterpart.

Throws `SpiceError`:

- `:emptystring` if `name` is empty or blank;
- `:badarg` if `id`, or `center` or `relative` given as an integer, is not a 32-bit
  integer, or if a kernel named `path` is loaded;
- `:idcodenotfound` for an unknown center name;
- `:unknownframe` for an unknown relative frame;
- `:badframe` if `name` or `id` is a frame built into the package, or `id` is the ID
  of `relative`.

A call that reaches the frame throws `SpiceError(:badarraysize)` if `f` returns
something other than a 3 x 3 matrix.

# Examples
```jldoctest
julia> ctx = SpiceContext();

julia> add_frame!(ctx, "SPIN", 1_400_001, 399, "J2000") do et
           s, c = sincos(1e-3 * et)
           [c -s 0; s c 0; 0 0 1]
       end

julia> pxform(ctx, "SPIN", "J2000", 0.0) == [1 0 0; 0 1 0; 0 0 1]
true

julia> sxform(ctx, "SPIN", "J2000", 0.0)[5, 1]    # derivative of the (2, 1) element, 1/s
0.001
```

See also [`add_ephemeris!`](@ref), [`unload`](@ref).
"""
function add_frame!(
        ctx::SpiceContext, f::F, name::AbstractString, id::Integer,
        center::NameOrID, relative::NameOrID; path::AbstractString = ""
    ) where {F}
    nn = normalize_name(name)
    _chkfstr("add_frame!", "frame name", nn)
    _int32_arg(id, "frame ID")
    _seg_int32(center => "center", relative => "relative frame")
    (haskey(BUILTIN_FRAMENAME2ID, nn) || haskey(BUILTIN_FRAMES, Int32(id))) &&
        throw(SpiceError(:badframe, "add_frame!: '$name' or ID $id is a built-in frame"))
    lock(ctx.lock) do
        ks = KernelSet(ctx)
        c, r = body_code(ks, center), frame_id(ks, relative)
        r == Int32(id) && throw(
            SpiceError(
                :badframe,
                "add_frame!: frame $id cannot be relative to itself"
            )
        )
        frame_def(ks, r)                    # the relative frame must be defined
        p = isempty(path) ? _default_provider_name(ks, "frame $name") : String(path)
        isempty(path) || _check_new_name(ks, "add_frame!", p)
        list = copy(ks.loaded)
        _provider_register_rotations(F)
        fp = FrameProvider(String(name), p, Int32(id), c, r, f, :TEXT, F)
        push!(list, Loaded(p, "", fp, true))
        _pool_x_swap_loaded!(ctx, list, Loaded[])
    end
    return nothing
end
# The form of a `do` block, and the call with two contexts, which would be ambiguous.
add_frame!(
    f, ctx::SpiceContext, name::AbstractString, id::Integer, center::NameOrID,
    relative::NameOrID; kw...
) = add_frame!(ctx, f, name, id, center, relative; kw...)
add_frame!(
    ctx::SpiceContext, f::SpiceContext, name::AbstractString, id::Integer, center::NameOrID,
    relative::NameOrID; kw...
) = invoke(add_frame!, Tuple{SpiceContext, Any, AbstractString, Integer, NameOrID, NameOrID}, ctx, f, name, id, center, relative; kw...)
add_frame!(f, name::AbstractString, id::Integer, center::NameOrID, relative::NameOrID; kw...) =
    add_frame!(default_context(), f, name, id, center, relative; kw...)
