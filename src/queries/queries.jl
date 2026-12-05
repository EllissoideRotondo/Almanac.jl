# Prepared queries: a state or a rotation whose names, frame and aberration correction
# are resolved once, on one snapshot of the kernels, and then evaluated at any number
# of epochs.

"""
    StateQuery

The state of one target relative to one observer in one frame with one aberration
correction, resolved once by [`state_query`](@ref). Evaluate it with
[`spkezr`](@ref)`(q, et)`, [`spkpos`](@ref)`(q, et)` or [`spkder`](@ref)`(q, et, Val(N))`,
or call it: `q(et)` is `spkezr(q, et)`.

The fields `targ`, `obs` and `ref` hold the NAIF codes of the target and the observer
and the frame ID, and `corr` the [`Aberration`](@ref). The type parameter is `Nothing`
for a query without a chain plan (see [`state_query`](@ref)).
"""
struct StateQuery{P <: Union{Nothing, _SPKPlan}}
    ks::KernelSet
    targ::Int32
    obs::Int32
    ref::Int32
    corr::Aberration
    plan::P
end

StateQuery(ks::KernelSet, targ::Int32, obs::Int32, ref::Int32, corr::Aberration) =
    StateQuery(ks, targ, obs, ref, corr, _spk_plan(ks, targ, ref, obs, corr))

"""
    state_query([ctx,] targ, ref, abcorr, obs) -> StateQuery

Resolve the names of the target `targ` and the observer `obs`, the frame `ref` and the
aberration correction `abcorr` once, for a state that a program needs at many epochs.
The arguments are those of [`spkezr`](@ref) without the epoch, in the same order.

The query holds the kernels of `ctx` as they are at the call: a later
[`furnsh`](@ref), [`unload`](@ref) or pool edit of `ctx` does not change it. The query
is immutable, so one query can be used from any number of threads.

[`spkezr`](@ref)`(q, et)`, [`spkpos`](@ref)`(q, et)` and
[`spkder`](@ref)`(q, et, Val(N))` return what `spkezr`, `spkpos` and `spkder` return
for the same arguments and kernels, to the last bit, without the lookup of the names at
each epoch. `spkder` gives the position and its derivatives without the light time. The
epoch can be a `ForwardDiff.Dual`, as for `spkezr`. This call has no CSPICE counterpart.

For the correction `"NONE"`, when every body on the chains from `targ` and `obs` to
their common body has SPK segments of one center, the query finds the chains once and
holds them as a *chain plan*. An evaluation then does not search them.

Throws `SpiceError`:

- `:idcodenotfound` if `targ` or `obs` is not a known body name;
- `:unknownframe` if `ref` is not a known frame;
- the kinds of [`Aberration`](@ref) for a malformed `abcorr`.

Data that is missing for an epoch throws at the evaluation, as `spkezr` does.

# Examples
```jldoctest
julia> ctx = SpiceContext();

julia> add_ephemeris!(et -> [7000.0, 0.001et, 0, 0, 0.001, 0], ctx, -1000, 399, "J2000", 0.0, 100.0)

julia> q = state_query(ctx, -1000, "J2000", "NONE", 399);

julia> q(50.0)[1] == spkezr(ctx, -1000, 50.0, "J2000", "NONE", 399)[1]
true
```

See also [`rotation_query`](@ref).
"""
function state_query(ks::KernelSet, targ::NameOrID, ref::NameOrID, abcorr, obs::NameOrID)
    corr = abcorr isa Aberration ? abcorr : Aberration(abcorr)
    t, o, f = body_code(ks, targ), body_code(ks, obs), frame_id(ks, ref)
    frame_def(ks, f)                         # the frame must be defined
    return StateQuery(ks, t, o, f, corr)
end
@_context_forms state_query(targ::NameOrID, ref::NameOrID, abcorr, obs::NameOrID)

# The type of the plan selects the method, so a query holds one path: an AD package that
# compiles every branch (Enzyme) does not compile the general path for a query with a plan.
# A query with a plan is geometric with `targ != obs`: the `corr.geometric` branch of
# `spkezr` and `spkpos`, with the jet of the plan.
spkezr(q::StateQuery, et::Real) = spkezr(q.ks, q.targ, et, q.ref, q.corr, q.obs)
spkpos(q::StateQuery, et::Real) = spkpos(q.ks, q.targ, et, q.ref, q.corr, q.obs)
spkder(q::StateQuery, et::Real, v::Val) = spkder(q.ks, q.targ, et, q.ref, q.corr, q.obs, v)
function spkezr(q::StateQuery{_SPKPlan}, et::Real)
    r, v = _spk_plan_jet(q.plan, check_epoch(et), Val(1))
    return vcat(r, v), _m_norm(r) / CLIGHT
end
function spkpos(q::StateQuery{_SPKPlan}, et::Real)
    (r,) = _spk_plan_jet(q.plan, check_epoch(et), Val(0))
    return r, _m_norm(r) / CLIGHT
end
function spkder(q::StateQuery{_SPKPlan}, et::Real, v::Val{N}) where {N}
    _check_jet_order(N, "spkder")
    e = check_epoch(et)
    jet = _spk_plan_jet(q.plan, e, v)
    N >= 2 || return jet
    return _spkder_state(jet, _spk_plan_jet(q.plan, e, Val(1)))
end
(q::StateQuery)(et::Real) = spkezr(q, et)
Base.broadcastable(q::StateQuery) = Ref(q)

"""
    RotationQuery

The orientation of one frame relative to another, resolved once by
[`rotation_query`](@ref). Evaluate it with [`pxform`](@ref)`(q, et)` or
[`sxform`](@ref)`(q, et)`, or call it: `q(et)` is `pxform(q, et)`. The fields `from`
and `to` hold the frame IDs. The type parameter is `Nothing` for a query without a
chain plan (see [`rotation_query`](@ref)).
"""
struct RotationQuery{P <: Union{Nothing, _FramePlan}}
    ks::KernelSet
    from::Int32
    to::Int32
    plan::P
end

RotationQuery(ks::KernelSet, from::Int32, to::Int32) =
    RotationQuery(ks, from, to, _frame_plan(ks, from, to))

# The default `show` would print the whole snapshot of the query.
function _show_named(io::IO, name::Union{Nothing, String}, id::Int32)
    name === nothing || print(io, name, " ")
    return print(io, "(", id, ")")
end
_show_plan(io::IO, plan) = print(io, plan === nothing ? "no chain plan" : "chain plan")

function Base.show(io::IO, q::StateQuery)
    print(io, "StateQuery(target ")
    _show_named(io, body_name(q.ks, q.targ), q.targ)
    print(io, ", observer ")
    _show_named(io, body_name(q.ks, q.obs), q.obs)
    print(io, ", frame ")
    _show_named(io, frame_name(q.ks, q.ref), q.ref)
    print(io, ", ", string(q.corr), ", ")
    _show_plan(io, q.plan)
    return print(io, ")")
end

function Base.show(io::IO, q::RotationQuery)
    print(io, "RotationQuery(from ")
    _show_named(io, frame_name(q.ks, q.from), q.from)
    print(io, " to ")
    _show_named(io, frame_name(q.ks, q.to), q.to)
    print(io, ", ")
    _show_plan(io, q.plan)
    return print(io, ")")
end

# A frame whose definition `frinfo` refuses is known: the plain calls throw its error when
# they evaluate it, and the query then takes the general path.
function _check_frame_known(ks::KernelSet, id::Int32)
    f = try
        _frame_def_or_nothing(ks, id)
    catch e
        e isa SpiceError || rethrow()
        return nothing
    end
    f === nothing && frame_def(ks, id)      # throws :unknownframe
    return nothing
end

"""
    rotation_query([ctx,] from, to) -> RotationQuery

Resolve the frames `from` and `to` once, for a rotation that a program needs at many
epochs. [`pxform`](@ref)`(q, et)` and [`sxform`](@ref)`(q, et)` return what `pxform`
and `sxform` return for the same frames and kernels, to the last bit.

When every frame on the two chains is an inertial, PCK or fixed-offset frame, the query
also finds the links of the chains once, and holds them as a *chain plan*. An evaluation
then makes no search of the chains.

As a [`state_query`](@ref), the query holds the kernels of `ctx` as they are at the
call, does not change, and can be used from any number of threads. This call has no
CSPICE counterpart.

Throws `SpiceError(:unknownframe)` if a frame is not known. A frame whose definition is
refused (a missing `CENTER`, for example) does not throw here: the query holds no chain
plan, and an evaluation gives what `pxform` and `sxform` give, a result or their error.

# Examples
```jldoctest
julia> q = rotation_query(SpiceContext(), "J2000", "ECLIPJ2000");

julia> q(0.0) == pxform(SpiceContext(), "J2000", "ECLIPJ2000", 0.0)
true
```

See also [`state_query`](@ref).
"""
function rotation_query(ks::KernelSet, from::NameOrID, to::NameOrID)
    f, t = frame_id(ks, from), frame_id(ks, to)
    _check_frame_known(ks, f)
    _check_frame_known(ks, t)
    return RotationQuery(ks, f, t)
end
@_context_forms rotation_query(from::NameOrID, to::NameOrID)

# As for a `StateQuery`, the type of the plan selects the method.
pxform(q::RotationQuery, et::Real) = pxform(q.ks, q.from, q.to, et)
sxform(q::RotationQuery, et::Real) = sxform(q.ks, q.from, q.to, et)
pxform(q::RotationQuery{_FramePlan}, et::Real) = _plan_rotation(q.plan, check_epoch(et))
function sxform(q::RotationQuery{_FramePlan}, et::Real)
    R, dR = _plan_frame_jet(q.plan, check_epoch(et), Val(1))
    return vcat(hcat(R, zero(R)), hcat(dR, R))
end
(q::RotationQuery)(et::Real) = pxform(q, et)
Base.broadcastable(q::RotationQuery) = Ref(q)
