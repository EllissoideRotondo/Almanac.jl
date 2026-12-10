# Rules for AD packages other than ForwardDiff (derivative points: AGENTS.md). A position
# derivative is the stored velocity for SPK type 3, exact for CK, dynamic and switch frames.

"""
Functions on the way from a public call to a derivative point whose results do not
depend on the epoch: lookups by name or code, the snapshot of a context, and the parsing of corrections and method
strings. The extensions mark them as constant, so that no AD
package looks into them (they hold strings, dictionaries, atomics and `try` blocks). The
root solvers `_m_nearpt_plain` and `_prop2b_root` are constants too: their callers take
the derivative of the root by a Newton step (see the header of this file).
"""
const _AD_CONSTANT = (
    body_code, frame_id, KernelSet, timedefaults, dsktolerances,
    default_context, Aberration, bodvcd, bodfnd, bodvrd, bodn2c, bodc2n, bods2c,
    gdpool, gipool, gcpool, gnpool, dtpool, expool, namfrm, frmnam, frinfo, cidfrm,
    cnmfrm, ccifrm, str2et, utc2et, tparse,
    _spk_abcorr, _geo_method, _body_id, _frame_code, _geo_frinfo,
    _geo_fixfid, _positive_radii, _geo_shape, _lsk, _lsk_table, _lsk_constants, _unitim_code, _deltet_isutc,
    _m_nearpt_plain, _prop2b_root, _spk_plan, _frame_plan,
    # string checks and parsers, and lookups with `try` blocks, on the way to a point
    _chkfstr, _m_bodyid, _m_pgrsense, _irf_id, _m_cosys, _m_unit, _ltime_sign, _geo_sepradius,
    _try_nparsi, _open_kernel,
    # public calls whose result does not depend on the epoch, or is text
    bodc2s, szpool, kplfrm, bltfrm, tpictr, timdef, scn2id, scid2n, scdecd, scfmt,
    sctiks, scencd, scs2e, getfov, getfvn, srfs2c, srfscc, ktotal, kdata, kinfo, badkpv,
    hx2dp, dp2hx, spkobj, spkcov, pckfrm, dskgtl, et2utc, etcal, timout, sce2s,
    # results that are integers, flags or text: their derivative is 0 where it exists
    et2lst, occult, fovtrg,
)

"The type to dispatch on for the callable `f`: `Type{f}` for a type, `typeof(f)` otherwise."
_ad_typeof(f) = f isa Type ? Type{f} : typeof(f)

"""
The derivative points, each with the types of its arguments and the position of the
epoch among them (`Real` there). The extensions for ChainRulesCore, Enzyme and Mooncake
generate their rules from this table; Mooncake takes the epoch as `Float64`.
"""
const _AD_POINTS = (
    (spk_jet, (KernelSet, Int32, Real, Int32, Int32, Val), 3),
    (frame_rotation, (KernelSet, Int32, Int32, Real), 4),
    (frame_jet, (KernelSet, Int32, Int32, Real, Val), 4),
    (_exact_frame_jet, (KernelSet, Int32, Int32, Real, Val), 4),
    (abcorr_jet, (KernelSet, Int32, Real, Int32, Aberration, Int32, Val), 3),
    (abcorr_position, (KernelSet, Int32, Real, Int32, Aberration, Int32), 3),
    (abcorr_state, (KernelSet, Int32, Real, Int32, Aberration, Int32), 3),
    (_deltet_eval, (KernelSet, Real, Bool), 2),
    (_spk_plan_jet, (_SPKPlan, Real, Val), 2),
    (_plan_rotation, (_FramePlan, Real), 2),
    (_plan_frame_jet, (_FramePlan, Real, Val), 2),
    (_tis_point, (KernelSet, Int32, Real, Int32, Val), 3),
)

# --- value and first derivative at an epoch ---------------------------------------------

"""
    _ad_rule(f, args...) -> (y, dy)

Return the value `y = f(args...)` of a derivative point and its derivative `dy` with
respect to the epoch, with the same structure as `y` (a tuple of vectors or matrices, a
matrix, or a tuple of a vector and the light time). The epoch can be any real number
that the point accepts, so a rule also works when the epoch is a `ForwardDiff.Dual`
(forward mode over a reverse-mode rule). No allocation.
"""
# Order 1 of `spk_jet` and `abcorr_jet` at `Val(1)` is the `sxform` rate, not the derivative
# of order 0 in CK and dynamic frames; derivatives come from a jet of order 2 or more.
# A value at `Val(1)` and a plain epoch takes the CK segments of `sxform`, which need
# angular velocity, and so does the jet of its derivatives.
@inline _ad_mode(::Float64, ::Val{1}) = _CKExact{true}()
@inline _ad_mode(::Real, ::Val) = _CKExact()

function _ad_rule(
        ::typeof(spk_jet), ks::KernelSet, targ::Int32, et::Real, ref::Int32,
        obs::Int32, ::Val{N}
    ) where {N}
    jet = _spk_jet_mode(_ad_mode(et, Val(N)), ks, targ, et, ref, obs, Val(max(N + 1, 2)))
    return spk_jet(ks, targ, et, ref, obs, Val(N)), ntuple(k -> jet[k + 1], Val(N + 1))
end

# The plans give the values of `spk_jet`, `frame_rotation` and `frame_jet` to the last
# bit, so their rules are the rules of these points.
_ad_rule(::typeof(_spk_plan_jet), p::_SPKPlan, et::Real, v::Val) =
    _ad_rule(spk_jet, p.ks, p.targ, et, p.ref, p.obs, v)
_ad_rule(::typeof(_plan_rotation), p::_FramePlan, et::Real) =
    _ad_rule(frame_rotation, p.ks, p.from, p.to, et)
_ad_rule(::typeof(_plan_frame_jet), p::_FramePlan, et::Real, v::Val) =
    _ad_rule(frame_jet, p.ks, p.from, p.to, et, v)

function _ad_rule(::typeof(frame_rotation), ks::KernelSet, from::Int32, to::Int32, et::Real)
    jet = _exact_frame_jet(ks, from, to, et, Val(1))
    return frame_rotation(ks, from, to, et), jet[2]
end

function _ad_rule(
        ::typeof(frame_jet), ks::KernelSet, from::Int32, to::Int32, et::Real,
        ::Val{N}
    ) where {N}
    jet = N == 1 ? _frame_jet(_ad_mode(et, Val(N)), ks, from, to, et, Val(2)) :
        _exact_frame_jet(ks, from, to, et, Val(N + 1))
    return frame_jet(ks, from, to, et, Val(N)), Base.tail(jet)
end

function _ad_rule(
        ::typeof(_exact_frame_jet), ks::KernelSet, from::Int32, to::Int32, et::Real,
        ::Val{N}
    ) where {N}
    jet = _exact_frame_jet(ks, from, to, et, Val(N + 1))
    return _exact_frame_jet(ks, from, to, et, Val(N)), Base.tail(jet)
end

function _ad_rule(
        ::typeof(abcorr_jet), ks::KernelSet, targ::Int32, et::Real, ref::Int32,
        corr::Aberration, obs::Int32, ::Val{N}
    ) where {N}
    jet = _abcorr_jet_mode(_ad_mode(et, Val(N)), ks, targ, et, ref, corr, obs, Val(max(N + 1, 2)))
    return abcorr_jet(ks, targ, et, ref, corr, obs, Val(N)), ntuple(k -> jet[k + 1], Val(N + 1))
end

function _ad_rule(
        ::typeof(abcorr_position), ks::KernelSet, targ::Int32, et::Real,
        ref::Int32, corr::Aberration, obs::Int32
    )
    r, lt = abcorr_position(ks, targ, et, ref, corr, obs)
    dr = abcorr_jet(ks, targ, et, ref, corr, obs, Val(1))[2]
    return (r, lt), (dr, _ad_lt_rate(r, dr))
end

function _ad_rule(
        ::typeof(abcorr_state), ks::KernelSet, targ::Int32, et::Real,
        ref::Int32, corr::Aberration, obs::Int32
    )
    s, lt = abcorr_state(ks, targ, et, ref, corr, obs)
    jet = _abcorr_jet_mode(_ad_mode(et, Val(1)), ks, targ, et, ref, corr, obs, Val(2))
    r = s[SVector(1, 2, 3)]
    return (s, lt), (vcat(jet[2], jet[3]), _ad_lt_rate(r, jet[2]))
end

function _ad_rule(
        ::typeof(_tis_point), ks::KernelSet, body::Int32, et::Real, req::Int32,
        ::Val{N}
    ) where {N}
    jet = _tis_taylor(ks, body, et, req, Val(N + 1))
    return _tis_point(ks, body, et, req, Val(N)), Base.tail(jet)
end

# `deltet` rounds the epoch: the derivative is the number 0, because Zygote returns a zero
# tangent as `nothing`.
_ad_rule(::typeof(_deltet_eval), ks::KernelSet, et::Real, isutc::Bool) =
    _deltet_eval(ks, et, isutc), 0.0

"The derivative `dy` of a rule times the tangent `s`, over the structure of `dy`."
_ad_scale(dy::Tuple, s) = map(d -> _ad_scale(d, s), dy)
_ad_scale(dy, s) = dy * s

"Derivative of the light time `|r| / c` for the position `r` with derivative `dr`."
@inline function _ad_lt_rate(r::Vec3, dr::Vec3)
    n = _norm3(r)
    return primal(n) == 0 ? zero(n) : _m_dot(r, dr) / (n * CLIGHT)
end

# --- results for a number type that carries derivatives ---------------------------------

"""
    _ad_lift(k, jet, x) -> value

Return order `k` of the jet at the epoch `x`, a number that carries derivatives, where
`jet[m+1]` is order `m` at `primal(x)`. The result is the Taylor polynomial of order `K =
_ad_order(typeof(x))` around the plain epoch, evaluated at `x`, so its value is order
`k` and its derivative parts of every order up to `K` are exact. Requires
`length(jet) > k + K`.
"""
@inline function _ad_lift(k::Int, jet::Tuple, x::T) where {T <: Real}
    K = _ad_order(T)
    d = x - primal(x)       # the derivative parts of `x`, with plain value 0
    return jet[k + 1] + _ad_terms(k, jet, d, Val(K))
end

@inline _ad_terms(k::Int, jet::Tuple, d, ::Val{K}) where {K} =
    sum(ntuple(j -> jet[k + j + 1] * (d^j / factorial(j)), Val(K)))

"Orders 0 to N at the epoch `x` from the jet `jet` of order `N + _ad_order(typeof(x))`."
@inline _ad_lift_jet(jet::Tuple, x::Real, ::Val{N}) where {N} =
    ntuple(i -> _ad_lift(i - 1, jet, x), Val(N + 1))

"""
Light time `|r| / c` of a position with derivative parts; zero for the zero vector. The
callers give it the plain value of the light time of the plain call (`_with_primal`),
which CSPICE takes from the norm of the position before the frame change.
"""
@inline function _ad_lt(r::Vec3{T}) where {T}
    iszero(primal(r[1])) && iszero(primal(r[2])) && iszero(primal(r[3])) && return zero(T)
    return sqrt(r[1] * r[1] + r[2] * r[2] + r[3] * r[3]) / CLIGHT
end

# Called by the methods of the derivative points for the number type of an extension (see
# `@_ad_epoch_methods`).

# The values are those of the plain call, as in `_ad_rule`; the derivative parts come
# from an exact jet of order at least 2.
function _ad_spk_jet(
        ks::KernelSet, targ::Int32, et::T, ref::Int32, obs::Int32,
        v::Val{N}
    ) where {T <: Real, N}
    t = primal(et)
    jet = _spk_jet_mode(_ad_mode(t, v), ks, targ, t, ref, obs, Val(max(N + _ad_order(T), 2)))
    return _ad_lift_plain(jet, spk_jet(ks, targ, t, ref, obs, v), et)
end

"Orders 0 to N at the epoch `x`, with the values `plain` and the derivative parts of `jet`."
@inline _ad_lift_plain(jet::Tuple, plain::NTuple{M, Any}, x::Real) where {M} =
    ntuple(i -> _ad_lift(i - 1, Base.setindex(jet, plain[i], i), x), Val(M))

# The value is that of the plain call, which differs from order 0 of the series of
# `rotation_jet` in the last bits for a dynamic frame; the partials are the exact jet.
function _ad_frame_rotation(ks::KernelSet, from::Int32, to::Int32, et::T) where {T <: Real}
    t = primal(et)
    jet = rotation_jet(ks, from, to, t, Val(_ad_order(T)))
    return _ad_lift(0, Base.setindex(jet, frame_rotation(ks, from, to, t), 1), et)
end

# Order 0 is `frame_rotation`; order 1 has the plain-epoch `sxform` rate as value (CK
# angular velocity, `zzdynfrm_`, `tisbod_`) and exact next orders as partials.
function _ad_frame_jet(
        ks::KernelSet, from::Int32, to::Int32, et::T,
        v::Val{N}
    ) where {T <: Real, N}
    N == 0 && return (_ad_frame_rotation(ks, from, to, et),)
    t = primal(et)
    jet = N == 1 ? _frame_jet(_ad_mode(t, v), ks, from, to, t, Val(1 + _ad_order(T))) :
        rotation_jet(ks, from, to, t, Val(N + _ad_order(T)))
    N == 1 || return _ad_lift_jet(jet, et, v)
    r0, dr0 = frame_jet(ks, from, to, t, v)
    return (
        _ad_lift(0, Base.setindex(jet, r0, 1), et),
        _ad_lift(1, Base.setindex(jet, dr0, 2), et),
    )
end

# `_exact_frame_jet` (`pxder`) keeps the exact jet in every order.
function _ad_exact_frame_jet(
        ks::KernelSet, from::Int32, to::Int32, et::T,
        v::Val{N}
    ) where {T <: Real, N}
    jet = rotation_jet(ks, from, to, primal(et), Val(N + _ad_order(T)))
    return _ad_lift_jet(jet, et, v)
end

function _ad_tis_point(
        ks::KernelSet, body::Int32, et::T, req::Int32, v::Val{N}
    ) where {T <: Real, N}
    t = primal(et)
    jet = _tis_taylor(ks, body, t, req, Val(max(N + _ad_order(T), 1)))
    return _ad_lift_plain(jet, _tis_point(ks, body, t, req, v), et)
end

function _ad_deltet_eval(ks::KernelSet, et::T, isutc::Bool) where {T <: Real}
    jet = ntuple(i -> i == 1 ? _deltet_eval(ks, primal(et), isutc) : 0.0, Val(_ad_order(T) + 1))
    return _ad_lift(0, jet, et)
end

function _ad_abcorr_jet(
        ks::KernelSet, targ::Int32, et::T, ref::Int32, corr::Aberration,
        obs::Int32, v::Val{N}
    ) where {T <: Real, N}
    t = primal(et)
    jet = _abcorr_jet_mode(_ad_mode(t, v), ks, targ, t, ref, corr, obs, Val(max(N + _ad_order(T), 2)))
    return _ad_lift_plain(jet, abcorr_jet(ks, targ, t, ref, corr, obs, v), et)
end

# The value is that of the plain call, as for a `Dual`.
function _ad_abcorr_position(
        ks::KernelSet, targ::Int32, et::T, ref::Int32,
        corr::Aberration, obs::Int32
    ) where {T <: Real}
    t = primal(et)
    jet = abcorr_jet(ks, targ, t, ref, corr, obs, Val(_ad_order(T)))
    r0, lt0 = abcorr_position(ks, targ, t, ref, corr, obs)
    r = _ad_lift(0, Base.setindex(jet, r0, 1), et)
    return r, _with_primal(_ad_lt(r), lt0)
end

function _ad_abcorr_state(
        ks::KernelSet, targ::Int32, et::T, ref::Int32,
        corr::Aberration, obs::Int32
    ) where {T <: Real}
    t = primal(et)
    jet = _abcorr_jet_mode(_ad_mode(t, Val(1)), ks, targ, t, ref, corr, obs, Val(_ad_order(T) + 1))
    s0, lt0 = abcorr_state(ks, targ, t, ref, corr, obs)
    r = _ad_lift(0, Base.setindex(jet, s0[SVector(1, 2, 3)], 1), et)
    v = _ad_lift(1, Base.setindex(jet, s0[SVector(4, 5, 6)], 2), et)
    return vcat(r, v), _with_primal(_ad_lt(r), lt0)
end

"""
    @_ad_epoch_methods T

Define the methods of the derivative points for an epoch of the number type `T` of an
extension (`ForwardDiff.Dual`, the `TrackedReal` of ReverseDiff and Tracker). Each one
takes the jet at the plain epoch and assembles the result with `_ad_lift`. The method of
`frame_jet` for `Val{0}` resolves the ambiguity with `frame_jet(..., et::Real, ::Val{0})`.
`_exact_frame_jet` (the jet of `pxder`) gets a method too, because its generic method
calls `frame_jet`, whose order 1 is the rate of `sxform`.
"""
macro _ad_epoch_methods(T)
    A = Almanac
    return esc(
        quote
            $A.spk_jet(
                ks::$KernelSet, targ::Int32, et::$T, ref::Int32, obs::Int32,
                v::Val
            ) = $A._ad_spk_jet(ks, targ, et, ref, obs, v)
            $A.frame_rotation(ks::$KernelSet, from::Int32, to::Int32, et::$T) =
                $A._ad_frame_rotation(ks, from, to, et)
            $A.frame_jet(ks::$KernelSet, from::Int32, to::Int32, et::$T, v::Val) =
                $A._ad_frame_jet(ks, from, to, et, v)
            $A.frame_jet(ks::$KernelSet, from::Int32, to::Int32, et::$T, v::Val{0}) =
                $A._ad_frame_jet(ks, from, to, et, v)
            $A._exact_frame_jet(ks::$KernelSet, from::Int32, to::Int32, et::$T, v::Val) =
                $A._ad_exact_frame_jet(ks, from, to, et, v)
            $A.abcorr_jet(
                ks::$KernelSet, targ::Int32, et::$T, ref::Int32,
                corr::$Aberration, obs::Int32, v::Val
            ) = $A._ad_abcorr_jet(ks, targ, et, ref, corr, obs, v)
            $A.abcorr_position(
                ks::$KernelSet, targ::Int32, et::$T, ref::Int32,
                corr::$Aberration, obs::Int32
            ) = $A._ad_abcorr_position(ks, targ, et, ref, corr, obs)
            $A.abcorr_state(
                ks::$KernelSet, targ::Int32, et::$T, ref::Int32,
                corr::$Aberration, obs::Int32
            ) = $A._ad_abcorr_state(ks, targ, et, ref, corr, obs)
            $A._deltet_eval(ks::$KernelSet, et::$T, isutc::Bool) =
                $A._ad_deltet_eval(ks, et, isutc)
            $A._tis_point(ks::$KernelSet, body::Int32, et::$T, req::Int32, v::Val) =
                $A._ad_tis_point(ks, body, et, req, v)
        end
    )
end
