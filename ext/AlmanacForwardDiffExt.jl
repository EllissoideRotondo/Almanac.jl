module AlmanacForwardDiffExt

using Almanac
using ForwardDiff: ForwardDiff
using ForwardDiff: Dual, value, partials

# A query with a `Dual` epoch takes the analytical time derivatives at the plain epoch and
# assembles the dual result by the chain rule, instead of running the evaluators on dual
# numbers. The partial of a result is the next order of `spkder`/`pxder`; for SPK type 3
# the partial of the position is the stored velocity, as in `spkder`. `invoke` on the
# `et::Real` signature reaches the generic evaluators, which the tests use as a check.

Almanac.primal(x::Dual) = Almanac.primal(value(x))

"`_ad_order(Dual)`: a dual number carries one derivative order more than its value type."
Almanac._ad_order(::Type{ForwardDiff.Dual{Tg, V, N}}) where {Tg, V, N} = 1 + Almanac._ad_order(V)

"`_with_primal(x::Dual, p)`: `x` with the plain value `p` and the same partials."
Almanac._with_primal(x::ForwardDiff.Dual{Tg}, p::Float64) where {Tg} =
    ForwardDiff.Dual{Tg}(Almanac._with_primal(ForwardDiff.value(x), p), ForwardDiff.partials(x))

"""
    lift(k, jet, x)

Return the derivative of order `k` of a function of time at the epoch `x`, where
`jet[m+1]` is the derivative of order `m` at `primal(x)`. Requires
`k + _ad_order(typeof(x)) < length(jet)`. For a dual `x` the value is order `k` at
`value(x)` and each partial is order `k+1` at `value(x)` times the partial of `x`.
This is the method of `_ad_lift` for a `Dual`: it builds the nested duals level by level,
not as the Taylor sum of the generic method.
"""
@inline lift(k::Int, jet::Tuple, ::Real) = jet[k + 1]
@inline function lift(k::Int, jet::Tuple, x::Dual{T}) where {T}
    v = lift(k, jet, value(x))
    d = lift(k + 1, jet, value(x))
    p = partials(x)
    return map((a, b) -> Dual{T}(a, b * p), v, d)
end

@inline Almanac._ad_lift(k::Int, jet::Tuple, x::Dual) = lift(k, jet, x)

# The methods of the derivative points (`@_ad_epoch_methods`) take the jet at the plain
# epoch and assemble the dual result with `lift`. The value is that of the plain call and
# the partials are the next orders of the jet. For the `LT` forms the velocity of `spkezr`
# is not the derivative of the position, so the partial of the position and the value of
# the velocity differ, as between `spkder` and `spkezr`. The light time has the derivative
# of `|r| / c`, because stellar aberration and the frame change are rotations. Order 1 of
# `frame_jet` has the `sxform` rate as value; `pxder` keeps the exact derivative.
Almanac.@_ad_epoch_methods Dual

end # module
