# Numeric helpers of the SPK evaluators: the functions that carry derivatives through an
# iterative solution.
# The vector routines are the `_m_` kernels of `math/kernels.jl`.

# --- derivatives through an iterative solution ----------------------------------------
#
# CSPICE solves the two Kepler equations (`prop2b`, `kpsolv`) by bisection, which
# carries no derivative. The evaluators here make the solution with plain `Float64`
# numbers exactly as CSPICE does, and then make Newton steps in the epoch number type
# on the residual with its plain value removed. Such a step does not change the plain
# value of the unknown, and each step makes at least one more derivative order exact;
# `_ad_order` steps are sufficient.

"""
    _ad_order(::Type{T}) -> Int

Number of derivative orders that a value of the number type `T` carries: 0 for a
plain float, `N` plus the order of the coefficient type for `Taylor{N}`, one more
than the value type for a `ForwardDiff.Dual` (package extension). Another `Real`
type gives 8, which is sufficient for a type that carries not more than 8 orders.
"""
@inline _ad_order(::Type{<:AbstractFloat}) = 0
@inline _ad_order(::Type{Taylor{N, T}}) where {N, T} = N + _ad_order(T)
@inline _ad_order(::Type{<:Real}) = 8

"""
    _with_primal(x::T, p::Float64) -> T

`x` with its plain value (`primal(x)`) replaced by `p`; the derivative parts do not
change.
"""
@inline _with_primal(x::AbstractFloat, p::Float64) = oftype(x, p)
@inline _with_primal(x::Taylor, p::Float64) = _taylor(_with_primal(x.v, p), x.d)
@inline _with_primal(x::Real, p::Float64) = x + (p - primal(x))

"""
    _ad_pin(a, p::Float64)

`_with_primal(a, p)`: the value `p` of one formula with the derivatives of another, `a`.
For a `Float64` it is `p`, and the rules of the ChainRulesCore, Enzyme and Mooncake
extensions give it the derivative 1 with respect to `a` and 0 with respect to `p`, so
the reverse-mode packages take the derivatives of `a`. `p` is a constant or comes from a
function that the extensions treat as constant (`_AD_CONSTANT`), so that no derivative is
taken through it. Not inlined: Enzyme applies its rule to a call that is still there,
and would otherwise differentiate `a + (p - a)`, whose derivative is 0.
"""
@noinline _ad_pin(a::Real, p::Float64) = _with_primal(a, p)
# The select is always `p` (`a == p` is false for a NaN `p`), but LLVM cannot prove it.
# A body that returns `p` itself gets the `returned` attribute, and Enzyme on Julia 1.10
# then takes the result as constant and calls the rule for neither value nor derivative.
@noinline _ad_pin(a::Float64, p::Float64) = ifelse(isnan(p) & (a == p), a, p)

"""
`|a|` with the sign of `b`, as `d_sign` of f2c: a zero `b` of either sign gives `+|a|`,
and `|a|` is `a` unless `a < 0` (so `-0.0` stays). The branches are taken on `primal`.
"""
@inline _dsign(a::Real, b::Real) = (x = primal(a) < 0.0 ? -a : a; primal(b) >= 0.0 ? x : -x)
