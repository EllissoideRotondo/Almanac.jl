# Truncated Taylor series arithmetic: a `Taylor{N,T}` is the jet of a function of time to
# order N, so an evaluator generic over the epoch type gives all derivatives in one pass.

"""
    Taylor{N,T} <: Real

Truncated Taylor series of order `N`: `x.c[k+1] = f⁽ᵏ⁾/k!` for `k = 0:N`. Every
operation returns the series of its result truncated at order `N`. `<`, `<=` and
`isless` compare the values, so a branch gives the series of the branch taken; `==`
compares every coefficient. Code of this package that branches calls `primal`.

The field type `NTuple{N+1,T}` cannot be written with the parameters `N` and `T`, so the
fields are the value `v` (coefficient 0) and the tuple `d` of the `N` higher
coefficients; the property `c` joins them.
"""
struct Taylor{N, T <: Real} <: Real
    v::T
    d::NTuple{N, T}
    global _taylor(v::T, d::NTuple{N, T}) where {N, T <: Real} = new{N, T}(v, d)
end

@inline function Taylor{N, T}(c::Tuple) where {N, T <: Real}
    length(c) == N + 1 ||
        throw(ArgumentError("Taylor{$N} needs $(N + 1) coefficients, got $(length(c))"))
    return _taylor(convert(T, c[1]), convert(NTuple{N, T}, Base.tail(c)))
end

@inline Taylor(c::Tuple{T, Vararg{T, N}}) where {N, T <: Real} = _taylor(c[1], Base.tail(c))

@inline Taylor{N, T}(x::Real) where {N, T <: Real} =
    _taylor(convert(T, x), ntuple(_ -> zero(T), Val(N)))
@inline Taylor{N, T}(x::Taylor{N, T}) where {N, T <: Real} = x
@inline Taylor{N, T}(x::Taylor{N}) where {N, T <: Real} =
    _taylor(convert(T, x.v), convert(NTuple{N, T}, x.d))

@inline Base.getproperty(x::Taylor, s::Symbol) =
    s === :c ? (getfield(x, :v), getfield(x, :d)...) : getfield(x, s)
Base.propertynames(::Taylor) = (:c, :v, :d)

"""
    taylor_var(t, Val(N)) -> Taylor{N,typeof(t)}

Return the independent variable at the value `t`: the coefficients `(t, 1, 0, ..., 0)`.
"""
@inline taylor_var(t::T, ::Val{N}) where {T <: Real, N} =
    _taylor(t, ntuple(k -> k == 1 ? one(T) : zero(T), Val(N)))

# Largest order of a jet: 19! exceeds the integers that a Float64 holds exactly.
const _MAX_JET_ORDER = 18

@inline _check_jet_order(N, who) = N isa Int && 0 <= N <= _MAX_JET_ORDER ||
    throw(SpiceError(:badarg, "$who: the order must be an integer from 0 to $_MAX_JET_ORDER"))

"""
    _plain_epoch(et, who) -> et

Return `et` unchanged if it is a plain real number. A call whose result has no
derivatives (`limbpt`, `occult`, `et2lst`, ...) takes such an epoch only; throws
`SpiceError(:badarg)` for a number that carries derivatives (a `ForwardDiff.Dual`, a
`Taylor`), which would otherwise fail later with a `MethodError`.
"""
function _plain_epoch(et::Real, who::AbstractString)
    (!(et isa Taylor) && float(et) isa AbstractFloat) || throw(
        SpiceError(
            :badarg,
            "$who: the epoch must be a plain real number such as a Float64, not a " *
                "$(nameof(typeof(et))); this call does not give derivatives"
        )
    )
    return et
end

"""
    derivatives(x::Taylor{N,T}) -> NTuple{N+1,T}

Return the derivatives of orders 0 to N: element `k+1` is `x.c[k+1] * k!`.
"""
@generated function derivatives(x::Taylor{N, T}) where {N, T}
    fact = [factorial(big(k)) for k in 1:N]
    all(f -> f <= maxintfloat(Float64), fact) ||
        return :(throw(ArgumentError("order too high for an exact factorial")))
    terms = [:(x.d[$k] * $(Float64(fact[k]))) for k in 1:N]
    return :(tuple(x.v, $(terms...)))
end

"""
    primal(x) -> Float64

Return the plain value of `x` for discrete decisions: `Float64(x)` for a plain real, the
order-0 coefficient (recursively) for a `Taylor`.
"""
@inline primal(x::Real) = Float64(x)
@inline primal(x::Taylor) = primal(x.v)

# --- conversion and promotion -------------------------------------------------------

# Plain number types that mix with `Taylor` values. The list is explicit so that the
# promotion rule cannot become ambiguous with the rule of another `Real` wrapper type.
const TaylorScalar = Union{AbstractFloat, Integer, Rational, AbstractIrrational}

Base.convert(::Type{Taylor{N, T}}, x::Taylor{N, T}) where {N, T <: Real} = x
Base.convert(::Type{Taylor{N, T}}, x::Taylor{N}) where {N, T <: Real} = Taylor{N, T}(x)
Base.convert(::Type{Taylor{N, T}}, x::TaylorScalar) where {N, T <: Real} = Taylor{N, T}(x)

Base.promote_rule(::Type{Taylor{N, T}}, ::Type{S}) where {N, T <: Real, S <: TaylorScalar} =
    Taylor{N, promote_type(T, S)}
Base.promote_rule(::Type{Taylor{N, T}}, ::Type{Taylor{N, S}}) where {N, T <: Real, S <: Real} =
    Taylor{N, promote_type(T, S)}

Base.zero(::Type{Taylor{N, T}}) where {N, T <: Real} = Taylor{N, T}(zero(T))
Base.one(::Type{Taylor{N, T}}) where {N, T <: Real} = Taylor{N, T}(one(T))
Base.zero(x::Taylor) = zero(typeof(x))
Base.one(x::Taylor) = one(typeof(x))

Base.show(io::IO, x::Taylor{N, T}) where {N, T} = print(io, "Taylor{", N, ",", T, "}", x.c)

# --- linear operations --------------------------------------------------------------

@inline Base.:+(x::Taylor{N, T}, y::Taylor{N, T}) where {N, T <: Real} =
    _taylor(x.v + y.v, map(+, x.d, y.d))
@inline Base.:-(x::Taylor{N, T}, y::Taylor{N, T}) where {N, T <: Real} =
    _taylor(x.v - y.v, map(-, x.d, y.d))
@inline Base.:-(x::Taylor) = _taylor(-x.v, map(-, x.d))
@inline Base.:+(x::Taylor) = x

# A plain scalar of the coefficient type (or a machine integer) changes only what it
# must; other plain types go through promotion.
const _FastScalar{T} = Union{T, Int}

@inline Base.:+(x::Taylor{N, T}, a::_FastScalar{T}) where {N, T <: AbstractFloat} = _taylor(x.v + a, x.d)
@inline Base.:+(a::_FastScalar{T}, x::Taylor{N, T}) where {N, T <: AbstractFloat} = _taylor(a + x.v, x.d)
@inline Base.:-(x::Taylor{N, T}, a::_FastScalar{T}) where {N, T <: AbstractFloat} = _taylor(x.v - a, x.d)
@inline Base.:-(a::_FastScalar{T}, x::Taylor{N, T}) where {N, T <: AbstractFloat} =
    _taylor(a - x.v, map(-, x.d))
@inline Base.:*(x::Taylor{N, T}, a::_FastScalar{T}) where {N, T <: AbstractFloat} =
    _taylor(x.v * a, map(c -> c * a, x.d))
@inline Base.:*(a::_FastScalar{T}, x::Taylor{N, T}) where {N, T <: AbstractFloat} =
    _taylor(a * x.v, map(c -> a * c, x.d))
@inline Base.:/(x::Taylor{N, T}, a::_FastScalar{T}) where {N, T <: AbstractFloat} =
    _taylor(x.v / a, map(c -> c / a, x.d))

# --- products, quotients and elementary functions -----------------------------------
# The bodies are generated as straight-line code on the coefficients (`a*` of the first
# argument, `b*` of the second), allocation-free and type-stable for every N.

_sym(p, k) = Symbol(p, k)

# Expressions that bind `p0 ... pN` to the coefficients of the argument named `arg`.
function _unpack(p, arg, N)
    ex = Any[:($(_sym(p, 0)) = $arg.v)]
    for k in 1:N
        push!(ex, :($(_sym(p, k)) = $arg.d[$k]))
    end
    return ex
end

_pack(p, N) = :(_taylor($(_sym(p, 0)), tuple($([_sym(p, k) for k in 1:N]...))))

_sum(terms) = length(terms) == 1 ? terms[1] : Expr(:call, :+, terms...)

# Cauchy product: r_k = Σ_{j=0}^{k} x_j y_{k-j}.
@generated function Base.:*(x::Taylor{N, T}, y::Taylor{N, T}) where {N, T <: Real}
    ex = vcat(_unpack(:a, :x, N), _unpack(:b, :y, N))
    for k in 0:N
        push!(ex, :($(_sym(:r, k)) = $(_sum([:($(_sym(:a, j)) * $(_sym(:b, k - j))) for j in 0:k]))))
    end
    return Expr(:block, Expr(:meta, :inline), ex..., _pack(:r, N))
end

# Quotient: q_k = (x_k - Σ_{j=1}^{k} y_j q_{k-j}) / y_0; y_0 == 0 gives non-finite
# coefficients, as for plain reals.
@generated function Base.:/(x::Taylor{N, T}, y::Taylor{N, T}) where {N, T <: Real}
    ex = vcat(_unpack(:a, :x, N), _unpack(:b, :y, N))
    push!(ex, :(q0 = a0 / b0))
    for k in 1:N
        s = _sum([:($(_sym(:b, j)) * $(_sym(:q, k - j))) for j in 1:k])
        push!(ex, :($(_sym(:q, k)) = ($(_sym(:a, k)) - $s) / b0))
    end
    return Expr(:block, Expr(:meta, :inline), ex..., _pack(:q, N))
end

@inline Base.inv(x::Taylor) = one(x) / x

# Coupled recurrences s_k = (1/k) Σ_{j=1}^{k} j x_j c_{k-j} and c_k = -(1/k) Σ_{j=1}^{k} j
# x_j s_{k-j}, started from s0 and c0 (those of sincos(x_0) for sin and cos).
@generated function _sincos_series(s0::T, c0::T, x::Taylor{N, T}) where {N, T <: Real}
    ex = _unpack(:a, :x, N)
    for j in 2:N
        push!(ex, :($(_sym(:ja, j)) = $j * $(_sym(:a, j))))
    end
    ja(j) = j == 1 ? :a1 : _sym(:ja, j)
    for k in 1:N
        ss = _sum([:($(ja(j)) * $(_sym(:c, k - j))) for j in 1:k])
        cs = _sum([:($(ja(j)) * $(_sym(:s, k - j))) for j in 1:k])
        if k == 1
            push!(ex, :(s1 = $ss), :(c1 = -$cs))
        else
            push!(ex, :($(_sym(:s, k)) = $ss / $k), :($(_sym(:c, k)) = -$cs / $k))
        end
    end
    return Expr(:block, Expr(:meta, :inline), ex..., :(($(_pack(:s, N)), $(_pack(:c, N)))))
end

@inline Base.sincos(x::Taylor) = _sincos_series(sincos(x.v)..., x)

@inline Base.sin(x::Taylor) = sincos(x)[1]
@inline Base.cos(x::Taylor) = sincos(x)[2]

# r_0 = sqrt(x_0), r_k = (x_k - Σ_{j=1}^{k-1} r_j r_{k-j}) / (2 r_0); x_0 == 0 gives
# non-finite higher coefficients.
@generated function Base.sqrt(x::Taylor{N, T}) where {N, T <: Real}
    ex = _unpack(:a, :x, N)
    push!(ex, :(r0 = sqrt(a0)), :(tr0 = 2 * r0))
    for k in 1:N
        if k == 1
            push!(ex, :(r1 = a1 / tr0))
        else
            s = _sum([:($(_sym(:r, j)) * $(_sym(:r, k - j))) for j in 1:(k - 1)])
            push!(ex, :($(_sym(:r, k)) = ($(_sym(:a, k)) - $s) / tr0))
        end
    end
    return Expr(:block, Expr(:meta, :inline), ex..., _pack(:r, N))
end

"""
    _sinhcosh(x::Taylor) -> (sinh(x), cosh(x))

Coupled recurrences `s_k = (1/k) Σ_{j=1}^{k} j x_j c_{k-j}` and
`c_k = (1/k) Σ_{j=1}^{k} j x_j s_{k-j}`, started from `sinh(x_0)` and `cosh(x_0)`.
"""
@generated function _sinhcosh(x::Taylor{N, T}) where {N, T <: Real}
    ex = _unpack(:a, :x, N)
    push!(ex, :(s0 = sinh(a0)), :(c0 = cosh(a0)))
    for k in 1:N
        ss = _sum([:($j * $(_sym(:a, j)) * $(_sym(:c, k - j))) for j in 1:k])
        cs = _sum([:($j * $(_sym(:a, j)) * $(_sym(:s, k - j))) for j in 1:k])
        push!(ex, :($(_sym(:s, k)) = $ss / $k), :($(_sym(:c, k)) = $cs / $k))
    end
    return Expr(:block, Expr(:meta, :inline), ex..., :(($(_pack(:s, N)), $(_pack(:c, N)))))
end

@inline Base.sinh(x::Taylor) = _sinhcosh(x)[1]
@inline Base.cosh(x::Taylor) = _sinhcosh(x)[2]

"""
    atan(y::Taylor, x::Taylor)

Series of the angle of the point `(x, y)`: `r_0 = atan(y_0, x_0)` and
`r' = (x y' - y x') / (x² + y²)`, by the quotient recurrence on the coefficients of
the derivative. Requires `x_0² + y_0² > 0` (not checked).
"""
@generated function Base.atan(y::Taylor{N, T}, x::Taylor{N, T}) where {N, T <: Real}
    ex = vcat(_unpack(:s, :y, N), _unpack(:c, :x, N))
    push!(ex, :(r0 = atan(s0, c0)))
    for m in 0:(N - 1)
        # q_m: coefficient m of x² + y²; d: coefficient m of x y' - y x';
        # e_m: coefficient m of the derivative of the angle.
        q = _sum(
            [
                :($(_sym(:c, j)) * $(_sym(:c, m - j)) + $(_sym(:s, j)) * $(_sym(:s, m - j)))
                    for j in 0:m
            ]
        )
        d = _sum(
            [
                :(
                    $(j + 1) * (
                        $(_sym(:c, m - j)) * $(_sym(:s, j + 1)) -
                            $(_sym(:s, m - j)) * $(_sym(:c, j + 1))
                    )
                ) for j in 0:m
            ]
        )
        push!(ex, :($(_sym(:q, m)) = $q))
        if m == 0
            push!(ex, :(e0 = $d / q0))
        else
            sub = _sum([:($(_sym(:q, j)) * $(_sym(:e, m - j))) for j in 1:m])
            push!(ex, :($(_sym(:e, m)) = ($d - $sub) / q0))
        end
        push!(ex, :($(_sym(:r, m + 1)) = $(_sym(:e, m)) / $(m + 1)))
    end
    return Expr(:block, Expr(:meta, :inline), ex..., _pack(:r, N))
end

# --- the other elementary functions -------------------------------------------------
# Order 0 is the plain function value, so it is the plain result bit for bit; the higher
# coefficients come from a recurrence.

# Series of f with f(x_0) = f0 and f' = g x' (g the series of f' at x):
# f_k = (1/k) Σ_{j=1}^{k} j x_j g_{k-j}. Only g_0 ... g_{N-1} enter.
@generated function _integrate(f0::T, g::Taylor{N, T}, x::Taylor{N, T}) where {N, T <: Real}
    ex = vcat(_unpack(:a, :x, N), _unpack(:b, :g, N))
    push!(ex, :(r0 = f0))
    for k in 1:N
        s = _sum([j == 1 ? :(a1 * $(_sym(:b, k - 1))) : :($j * $(_sym(:a, j)) * $(_sym(:b, k - j))) for j in 1:k])
        push!(ex, k == 1 ? :(r1 = $s) : :($(_sym(:r, k)) = $s / $k))
    end
    return Expr(:block, Expr(:meta, :inline), ex..., _pack(:r, N))
end

# exp: e_k = (1/k) Σ_{j=1}^{k} j x_j e_{k-j}, started from exp(x_0).
@generated function Base.exp(x::Taylor{N, T}) where {N, T <: Real}
    ex = _unpack(:a, :x, N)
    push!(ex, :(r0 = exp(a0)))
    for k in 1:N
        s = _sum([j == 1 ? :(a1 * $(_sym(:r, k - 1))) : :($j * $(_sym(:a, j)) * $(_sym(:r, k - j))) for j in 1:k])
        push!(ex, k == 1 ? :(r1 = $s) : :($(_sym(:r, k)) = $s / $k))
    end
    return Expr(:block, Expr(:meta, :inline), ex..., _pack(:r, N))
end

# Real power p = x^y from p x' y = x p': p_k = Σ_{j=0}^{k-1} (y (k-j) - j) x_{k-j} p_j / (k
# x_0), started from p0. x_0 == 0 gives non-finite higher coefficients.
@generated function _pow_series(x::Taylor{N, T}, p0::T, y::Real) where {N, T <: Real}
    ex = _unpack(:a, :x, N)
    push!(ex, :(r0 = p0))
    for k in 1:N
        s = _sum([:((y * $(k - j) - $j) * $(_sym(:a, k - j)) * $(_sym(:r, j))) for j in 0:(k - 1)])
        push!(ex, :($(_sym(:r, k)) = $s / ($k * a0)))
    end
    return Expr(:block, Expr(:meta, :inline), ex..., _pack(:r, N))
end

# `x` with the value of order 0 replaced by `v`; `x` times a constant `c` of its
# coefficient type; `x` times the constant `log(b)`.
@inline _value(x::Taylor, v) = _taylor(v, x.d)
@inline _scale(x::Taylor{N, T}, c::T) where {N, T <: Real} = _taylor(x.v * c, map(d -> d * c, x.d))
@inline _times_log(x::Taylor{N, T}, b::Float64) where {N, T <: Real} = _scale(x, convert(T, log(b)))

# `float` returns its argument so that Base methods for a `Real` that call `float` reach the
# methods below; a Base fallback that calls `float` again would recurse.
Base.float(x::Taylor) = x
@inline Base.abs(x::Taylor) = signbit(primal(x)) ? -x : x
# The order of the values, as `ForwardDiff.Dual`, so that a function given by the caller,
# such as an interpolation, can branch on the epoch.
# One method per scalar type: a `Union` would be ambiguous with `isless(::AbstractFloat, ::Real)`.
for op in (:<, :<=, :isless)
    @eval @inline Base.$op(x::Taylor, y::Taylor) = $op(primal(x), primal(y))
    for S in (AbstractFloat, Integer, Rational, AbstractIrrational)
        @eval @inline Base.$op(x::Taylor, y::$S) = $op(primal(x), y)
        @eval @inline Base.$op(x::$S, y::Taylor) = $op(x, primal(y))
    end
end
@inline Base.deg2rad(x::Taylor) = _scale(x, deg2rad(one(x.v)))
@inline Base.rad2deg(x::Taylor) = _scale(x, rad2deg(one(x.v)))

@inline Base.expm1(x::Taylor) = _value(exp(x), expm1(x.v))
@inline Base.exp2(x::Taylor) = _value(exp(_times_log(x, 2.0)), exp2(x.v))
@inline Base.exp10(x::Taylor) = _value(exp(_times_log(x, 10.0)), exp10(x.v))
@inline Base.log(x::Taylor) = _integrate(log(x.v), inv(x), x)
@inline Base.log1p(x::Taylor) = _integrate(log1p(x.v), inv(1 + x), x)
@inline Base.log2(x::Taylor) = _integrate(log2(x.v), inv(_times_log(x, 2.0)), x)
@inline Base.log10(x::Taylor) = _integrate(log10(x.v), inv(_times_log(x, 10.0)), x)

# Binary powering in the order of the products of `Base.power_by_squaring`, which is
# not public.
function _pow_squaring(x::Taylor, p::Integer)
    p == 0 && return one(x)
    p == 1 && return x
    t = trailing_zeros(p) + 1
    p >>= t
    while (t -= 1) > 0
        x *= x
    end
    y = x
    while p > 0
        t = trailing_zeros(p) + 1
        p >>= t
        while (t -= 1) >= 0
            x *= x
        end
        y *= x
    end
    return y
end
@inline Base.:^(x::Taylor, p::Integer) =
    _value(p >= 0 ? _pow_squaring(x, p) : _pow_squaring(inv(x), -p), x.v^p)
# A literal power `x^p` takes its value from `literal_pow` of the value type, which
# differs from `x.v^p` by one ulp for some negative `p`.
@inline Base.literal_pow(::typeof(^), x::Taylor, ::Val{p}) where {p} =
    _value(x^p, Base.literal_pow(^, x.v, Val(p)))
# A whole exponent takes the integer power, whose series is defined at a zero base too.
@inline Base.:^(x::Taylor{N, T}, y::AbstractFloat) where {N, T <: Real} =
    (isinteger(y) && abs(y) <= 2.0^30) ? _value(x^Int(y), x.v^y) : _pow_series(x, x.v^y, y)
@inline Base.:^(x::Taylor, y::Rational) = x^float(y)
@inline Base.:^(x::Taylor{N, T}, y::Taylor{N, T}) where {N, T <: Real} =
    _value(exp(y * log(x)), x.v^y.v)
@inline Base.cbrt(x::Taylor{N, T}) where {N, T <: Real} = _pow_series(x, cbrt(x.v), one(T) / 3)
@inline Base.hypot(x::Taylor{N, T}, y::Taylor{N, T}) where {N, T <: Real} =
    _value(sqrt(x * x + y * y), hypot(x.v, y.v))
# Base sends a mixed call to its own `_hypot`, which compares.
@inline Base.hypot(x::Taylor, y::Taylor) = hypot(promote(x, y)...)
@inline Base.hypot(x::Taylor, y::TaylorScalar) = hypot(promote(x, y)...)
@inline Base.hypot(x::TaylorScalar, y::Taylor) = hypot(promote(x, y)...)
# Three or more arguments, with a Taylor number among the first three.
@inline _hypot_taylor(x::Taylor{N, T}, xs::Taylor{N, T}...) where {N, T <: Real} =
    _value(sqrt(x * x + sum(t -> t * t, xs)), hypot(x.v, map(t -> t.v, xs)...))
const _TaylorOrScalar = Union{Taylor, TaylorScalar}
@inline Base.hypot(x::Taylor, y::_TaylorOrScalar, z::_TaylorOrScalar, xs::_TaylorOrScalar...) =
    _hypot_taylor(promote(x, y, z, xs...)...)
@inline Base.hypot(x::TaylorScalar, y::Taylor, z::_TaylorOrScalar, xs::_TaylorOrScalar...) =
    _hypot_taylor(promote(x, y, z, xs...)...)
@inline Base.hypot(x::TaylorScalar, y::TaylorScalar, z::Taylor, xs::_TaylorOrScalar...) =
    _hypot_taylor(promote(x, y, z, xs...)...)

@inline Base.tan(x::Taylor) = ((s, c) = sincos(x); _value(s / c, tan(x.v)))
@inline Base.sincospi(x::Taylor) = _sincos_series(sincospi(x.v)..., _taylor(x.v, map(c -> c * π, x.d)))
@inline Base.sinpi(x::Taylor) = sincospi(x)[1]
@inline Base.cospi(x::Taylor) = sincospi(x)[2]
@inline Base.asin(x::Taylor) = _integrate(asin(x.v), inv(sqrt(1 - x * x)), x)
@inline Base.acos(x::Taylor) = _integrate(acos(x.v), -inv(sqrt(1 - x * x)), x)
@inline Base.atan(x::Taylor) = _integrate(atan(x.v), inv(1 + x * x), x)

@inline Base.tanh(x::Taylor) = ((s, c) = _sinhcosh(x); _value(s / c, tanh(x.v)))
@inline Base.asinh(x::Taylor) = _integrate(asinh(x.v), inv(sqrt(x * x + 1)), x)
@inline Base.acosh(x::Taylor) = _integrate(acosh(x.v), inv(sqrt(x * x - 1)), x)
@inline Base.atanh(x::Taylor) = _integrate(atanh(x.v), inv(1 - x * x), x)
