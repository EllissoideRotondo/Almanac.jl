# Private vector and matrix kernels of `src/math/` (prefix `_m_`): input conversion,
# 3-vector and 3 by 3 matrix arithmetic in the operation order of SPICELIB, rotations and
# derivatives of unit vectors. Included early so that every file can use them.

# --- constants of SPICELIB ---------------------------------------------------------

"`pi_()`, `twopi_()` and `halfpi_()` of CSPICE as plain doubles."
const _PI = Float64(pi)
const _TWOPI = 2 * Float64(pi)
const _HALFPI = Float64(pi) / 2
const _RPD = pi / 180                # radians per degree, `rpd_`

"The ID of the frame J2000."
const _J2000_FRAME = Int32(1)

"Seconds per day (`spd_()`) and the Julian date of J2000 (`j2000_()`)."
const _SPD = 86400.0
const _JD2000 = 2451545.0

# --- input conversion ---------------------------------------------------------------

@inline _m_f(x::Integer) = Float64(x)
@inline _m_f(x::AbstractIrrational) = Float64(x)
@inline _m_f(x::Real) = x

# `sincos` and `sin` of an angle as the C library gives them: NaN for an infinite angle,
# where those of Base throw a `DomainError`. The value is unchanged for a finite angle.
@inline _m_sincos(x::Real) = sincos(ifelse(isinf(primal(x)), x - x, x))
@inline _m_sin(x::Real) = sin(ifelse(isinf(primal(x)), x - x, x))
@inline _m_cos(x::Real) = cos(ifelse(isinf(primal(x)), x - x, x))

"`acos` that returns NaN outside [-1, 1], as the C library does."
@inline _m_acos(x::Real) = abs(primal(x)) > 1.0 ? x * NaN : acos(x)

"`asin` that returns NaN outside [-1, 1], as the C library does."
@inline _m_asin(x::Real) = abs(primal(x)) > 1.0 ? x * NaN : asin(x)

# The readers below take the first element at index 1 and refuse other indices
# (`ArgumentError`), as `src/math/polynomials.jl` does.
@noinline _m_baddim(what::String, n) =
    throw(SpiceError(:badarg, "$what must have $n elements"))

@inline function _m_v3(a::AbstractVector)
    Base.require_one_based_indexing(a)
    length(a) == 3 || _m_baddim("a vector", 3)
    @inbounds return SVector(_m_f(a[1]), _m_f(a[2]), _m_f(a[3]))
end
@inline _m_v3(a::SVector{3, <:AbstractFloat}) = a

@inline function _m_v6(a::AbstractVector)
    Base.require_one_based_indexing(a)
    length(a) == 6 || _m_baddim("a state vector", 6)
    @inbounds return SVector(
        _m_f(a[1]), _m_f(a[2]), _m_f(a[3]), _m_f(a[4]), _m_f(a[5]),
        _m_f(a[6])
    )
end

@inline function _m_v4(a::AbstractVector)
    Base.require_one_based_indexing(a)
    length(a) == 4 || _m_baddim("a quaternion", 4)
    @inbounds return SVector(_m_f(a[1]), _m_f(a[2]), _m_f(a[3]), _m_f(a[4]))
end

@inline function _m_m3(m::AbstractMatrix)
    Base.require_one_based_indexing(m)
    size(m) == (3, 3) || _m_baddim("a matrix", "3 by 3")
    @inbounds return SMatrix{3, 3}(
        _m_f(m[1, 1]), _m_f(m[2, 1]), _m_f(m[3, 1]), _m_f(m[1, 2]),
        _m_f(m[2, 2]), _m_f(m[3, 2]), _m_f(m[1, 3]), _m_f(m[2, 3]), _m_f(m[3, 3])
    )
end
@inline _m_m3(m::SMatrix{3, 3, <:AbstractFloat, 9}) = m

@inline function _m_m6(m::AbstractMatrix)
    Base.require_one_based_indexing(m)
    size(m) == (6, 6) || _m_baddim("a state transformation", "6 by 6")
    f(i, j) = SMatrix{3, 3}(ntuple(k -> @inbounds(_m_f(m[i + (k - 1) % 3, j + (k - 1) ÷ 3])), Val(9))...)
    return _m_6x6(f(1, 1), f(1, 4), f(4, 1), f(4, 4))
end
@inline _m_m6(m::SMatrix{6, 6, <:AbstractFloat, 36}) = m

@inline _m_pv(s::SVector{6}) = SVector(s[1], s[2], s[3]), SVector(s[4], s[5], s[6])

@inline _m_state(p::SVector{3}, v::SVector{3}) = SVector(p[1], p[2], p[3], v[1], v[2], v[3])

# The largest magnitude with the max of each C routine, which drops a NaN in its own way:
# `max(max(|v1|, |v2|), |v3|)` of f2c (`vnorm_`, `vproj_`, `ucrss_c`), and
# `MaxAbs(v1, MaxAbs(v2, v3))` of the C wrappers (`vnorm_c`, `vproj_c`, `reclat_c`).
@inline _m_fmax(a, b) = a >= b ? a : b
@inline _m_maxabs(v::SVector{3}) =
    _m_fmax(_m_fmax(abs(primal(v[1])), abs(primal(v[2]))), abs(primal(v[3])))
@inline _m_maxabs_c(v::SVector{3}) =
    _m_fmax(abs(primal(v[1])), _m_fmax(abs(primal(v[2])), abs(primal(v[3]))))

@inline _m_iszero(v::SVector{3}) =
    primal(v[1]) == 0.0 && primal(v[2]) == 0.0 && primal(v[3]) == 0.0

# --- private kernels (arguments are static vectors and matrices) -----------------------

@inline _m_dot(a, b) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]

@inline _m_cross(a, b) = SVector(
    a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3],
    a[1] * b[2] - a[2] * b[1]
)

"`sqrt(a ⋅ a)`, without the scaling of `vnorm`, for every element type (no comparison)."
@inline _norm3(a) = sqrt(_m_dot(a, a))

"Norm with the scaling by the largest component of `vnorm_` (`vnorm_c` with `c`)."
@inline function _m_norm(v::SVector{3, T}, c::Bool = false) where {T}
    vmax = c ? _m_maxabs_c(v) : _m_maxabs(v)
    vmax == 0.0 && return zero(T)
    a = v[1] / vmax
    b = v[2] / vmax
    c = v[3] / vmax
    return vmax * sqrt(a * a + b * b + c * c)
end

"Norm of `(s1, s2, s3, s4)` as `vnormg_`: the components are divided by the largest magnitude before they are squared."
@inline function _m_vnormg4(s1::T, s2::T, s3::T, s4::T) where {T <: Real}
    smax = zero(abs(primal(s1)))                 # `vnormg_` takes |s| only if it is larger
    for a in (abs(primal(s1)), abs(primal(s2)), abs(primal(s3)), abs(primal(s4)))
        a > smax && (smax = a)
    end
    smax == 0.0 && return zero(T)
    a1, a2, a3, a4 = s1 / smax, s2 / smax, s3 / smax, s4 / smax
    return smax * sqrt(a1 * a1 + a2 * a2 + a3 * a3 + a4 * a4)
end

"`(unit vector, norm)` as `unorm_` (`unorm_c` with `c`): the zero vector for a zero input."
@inline function _m_unorm(v::SVector{3}, c::Bool = false)
    vmag = _m_norm(v, c)
    primal(vmag) > 0.0 || return zero(v), vmag
    return SVector(v[1] / vmag, v[2] / vmag, v[3] / vmag), vmag
end

@inline _m_hat(v::SVector{3}, c::Bool = false) = _m_unorm(v, c)[1]

"Projection of `a` on `b`: with `recip` the scaling of `vproj_c` (a product with the reciprocal of the largest component), without it the division of `vproj_`."
@inline function _m_proj(a::SVector{3}, b::SVector{3}, recip::Bool)
    biga = recip ? _m_maxabs_c(a) : _m_maxabs(a)
    bigb = recip ? _m_maxabs_c(b) : _m_maxabs(b)
    (biga == 0.0 || bigb == 0.0) && return zero(a) - zero(b)
    t = recip ? (1.0 / biga) * a : a / biga
    r = recip ? (1.0 / bigb) * b : b / bigb
    scale = _m_dot(t, r) * biga / _m_dot(r, r)
    return scale * r
end

"Component of `a` perpendicular to `b`, with the scaling of `_m_proj`; a zero `b` gives `a`, as `vperp_` does."
@inline function _m_perp(a::SVector{3}, b::SVector{3}, recip::Bool)
    biga = recip ? _m_maxabs_c(a) : _m_maxabs(a)
    bigb = recip ? _m_maxabs_c(b) : _m_maxabs(b)
    biga == 0.0 && return zero(a) - zero(b)
    bigb == 0.0 && return a - zero(b)
    t = recip ? (1.0 / biga) * a : a / biga
    r = recip ? (1.0 / bigb) * b : b / bigb
    # `vproj_c` and `vproj_` scale their arguments again; t and r have largest
    # component 1, so that scaling changes nothing.
    v = _m_proj(t, r, recip)
    return biga * (t - v)
end

"Unit cross product as `ucrss`: each vector is scaled by its largest component first."
@inline function _m_ucrss(v1::SVector{3}, v2::SVector{3})
    m1 = _m_maxabs(v1)
    m2 = _m_maxabs(v2)
    t1 = m1 != 0.0 ? v1 / m1 : zero(v1)
    t2 = m2 != 0.0 ? v2 / m2 : zero(v2)
    return _m_hat(_m_cross(t1, t2))
end

"Rotation of `v` about `axis` by `theta`, as `vrotv_`."
@inline function _m_vrotv(v::SVector{3}, axis::SVector{3}, theta)
    primal(_m_norm(axis)) == 0.0 && return v - zero(axis) * zero(theta)
    x = _m_hat(axis)
    p = _m_proj(v, x, false)
    v1 = v - p
    v2 = _m_cross(x, v1)
    s, c = _m_sincos(theta)
    return (c * v1 + s * v2) + p
end

"""
    _m_mxv(m, v) -> SVector{3}

Return the product of the 3 by 3 matrix `m` and the vector `v`, each component the sum
of its three products from left to right, as `mxv_c`. The StaticArrays product `m * v`
lets the compiler fuse a multiplication and an addition, and compilers differ in where
they do so; this result does not depend on the compiler. `_m_mtxv`, `_m_mxm`, `_m_mtxm`
and `_m_mxmt` follow the same rule, and every 3 by 3 product of the package uses them in
place of `*`. They build the matrix from its elements (`SMatrix{3, 3}(x...)`), not from
a tuple, because Zygote fails on the rule of the tuple constructor of StaticArrays.
"""
@inline _m_mxv(m::SMatrix{3, 3}, v::SVector{3}) = SVector(
    m[1, 1] * v[1] + m[1, 2] * v[2] + m[1, 3] * v[3],
    m[2, 1] * v[1] + m[2, 2] * v[2] + m[2, 3] * v[3],
    m[3, 1] * v[1] + m[3, 2] * v[2] + m[3, 3] * v[3]
)

@inline _m_mtxv(m::SMatrix{3, 3}, v::SVector{3}) = SVector(
    m[1, 1] * v[1] + m[2, 1] * v[2] + m[3, 1] * v[3],
    m[1, 2] * v[1] + m[2, 2] * v[2] + m[3, 2] * v[3],
    m[1, 3] * v[1] + m[2, 3] * v[2] + m[3, 3] * v[3]
)

@inline _m_rowcol(k::Int) = (k - 1) % 3 + 1, (k - 1) ÷ 3 + 1

@inline _m_mxm(a::SMatrix{3, 3}, b::SMatrix{3, 3}) = SMatrix{3, 3}(
    ntuple(Val(9)) do k
        i, j = _m_rowcol(k)
        a[i, 1] * b[1, j] + a[i, 2] * b[2, j] + a[i, 3] * b[3, j]
    end...
)

@inline _m_mtxm(a::SMatrix{3, 3}, b::SMatrix{3, 3}) = SMatrix{3, 3}(
    ntuple(Val(9)) do k
        i, j = _m_rowcol(k)
        a[1, i] * b[1, j] + a[2, i] * b[2, j] + a[3, i] * b[3, j]
    end...
)

@inline _m_mxmt(a::SMatrix{3, 3}, b::SMatrix{3, 3}) = SMatrix{3, 3}(
    ntuple(Val(9)) do k
        i, j = _m_rowcol(k)
        a[i, 1] * b[j, 1] + a[i, 2] * b[j, 2] + a[i, 3] * b[j, 3]
    end...
)

@inline _m_xpose(m::SMatrix{3, 3}) = SMatrix{3, 3}(
    m[1, 1], m[1, 2], m[1, 3], m[2, 1], m[2, 2],
    m[2, 3], m[3, 1], m[3, 2], m[3, 3]
)

@inline _m_col(m::SMatrix{3, 3}, j::Int) = SVector(m[1, j], m[2, j], m[3, j])
@inline _m_row(m::SMatrix{3, 3}, i::Int) = SVector(m[i, 1], m[i, 2], m[i, 3])

"""
    _m_6x6(a, b, c, d)

The 6 by 6 matrix `[a b; c d]` of the 3 by 3 blocks `a`, `b`, `c` and `d`. The 6 by 6
builders join blocks: a constructor of 36 elements from a tuple fails under Zygote, and
a splat of more than 32 elements allocates.
"""
@inline _m_6x6(a::SMatrix{3, 3}, b::SMatrix{3, 3}, c::SMatrix{3, 3}, d::SMatrix{3, 3}) =
    vcat(hcat(a, b), hcat(c, d))

"""
    _m_smatrix(f, Val(N), Val(P)) -> SMatrix{N, P}

The `N` by `P` matrix whose element `(i, j)` is `f(i, j)`, joined from its columns, each
built from its elements: Zygote fails on the constructor from a tuple, and a splat of
more than 32 elements allocates.
"""
@inline function _m_smatrix(f::F, ::Val{N}, ::Val{P}) where {F, N, P}
    (N == 0 || P == 0) && return SMatrix{N, P}(ntuple(q -> f((q - 1) % N + 1, (q - 1) ÷ N + 1), Val(N * P)))
    return hcat(ntuple(j -> SVector{N}(ntuple(i -> f(i, j), Val(N))...), Val(P))...)
end

"The transpose of the 3 by 3 block of the 6 by 6 matrix `m` whose first element is `m[i, j]`."
@inline _m_blockt(m::SMatrix{6, 6}, i::Int, j::Int) =
    SMatrix{3, 3}(ntuple(k -> m[i + (k - 1) ÷ 3, j + (k - 1) % 3], Val(9))...)

@inline _m_cols(a::SVector{3}, b::SVector{3}, c::SVector{3}) =
    SMatrix{3, 3}(a[1], a[2], a[3], b[1], b[2], b[3], c[1], c[2], c[3])

@inline _m_rows(a::SVector{3}, b::SVector{3}, c::SVector{3}) =
    SMatrix{3, 3}(a[1], b[1], c[1], a[2], b[2], c[2], a[3], b[3], c[3])

"Determinant with the operation order of `det_c`."
@inline _m_det(m::SMatrix{3, 3}) =
    (m[1, 1] * (m[2, 2] * m[3, 3] - m[3, 2] * m[2, 3])) -
    (m[1, 2] * (m[2, 1] * m[3, 3] - m[3, 1] * m[2, 3])) +
    (m[1, 3] * (m[2, 1] * m[3, 2] - m[3, 1] * m[2, 2]))

"The index triple `(i1, i2, i3)` of `rotate_` for any integer axis (taken modulo 3)."
@inline function _m_axes(iaxis::Integer)
    t = Int(mod(iaxis, 3))
    return t == 1 ? (1, 2, 3) : t == 2 ? (2, 3, 1) : (3, 1, 2)
end

@inline function _m_rotate(angle::T, iaxis::Integer) where {T <: Real}
    s, c = _m_sincos(angle)
    i1, i2, i3 = _m_axes(iaxis)
    z = zero(s)
    o = one(s)
    return SMatrix{3, 3}(
        ntuple(Val(9)) do k
            i, j = _m_rowcol(k)
            (i == i1 || j == i1) ? (i == j ? o : z) :
                i == j ? c : (i == i2 ? s : -s)
        end...
    )
end

@inline function _m_rotmat(m::SMatrix{3, 3}, angle::Real, iaxis::Integer)
    s, c = _m_sincos(angle)
    i1, i2, i3 = _m_axes(iaxis)
    return SMatrix{3, 3}(
        ntuple(Val(9)) do k
            i, j = _m_rowcol(k)
            i == i1 ? m[i1, j] - zero(c) :
                i == i2 ? c * m[i2, j] + s * m[i3, j] : -s * m[i2, j] + c * m[i3, j]
        end...
    )
end

"`[a3]_x3 * [a2]_x2 * [a1]_x1` with the arithmetic of `eul2m_`, in the number type of the angles; the axes are not checked and are taken modulo 3."
@inline _m_eul2m_unchecked(a3, a2, a1, x3::Integer, x2::Integer, x1::Integer) =
    _m_rotmat(_m_rotmat(_m_rotate(a1, x1), a2, x2), a3, x3)

"Inverse of a matrix with orthogonal columns, with the checks of `invort_`: the transpose with each row divided by the squared length of its column."
@inline function _m_invort(m::SMatrix{3, 3})
    unit(i) = begin
        u, len = _m_unorm(_m_col(m, i))
        l0 = primal(len)
        l0 == 0.0 && throw(SpiceError(:zerolengthcolumn, "column $i of the matrix has norm zero"))
        (l0 < 1.0 && l0 * floatmax(Float64) < 1.0) && throw(
            SpiceError(
                :columntoosmall,
                "the length $l0 of column $i cannot be inverted"
            )
        )
        (1.0 / len) * u
    end
    return _m_rows(unit(1), unit(2), unit(3))
end

"True if `m` is a rotation within the tolerances, as `isrot_c` (no argument checks)."
@inline function _m_isrot(m::SMatrix{3, 3}, ntol::Real, dtol::Real)
    u1, n1 = _m_unorm(_m_col(m, 1))
    u2, n2 = _m_unorm(_m_col(m, 2))
    u3, n3 = _m_unorm(_m_col(m, 3))
    inside(x, tol) = (p = primal(x); 1.0 - tol <= p <= 1.0 + tol)
    normok = inside(n1, ntol) && inside(n2, ntol) && inside(n3, ntol)
    # `isrot_c` takes the determinant of the matrix whose rows are the unit columns.
    return normok && inside(_m_det(_m_rows(u1, u2, u3)), dtol)
end

"""
Unit state of `dvhat`: the unit position and its derivative; a zero position gives the
zero position and the velocity as it is. With `recip` the velocity is scaled as
`dvhat_c` does (through `vperp_c`); without it by the division of the f2c `dvhat_`, which
`ducrss_`, `dvsep_`, `zztwovxf_` and `surfpv_` call. The two differ by rounding, and only
the division keeps a velocity below about 5.6e-309 finite.
"""
@inline function _m_dvhat(s::SVector{6}, recip::Bool = true)
    p, v = _m_pv(s)
    u, len = _m_unorm(p, recip)
    primal(len) == 0.0 && return _m_state(u, v - zero(u))
    return _m_state(u, (1.0 / len) * _m_perp(v, u, recip))
end

"Cross product of the positions of two states and its derivative, as `dvcrss_c`."
@inline function _m_dvcrss(s1::SVector{6}, s2::SVector{6})
    p1, v1 = _m_pv(s1)
    p2, v2 = _m_pv(s2)
    return _m_state(_m_cross(p1, p2), _m_cross(v1, p2) + _m_cross(p1, v2))
end

"Unit cross product of two states and its derivative, as `ducrss_`."
@inline function _m_ducrss(s1::SVector{6}, s2::SVector{6})
    f1 = _m_maxabs(_m_pv(s1)[1])
    f2 = _m_maxabs(_m_pv(s2)[1])
    a = f1 > 0.0 ? (1.0 / f1) * s1 : s1
    b = f2 > 0.0 ? (1.0 / f2) * s2 : s2
    return _m_dvhat(_m_dvcrss(a, b), false)
end

"""
A work vector of `N` elements of type `T`: an `MVector` (no allocation) for a bits type,
a `Vector` for another type (`BigFloat`), for which StaticArrays has no uninitialized
`MVector`.
"""
@inline _work_vector(::Val{N}, ::Type{T}) where {N, T} =
    isbitstype(T) ? MVector{N, T}(undef) : Vector{T}(undef, N)

"`brcktd_`: `x` bracketed between the two ends `e1` and `e2`, in either order."
@inline _m_brcktd(x::Float64, e1::Float64, e2::Float64) =
    e1 < e2 ? _f2c_max(e1, _f2c_min(e2, x)) : _f2c_max(e2, _f2c_min(e1, x))

"Distance between two vectors of equal length, as `vdistg_`; the largest difference is taken with the `max` of f2c, which keeps the previous value at a NaN."
function _m_vdistg(v1::AbstractVector, v2::AbstractVector)
    scale = 0.0
    o1, o2 = firstindex(v1) - 1, firstindex(v2) - 1     # the axes may differ
    @inbounds for i in 1:length(v1)       # invariant: scale bounds the differences seen
        d = abs(primal(_m_f(v1[o1 + i]) - _m_f(v2[o2 + i])))
        scale = _f2c_max(scale, d)
    end
    dist = zero(_m_f(zero(eltype(v1))) - _m_f(zero(eltype(v2)))) / 1.0
    scale == 0.0 && return dist
    @inbounds for i in 1:length(v1)            # invariant: dist is the sum of squares seen
        t = (_m_f(v1[o1 + i]) - _m_f(v2[o2 + i])) / scale
        dist += t * t
    end
    return scale * sqrt(dist)
end

"Angle between two unit vectors `u1` and `u2`, with the two-branch arcsine of `vsep`."
@inline function _m_usep(u1::SVector{3}, u2::SVector{3}, c::Bool = false)
    d = primal(_m_dot(u1, u2))
    if d > 0.0
        return 2.0 * asin(0.5 * _m_norm(u1 - u2, c))
    elseif d < 0.0
        return Float64(pi) - 2.0 * asin(0.5 * _m_norm(u1 + u2, c))
    end
    return Float64(pi) / 2 - zero(_m_dot(u1, u2))
end

"Angle between `v1` and `v2` as `vsep_` (`vsep_c` with `c`): zero if one of them is the zero vector."
@inline function _m_vsep(v1::SVector{3}, v2::SVector{3}, c::Bool = false)
    u1, m1 = _m_unorm(v1, c)
    u2, m2 = _m_unorm(v2, c)
    (primal(m1) == 0.0 || primal(m2) == 0.0) && return zero(asin(_m_dot(u1, u2)))
    return _m_usep(u1, u2, c)
end

# --- quaternions and axis-angle rotations ---------------------------------------------

"""
    _m_q2m(q0, q1, q2, q3, always::Bool) -> SMatrix{3,3}

Rotation matrix of the SPICE quaternion `(q0, q1, q2, q3)`, as `q2m_`: the products are
divided by the squared length unless it is 0 or 1. With `always` a number type other
than `Float64` is divided also when the plain part is 1, so that the derivatives of the
length cancel.
"""
@inline function _m_q2m(q0, q1, q2, q3, always::Bool)
    q01, q02, q03 = q0 * q1, q0 * q2, q0 * q3
    q12, q13, q23 = q1 * q2, q1 * q3, q2 * q3
    q1s, q2s, q3s = q1 * q1, q2 * q2, q3 * q3
    l2 = q0 * q0 + q1s + q2s + q3s
    pl = primal(l2)
    if pl != 0.0 && (pl != 1.0 || (always && !(l2 isa Float64)))
        f = 1.0 / l2
        q01 *= f; q02 *= f; q03 *= f
        q12 *= f; q13 *= f; q23 *= f
        q1s *= f; q2s *= f; q3s *= f
    end
    return SMatrix{3, 3}(
        1.0 - (q2s + q3s) * 2.0, (q12 + q03) * 2.0, (q13 - q02) * 2.0,
        (q12 - q03) * 2.0, 1.0 - (q1s + q3s) * 2.0, (q23 + q01) * 2.0,
        (q13 + q02) * 2.0, (q23 - q01) * 2.0, 1.0 - (q1s + q2s) * 2.0
    )
end

"Unit quaternion of the rotation matrix `r`, scalar part first and not negative, as `m2q_` without its rotation check."
@inline function _m_m2q_unchecked(r::SMatrix{3, 3})
    trace = r[1, 1] + r[2, 2] + r[3, 3]
    mtrace = 1.0 - trace
    cc4 = 1.0 + trace
    s114 = mtrace + 2.0 * r[1, 1]
    s224 = mtrace + 2.0 * r[2, 2]
    s334 = mtrace + 2.0 * r[3, 3]
    # The first of the four squares that is at least 1/4 gives the divisor; the order
    # of the tests is the one of `m2q_`.
    if 1.0 <= primal(cc4)
        c = sqrt(cc4 * 0.25)
        factor = 1.0 / (c * 4.0)
        s1 = (r[3, 2] - r[2, 3]) * factor
        s2 = (r[1, 3] - r[3, 1]) * factor
        s3 = (r[2, 1] - r[1, 2]) * factor
    elseif 1.0 <= primal(s114)
        s1 = sqrt(s114 * 0.25)
        factor = 1.0 / (s1 * 4.0)
        c = (r[3, 2] - r[2, 3]) * factor
        s2 = (r[1, 2] + r[2, 1]) * factor
        s3 = (r[1, 3] + r[3, 1]) * factor
    elseif 1.0 <= primal(s224)
        s2 = sqrt(s224 * 0.25)
        factor = 1.0 / (s2 * 4.0)
        c = (r[1, 3] - r[3, 1]) * factor
        s1 = (r[1, 2] + r[2, 1]) * factor
        s3 = (r[2, 3] + r[3, 2]) * factor
    else
        s3 = sqrt(s334 * 0.25)
        factor = 1.0 / (s3 * 4.0)
        c = (r[2, 1] - r[1, 2]) * factor
        s1 = (r[1, 3] + r[3, 1]) * factor
        s2 = (r[2, 3] + r[3, 2]) * factor
    end
    l2 = c * c + s1 * s1 + s2 * s2 + s3 * s3
    if primal(l2) != 1.0
        polish = 1.0 / sqrt(l2)
        c *= polish
        s1 *= polish
        s2 *= polish
        s3 *= polish
    end
    return primal(c) > 0.0 ? SVector(c, s1, s2, s3) : SVector(-c, -s1, -s2, -s3)
end

"Throw `:notarotation` unless `isrot(r, 0.1, 0.1)`, the check of `m2q_` and `m2eul_`."
@inline function _m_checkrot(r::SMatrix{3, 3})
    _m_isrot(r, 0.1, 0.1) || throw(SpiceError(:notarotation, "the input matrix is not a rotation"))
    return nothing
end

@inline function _m_m2q(r::SMatrix{3, 3})
    _m_checkrot(r)
    return _m_m2q_unchecked(r)
end

"Axis and angle in [0, pi] of the rotation with the quaternion `q`, as `raxisa_`; the identity gives the axis `(0, 0, 1)`."
@inline function _m_raxisa_q(q::SVector{4})
    v = SVector(q[2], q[3], q[4])
    if _m_iszero(v)
        return SVector(zero(q[1]), zero(q[1]), one(q[1])), zero(atan(q[1]))
    elseif primal(q[1]) == 0.0
        return v, Float64(pi) - zero(atan(q[1]))
    end
    return _m_hat(v), 2.0 * atan(_m_norm(v), q[1])
end

"Matrix that rotates vectors by `angle` about `axis`, as `axisar_`; a zero axis gives the identity."
@inline _m_axisar(axis::SVector{3}, angle) = _m_cols(
    _m_vrotv(SVector(1.0, 0.0, 0.0), axis, angle), _m_vrotv(SVector(0.0, 1.0, 0.0), axis, angle),
    _m_vrotv(SVector(0.0, 0.0, 1.0), axis, angle)
)

"Quotient `a / b` with the checks of `zzdiv_`: `:dividebyzero`, `:numericoverflow`, and zero for a quotient that underflows."
@inline function _m_div(a::Real, b::Real)
    a0 = primal(a)
    b0 = primal(b)
    b0 == 0.0 && throw(SpiceError(:dividebyzero, "numerical divide by zero"))
    a0 == 0.0 && return zero(a) * zero(b)
    expnt = trunc(log10(floatmax(Float64)))
    logn = log10(abs(a0))
    logd = log10(abs(b0))
    logn - logd > expnt && throw(SpiceError(:numericoverflow, "numerical overflow in a quotient"))
    logn - logd < -(expnt - 1.0) && return zero(a) * zero(b)
    return a / b
end

# --- coordinates, ellipsoids, lines and planes -----------------------------------------
#
# The kernels of `math/coordinates.jl` and `math/ellipsoid.jl` that the DSK files, which
# come before them, use too.

"""
`(radius, lon, lat)` of `v`. With `scaled` the longitude comes from the components
divided by the largest one, as in `reclat_c`; without it from the components themselves,
as in `reclat_`, which also decide whether the point is on the z axis (`[0, 5e-324, 1e10]`
has the longitude pi/2 in `reclat_` and 0 in `reclat_c`).
"""
@inline function _m_reclat(v::SVector{3}, scaled::Bool)
    vmax = scaled ? _m_maxabs_c(v) : _m_maxabs(v)
    z0 = zero(atan(v[1] / 1.0))
    vmax > 0.0 || return z0, z0, z0
    x1 = v[1] / vmax
    y1 = v[2] / vmax
    z1 = v[3] / vmax
    radius = vmax * sqrt(x1 * x1 + y1 * y1 + z1 * z1)
    lat = atan(z1, sqrt(x1 * x1 + y1 * y1))
    if scaled
        (primal(x1) == 0.0 && primal(y1) == 0.0) && return radius + z0, z0, lat
        return radius + z0, atan(y1, x1), lat
    end
    (primal(v[1]) == 0.0 && primal(v[2]) == 0.0) && return radius + z0, z0, lat
    return radius + z0, atan(v[2], v[1]), lat
end

@inline function _m_latrec(radius, lon, lat)
    slon, clon = _m_sincos(lon)
    slat, clat = _m_sincos(lat)
    return SVector(radius * clon * clat, radius * slon * clat, radius * slat)
end

@inline function _m_cylrec(r, clon, z)
    s, c = _m_sincos(clon)
    return SVector(r * c, r * s, z - zero(r * c))
end

@noinline _m_badre(re, kind::Symbol = :valueoutofrange) = throw(
    SpiceError(
        kind,
        "the equatorial radius must be positive; it is $(primal(re))"
    )
)
@noinline _m_badflat(f) = throw(
    SpiceError(
        :valueoutofrange,
        "the flattening coefficient must be less than 1; it is $(primal(f))"
    )
)

@inline function _m_georec(lon, lat, alt, re, f)
    primal(re) > 0.0 || _m_badre(re)
    primal(f) < 1.0 || _m_badflat(f)
    rp = re - f * re
    sphi, cphi = _m_sincos(lat)
    slmbda, clmbda = _m_sincos(lon)
    big = max(abs(primal(re * cphi)), abs(primal(rp * sphi)))
    x = re * cphi / big
    y = rp * sphi / big
    scale = 1.0 / (big * sqrt(x * x + y * y))
    base = SVector(
        scale * re * re * clmbda * cphi, scale * re * re * slmbda * cphi,
        scale * rp * rp * sphi
    )
    normal = _m_surfnm(re, re, rp, base)
    return 1.0 * base + alt * normal
end

@inline _m_abs(x::Real) = primal(x) < 0.0 ? -x : x

# `max` of f2c and `MaxVal` of CSPICE, `x >= y ? x : y`
@inline _m_max(x, y) = primal(x) >= primal(y) ? x : y

@noinline _m_badaxis(a, b, c) = throw(
    SpiceError(
        :badaxislength,
        "the ellipsoid semi-axis lengths must be positive; they are $(primal(a)), $(primal(b)), $(primal(c))"
    )
)

@inline _m_axes_ok(a, b, c) = primal(a) > 0.0 && primal(b) > 0.0 && primal(c) > 0.0

@inline function _m_surfnm(a, b, c, point::SVector{3})
    _m_axes_ok(a, b, c) || _m_badaxis(a, b, c)
    m = primal(a) <= primal(b) ? a : b
    m = primal(m) <= primal(c) ? m : c
    a1 = m / a
    b1 = m / b
    c1 = m / c
    return _m_hat(SVector(point[1] * (a1 * a1), point[2] * (b1 * b1), point[3] * (c1 * c1)))
end

"`(found, point)` of `surfpt_`, with the semi-axes `a`, `b`, `c`; the point is zero when nothing is found."
@inline function _m_surfpt(positn::SVector{3}, u::SVector{3}, a, b, c)
    _m_iszero(u) && throw(SpiceError(:zerovector, "the ray direction is the zero vector"))
    _m_axes_ok(a, b, c) || _m_badaxis(a, b, c)
    x = SVector(u[1] / a, u[2] / b, u[3] / c)
    y = SVector(positn[1] / a, positn[2] / b, positn[3] / c)
    # In the scaled space the ellipsoid is the unit sphere; p is the point of the
    # line that is nearest to the center.
    p = _m_perp(y, x, false)
    yproj = y - p
    ymag = _m_norm(y)
    pmag = _m_norm(p)
    ux = _m_hat(x)
    none = zero(p)
    sign = 1.0
    if primal(ymag) > 1.0
        primal(pmag) > 1.0 && return false, none
        primal(_m_dot(yproj, x)) > 0.0 && return false, none
        primal(pmag) == 1.0 && return true, SVector(p[1] * a, p[2] * b, p[3] * c)
        sign = -1.0
    elseif primal(ymag) == 1.0
        return true, convert(typeof(none), positn)  # `vequ_`: keeps the sign of a zero
    end
    t = 1.0 - pmag * pmag
    # `sqrt(max(0, t))` of f2c, which keeps a NaN
    scale = primal(t) <= 0.0 ? zero(t) : sqrt(t)
    q = 1.0 * p + (sign * scale) * ux
    return true, SVector(q[1] * a, q[2] * b, q[3] * c)
end

"`edpnt_` after its checks of the axes and of a zero `v`: `v` scaled to the ellipsoid."
@inline function _m_edpnt(v::SVector{3}, a, b, c)
    x = v[1] / a
    y = v[2] / b
    z = v[3] / c
    level = x * x + y * y + z * z
    primal(level) <= 0.0 && throw(
        SpiceError(
            :pointtoosmall,
            "the input point is too close to the origin to be scaled to the ellipsoid"
        )
    )
    sq = sqrt(level)
    return SVector(v[1] / sq, v[2] / sq, v[3] / sq)
end

"""
Nearest point of the line through `lp` along a nonzero `ld` to `p`, and its distance;
`recip` true projects as `nplnpt_c`, false as the f2c `nplnpt_`.
"""
@inline function _m_nplnpt(lp::SVector{3}, ld::SVector{3}, p::SVector{3}, recip::Bool)
    pnear = _m_proj(p - lp, ld, recip) + lp
    return pnear, _m_norm(pnear - p)
end

"`npsgpt`: the point of the segment from `e1` to `e2` that is nearest to `p`, and its distance."
@inline function _m_npsgpt(e1::SVector{3}, e2::SVector{3}, p::SVector{3})
    seg = e2 - e1
    _m_iszero(seg) && return e1, _m_norm(e1 - p)
    # `npsgpt_` calls the Fortran `nplnpt_`, whose projection is `vproj_`.
    lnear, dist = _m_nplnpt(e1, seg, p, false)
    offdot = _m_dot(lnear - e1, seg)
    primal(offdot) < 0.0 && return e1, _m_norm(e1 - p)
    primal(offdot) > primal(_m_dot(seg, seg)) && return e2, _m_norm(e2 - p)
    return lnear, dist
end


# --- planes as (unit normal, constant) ------------------------------------------------

"The plane `(normal, constant)` with the signs of both changed if `constant < 0`."
@inline _m_nvc(normal::SVector{3}, constant) =
    primal(constant) < 0.0 ? (-normal, -constant) : (normal, constant)

"`nvc2pl_` as a tuple `(normal, constant)`; throws `:zerovector` for a zero `normal`."
@inline function _m_nvc2pl(normal::SVector{3}, konst, c::Bool = false)
    u, mag = _m_unorm(normal, c)
    primal(mag) == 0.0 && throw(SpiceError(:zerovector, "the normal of a plane must not be zero"))
    return _m_nvc(u, konst / mag)
end

"`nvp2pl_` as a tuple `(normal, constant)`, without its check: a zero `normal` gives `(0, 0)`."
@inline function _m_nvp2pl(normal::SVector{3}, point::SVector{3})
    u = _m_hat(normal)
    # The zero (which gives the number type of `point` to the normal) is subtracted, not
    # added, because `-0.0 + 0.0` is `0.0`: a zero component keeps its sign, as in CSPICE.
    return _m_nvc(u - zero(point), _m_dot(point, u))
end

"""
`(nxpts, xpt)` of `inrypl_` for the ray from `vtx` along `d` and the plane of the unit
normal `normal` and the constant `constant >= 0`.
"""
@inline function _m_inrypl(vtx::SVector{3}, d::SVector{3}, normal::SVector{3}, constant)
    toobig = floatmax(Float64) / 3.0
    vnrm = _m_norm(vtx)
    primal(vnrm) >= toobig && throw(
        SpiceError(
            :vectortoobig,
            "the vertex of the ray is too far from the origin"
        )
    )
    primal(constant) >= toobig && throw(
        SpiceError(
            :vectortoobig,
            "the plane is too far from the origin"
        )
    )
    udir = _m_hat(d)
    _m_iszero(udir) && throw(SpiceError(:zerovector, "the direction of the ray is the zero vector"))
    mscale = _m_max(_m_abs(constant) - zero(vnrm), _m_abs(vnrm) - zero(constant))
    if primal(mscale) != 0.0
        sclvtx = (1.0 / mscale) * vtx
        sclcon = constant / mscale
    else
        sclvtx = vtx - zero(SVector{3, typeof(mscale)})
        sclcon = constant - zero(mscale)
    end
    primal(mscale) > 1.0 && (toobig = toobig / primal(mscale))
    prjdif = sclcon - _m_dot(sclvtx, normal)
    prjdir = _m_dot(udir, normal)
    none = zero(1.0 * sclvtx + prjdif * udir)
    if primal(prjdif) == 0.0
        return (primal(_m_dot(normal, udir)) == 0.0 ? -1 : 1), convert(typeof(none), vtx)
    end
    pd, pf = primal(prjdir), primal(prjdif)
    samesign = (pd > 0.0 && pf > 0.0) || (pd < 0.0 && pf < 0.0)
    (!samesign || abs(pf) >= abs(pd) * toobig) && return 0, none
    scale = _m_abs(prjdif) / _m_abs(prjdir)
    return 1, mscale * (1.0 * sclvtx + scale * udir)
end

# --- Integer conversions of C ---

"`x` cut toward zero as the C cast `(integer) x` on x86; the smallest 32-bit integer for NaN or out of range."
@inline _cint(x::Float64)::Int =
    (x > -2147483649.0 && x < 2147483648.0) ? Int(trunc(Int32, x)) : Int(typemin(Int32))

"`n` reduced to the range of a 32-bit integer, as the integer arithmetic of the C code."
@inline _wrap32(n::Int)::Int = Int(n % Int32)

"Integer nearest to `x`, a tie away from zero, as f2c `i_dnnt`."
@inline _nint(x::Float64)::Int = _cint(x >= 0.0 ? floor(x + 0.5) : -floor(0.5 - x))

"`x` rounded to a whole number, a tie away from zero, as f2c `d_nint`."
@inline _dnint(x::Float64)::Float64 = x >= 0.0 ? floor(x + 0.5) : -floor(0.5 - x)

# The `min` and `max` macros of f2c, `a <= b ? a : b` and `a >= b ? a : b`, as
# selections without branches. Unlike `Base.min`, they do not propagate a NaN and keep
# the first of two equal zeros. Ported code uses them where CSPICE uses the macros.
@inline _f2c_min(a::Float64, b::Float64) = ifelse(a <= b, a, b)
@inline _f2c_max(a::Float64, b::Float64) = ifelse(a >= b, a, b)

# --- Euler angles and orthonormal columns ---

@noinline _m_badaxes(a, b, c) =
    throw(SpiceError(:badaxisnumbers, "axis numbers are $a, $b, $c; each must be 1, 2 or 3"))

"Throw `:badaxisnumbers` unless each of the axes `a`, `b`, `c` is 1, 2 or 3."
@inline function _m_checkaxes(a::Integer, b::Integer, c::Integer)
    (1 <= a <= 3 && 1 <= b <= 3 && 1 <= c <= 3) || _m_badaxes(a, b, c)
    return nothing
end

"`[angle3]_axis3 * [angle2]_axis2 * [angle1]_axis1` as `eul2m_`, with its axis check."
@inline function _m_eul2m(angle3, angle2, angle1, axis3::Integer, axis2::Integer, axis1::Integer)
    _m_checkaxes(axis3, axis2, axis1)
    return _m_eul2m_unchecked(angle3, angle2, angle1, axis3, axis2, axis1)
end

"`m` with orthonormal columns as `sharpr_`: column 1 scaled, column 3 the unit cross product of columns 1 and 2, column 2 that of columns 3 and 1."
@inline function _m_sharpr(m::SMatrix{3, 3})
    c1 = _m_hat(_m_col(m, 1))
    c3 = _m_ucrss(c1, _m_col(m, 2))
    c2 = _m_ucrss(c3, c1)
    return _m_cols(c1, c2, c3)
end

"The upper left and lower left 3 by 3 blocks of a state transformation: the rotation and its derivative."
@inline function _m_blocks(x::SMatrix{6, 6})
    r = SMatrix{3, 3}(ntuple(k -> x[(k - 1) % 3 + 1, (k - 1) ÷ 3 + 1], Val(9))...)
    d = SMatrix{3, 3}(ntuple(k -> x[(k - 1) % 3 + 4, (k - 1) ÷ 3 + 1], Val(9))...)
    return r, d
end

"""
    _m_rsqrt(x)

`x^(-0.5)`, rounded once for a `Float64`: `1 / sqrt(x)` with one correction by `fma`.
`pow_dd(x, -0.5)` of CSPICE calls the `pow` of the C library, which glibc rounds
correctly in all but rare cases; `1 / sqrt(x)` rounds twice and `x^(-0.5)` of Julia is
not always correctly rounded.
"""
@inline function _m_rsqrt(x::Float64)
    (isfinite(x) && x > 0.0) || return 1.0 / sqrt(x)
    k = exponent(x) >> 1
    m = ldexp(x, -2k)                         # x = m 4^k with m in [1, 4)
    r = 1.0 / sqrt(m)
    h = r * r
    e = fma(-m, h, 1.0) - m * fma(r, r, -h)   # 1 - m r^2, without the rounding of r^2
    return ldexp(fma(0.5 * r, e, r), -k)
end
@inline _m_rsqrt(x::Real) = x^(-0.5)

# `ednmpt_`.
function _m_ednmpt(a, b, c, n::SVector{3})
    _m_axes_ok(a, b, c) || _m_badaxis(a, b, c)
    scale = _m_max(_m_max(a, b), c)
    sa = a / scale
    sb = b / scale
    sc = c / scale
    _m_axes_ok(sa, sb, sc) || throw(
        SpiceError(
            :axisunderflow,
            "a scaled semi-axis length is not positive"
        )
    )
    _m_iszero(n) && throw(SpiceError(:zerovector, "the input normal vector is the zero vector"))
    na2 = n[1] * sa * sa
    nb2 = n[2] * sb * sb
    nc2 = n[3] * sc * sc
    arg = na2 * n[1] + nb2 * n[2] + nc2 * n[3]
    primal(arg) > 0.0 || throw(
        SpiceError(
            :degeneratecase,
            "the reciprocal of the square of the scale factor is not positive"
        )
    )
    lambda = _m_rsqrt(arg) * scale
    return SVector(lambda * na2, lambda * nb2, lambda * nc2)
end

# --- units of `convrt_` -----------------------------------------------------------------

"Unit names of `convrt_`, the factor to the base unit of the class, and the class."
const _M_UNITS = (
    ("RADIANS", 180.0 / Float64(pi), :angle), ("DEGREES", 1.0, :angle),
    ("ARCMINUTES", 0.016666666666666666, :angle), ("ARCSECONDS", 2.7777777777777778e-4, :angle),
    ("HOURANGLE", 15.0, :angle), ("MINUTEANGLE", 0.25, :angle),
    ("SECONDANGLE", 0.0041666666666666666, :angle),
    ("METERS", 1.0, :distance), ("KM", 1.0e3, :distance), ("CM", 0.01, :distance),
    ("MM", 0.001, :distance), ("LIGHTSECS", 299792458.0, :distance),
    ("AU", 149597870613.68887, :distance), ("M", 1.0, :distance),
    ("KILOMETERS", 1.0e3, :distance), ("CENTIMETERS", 0.01, :distance),
    ("MILLIMETERS", 0.001, :distance), ("FEET", 0.3048, :distance), ("INCHES", 0.0254, :distance),
    ("STATUTE_MILES", 1609.344, :distance), ("NAUTICAL_MILES", 1852.0, :distance),
    ("YARDS", 0.9144, :distance), ("LIGHTYEARS", 9460730472580800.0, :distance),
    ("PARSECS", 30856775797231604.0, :distance),
    ("SECONDS", 1.0, :time), ("MINUTES", 60.0, :time), ("HOURS", 3600.0, :time),
    ("DAYS", 86400.0, :time), ("JULIAN_YEARS", 31557600.0, :time),
    ("TROPICAL_YEARS", 31556925.976319999, :time), ("YEARS", 31557600.0, :time),
)

"Index in `_M_UNITS` of the unit `name` (ASCII case and trailing blanks ignored); 0 if unknown."
function _m_unit(name::AbstractString)
    s = _ucase(rstrip(name, ' '))
    return something(findfirst(u -> u[1] == s, _M_UNITS), 0)
end

# --- Shell sort of SPICELIB -------------------------------------------------------------

@noinline _throw_sort_bounds(n::Int, len::Int) =
    throw(ArgumentError(string("_shellsort!: cannot sort ", n, " of ", len, " items")))

"""
    _shellsort!(ord, n, le) -> ord

Sort `ord[1:n]` in place by the Shell sort of SPICELIB (`orderd`, `zzekjsrt`): `le(a, b)`
tells that item `a` can stay before item `b`. The comparisons and swaps are those of
CSPICE, so the result is the same also where the sort is not stable.
"""
@inline function _shellsort!(ord, n::Int, le::F) where {F}
    # not `checkbounds`, whose error captures `ord` and allocates on Julia 1.10
    (firstindex(ord) == 1 && 0 <= n <= length(ord)) || _throw_sort_bounds(n, length(ord))
    gap = n ÷ 2
    while gap > 0
        for i in (gap + 1):n
            j = i - gap
            while j > 0   # invariant: ord[j + gap:gap:i] is sorted
                jg = j + gap
                oj = @inbounds ord[j]
                ojg = @inbounds ord[jg]
                if le(oj, ojg)
                    j = 0
                else
                    @inbounds ord[j] = ojg
                    @inbounds ord[jg] = oj
                end
                j -= gap
            end
        end
        gap ÷= 2
    end
    return ord
end
