# Rotation calls of CSPICE: Euler angles, axis and angle, quaternions, angular velocity
# and state transformations.
#
# A matrix argument or result has the mathematical index order (`m[i, j]` is row `i`,
# column `j`), which is the order of the CSPICE C interface. The f2c sources index a
# matrix by one number in column-major order; a comment gives that index where the
# branch logic of CSPICE reads single elements.

"`acos` that returns NaN outside [-1, 1], as the C library does."
@inline _m_acos(x::Real) = abs(primal(x)) > 1.0 ? x * NaN : acos(x)

"`asin` that returns NaN outside [-1, 1], as the C library does."
@inline _m_asin(x::Real) = abs(primal(x)) > 1.0 ? x * NaN : asin(x)

@inline _m_next(a::Integer) = Int(a) % 3 + 1

"The factor `delta(a, b)` of `m2eul_` and `xf2eul_`: 1 if `b` follows `a` in the cycle, else -1."
@inline _m_delta(a::Integer, b::Integer) = b == _m_next(a) ? 1.0 : -1.0

"""
    eul2m(angle3, angle2, angle1, axis3, axis2, axis1) -> SMatrix{3,3}

Return the rotation matrix `[angle3]_axis3 * [angle2]_axis2 * [angle1]_axis1` of three
Euler angles in radians, as
`eul2m_c` of CSPICE.

`[angle]_axis` is `rotate(angle, axis)`, about the axis 1, 2 or 3 (x, y, z). The factor
of `angle1` is applied first to the components of a vector. `axis2` can be equal to
`axis3` or to `axis1`; [`m2eul`](@ref) does not accept such axes.

Throws `SpiceError(:badaxisnumbers)` if an axis is not 1, 2 or 3.

# Examples
```jldoctest
julia> r = eul2m(0.1, 0.2, 0.3, 3, 1, 3);

julia> r ≈ rotate(0.1, 3) * rotate(0.2, 1) * rotate(0.3, 3)
true

julia> round.(m2eul(r, 3, 1, 3); digits=12)
(0.1, 0.2, 0.3)
```

See also [`m2eul`](@ref), [`eul2xf`](@ref), [`rotate`](@ref).

# References

- [NAIF documentation of `eul2m_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/eul2m_c.html)
"""
function eul2m(
        angle3::Real, angle2::Real, angle1::Real, axis3::Integer, axis2::Integer,
        axis1::Integer
    )
    a3, a2, a1 = promote(_m_f(angle3), _m_f(angle2), _m_f(angle1))
    return _m_eul2m(a3, a2, a1, axis3, axis2, axis1)
end

"Axis change of `m2eul_`: column `j` has the value `sj` in row `rj` and zeros elsewhere."
@inline function _m_change(r1::Int, s1::Float64, r2::Int, s2::Float64, r3::Int, s3::Float64)
    return SMatrix{3, 3, Float64, 9}(
        ntuple(Val(9)) do k
            i, j = _m_rowcol(k)
            j == 1 ? (i == r1 ? s1 : 0.0) : j == 2 ? (i == r2 ? s2 : 0.0) : (i == r3 ? s3 : 0.0)
        end...
    )
end

@inline _m_p0(x) = primal(x) == 0.0

@inline function _m_m2eul(r::SMatrix{3, 3}, axis3::Integer, axis2::Integer, axis1::Integer)
    _m_checkaxes(axis3, axis2, axis1)
    (axis3 == axis2 || axis1 == axis2) && throw(
        SpiceError(
            :badaxisnumbers,
            "the middle axis matches a neighbor: $axis3 $axis2 $axis1"
        )
    )
    _m_checkrot(r)
    t0 = _m_cols(_m_hat(_m_col(r, 1)), _m_hat(_m_col(r, 2)), _m_hat(_m_col(r, 3)))
    sign = _m_delta(axis3, axis2)
    if axis3 == axis1
        # a-b-a sequence: the factorization of a 3-1-3 rotation after the axis change
        c = 6 - Int(axis3) - Int(axis2)
        change = _m_change(Int(axis2), 1.0, c, sign, Int(axis3), 1.0)
        t = _m_mtxm(change, _m_mxm(t0, change))
        # f2c elements 6, 7 are (1,3), (2,3); 2, 5 are (3,1), (3,2); 8 is (3,3)
        degen = (_m_p0(t[1, 3]) && _m_p0(t[2, 3])) || (_m_p0(t[3, 1]) && _m_p0(t[3, 2])) ||
            abs(primal(t[3, 3])) == 1.0
        angle2 = _m_acos(t[3, 3])
        if degen
            return zero(angle2), angle2, atan(t[1, 2], t[1, 1]) - zero(angle2)
        end
        return atan(t[1, 3], t[2, 3]) - zero(angle2), angle2, atan(t[3, 1], -t[3, 2]) - zero(angle2)
    end
    # a-b-c sequence: the factorization of a 1-2-3 rotation after the axis change
    change = _m_change(Int(axis3), 1.0, Int(axis2), 1.0, Int(axis1), sign)
    t = _m_mtxm(change, _m_mxm(t0, change))
    # f2c elements 0, 3 are (1,1), (1,2); 7, 8 are (2,3), (3,3); 6 is (1,3)
    degen = (_m_p0(t[1, 1]) && _m_p0(t[1, 2])) || (_m_p0(t[2, 3]) && _m_p0(t[3, 3])) ||
        abs(primal(t[1, 3])) == 1.0
    angle2 = _m_asin(-t[1, 3])
    if degen
        return zero(angle2), angle2, sign * atan(-t[2, 1], t[2, 2]) - zero(angle2)
    end
    return atan(t[2, 3], t[3, 3]) - zero(angle2), angle2, sign * atan(t[1, 2], t[1, 1]) - zero(angle2)
end

"""
    m2eul(r, axis3, axis2, axis1) -> (angle3, angle2, angle1)

Return the Euler angles in radians that factor the rotation matrix `r` as
`[angle3]_axis3 * [angle2]_axis2 * [angle1]_axis1`, as
`m2eul_c` of CSPICE.

`angle3` and `angle1` are in (-pi, pi]. `angle2` is in [0, pi] if `axis3 == axis1` and
in [-pi/2, pi/2] otherwise. If `angle2` is at an end of its range, the factors are not
unique: `angle3` is then 0 and `angle1` holds the full rotation. The columns of `r` are
scaled to unit length before the angles are found.

Throws:
- `SpiceError(:badaxisnumbers)` if an axis is not 1, 2 or 3, or if `axis2` is equal to
  `axis3` or to `axis1`.
- `SpiceError(:notarotation)` if `isrot(r, 0.1, 0.1)` is false.
- `SpiceError(:badarg)` if `r` is not 3 by 3.

# Examples
The degenerate case, where `angle2` is 0:
```jldoctest
julia> round.(m2eul(rotate(0.3, 3), 3, 1, 3); digits=12)
(0.0, 0.0, 0.3)
```

See also [`eul2m`](@ref), which has an example, and [`xf2eul`](@ref).

# References

- [NAIF documentation of `m2eul_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/m2eul_c.html)
"""
m2eul(r::AbstractMatrix, axis3::Integer, axis2::Integer, axis1::Integer) =
    _m_m2eul(_m_m3(r), axis3, axis2, axis1)

"""
    eul2xf(eulang, axisa, axisb, axisc) -> SMatrix{6,6}

Return the 6 by 6 state transformation of three Euler angles and their rates, as
`eul2xf_c` of CSPICE.

`eulang[1:3]` and `axisa`, `axisb`, `axisc` are `angle3`, `angle2`, `angle1` and
`axis3`, `axis2`, `axis1` of [`eul2m`](@ref). `eulang[4:6]` are their rates in radians
per unit of time. `axisb` can be equal to `axisa` or to `axisc`, as in CSPICE: the two
angles add.

The upper left and lower right 3 by 3 blocks of the result are the matrix
`eul2m(eulang[1], eulang[2], eulang[3], axisa, axisb, axisc)`. The lower left block is
its derivative with respect to that time. The upper right block is zero.

Throws `SpiceError(:badaxisnumbers)` if an axis is not 1, 2 or 3, and
`SpiceError(:badarg)` if `eulang` does not have 6 elements.

# Examples
```jldoctest
julia> x = eul2xf([0.1, 0.2, 0.3, 0.01, 0.02, 0.03], 3, 1, 3);

julia> angles, isunique = xf2eul(x, 3, 1, 3);

julia> isunique
true

julia> angles ≈ [0.1, 0.2, 0.3, 0.01, 0.02, 0.03]
true
```

See also [`xf2eul`](@ref), [`eul2m`](@ref), [`rav2xf`](@ref).

# References

- [NAIF documentation of `eul2xf_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/eul2xf_c.html)
"""
function eul2xf(eulang::AbstractVector, axisa::Integer, axisb::Integer, axisc::Integer)
    e = _m_v6(eulang)
    _m_checkaxes(axisa, axisb, axisc)
    a1, a2, a3, d1, d2, d3 = e
    locaxb = Int(axisb)
    if axisb == axisa || axisb == axisc
        if axisb == axisa
            a1 += a2
            d1 += d2
        else
            a3 += a2
            d3 += d2
        end
        a2 = zero(a2)
        d2 = zero(d2)
        locaxb = axisc == _m_next(axisa) ? _m_next(axisc) : _m_next(axisa)
    end
    r = _m_eul2m(a1, a2, a3, axisa, locaxb, axisc)
    a = Int(axisa)
    b = locaxb
    l = 6 - a - b
    d = _m_delta(a, b)
    sa, ca = _m_sincos(a1)
    s2, c2 = _m_sincos(a2)
    u, v = axisa == axisc ? (c2, d * s2) : (-d * s2, c2)
    # domega = solutn * rates, with the matrix `solutn` of `eul2xf_` and every product of
    # `mxv_`: a zero element times an infinite rate is NaN, as in CSPICE.
    w1 = -d * d1 + 0.0 * d2 + (-d * u) * d3
    w2 = 0.0 * d1 + (-d * ca) * d2 + (-sa * v) * d3
    w3 = 0.0 * d1 + sa * d2 + (-d * ca * v) * d3
    z = zero(w1)
    drdtrt = SMatrix{3, 3}(
        ntuple(Val(9)) do k
            i, j = _m_rowcol(k)
            (i == l && j == b) ? w1 : (i == b && j == l) ? -w1 :
                (i == a && j == l) ? w2 : (i == l && j == a) ? -w2 :
                (i == b && j == a) ? w3 : (i == a && j == b) ? -w3 : z
        end...
    )
    return _m_xform(r, _m_mxm(drdtrt, r))
end

"""
    xf2eul(xform, axisa, axisb, axisc) -> (eulang::SVector{6}, unique::Bool)

Return the Euler angles and their rates of the 6 by 6 state transformation `xform`, and
a flag that tells if they are unique, as
`xf2eul_c` of CSPICE.

`eulang` has the layout of [`eul2xf`](@ref): three angles in radians, then their rates.
`unique` is `false` in the degenerate case of [`m2eul`](@ref); `eulang[1]` (`angle3`)
and its rate `eulang[4]` are then 0.

Throws as [`m2eul`](@ref) for the upper left 3 by 3 block, and `SpiceError(:badarg)` if
`xform` is not 6 by 6.

See also [`eul2xf`](@ref), which has an example, and [`xf2rav`](@ref).

# References

- [NAIF documentation of `xf2eul_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/xf2eul_c.html)
"""
function xf2eul(xform::AbstractMatrix, axisa::Integer, axisb::Integer, axisc::Integer)
    r, drdt = _m_blocks(_m_m6(xform))
    e1, e2, e3 = _m_m2eul(r, axisa, axisb, axisc)
    a = Int(axisa)
    b = Int(axisb)
    l = 6 - a - b
    d = _m_delta(a, b)
    drdtrt = _m_mxmt(drdt, r)
    o1 = d * drdtrt[l, b]
    o2 = d * drdtrt[a, l]
    o3 = d * drdtrt[b, a]
    sa, ca = _m_sincos(e1)
    s2, c2 = _m_sincos(e2)
    u, v = axisa == axisc ? (c2, d * s2) : (-d * s2, c2)
    abs(primal(u)) == 1.0 && (v = zero(v))
    if primal(v) == 0.0
        r5 = abs(primal(ca)) > abs(primal(sa)) ? -o2 / ca : d * o3 / sa
        return SVector(e1 - zero(o1), e2 - zero(o1), e3 - zero(o1), zero(o1), r5, -u * o1), false
    end
    r4 = -o1 + (u * d * sa / v) * o2 + (u * ca / v) * o3
    r5 = -ca * o2 + (d * sa) * o3
    r6 = (-d * sa / v) * o2 + (-ca / v) * o3
    return SVector(e1 - zero(r4), e2 - zero(r4), e3 - zero(r4), r4, r5, r6), true
end

"""
    axisar(axis, angle) -> SMatrix{3,3}

Return the matrix that rotates vectors by `angle` radians about the vector `axis`, as
`axisar_c` of CSPICE.

The rotation follows the right-hand rule. `axis` need not have unit length; a zero
`axis` gives the identity. The result is the transpose of the coordinate system
rotation that [`rotate`](@ref) gives for the same axis and angle.

Throws `SpiceError(:badarg)` if `axis` does not have 3 elements.

# Examples
```jldoctest
julia> r = axisar([0, 0, 1], pi / 2);

julia> r * [1, 0, 0] ≈ [0, 1, 0]
true

julia> r ≈ rotate(pi / 2, 3)'
true

julia> axis, angle = raxisa(r);

julia> axis == [0, 0, 1] && angle ≈ pi / 2
true
```

See also [`raxisa`](@ref), [`vrotv`](@ref), [`rotate`](@ref).

# References

- [NAIF documentation of `axisar_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/axisar_c.html)
"""
axisar(axis::AbstractVector, angle::Real) = _m_axisar(_m_v3(axis), _m_f(angle))

"""
    m2q(r) -> SVector{4}

Return the unit quaternion of the rotation matrix `r`, in the SPICE convention, as
`m2q_c` of CSPICE.

In the SPICE convention the scalar part is first: the matrix that rotates vectors by
the angle `θ` about the unit vector `u` (`axisar(u, θ)`) has the quaternion
`(cos(θ/2), sin(θ/2) * u)`. The result has unit norm and a scalar part that is not
negative. `q2m(m2q(r))` is `r` to rounding.

Throws `SpiceError(:notarotation)` if `isrot(r, 0.1, 0.1)` is false, and
`SpiceError(:badarg)` if `r` is not 3 by 3.

# Examples
```jldoctest
julia> q = m2q(axisar([0, 0, 1], pi / 2));

julia> q ≈ [cos(pi / 4), 0, 0, sin(pi / 4)]
true

julia> q2m(q) ≈ axisar([0, 0, 1], pi / 2)
true
```

See also [`q2m`](@ref), [`qxq`](@ref), [`raxisa`](@ref).

# References

- [NAIF documentation of `m2q_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/m2q_c.html)
"""
m2q(r::AbstractMatrix) = _m_m2q(_m_m3(r))

"""
    q2m(q) -> SMatrix{3,3}

Return the rotation matrix of the quaternion `q` in the SPICE convention (scalar part
first, see [`m2q`](@ref)), as
`q2m_c` of CSPICE.

A quaternion that does not have unit length is scaled to it, as in CSPICE. The zero
quaternion gives the identity.

Throws `SpiceError(:badarg)` if `q` does not have 4 elements.

See also [`m2q`](@ref), which has an example.

# References

- [NAIF documentation of `q2m_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/q2m_c.html)
"""
function q2m(q::AbstractVector)
    v = _m_v4(q)
    return _m_q2m(v[1], v[2], v[3], v[4], false)
end

@inline function _m_qxq(q1::SVector{4}, q2::SVector{4})
    a = SVector(q1[2], q1[3], q1[4])
    b = SVector(q2[2], q2[3], q2[4])
    v = q1[1] * b + q2[1] * a + 1.0 * _m_cross(a, b)
    return SVector(q1[1] * q2[1] - _m_dot(a, b), v[1], v[2], v[3])
end

"""
    qxq(q1, q2) -> SVector{4}

Return the product `q1 * q2` of two quaternions in the SPICE convention (scalar part
first), as
`qxq_c` of CSPICE.

For unit quaternions `q2m(qxq(q1, q2))` is `q2m(q1) * q2m(q2)` to rounding.

Throws `SpiceError(:badarg)` if an argument does not have 4 elements.

# Examples
With the quaternion units `i` and `j`, the product is `k`:
```jldoctest
julia> qxq([0, 1, 0, 0], [0, 0, 1, 0]) == [0, 0, 0, 1]
true
```

See also [`m2q`](@ref), [`q2m`](@ref), [`qdq2av`](@ref).

# References

- [NAIF documentation of `qxq_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/qxq_c.html)
"""
qxq(q1::AbstractVector, q2::AbstractVector) = _m_qxq(_m_v4(q1), _m_v4(q2))

"""
    qdq2av(q, dq) -> SVector{3}

Return the angular velocity of a frame from its quaternion `q` and the time derivative
`dq`, as
`qdq2av_c` of CSPICE.

`q` has the SPICE convention (scalar part first) and is scaled to unit length.
`q2m(q)` transforms the components of a vector from a base frame to the frame; for
`q = (cos(θ/2), sin(θ/2) * u)` the frame is the base frame rotated by `-θ` about `u`.
The result is the angular velocity of the frame relative to the base frame, in the base
frame, as [`xf2rav`](@ref) gives it. The unit is radians per unit of the time of `dq`.

Throws `SpiceError(:badarg)` if an argument does not have 4 elements.

See also [`qxq`](@ref), [`xf2rav`](@ref).

# References

- [NAIF documentation of `qdq2av_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/qdq2av_c.html)
"""
function qdq2av(q::AbstractVector, dq::AbstractVector)
    qq = _m_v4(q)
    qhat = unormg(qq)[1]
    qstar = SVector(qhat[1], -qhat[2], -qhat[3], -qhat[4])
    t = _m_qxq(qstar, _m_v4(dq))
    return SVector(-2.0 * t[2], -2.0 * t[3], -2.0 * t[4])
end

"""
    rav2xf(rot, av) -> SMatrix{6,6}

Return the 6 by 6 state transformation of the rotation matrix `rot` and the angular
velocity `av`, as
`rav2xf_c` of CSPICE.

`rot` transforms the components of a vector from frame 1 to frame 2. `av` is the
angular velocity of frame 2 relative to frame 1, in frame 1, in radians per unit of
time. The upper left and lower right 3 by 3 blocks of the result are `rot`. The lower
left block is the derivative of `rot` with respect to that time. The upper right block
is zero.

Throws `SpiceError(:badarg)` if `rot` is not 3 by 3 or `av` does not have 3 elements.

# Examples
```jldoctest
julia> x = rav2xf(rotate(0.3, 3), [0, 0, 1]);

julia> rot, av = xf2rav(x);

julia> rot == rotate(0.3, 3) && av ≈ [0, 0, 1]
true
```

See also [`xf2rav`](@ref), [`eul2xf`](@ref).

# References

- [NAIF documentation of `rav2xf_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/rav2xf_c.html)
"""
function rav2xf(rot::AbstractMatrix, av::AbstractVector)
    r = _m_m3(rot)
    w = _m_v3(av)
    z = zero(w[1])
    omegat = SMatrix{3, 3}(z, -w[3], w[2], w[3], z, -w[1], -w[2], w[1], z)
    return _m_xform(r, _m_mxm(r, omegat))
end

"""
    xf2rav(xform) -> (rot::SMatrix{3,3}, av::SVector{3})

Return the rotation matrix and the angular velocity of the 6 by 6 state transformation
`xform`, as
`xf2rav_c` of CSPICE.

`rot` is the upper left 3 by 3 block. `av` has the meaning and the unit that
[`rav2xf`](@ref) states. `rav2xf(xf2rav(xform)...)` is `xform` to rounding if that block
is a rotation.

Throws `SpiceError(:badarg)` if `xform` is not 6 by 6.

See also [`rav2xf`](@ref), which has an example, and [`xf2eul`](@ref).

# References

- [NAIF documentation of `xf2rav_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/xf2rav_c.html)
"""
function xf2rav(xform::AbstractMatrix)
    r, drdt = _m_blocks(_m_m6(xform))
    omega = _m_mtxm(drdt, r)
    return r, SVector(omega[3, 2], omega[1, 3], omega[2, 1])
end

"""
    raxisa(matrix) -> (axis::SVector{3}, angle)

Return the unit axis and the angle in radians, in [0, pi], of the rotation `matrix`, as
`raxisa_c` of CSPICE.

The matrix rotates vectors by `angle` about `axis`: `axisar(axis, angle)` is `matrix`
to rounding. The identity gives the axis (0, 0, 1) and the angle 0.

Throws `SpiceError(:notarotation)` if `isrot(matrix, 0.1, 0.1)` is false, and
`SpiceError(:badarg)` if `matrix` is not 3 by 3.

See also [`axisar`](@ref), which has an example, and [`m2q`](@ref).

# References

- [NAIF documentation of `raxisa_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/raxisa_c.html)
"""
raxisa(matrix::AbstractMatrix) = _m_raxisa_q(_m_m2q(_m_m3(matrix)))

"""
    sharpr(rot) -> SMatrix{3,3}

Return the 3 by 3 matrix `rot` with its columns made orthonormal, as
`sharpr` of SPICELIB.

Column 1 is scaled to unit length. Column 3 is the unit cross product of columns 1 and
2, and column 2 is the unit cross product of columns 3 and 1.

Throws `SpiceError(:badarg)` if `rot` is not 3 by 3.

See also [`isrot`](@ref).

# References

- [NAIF documentation of `sharpr`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/FORTRAN/spicelib/sharpr.html)
"""
sharpr(rot::AbstractMatrix) = _m_sharpr(_m_m3(rot))
