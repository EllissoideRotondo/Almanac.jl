# Frame interface: rotation matrices between reference frames, at one epoch or at two
# epochs, and their derivatives.

"""
    pxform([ctx,] from, to, et) -> SMatrix{3,3}

Return the matrix that rotates a position vector from frame `from` to frame `to` at
`et`, as
`pxform_c`.

For the matrix `R`, `R * v` gives in `to` the components of a vector `v` given in
`from`. `from` and `to` are frame names or frame IDs. `et` is in seconds past J2000
TDB. All frame classes of CSPICE are supported. Two inertial frames need no kernel. With ForwardDiff loaded, `et` can be a dual number.

Throws `SpiceError`:
- `:emptystring` if a frame name is an empty string;
- `:unknownframe` if a frame name is not known;
- `:badarg` if `et` is not finite (CSPICE does not check this);
- `:framedatanotfound` if the definition or the constants of a frame are not loaded
  (the `BODY<id>_PM` variables of a PCK frame);
- the error kinds of [`tkfram`](@ref) for a fixed-offset frame whose definition is
  incomplete or not valid;
- `:noframeconnect` if a CK frame has no pointing or no clock kernel at `et`, or a
  switch frame has no base there;
- `:valueoutofrange` if `et` is outside the range of the clock of a CK frame.

# Examples
```jldoctest
julia> R = pxform("J2000", "ECLIPJ2000", 0.0);

julia> round.(R; digits=6)
3×3 StaticArraysCore.SMatrix{3, 3, Float64, 9} with indices SOneTo(3)×SOneTo(3):
 1.0   0.0       0.0
 0.0   0.917482  0.397777
 0.0  -0.397777  0.917482
```

With a planetary constants kernel loaded:

```julia
furnsh("pck00011.tpc")
et = 0.0                                # seconds past J2000 TDB
r_inertial = [7000.0, 0.0, 0.0]         # km, in J2000
R = pxform("J2000", "IAU_EARTH", et)
r_fixed = R * r_inertial
```

See also [`sxform`](@ref), [`pxder`](@ref).

# References

- [NAIF documentation of `pxform_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/pxform_c.html)
"""
function pxform(ks::KernelSet, from::NameOrID, to::NameOrID, et::Real)
    _chkfstr("pxform", "string `from`", from)       # CHKFSTR of pxform_c
    _chkfstr("pxform", "string `to`", to)
    return frame_rotation(ks, frame_id(ks, from), frame_id(ks, to), check_epoch(et))
end
pxform(ctx::SpiceContext, from::NameOrID, to::NameOrID, et::Real) =
    pxform(KernelSet(ctx), from, to, et)
pxform(from::NameOrID, to::NameOrID, et::Real) = pxform(default_context(), from, to, et)

"""
    pxfrm2([ctx,] from, to, etfrom, etto) -> SMatrix{3,3}

Return the matrix that rotates a position vector from frame `from` at the epoch
`etfrom` to frame `to` at the epoch `etto`, as
`pxfrm2_c` of CSPICE.

The matrix is the product of the rotation from `from` to J2000 at `etfrom` and the
rotation from J2000 to `to` at `etto`. The arguments and the errors are those of [`pxform`](@ref); with
`etfrom == etto` the result is the matrix of `pxform` to rounding.

# Examples
```jldoctest
julia> R = pxfrm2(SpiceContext(), "J2000", "ECLIPJ2000", 0.0, 1.0e9);

julia> R == pxform(SpiceContext(), "J2000", "ECLIPJ2000", 0.0)    # inertial frames
true
```

See also [`pxform`](@ref), [`spkcpt`](@ref).

# References

- [NAIF documentation of `pxfrm2_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/pxfrm2_c.html)
"""
function pxfrm2(ks::KernelSet, from::NameOrID, to::NameOrID, etfrom::Real, etto::Real)
    _chkfstr("pxfrm2", "string `from`", from)       # CHKFSTR of pxfrm2_c
    _chkfstr("pxfrm2", "string `to`", to)
    fcode = frame_id(ks, from)
    tcode = frame_id(ks, to)
    jf = frame_rotation(ks, fcode, Int32(1), check_epoch(etfrom))
    tj = frame_rotation(ks, Int32(1), tcode, check_epoch(etto))
    return _m_mxm(tj, jf)
end
pxfrm2(ctx::SpiceContext, from::NameOrID, to::NameOrID, etfrom::Real, etto::Real) =
    pxfrm2(KernelSet(ctx), from, to, etfrom, etto)
pxfrm2(from::NameOrID, to::NameOrID, etfrom::Real, etto::Real) =
    pxfrm2(default_context(), from, to, etfrom, etto)

"""
    pxder([ctx,] from, to, et, Val(N)) -> NTuple{N+1,SMatrix{3,3}}

Return the rotation matrix from frame `from` to frame `to` at `et` and its time
derivatives to order `N`. This call has no CSPICE counterpart.

Element `k + 1` of the result is the derivative of order `k`, in 1/s^k. The
arguments `from`, `to` and `et` are those of [`pxform`](@ref). Order 0 is the matrix of
`pxform`, and every higher order is the exact derivative of that matrix as a function
of `et`.

Order 1 is the derivative block of [`sxform`](@ref), except where `sxform` follows the
rates of CSPICE. By frame class:

| Frame | `pxder` differentiates | Derivative block of `sxform` |
|:---|:---|:---|
| Inertial, PCK, fixed offset | the rotation | the same |
| CK (class 3) | the interpolation of the CK segment, composed with the clock conversion of `sce2c`; the stored angular velocity is not used | built from the stored angular velocity; only segments that have one are used |
| Dynamic (class 5), mean equator or mean ecliptic and equinox of date | the precession and obliquity series | the same |
| Dynamic, true equator and equinox of date | the precession, nutation and obliquity series, with all terms | the nutation rates of CSPICE, which omit the drift of the coefficients |
| Dynamic, two-vector | each defining vector with its aberration correction, as in [`spkder`](@ref) | velocities of `spkezr`; a central difference for a velocity vector; zero for a constant vector |
| Dynamic, Euler | the polynomials of the angles | the same |
| Dynamic, frozen at its `FREEZE_EPOCH` | a constant: zero relative to the base frame | zero |
| Dynamic, with `ROTATION_STATE = 'INERTIAL'` | the rotation of the frame; the setting is ignored | zero |
| Switch (class 6), which selects a base frame by epoch | the base that `pxform` selects at the epoch | the block of that base |

Throws `SpiceError(:badarg)` if `N` is not an integer `>= 0`, and the errors of
[`pxform`](@ref).

# Examples
```jldoctest
julia> R, dR = pxder("J2000", "ECLIPJ2000", 0.0, Val(1));

julia> iszero(dR)    # two inertial frames
true
```

See also [`spkder`](@ref).
"""
function pxder(ks::KernelSet, from::NameOrID, to::NameOrID, et::Real, ::Val{N}) where {N}
    N isa Int && N >= 0 || throw(SpiceError(:badarg, "pxder: the order must be an integer >= 0"))
    return _exact_frame_jet(ks, frame_id(ks, from), frame_id(ks, to), check_epoch(et), Val(N))
end
pxder(ctx::SpiceContext, from::NameOrID, to::NameOrID, et::Real, v::Val) =
    pxder(KernelSet(ctx), from, to, et, v)
pxder(from::NameOrID, to::NameOrID, et::Real, v::Val) =
    pxder(default_context(), from, to, et, v)

"""
    sxform([ctx,] from, to, et) -> SMatrix{6,6}

Return the matrix that transforms a state (position, velocity) from frame `from` to
frame `to` at `et`, as
`sxform_c`.

The matrix is `[R 0; dR R]`: `R` is the rotation of [`pxform`](@ref) and `dR` is its
time derivative in 1/s. `from` and `to` are frame names or frame IDs; `et` is in
seconds past J2000 TDB.

`dR` is the rate that CSPICE gives. For a CK frame it comes from the angular velocity
of the CK segment, and only segments with angular velocity are used. For CK frames,
some dynamic frames and switch frames, which [`pxder`](@ref) lists, `dR` can differ
from the exact derivative of `R`; order 1 of `pxder` gives that.

!!! warning "Difference from CSPICE"
    For a body-fixed frame whose text PCK has cubic angles, `dR` is the exact derivative
    and differs from the rate of CSPICE; see [`tisbod`](@ref).

Throws the errors of [`pxform`](@ref).

# Examples
```julia
furnsh("naif0012.tls")
furnsh("pck00011.tpc")
et = str2et("2025-03-01T12:00:00")
X = sxform("J2000", "IAU_MARS", et)
state_inertial = [3500.0, 0.0, 0.0, 0.0, 2.0, 0.0]     # km, km/s, in J2000
state_fixed = X * state_inertial       # km, km/s
```

See also [`pxform`](@ref), [`pxder`](@ref).

# References

- [NAIF documentation of `sxform_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/sxform_c.html)
"""
function sxform(ks::KernelSet, from::NameOrID, to::NameOrID, et::Real)
    _chkfstr("sxform", "string `from`", from)       # CHKFSTR of sxform_c
    _chkfstr("sxform", "string `to`", to)
    R, dR = frame_jet(ks, frame_id(ks, from), frame_id(ks, to), check_epoch(et), Val(1))
    return vcat(hcat(R, zero(R)), hcat(dR, R))
end
sxform(ctx::SpiceContext, from::NameOrID, to::NameOrID, et::Real) =
    sxform(KernelSet(ctx), from, to, et)
sxform(from::NameOrID, to::NameOrID, et::Real) = sxform(default_context(), from, to, et)
