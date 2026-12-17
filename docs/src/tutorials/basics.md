# Basics

## Load kernels

[`furnsh`](@ref) loads a kernel file, or a meta-kernel that lists other kernels. Where two loaded kernels hold data for the same body or frame at the same epoch, the one loaded later takes priority. [`unload`](@ref) unloads one file and [`kclear`](@ref) unloads all of them.

```@example basics
using Almanac, SPICEKernels

furnsh(naif0012_tls())
furnsh(de440s())
furnsh(pck00011())
ktotal()
```

## Convert times

Almanac.jl computes with ephemeris time (ET), in TDB seconds past J2000. [`str2et`](@ref) converts a time string to ET, as UTC unless the string names another time system; [`et2utc`](@ref) and [`timout`](@ref) format an epoch.

```@example basics
et = str2et("2025-03-14T06:58:00")
(et, et2utc(et, "C", 0), timout(et, "YYYY-MM-DD HR:MN:SC.### ::TDB"))
```

## Compute positions and states

[`spkezr`](@ref) returns the state (km, km/s) of a target relative to an observer in a reference frame, and the one-way light time (s); [`spkpos`](@ref) returns the position only. The aberration correction is `"NONE"` for the geometric state, `"LT"` or `"CN"` for the light time, and `"LT+S"` or `"CN+S"` for the light time and stellar aberration; [`Aberration`](@ref) lists all of them.

```@example basics
state, lt = spkezr("MOON", et, "J2000", "LT+S", "EARTH")
sun, _ = spkpos("SUN", et, "ECLIPJ2000", "NONE", "EARTH")
(state, lt, sun)
```

## Transform between frames

[`pxform`](@ref) returns the rotation matrix that transforms a position from one frame to another at an epoch, and [`sxform`](@ref) the state transformation matrix, which transforms a state and includes the rate of the rotation.

```@example basics
Q = pxform("J2000", "IAU_EARTH", et)
X = sxform("J2000", "IAU_EARTH", et)
(Q * state[1:3], X * state)
```

## Bodies

[`bodn2c`](@ref) and [`bodc2n`](@ref) map between body names and NAIF ID codes, and [`bodvrd`](@ref) returns a constant of a body from the kernel pool, such as its radii (km).

```@example basics
(bodn2c("MOON"), bodc2n(399), bodvrd("EARTH", "RADII"))
```

## Observation geometry

[`subpnt`](@ref) returns the sub-observer point on a target body, [`sincpt`](@ref) the surface intercept point of a ray, and [`ilumin`](@ref) the illumination angles at a surface point. Here the sub-Earth point on the Moon, as planetocentric longitude and latitude in degrees:

```@example basics
spoint, trgepc, srfvec = subpnt("NEAR POINT/ELLIPSOID", "MOON", et, "IAU_MOON", "LT+S", "EARTH")
radius, lon, lat = reclat(spoint)
(rad2deg(lon), rad2deg(lat))
```
