# Geometry

A reception correction (`"LT"`, `"CN"`, with or without `"+S"`) gives the target as the
observer sees it at `et`, and a transmission correction (`"XLT"`, `"XCN"`) gives it
where a signal that the observer sends at `et` reaches it. The type
[`Aberration`](@ref) lists the corrections.

The string `method` selects the shape of the target: a form that contains `ELLIPSOID`
for the ellipsoid of the radii in the kernel pool, or a form that contains
`DSK/UNPRIORITIZED` for the loaded DSK plates, such as `"NEAR POINT/ELLIPSOID"` and
`"NADIR/DSK/UNPRIORITIZED"` in [`subpnt`](@ref). A DSK form can end
with `"/SURFACES = <list>"`. The docstring of each call lists its methods.

## Points on a body

```@docs
subpnt
subslr
sincpt
srfrec
latsrf
srfnrm
```

## Illumination

```@docs
ilumin
illumg
illumf
phaseq
trgsep
```

## Occultation, limb and terminator

```@docs
occult
limbpt
termpt
edterm
tangpt
```

## Fields of view

```@docs
fovtrg
fovray
getfov
getfvn
```

## Azimuth and elevation

```@docs
azlcpo
azlrec
recazl
dazldr
drdazl
```
