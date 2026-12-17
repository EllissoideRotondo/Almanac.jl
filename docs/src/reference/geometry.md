# Geometry

The aberration corrections are those of [`Aberration`](@ref).

The string `method` selects the shape of the target: a form that contains `ELLIPSOID`
selects the reference ellipsoid, whose radii are in the kernel pool, and a form that
contains `DSK/UNPRIORITIZED` selects the loaded DSK data, as in `"NEAR POINT/ELLIPSOID"`
and `"NADIR/DSK/UNPRIORITIZED"` of [`subpnt`](@ref). A DSK form can end with
`"/SURFACES = <list>"`. The docstring of each call lists its methods.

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
