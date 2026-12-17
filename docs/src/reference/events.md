# Geometry finder and windows

## Geometry finder searches

```@docs
gfdist
gfsep
gfposc
gfrr
gfpa
gfuds
gfudb
gfevnt
gfstol
gfrefn
uddc
uddf
gfsubc
gfsntc
gfilum
gfoclt
gftfov
gfrfov
gfocce
gffove
```

## Window operations

Each search returns its result window as a [`Window`](@ref). [`wncard`](@ref) gives the
number of intervals of a window, and [`card`](@ref) the number of endpoints, which is
twice as many.

```@docs
Window
card
wncard
wninsd!
wnvald!
wnunid
wnintd
wndifd
wncomd
wnelmd
wnincd
wnfetd
wnsumd
wnreld
wnexpd!
wncond!
wnfild!
wnfltd!
wnextd!
```
