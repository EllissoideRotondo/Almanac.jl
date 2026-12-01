# Event searches and windows

The geometry finder is the set of searches of CSPICE, the `gf` routines, that return the
window of epochs on which a geometric condition holds; a [`Window`](@ref) holds each
result, and the calls of the second section combine windows.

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

[`wncard`](@ref) gives the number of intervals of a window, and [`card`](@ref) the
number of endpoints, twice as many.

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
