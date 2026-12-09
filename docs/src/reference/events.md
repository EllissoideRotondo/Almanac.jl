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

A [`Window`](@ref) holds the result of each search. [`wncard`](@ref) gives the number
of intervals of a window, and [`card`](@ref) the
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
