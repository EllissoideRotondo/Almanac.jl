# Event searches and windows

[Event searches](@ref) describes the geometry finder. A [`Window`](@ref) holds the
result of each search, and the calls of the second section combine windows.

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
