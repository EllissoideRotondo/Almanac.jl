# Time

A call that needs the leap-second kernel and finds none throws a `SpiceError` whose
`kind` is the short message (the name in parentheses of a CSPICE error, such as
`SPICE(NOLEAPSECONDS)`) of the CSPICE routine that fails inside the call, in lower case:
`:kernelvarnotfound` from
[`deltet`](@ref), `:noleapseconds` from [`str2et`](@ref), [`utc2et`](@ref) and
[`et2utc`](@ref) with the format `"J"`, and `:missingtimeinfo` from [`et2utc`](@ref) with
the other formats, [`timout`](@ref), [`unitim`](@ref) and the spacecraft clock calls such
as [`sct2e`](@ref).

## Conversion and formatting

```@docs
deltet
utc2et
str2et
et2utc
etcal
timout
tpictr
tparse
timdef
unitim
tsetyr
tparch
jul2gr
gr2jul
```

## Spacecraft clocks

```@docs
sct2e
sce2c
sce2t
sce2s
scs2e
scencd
scdecd
sctiks
scfmt
scpart
sctype
```

## Local solar time

```@docs
et2lst
lspcn
```

## Epochs and time constants

```@docs
j1900
j1950
j2000
j2100
jyear
tyear
spd
b1900
b1950
```
