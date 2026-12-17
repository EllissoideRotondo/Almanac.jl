# Time

Epochs are ephemeris time (ET), in TDB seconds past J2000. [`str2et`](@ref) converts a
time string to ET, and [`et2utc`](@ref) and [`timout`](@ref) write ET as a string;
[`unitim`](@ref) converts between uniform time scales, and the spacecraft clock calls
convert between ET and spacecraft clock (SCLK) values. [`timdef`](@ref),
[`tsetyr`](@ref) and [`tparch`](@ref) set the defaults of a context for reading and
writing time strings.

A call that needs the leap-second kernel and finds none throws a [`SpiceError`](@ref).
Its kind is that of the CSPICE routine that fails inside the call:

- `:kernelvarnotfound` from [`deltet`](@ref);
- `:noleapseconds` from [`str2et`](@ref), [`utc2et`](@ref), and [`et2utc`](@ref) with the
  format `"J"`;
- `:missingtimeinfo` from [`et2utc`](@ref) with the other formats, [`timout`](@ref),
  [`unitim`](@ref) and the spacecraft clock calls such as [`sct2e`](@ref).

## Conversion and formatting

[`str2et`](@ref) is the call for new code. [`utc2et`](@ref) keeps the rules of the older
CSPICE routine: UTC only, no [`timdef`](@ref) defaults, and no range check of the
components.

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
