# Kernels, contexts and the kernel pool

A call that reads kernels takes an optional [`SpiceContext`](@ref) or
[`KernelSet`](@ref), written `[ctx,]`, as its first argument. Two kinds of call put it
later. A call that fills a container takes the container first, as
`ckcov!(cover, [ctx,] ck, ...)` and [`dskxv!`](@ref). [`add_ephemeris!`](@ref) and
[`add_frame!`](@ref) take their function first. A call that reads no kernel, such as
`vnorm`, takes no context. [Contexts and threads](@ref) shows contexts in use.

These calls take a `SpiceContext` and refuse a `KernelSet`:

- the calls that change a context: [`furnsh`](@ref), [`unload`](@ref), [`kclear`](@ref),
  [`eklef`](@ref), [`ekuef`](@ref), [`load_samples!`](@ref), [`load_function!`](@ref),
  [`add_ephemeris!`](@ref), [`add_frame!`](@ref), the calls of
  [Changing the kernel pool](@ref) and [`boddef`](@ref);
- the calls that set or read a setting of a context: [`timdef`](@ref),
  [`tsetyr`](@ref), [`tparch`](@ref), [`gfstol`](@ref), [`dskstl`](@ref) and
  [`dskgtl`](@ref);
- [`dskw02`](@ref), which looks up the name of its frame in the context.

A call that has a `found` flag in CSPICE returns `nothing` where CSPICE sets the flag to
false, except these calls:

- [`gdpool`](@ref), [`gipool`](@ref) and [`gcpool`](@ref) throw a
  [`SpiceError`](@ref) of kind `:kernelvarnotfound`;
- [`expool`](@ref), [`daffna`](@ref) and [`daffpa`](@ref) return `false`;
- [`dtpool`](@ref) returns `(0, :X)`, where `:X` marks a missing variable, and
  [`gnpool`](@ref) an empty vector;
- [`ekgc`](@ref), [`ekgd`](@ref) and [`ekgi`](@ref) return the flag as the third
  element of their result.

## Contexts and errors

A call that fails throws a [`SpiceError`](@ref). This abstract type has two subtypes:
[`SpiceKindError`](@ref) for most failures, and [`SpkInsufficientDataError`](@ref) for
missing SPK data. Both have the fields `kind` and `msg`.

```@docs
SpiceContext
default_context
KernelSet
SpiceError
SpiceKindError
SpkInsufficientDataError
Almanac.ERROR_KINDS
```

## Loading and inspecting kernels

```@docs
furnsh
unload
kclear
ktotal
kinfo
kdata
tkvrsn
getfat
spkobj
spkobj!
spkcov
spkcov!
```

## Text kernels in JSON

A file named `*.json` is read as a text kernel written as one JSON object, in the
format of [jsonspice](https://github.com/jacobwilliams/jsonspice), which
[PEPPER](https://github.com/jacobwilliams/pepper) also reads. [`furnsh`](@ref),
[`ldpool`](@ref), [`unload`](@ref), [`kinfo`](@ref) and meta-kernels (text kernels
that list other kernels to load) accept it;
CSPICE does not. The extension decides the format: a JSON file with another extension
is read as a classic text kernel, and loads nothing, because it has no `\begindata`.

```json
// probe.json
{
    "+NAIF_BODY_NAME": "MY PROBE",
    "+NAIF_BODY_CODE": -1000,
    "BODY-1000_RADII": [0.002, 0.002, 0.001],
    "MY_PROBE_LAUNCH": "@2026-NOV-11/12:00",
}
```

- Each member is one assignment. A key `"+NAME"` appends to the variable, like `+=`.
- Numbers, `true` (1) and `false` (0) are numeric values. Strings are string values,
  and a string that starts with `@` is a time.
- An array holds numbers and times, or strings.
- `//` line comments and trailing commas are allowed; any other JSON5 syntax is an
  error.

JSON numbers are read correctly rounded, while the numbers of a text kernel are read
as CSPICE reads them, which can be a few units in the last place off, so one value
written in the two formats can give pools that differ in the last bits.

## Reading the kernel pool

```@docs
gdpool
gcpool
gipool
bodvrd
bodvcd
bodfnd
expool
dtpool
gnpool
szpool
stpool
badkpv
```

## Changing the kernel pool

```@docs
pdpool
pcpool
pipool
dvpool
lmpool
ldpool
clpool
swpool
cvpool
dwpool
poolversion
```

## Body and frame names

```@docs
bodn2c
bodc2n
bodc2s
bods2c
scn2id
scid2n
boddef
namfrm
frmnam
```
