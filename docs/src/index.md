# Almanac.jl

Almanac.jl is a pure-Julia port of CSPICE (toolkit version N0067), the library of NASA's
NAIF for spacecraft and planetary geometry, which reads SPICE kernels and computes
positions, velocities, orientations, time conversions, surface geometry and event times.
A kernel is a SPICE data file: an SPK holds trajectories, a PCK the size, shape and
rotation of bodies, an LSK the leap seconds, and a CK or an FK the orientation or the
definition of frames; NAIF's [tutorials](https://naif.jpl.nasa.gov/naif/tutorials.html)
explain them.

## Installation

```julia-repl
pkg> add Almanac
```

## Quickstart

```julia
using Almanac
using SPICEKernels

furnsh(naif0012_tls())
furnsh(de440s())
furnsh(pck00011())

# Convert a UTC time to ephemeris time (TDB seconds past J2000), and back
et = str2et("2025-03-01T12:00:00")
et2utc(et, "ISOC", 3)

# State of the Moon relative to the Earth (km, km/s) and the one-way light time (s),
# corrected for light time and stellar aberration
state, lt = spkezr("MOON", et, "J2000", "LT+S", "EARTH")

# Rotate the position into the Earth-fixed frame
r = pxform("J2000", "IAU_EARTH", et)
mxv(r, state[1:3])
```

## Notable differences from CSPICE

- **No hidden state.** Loaded kernels, the kernel pool and settings such as
  [`timdef`](@ref) belong to a [`SpiceContext`](@ref), which a call takes as an
  optional first argument; a [`KernelSet`](@ref), the snapshot of the kernels of a
  context, can take its place.
  A call without one uses [`default_context`](@ref), the only default context; other
  contexts are independent of it and of each other. Calls take no lock, so any number of
  threads can make calls while another loads kernels.
- **Results are static arrays.** A vector or matrix result is an immutable
  `SVector` or `SMatrix` of StaticArrays.jl, which cannot be changed in place; `Vector(v)`
  or `Matrix(m)` gives a mutable copy.
- **One value per call.** A call takes one string or one epoch, not a list; a broadcast
  applies it to many, as in `str2et.(strings)`, `str2et.(ctx, strings)` or
  `furnsh.(paths)`.
- **Cells and windows.** A CSPICE cell is a `Vector` or a [`Window`](@ref), with no
  declared size. The calls that fill one, such as [`spkcov!`](@ref) and
  [`ckcov!`](@ref), take it as the first argument, where CSPICE takes it last.
- **Indices count from 1**, where CSPICE counts from 0: the interval of
  [`wnfetd`](@ref), the `which` of [`kdata`](@ref), the `start` of [`gnpool`](@ref),
  and the rows and segments of an EK. An index copied unchanged from C code selects the element before the one intended.
- **No memory arguments.** String lengths, workspaces and counts such as
  `nintvls`, which serve only C memory, are absent. [`gdpool`](@ref), [`gipool`](@ref)
  and [`gcpool`](@ref) take only the name of the variable: they have no `start` and
  `room`, and no `found` flag (see the next item). [`gnpool`](@ref) keeps `start` and `room`. The writers also leave out the
  counts and flags that follow from the input
  ([SPK, CK and binary PCK writers](@ref)).
- **`nothing` for a found flag.** A call that has a `found` flag in CSPICE returns
  `nothing` where CSPICE sets the flag to false, except the calls that
  [Kernels, contexts and the kernel pool](@ref) lists.
- **Handles are objects.** A DAF or DAS file handle is a [`DAFHandle`](@ref) or a
  [`DASHandle`](@ref), not an integer, and the DAF calls that continue a search take
  the handle ([DAF files and SPK segments](@ref)).
- **Loading.** A file open for write can be loaded ([Write an SPK](@ref)), and a text
  kernel can be written in JSON ([Text kernels in JSON](@ref)).
- **Routines left out.** Error handling (`chkin`, `failed`, `reset`) is replaced by
  exceptions: a call throws a subtype of the abstract type [`SpiceError`](@ref)
  ([`SpiceKindError`](@ref) or [`SpkInsufficientDataError`](@ref)), whose field `kind`
  is the CSPICE short message in lower case (`:noleapseconds` for
  SPICE(NOLEAPSECONDS)). The cell,
  set and string utilities are replaced by Base functions. Routines deprecated by NAIF are replaced by their
  successors ([`bodvrd`](@ref) for `bodvar`, [`subpnt`](@ref) for `subpt`). Loading by
  handle (`spklef`, `cklpf`, `pcklof`) is replaced by [`furnsh`](@ref).
