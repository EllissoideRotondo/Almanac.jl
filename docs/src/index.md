# Almanac.jl

Almanac.jl is a native Julia port of CSPICE (toolkit version N0067), the library of
NASA's NAIF for spacecraft and planetary geometry. It reads SPICE kernels to compute
observation geometry: positions, velocities and orientations, surface geometry, geometric
events, and conversions between time systems. NAIF's
[tutorials](https://naif.jpl.nasa.gov/naif/tutorials.html) explain SPICE and its kernels.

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

# State of the Moon relative to the Earth (km, km/s), corrected for light time and
# stellar aberration, and the one-way light time (s)
state, lt = spkezr("MOON", et, "J2000", "LT+S", "EARTH")

# Rotate the position into the body-fixed frame of the Earth
r = state[1:3]
Q = pxform("J2000", "IAU_EARTH", et)
Q * r
```

## Notable differences from CSPICE

- **No hidden state.** Loaded kernels, the kernel pool and settings such as
  [`timdef`](@ref) belong to a [`SpiceContext`](@ref), which a call takes as an
  optional first argument; a call without one uses [`default_context`](@ref). Contexts
  are independent of each other, and calls that read kernels take no lock, so any number
  of threads can make them while another loads kernels. [Contexts and threads](@ref)
  gives the details, and the objects that threads must not share.
- **Results are static arrays.** A vector or matrix result is an immutable
  `SVector` or `SMatrix` of StaticArrays.jl, which cannot be changed in place; `Vector(v)`
  or `Matrix(m)` gives a mutable copy.
- **No memory arguments.** String lengths, workspaces and sizes such as the `maxn` of
  [`bodvrd`](@ref) are absent, and results come back at their full size.
  [`gdpool`](@ref), [`gipool`](@ref) and [`gcpool`](@ref) take only the name of the
  variable and return all its values, with no `start`, `room` or `found` flag; in
  [`gnpool`](@ref), `start` and `room` are optional. The writers also leave out the
  counts and flags that follow from the input ([SPK, CK and binary PCK writers](@ref)).
- **Errors are exceptions.** A call throws a subtype of [`SpiceError`](@ref)
  ([`SpiceKindError`](@ref) or [`SpkInsufficientDataError`](@ref)) in place of the
  CSPICE error subsystem (`chkin`, `failed`, `reset`). Its field `kind` is the CSPICE
  short message in lower case (`:noleapseconds` for SPICE(NOLEAPSECONDS)).
