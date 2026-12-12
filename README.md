# Almanac.jl

[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://orbitology.github.io/Almanac.jl/dev/)
[![CI](https://github.com/Orbitology/Almanac.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/Orbitology/Almanac.jl/actions/workflows/CI.yml)
[![Coverage](https://codecov.io/gh/Orbitology/Almanac.jl/graph/badge.svg)](https://codecov.io/gh/Orbitology/Almanac.jl)

*NASA NAIF's SPICE toolkit in native Julia*

**Almanac.jl** is a pure-Julia port of [CSPICE](https://naif.jpl.nasa.gov/naif/toolkit.html)
(toolkit version N0067), the library of NASA's Navigation and Ancillary Information Facility
(NAIF) for spacecraft and planetary geometry; NAIF's
[documentation](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/index.html) describes the
CSPICE routines. Beyond the core CSPICE routines, **Almanac.jl** also supports lock-free
calls from multiple threads, automatic differentiation, and ephemeris tables that run on a
GPU.

**Note:** This project is *not* affiliated with NASA, NAIF or JPL in any way.

**AI assistance:** the code for this project was written with the help of
Claude Opus 5.5. The code was
[validated](https://orbitology.github.io/Almanac.jl/dev/manual/validation/) against
CSPICE using NAIF's test suite, [tspice](https://naif.jpl.nasa.gov/pub/naif/misc/tspice/N0067/).

## Installation

```julia
import Pkg; Pkg.add("Almanac")
```

## Quickstart

```julia
using Almanac
using SPICEKernels

# Load the leap seconds kernel and a planetary ephemeris
furnsh(naif0012_tls())
furnsh(de440s())

# Convert the calendar date to ephemeris time (TDB seconds past J2000)
et = str2et("2025-03-01T12:00:00")

# Position of the Moon as seen from the Earth, corrected for light time and stellar aberration
pos, lt = spkpos("MOON", et, "J2000", "LT+S", "EARTH")
# pos ≈ [362037.0, 4689.4, 4516.6] km, lt ≈ 1.208 s
```

## Features

- **CSPICE routines.** States, frames, time systems, spacecraft clocks, the kernel pool
  and the mathematics routines, with every SPK and CK data type.
- **Geometry and events.** Sub-observer points, illumination angles, occultations and fields
  of view on ellipsoids and DSK shape models, and event searches with CSPICE's geometry finder
  (the `gf` routines).
- **Kernel writers.** SPK, CK, binary PCK, DSK and EK files, with the same contents as the
  files CSPICE writes.

Beyond CSPICE:

- **Thread safety.** Each call reads an immutable snapshot of the loaded kernels, so any
  number of threads can make calls at once, even while another thread loads kernels.
- **Independent kernel sets.** A `SpiceContext` holds its own kernels and settings, so a
  program can compare two ephemerides or keep two missions separate.
- **Derivatives.** The routines for states, rotations, sub-observer points, surface intercepts
  and illumination angles support automatic differentiation (AD) with respect to the epoch. To get time derivatives of any order without
  an AD backend, call `spkder` for a state or `pxder` for a rotation.
- **Fast tables.** `ephemeris_table` and `rotation_table` compress a trajectory or a rotation
  into Chebyshev coefficients, which is useful for fast inner loops and for code that runs on a GPU.

## Citing

If you publish work that uses Almanac.jl, please cite the original SPICE toolkit:

- C. Acton, "Ancillary data services of NASA's Navigation and Ancillary Information
  Facility", *Planetary and Space Science* 44 (1), 65–70, 1996.
- C. Acton, N. Bachman, B. Semenov, and E. Wright, "A look towards the future in the handling
  of space science mission geometry", *Planetary and Space Science* 150, 9–12, 2018.

## Documentation

For information on using this package, see the
[documentation](https://orbitology.github.io/Almanac.jl/dev/).

## Acknowledgements

Almanac.jl follows the interface of [SPICE.jl](https://github.com/JuliaAstro/SPICE.jl), which
is also used for validation. [PEPPER](https://github.com/jacobwilliams/pepper), a modern Fortran
implementation of SPICELIB, inspired this port.
