# Validation

Almanac.jl follows the arithmetic of CSPICE N0067 operation by operation, in the same
order of summation, and two comparisons check it. The tests call each routine and its
CSPICE counterpart, through SPICE.jl, on the same input, with NAIF kernels and with
kernels that the CSPICE writers wrote, so that every data type is tested. NAIF's test
suite of N0067, tspice, records the calls that its tests make to SPICELIB, the Fortran
library from which CSPICE is translated, replays them on Almanac.jl, and checks each
difference against CSPICE. The replay also runs with the elementary functions of
[CORE-MATH](https://core-math.gitlabpages.inria.fr/), which rounds them correctly, on
both sides; a user cannot select these functions. The measured agreement was:

| Comparison | Elementary functions | Agreement |
|:---|:---|:---|
| States and light times, `de440s.bsp`, all nine aberration corrections, inertial frames | Julia and C library | bit for bit |
| The same, body-fixed frames | Julia and C library | 4e-15 relative |
| Kernels written from the same input | none | word for word |
| tspice replay | CORE-MATH on both sides | last bit, except where a docstring states a difference from CSPICE, and where CSPICE differs from SPICELIB, in which case Almanac.jl agrees with CSPICE |
| tspice replay | Julia and C library | 2.5e-3 km at most between Almanac.jl and CSPICE, at a limb point (next section) |

## Known limits of accuracy

The elementary functions (`sin`, `cos`, `exp`, ...) are those of Julia, whereas CSPICE
calls the C library of the platform; for about 3 % of arguments, `sin` and `cos` differ
in the last bit, and so can a result. The tests run on Linux, macOS and Windows, with
wider limits for the elementary functions on Windows, whose C library computes them
less accurately, and they compare the conversion of a number outside the 32-bit integers
to an integer only on x86-64, where CSPICE converts it as Almanac.jl does. The difference grows where a computation carries
it over a long span, as in a type 5 SPK segment propagated over six years (3e-8 km at
2e8 km from the Sun), and where the geometry amplifies it, as at a limb point or a
grazing intercept on a DSK shape: the limb point of the largest difference in the
tspice replay moves by 3e-3 km in CSPICE itself when the epoch changes by one unit in the last
place.

Two limits come from the size of a number or from the method, and hold in CSPICE as
well:

- The rotation angle of `IAU_EARTH` grows by 6.3 rad per day, from 3.3 rad at J2000
  to 2.3e5 rad at 2100 JAN 01 TDB; at that size, the rounding of the angle alone moves
  the Sun by about 2 m in that frame.
- An aberration-corrected position has millimeter steps at the boundaries between SPK
  [records](@ref "Smoothness at record boundaries"), which target and observer cross at
  different epochs.

As in CSPICE, `spkezr` and `spkpos` differ by up to 2e-11 relative with `CN` or `CN+S`,
because they stop iterating by different rules.

Where CSPICE approximates a velocity or a rate, the derivative of Almanac.jl differs from
it; the tutorial section
[Differences from `spkezr` and `sxform`](@ref "Differences from spkezr and sxform") gives
each case.

## Other checks

- **Errors:** an input that CSPICE refuses gives the kind of the CSPICE error, and a check
  that CSPICE does not make throws an error kind of Almanac.jl, such as `:badarg`.
- **Derivatives:** each order of a [jet](@ref "Build and evaluate an ephemeris table") of a position or a rotation is compared with automatic differentiation of the order
  below, and every AD backend with ForwardDiff.
- **Threads:** queries from many threads, while kernels are loaded and unloaded, give the
  answers of one thread.
- **Allocation:** AllocCheck.jl proves that the vector, matrix, coordinate and table calls
  do not allocate on `Float64` static-array inputs, apart from their error paths. The
  state and rotation calls, [`spkder`](@ref) and [`pxder`](@ref) of orders 0 to 3, and
  prepared queries measured 0 bytes at a `Float64` epoch with integer IDs, with every
  aberration correction; the docstring of [`spkezr`](@ref) gives the condition.
- **Compilation:** a library built with
  [`juliac --trim=safe`](https://github.com/JuliaLang/JuliaC.jl) calls every area of the
  package from C and gives the results of Julia to the last bit, within the limits that
  [Programs compiled with `--trim`](@ref "Programs compiled with --trim") lists.
