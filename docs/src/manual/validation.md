# Validation

Almanac.jl follows the arithmetic of CSPICE N0067 operation by operation, in the same
order of summation, and its tests call each routine and its CSPICE counterpart, through
SPICE.jl, on the same input. The inputs include NAIF kernels and kernels written by the
CSPICE writers, so that every data type is tested. With `de440s.bsp` and all nine
aberration corrections, states and light times agreed bit for bit in inertial frames and
to 4e-15 relative in body-fixed frames, whose rotation angles go through `sin` and `cos`
(see the next section); a kernel written by Almanac.jl holds the same data, word for
word, as the one that CSPICE writes from the same input. NAIF's test suite of N0067
(tspice_c, the tests of SPICELIB, the Fortran library from which CSPICE is translated)
also runs against Almanac.jl. For that test only, both sides take their elementary
functions from [CORE-MATH](https://core-math.gitlabpages.inria.fr/), which rounds them
correctly; a user cannot select these functions. The results of the calls that the test
replays are then those of SPICELIB to the last bit, except where a docstring states a
difference from CSPICE and where Almanac.jl follows CSPICE in a difference from SPICELIB.

## Known limits of accuracy

The elementary functions (`sin`, `cos`, `exp`, ...) are those of Julia, whereas CSPICE
calls the C library of the platform; for about 3 % of arguments, `sin` and `cos` differ
in the last bit, and so can a result. The difference grows where a computation carries
it over a long span, as in a type 5 SPK segment propagated over six years (3e-8 km at
2e8 km from the Sun), and where the geometry amplifies it, as at a limb point or a
grazing intercept on a DSK shape. In NAIF's test suite run with the functions of Julia,
the largest difference was 2.5e-3 km, at a limb point that a change of the epoch by one
unit in the last place moves by 3e-3 km in CSPICE itself.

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
- **Derivatives:** each order of a jet (a position or a rotation together with its time
  derivatives up to an order) is compared with automatic differentiation of the order
  below, and every AD backend with ForwardDiff.
- **Threads:** queries from many threads, while kernels are loaded and unloaded, give the
  answers of one thread.
- **Allocation:** AllocCheck.jl proves that the vector, matrix, coordinate and table calls
  do not allocate on `Float64` static-array inputs, apart from their error paths, and the
  tests measured 0 bytes for [`spkezr`](@ref), [`spkpos`](@ref), `spkgeo`, `spkgps`,
  [`pxform`](@ref), [`sxform`](@ref), [`spkder`](@ref) and [`pxder`](@ref) of orders 0
  to 3, and the evaluation of state and rotation queries, at a `Float64` epoch with
  integer IDs; `spkezr`, `spkpos` and `spkder` measured 0 bytes with every aberration
  correction. With body and frame names, these three calls also measured 0 bytes with
  `"NONE"` and `"LT+S"`, but the tests do not check the name forms.
- **Compilation:** a library built with
  [`juliac --trim=safe`](https://github.com/JuliaLang/JuliaC.jl) calls every area of the
  package from C and gives the results of Julia to the last bit, within the limits that
  [Programs compiled with `--trim`](@ref "Programs compiled with --trim") lists.
