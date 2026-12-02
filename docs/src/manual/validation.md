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
also runs against Almanac.jl. When both sides use the correctly rounded elementary
functions of [CORE-MATH](https://core-math.gitlabpages.inria.fr/), its results are those
of SPICELIB to the last bit, apart from a few known differences.

## Known limits of accuracy

The elementary functions (`sin`, `cos`, `exp`, ...) are those of Julia, whereas CSPICE
calls the C library of the platform; for about 3 % of arguments, `sin` and `cos` differ
in the last bit, and so can a result. The difference grows where a computation carries
it over a long span, as in a type 5 SPK segment propagated over six years (3e-8 km at
2e8 km from the Sun), and where the geometry amplifies it, as at a limb point or a
grazing intercept on a DSK shape. In NAIF's test suite run with the functions of Julia,
the largest difference was 2.5e-3 km, at a limb point that a change of the epoch by one
unit in the last place moves by 3e-3 km in CSPICE itself.

Three limits come from the size of a number or from the method, and hold in CSPICE as
well:

- The rotation angle of `IAU_EARTH` grows by 6.3 rad per day, from 3.3 rad at J2000
  to 2.3e5 rad at 2100 JAN 01 TDB; at that size, the rounding of the angle alone moves
  the Sun by about 2 m in that frame.
- An aberration-corrected position has millimeter steps at the boundaries between SPK
  [records](@ref "Smoothness at record boundaries"), which target and observer cross at
  different epochs.
- `spkezr` and `spkpos` differ by up to 2e-11 relative with `CN` or `CN+S`, because they
  stop iterating by different rules.

Where CSPICE approximates a velocity or a rate, the derivative of Almanac.jl differs from
it; the tutorial section
[Differences from `spkezr` and `sxform`](@ref "Differences from spkezr and sxform") gives
each case.

## Other checks

- **Errors:** an input that CSPICE refuses gives the kind of the CSPICE error, and a check
  that CSPICE does not make throws an error kind of Almanac.jl, such as `:badarg`.
- **Derivatives:** each order of a jet is compared with automatic differentiation of the
  order below, and every AD backend with ForwardDiff.
- **Threads:** queries from many threads, while kernels are loaded and unloaded, give the
  answers of one thread.
- **Allocation:** AllocCheck.jl proves that the vector, matrix, coordinate and table calls
  do not allocate on `Float64` static-array inputs, apart from their error paths, and the
  tests measure the allocations of [`spkezr`](@ref), [`spkpos`](@ref), [`spkder`](@ref),
  [`pxform`](@ref), [`sxform`](@ref) and [`pxder`](@ref) call by call.
- **Compilation:** a library built with `juliac --trim=safe` calls every area of the
  package from C and gives the results of Julia to the last bit, within the limits of
  the next section.

## Programs compiled with `--trim`

A program compiled with `juliac --trim=safe` has no compiler at run time, so it can make
only the calls that were compiled ahead of time. It loads kernels with
[`furnsh`](@ref) of file paths, and can build kernels in memory and call
[`add_ephemeris!`](@ref) and [`add_frame!`](@ref), whose functions are compiled for the
epoch types of the lower orders of derivative. `juliac` refuses to build a program that
passes such a function another epoch type: a `ForwardDiff.Dual` epoch in any call that
reaches the function, [`spkder`](@ref) of order 4 or more for the body (order 2 or more
with an aberration correction), and [`pxder`](@ref) of order 4 or more for the frame. In
such a program, a dynamic frame whose definition takes a velocity in another dynamic
frame works in `pxform`, `sxform`, `spkezr` and `spkpos`, but [`pxder`](@ref) of order 1
or more, and [`spkder`](@ref) of order 2 or more (order 1 or more with an aberration
correction), in that frame throw a [`SpiceError`](@ref) of kind `:recursiontoodeep`.
The functions must be added when the program runs: a provider that a module adds at its
top level, while the program is compiled, makes its queries throw a
[`SpiceError`](@ref) of kind `:notsupported`.
