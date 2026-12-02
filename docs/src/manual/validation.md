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
correctly; a user cannot select these functions. The results are then those of SPICELIB
to the last bit, except for the differences from CSPICE that the docstrings state, the
calls where Almanac.jl follows CSPICE because CSPICE differs from SPICELIB, and the calls
that the test cannot replay.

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
  integer IDs and the correction `"NONE"`.
- **Compilation:** a library built with
  [`juliac --trim=safe`](https://github.com/JuliaLang/JuliaC.jl) calls every area of the
  package from C and gives the results of Julia to the last bit, within the limits of
  the next section.

## Programs compiled with `--trim`

A program compiled with `juliac --trim=safe` has no compiler at run time, so it can make
only the calls that were compiled ahead of time. When `juliac` builds the program, it
compiles the function of a body of [`add_ephemeris!`](@ref) for `Float64` epochs and
for the epochs that [`spkder`](@ref) passes up to order 3, or up to order 1 with an
aberration correction. It compiles the function of a frame of [`add_frame!`](@ref) for
`Float64` epochs and for the epochs that `sxform`, a state in the frame and
[`pxder`](@ref) up to order 3 pass. A call that passes another epoch type makes `juliac`
refuse to build the program. A dynamic frame, a frame that a frame kernel
defines from the geometry of bodies (such as a frame aligned with the direction to the
Sun), also has limits, and some calls throw a [`SpiceError`](@ref) when the program runs:

| Call in a program compiled with `--trim` | Result |
|---|---|
| [`furnsh`](@ref) of a file path or of a kernel in memory | works |
| `add_ephemeris!` and `add_frame!` | works |
| A `ForwardDiff.Dual` epoch in a call that reaches the function of a body or a frame | `juliac` refuses |
| `spkder` of order 4 or more for a body of `add_ephemeris!`, or of order 2 or more with an aberration correction | `juliac` refuses |
| `pxder` of order 4 or more for a frame of `add_frame!` | `juliac` refuses |
| `pxform`, `sxform`, `spkezr` and `spkpos` in a dynamic frame whose definition takes a velocity in another dynamic frame | works |
| In that frame, `pxder` of order 1 or more, and `spkder` of order 2 or more, or of order 1 or more with an aberration correction | throws `:recursiontoodeep` |
| A query of a body or frame that a module adds with `add_ephemeris!` or `add_frame!` at its top level, while the program is compiled | throws `:notsupported` |

To avoid the last case, add the functions of bodies and frames when the program runs.
