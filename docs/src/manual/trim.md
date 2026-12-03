# Programs compiled with `--trim`

A program compiled with
[`juliac --trim=safe`](https://github.com/JuliaLang/JuliaC.jl) has no compiler at run
time, so it can make only the calls that were compiled ahead of time; `juliac` refuses to
build a program in which a call passes the function of a body or a frame an epoch type
that the table below does not allow. A dynamic frame, which a frame kernel defines from the geometry of bodies, also has limits, and some
calls throw a [`SpiceError`](@ref) when the program runs:

| Call in a program compiled with `--trim` | Result |
|---|---|
| [`furnsh`](@ref) of a file path or of a kernel in memory | works |
| [`add_ephemeris!`](@ref), with its function called at a `Float64` epoch or at the Taylor number of fixed order that [`spkder`](@ref) passes up to order 3 (order 1 with an aberration correction) | works |
| [`add_frame!`](@ref), with its function called at a `Float64` epoch or in `sxform`, a state in the frame and [`pxder`](@ref) up to order 3 | works |
| A higher order of `spkder` or `pxder`, or a `ForwardDiff.Dual` epoch, that reaches one of these functions | `juliac` refuses to build the program |
| `pxform`, `sxform`, `spkezr` and `spkpos` in a dynamic frame whose definition takes a velocity in another dynamic frame | works |
| In that frame, `pxder` of order 1 or more, and `spkder` of order 2 or more, or of order 1 or more with an aberration correction | throws `:recursiontoodeep` |
| A call that reaches a body or frame that a module adds with `add_ephemeris!` or `add_frame!` at its top level | throws `:notsupported` |

The `:recursiontoodeep` case occurs only with `--trim`: elsewhere, `pxder` and `spkder` in that frame return the derivatives.

A call of `add_ephemeris!` or `add_frame!` at the top level of a module runs while
`juliac` compiles the program. The program keeps the body or the frame, but not the
compiled code of its function. Add the bodies and frames when the program runs.
