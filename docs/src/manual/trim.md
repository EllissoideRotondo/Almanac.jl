# Programs compiled with `--trim`

A program compiled with
[`juliac --trim=safe`](https://github.com/JuliaLang/JuliaC.jl) has no compiler at run time, so it can make
only the calls that were compiled ahead of time. When `juliac` builds the program, it
compiles the function `f` given to [`add_ephemeris!`](@ref) for `Float64` epochs and
for the epochs that [`spkder`](@ref) passes up to order 3, or up to order 1 with an
aberration correction. It compiles the function `f` given to [`add_frame!`](@ref) for
`Float64` epochs and for the epochs that `sxform`, a state in the frame and
[`pxder`](@ref) up to order 3 pass. If a call passes another epoch type, `juliac`
refuses to build the program. A
[dynamic frame](@ref "Differences from spkezr and sxform") also has limits, and some
calls throw a [`SpiceError`](@ref) when the program runs:

| Call in a program compiled with `--trim` | Result |
|---|---|
| [`furnsh`](@ref) of a file path or of a kernel in memory | works |
| `add_ephemeris!` and `add_frame!` | works |
| A `ForwardDiff.Dual` epoch in a call that reaches the function of a body or a frame | `juliac` refuses to build the program |
| `spkder` of order 4 or more for a body of `add_ephemeris!`, or of order 2 or more with an aberration correction | `juliac` refuses to build the program |
| `pxder` of order 4 or more for a frame of `add_frame!` | `juliac` refuses to build the program |
| `pxform`, `sxform`, `spkezr` and `spkpos` in a dynamic frame whose definition takes a velocity in another dynamic frame | works |
| In that frame, `pxder` of order 1 or more, and `spkder` of order 2 or more, or of order 1 or more with an aberration correction | throws `:recursiontoodeep` |
| A call that reaches a body or frame that a module adds with `add_ephemeris!` or `add_frame!` at its top level | throws `:notsupported` |

The `:recursiontoodeep` case occurs only with `--trim`: elsewhere, `pxder` and `spkder` in that frame return the derivatives.

A call of `add_ephemeris!` or `add_frame!` at the top level of a module runs while
`juliac` compiles the program. The program keeps the body or the frame, but not the
compiled code of its function, so a call that reaches it throws `:notsupported`. To
avoid this, add the bodies and frames when the program runs.
