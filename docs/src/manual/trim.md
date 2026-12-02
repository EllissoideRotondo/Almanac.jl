# Programs compiled with `--trim`

A program compiled with
[`juliac --trim=safe`](https://github.com/JuliaLang/JuliaC.jl) has no compiler at run time, so it can make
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
