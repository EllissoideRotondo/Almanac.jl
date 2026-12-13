# Custom bodies and frames

A trajectory that the program computes (with a propagator, an optimizer, an interpolation) can be used directly, without writing an SPK. [`add_ephemeris!`](@ref) makes a function the source of the state of a body, and [`add_frame!`](@ref) of the orientation of a frame. Every call that takes a body or a frame then uses them: with any aberration correction, in surface geometry, in event searches and in tables.

## Define a body

The function takes an epoch, ET (ephemeris time, TDB seconds past J2000), and returns six numbers: the position (km) and the velocity (km/s) relative to the center, in the given frame. Here, a circular orbit of radius 8000 km around the Earth, for a body with the ID -1000 (a negative ID, as for a spacecraft). The keyword `name` names the entry in the list of loaded kernels, and `bodies` gives the body a name:

```@example prov
using Almanac, SPICEKernels

furnsh(naif0012_tls())
furnsh(de440s())
furnsh(pck00011())

const mu = 3.986004418e5                    # km³/s², the Earth
const r = 8000.0                            # km
const n = sqrt(mu / r^3)                    # rad/s
circular(et) = [r * cos(n * et), r * sin(n * et), 0.0,
                -r * n * sin(n * et), r * n * cos(n * et), 0.0]

t0 = str2et("2025 MAR 01 00:00:00 UTC")
add_ephemeris!(circular, -1000, "EARTH", "J2000", t0, t0 + 86400.0;
               name = "my orbit", bodies = ["MY ORBITER" => -1000])
state, light_time = spkezr("MY ORBITER", t0 + 600.0, "J2000", "LT+S", "MOON")
round.(state; digits = 3)
```

The body acts as a file loaded at the time of the call, so a call that starts after it sees the body, but a prepared query made before it does not ([Contexts and threads](@ref)). It takes priority over the files loaded earlier, which apply outside its interval, and [`unload`](@ref) with its name removes it.

The function is called at every query. When it is expensive, or when the states exist as samples, load them as a kernel in memory instead, as [Build a kernel in memory](@ref) shows.

## Define a frame

The function returns the rotation from the new frame to its relative frame, the matrix of [`pxform`](@ref)`(new, relative, et)`. The other arguments are the name and the ID code of the new frame (NAIF leaves the frame IDs 1400000 to 2000000 to users), its center and its relative frame:

```@example prov
spin(et) = (c = cos(n * et); s = sin(n * et); [c -s 0; s c 0; 0 0 1])
add_frame!(spin, "ORBIT_FIXED", 1_400_000, "EARTH", "J2000")

spkpos(-1000, t0 + 600.0, "ORBIT_FIXED", "NONE", "EARTH")[1]
```

In that frame the spacecraft stays on the X axis. `unload("frame ORBIT_FIXED")`, or `unload` of the name given with the keyword `path`, removes the frame.

## Epoch types and thread safety

The function of [`add_ephemeris!`](@ref) or [`add_frame!`](@ref) gets the epoch type of the query, whereas the function of [`load_function!`](@ref) gets `Float64` epochs, and only during the fit. A *Taylor number* is a type internal to Almanac.jl that holds a value together with its time derivatives up to a fixed order, so that one evaluation of the function gives the derivatives:

| Epoch | Body function | Frame function |
|:---|:---|:---|
| `Float64` | [`spkezr`](@ref), [`spkpos`](@ref) and their prepared queries with any correction; [`spkder`](@ref) of order 0 without a correction; tables, surface calls and event searches | [`pxform`](@ref); `spkpos` with any correction; `subpnt` and `sincpt`; tables |
| Taylor number | `spkder` of order 1 or more, and of any order with a correction; a call that the caller differentiates with an AD package such as ForwardDiff | every call that needs the rate of the rotation: [`sxform`](@ref), [`pxder`](@ref), `spkezr` in the frame, `ilumin`, and event searches that need a velocity in the frame, such as [`gfposc`](@ref); a call that the caller differentiates |

A Taylor number supports arithmetic, the elementary functions that the docstring of [`add_ephemeris!`](@ref) lists, and the comparisons `<`, `<=` and `isless`, which compare its value. A function that compares the epoch (an `if`, `min`, `clamp`, a search in a table, an interpolation or an ODE solution) therefore works in every call, and where it changes branch its derivative is that of the branch taken. A function that rounds the epoch (`floor`, `round`, `Int`) or calls code accepting only `Float64` works only in the calls that pass `Float64`; for such a body function, use [`load_function!`](@ref), which calls it with `Float64` epochs only.

The function is called from every thread that queries, so it must not change shared data.

A program compiled with [`juliac --trim=safe`](https://github.com/JuliaLang/JuliaC.jl) can call [`add_ephemeris!`](@ref) and [`add_frame!`](@ref), with the limits that [Programs compiled with `--trim`](@ref "Programs compiled with --trim") lists.
