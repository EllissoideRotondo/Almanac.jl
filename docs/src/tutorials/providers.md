# Custom bodies and frames

A trajectory that the program computes (with a propagator, an optimizer, an interpolation) can be used directly, without writing an SPK. [`add_ephemeris!`](@ref) makes a function the source of the state of a body, and [`add_frame!`](@ref) of the orientation of a frame. Every call that takes a body or a frame then uses them: with any aberration correction, in surface geometry, in event searches and in tables. An event search calls the function of a body with `Float64` epochs; it calls the function of a frame with the Taylor numbers described [below](@ref "Epoch types and thread safety") when it needs a velocity in that frame, as [`gfposc`](@ref) does.

## Define a body

The function takes an epoch, ET (ephemeris time, TDB seconds past J2000), and returns six numbers: the position (km) and the velocity (km/s) relative to the center, in the given frame. Here, a circular orbit of radius 8000 km around the Earth, for a body with the ID -1000, which no NAIF kernel uses. The keyword `name` names the entry in the list of loaded kernels, and `bodies` gives the body a name:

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

The body acts as if it were a file loaded at the time of the call: a call or search that starts after it, or a query that [`state_query`](@ref) prepares after it, sees the body, and one that started or was prepared before it does not. It takes priority over the files loaded earlier, which apply outside its interval, and [`unload`](@ref) with its name removes it. [`kinfo`](@ref) gives the file type, the meta-kernel (the text kernel that listed the entry, `""` here) and the handle, which is 0 for every loaded kernel:

```@example prov
kinfo("my orbit")                           # (file type, meta-kernel, handle)
```

The function is called at every query. When it is expensive, or when the states exist as samples, load them as a kernel in memory instead, as [Build a kernel in memory](@ref) shows.

## Define a frame

The function returns the rotation from the new frame to its relative frame, the matrix of [`pxform`](@ref)`(new, relative, et)`. The other arguments are the name and the ID code of the new frame, its center and its relative frame:

```@example prov
spin(et) = (c = cos(n * et); s = sin(n * et); [c -s 0; s c 0; 0 0 1])
add_frame!(spin, "ORBIT_FIXED", 1_400_000, "EARTH", "J2000")

spkpos(-1000, t0 + 600.0, "ORBIT_FIXED", "NONE", "EARTH")[1]
```

In that frame the spacecraft stays on the X axis.

## Epoch types and thread safety

The function of [`add_ephemeris!`](@ref) or [`add_frame!`](@ref) gets the epoch type of the query, which is not always `Float64`, whereas the function of [`load_function!`](@ref) gets `Float64` epochs, and only during the fit. The epoch is a `ForwardDiff.Dual` when the caller differentiates with ForwardDiff. It is a Taylor number when a call needs a derivative that the function does not return: for a body, [`spkder`](@ref) of order 2 or more without an aberration correction, or of order 1 or more with one; for a frame, every call that needs the rate of the rotation, as [`sxform`](@ref), [`pxder`](@ref) and a state in the frame do.

A Taylor number is a type internal to Almanac.jl that holds a value together with its time derivatives up to a fixed order, so that evaluating the function once on it gives the derivatives. It supports arithmetic and the elementary functions that the docstring of [`add_ephemeris!`](@ref) lists, but no comparison, so a function that compares the epoch (an `if`, `min`, `clamp`, a search in a table) fails on a Taylor number; a `Dual` defines comparisons and passes. A function that calls code accepting only `Float64` fails on both, and works only in the calls that pass `Float64`:

- a body function gets `Float64` from [`spkezr`](@ref), [`spkpos`](@ref) and their prepared queries with any aberration correction, from [`spkder`](@ref) of order 0 or 1 without a correction, and from the tables, the surface calls and the event searches;
- a frame function gets `Float64` from [`pxform`](@ref), from `spkpos` with any correction, from `subpnt` and `sincpt`, and from the tables, but a Taylor number from [`sxform`](@ref), [`pxder`](@ref), `spkezr` in the frame, `ilumin`, and the event searches that need a velocity in the frame, such as [`gfposc`](@ref).

The function is called from every thread that queries, so it must not change shared data. Beware of closures that assign to a variable of the enclosing function, because they share it. Declare such variables `local` in the closure, or give them names that the enclosing function does not use.

A program compiled with [`juliac --trim=safe`](https://github.com/JuliaLang/JuliaC.jl) can call [`add_ephemeris!`](@ref) and [`add_frame!`](@ref), with the limits that [Programs compiled with `--trim`](@ref "Programs compiled with --trim") lists.
