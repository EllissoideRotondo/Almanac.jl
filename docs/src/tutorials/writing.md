# Writing kernels

Almanac.jl writes SPK, CK, binary PCK, DSK and EK files, with the data that CSPICE writes from the same input ([Validation](@ref)). A binary kernel holds segments, each of which gives the data of one body or frame over one time span. Every kernel is written in three steps, with calls named after the kernel:

1. Open the file, for example with [`spkopn`](@ref), [`ckopn`](@ref), [`pckopn`](@ref), [`dskopn`](@ref) or [`ekopn`](@ref).
2. Add segments with the writers of the data type, for example [`spkw05`](@ref).
3. Close the file, for example with [`spkcls`](@ref).

The writers are on the pages [SPK, CK and binary PCK writers](@ref), [DAS and DSK files](@ref), [EK files](@ref) and [DAF files and SPK segments](@ref). Most SPK, CK and binary PCK writers put their segment on disk when they return. SPK type 14, CK type 4 and binary PCK type 3 are written in three calls: the call ending in `b` begins a segment, the calls ending in `a` add data, and the call ending in `e` writes the segment. A DSK or EK file changes on disk when it is closed. The epochs of a CK are encoded spacecraft clock ticks, so a query of a CK frame by ephemeris time (ET, TDB seconds past J2000) needs the spacecraft clock (SCLK) kernel of the spacecraft.

## Write an SPK

[`spkopn`](@ref) creates a file, which must not exist, and returns the handle that the writers take. A file open for write can be loaded, which CSPICE refuses, and a context sees only the segments written before it loaded the file; a later [`furnsh`](@ref) of the file loads it again as a second entry, with all its segments.

Type 5 interpolates states with two-body motion, so a few states per revolution are enough. [`conics`](@ref) computes them from orbital elements.

```@example write
using Almanac

mu = 3.986004418e5                           # km³/s²
t0, t1 = 0.0, 86400.0                        # seconds past J2000 TDB

# perifocal distance (km), eccentricity, inclination, longitude of the node, argument
# of periapsis, mean anomaly at the epoch (rad), epoch, gravitational parameter
elements = [7000.0, 0.01, 0.9, 0.0, 0.0, 0.0, t0, mu]
epochs = collect(range(t0, t1; length=97))   # one state each 15 minutes
states = [conics(elements, t) for t in epochs]

path = joinpath(mktempdir(), "example.bsp")
handle = spkopn(path, "example", 0)          # path, name stored in the file, characters reserved for comments
# handle, body, center, frame, coverage, segment name, mu, states, epochs
spkw05(handle, -77, 399, "J2000", t0, t1, "low orbit", mu, states, epochs)
spkcls(handle)
spkobj(path)                                 # the bodies in the file
```

The DAF (double precision array file) calls of [DAF files and SPK segments](@ref) list the segments of a file, and [`spkobj`](@ref) and [`spkcov`](@ref) read its bodies and its coverage, without loading it:

```@example write
spkcov(path, -77)
```

After [`furnsh`](@ref) loads the file, queries read it. A body without a name is given by its ID code, as an integer or as a string. The epoch is a number, so no leap-seconds kernel is needed. [`kclear`](@ref) then unloads the file, so that the next sections start from an empty context.

```@example write
furnsh(path)
state, _ = spkezr("-77", 3600.0, "J2000", "NONE", "399")
kclear()
state[1:3]                                   # km
```

## Build a kernel in memory

A kernel can also live in memory, with no file, for states that a program computes or that exist as samples. A query of it costs what a query of an SPK file costs, whereas [`add_ephemeris!`](@ref) calls its Julia function at every query. The examples use a circular orbit of radius 8000 km around the Earth:

```@example write
circular = let mu = 3.986004418e5, r = 8000.0  # km³/s², km
    n = sqrt(mu / r^3)                           # rad/s
    et -> [r * cos(n * et), r * sin(n * et), 0.0,
           -r * n * sin(n * et), r * n * cos(n * et), 0.0]
end
nothing # hide
```

[`load_samples!`](@ref) loads states at epochs, which queries interpolate with SPK type 13 (Hermite, which uses the velocities; `method = :hermite`, the default) or type 9 (Lagrange; `method = :lagrange`), with polynomials of degree `degree` (7 by default):

```@example write
ets = collect(0.0:60.0:3600.0)
load_samples!("samples", -1001, "EARTH", "J2000", ets, circular.(ets))
vnorm(spkpos(-1001, 1234.5, "J2000", "NONE", "EARTH")[1] - circular(1234.5)[1:3])  # km
```

[`load_function!`](@ref) fits any function with Chebyshev polynomials to a tolerance `tol` on the position (km) and returns the measured errors in position (km) and velocity (km/s). The function is called only during the fit:

```@example write
poserr, velerr = load_function!("fit", circular, -1002, "EARTH", "J2000", 0.0, 86400.0; tol = 1e-6)
```

An `ODESolution` of DifferentialEquations.jl is such a function, through a closure such as `et -> sol(et - et0)[1:6]`. Check three things in it: the time of the solver is usually counted from a start epoch `et0`, not from J2000; the state may hold more than six components (a mass, a transition matrix); and the units must be km and km/s.

For several arcs (a trajectory with burns) or another SPK type, write the segments yourself into an SPK in memory, from [`spkops`](@ref), with any writer, and load it with [`furnsh`](@ref). The keyword `bodies` of `furnsh` names bodies, and unloading the kernel removes the names; [`save_kernel`](@ref) writes the same bytes to a file:

```@example write
h = spkops()
half = length(ets) ÷ 2
spkw13(h, -1003, 399, "J2000", ets[1], ets[half], "arc 1", 7, circular.(ets[1:half]), ets[1:half])
spkw13(h, -1003, 399, "J2000", ets[half], ets[end], "arc 2", 7, circular.(ets[half:end]), ets[half:end])
furnsh(h; name = "arcs", bodies = ["MY PROBE" => -1003])
save_kernel(h, joinpath(mktempdir(), "arcs.bsp"))
spkcls(h)
bodn2c("MY PROBE")
```

The load takes a copy, so later writes to the handle do not change the loaded kernel. Call `furnsh` and `save_kernel` before `spkcls`: on a closed handle they throw a [`SpiceError`](@ref) of kind `:dafnosuchhandle`.
