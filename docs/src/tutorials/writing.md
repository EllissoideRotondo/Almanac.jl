# Writing kernels

Almanac.jl writes SPK, CK, binary PCK, DSK and EK files, with the data that CSPICE writes from the same input ([Validation](@ref)). A binary kernel holds segments, each of which gives the data of one body or frame over one time span; a writer adds one segment. Every writer follows the pattern open, write, close, with calls named after the kernel:

- **SPK:** [`spkopn`](@ref) creates a file and [`spkopa`](@ref) opens one to append. The writer `spkwNN` writes data type `NN`, for the types 1, 2, 3, 5, 8, 9, 10, 12, 13, 15, 17, 18, 19, 20 and 21; [`spkw10`](@ref) writes two-line elements read by [`getelm`](@ref). Type 14 is written with [`spk14b`](@ref), [`spk14a`](@ref) and [`spk14e`](@ref). [`spkcls`](@ref) closes the file.
- **CK:** [`ckopn`](@ref), then `ckw01`, `ckw02`, `ckw03`, `ckw05` or `ckw06`, or [`ckw04b`](@ref), [`ckw04a`](@ref) and [`ckw04e`](@ref) for type 4, and [`ckcls`](@ref).
- **Binary PCK:** [`pckopn`](@ref), then [`pckw02`](@ref) or [`pckw20`](@ref), or [`pck03b`](@ref), [`pck03a`](@ref) and [`pck03e`](@ref) for type 3, and [`pckcls`](@ref).
- **DSK:** [`dskopn`](@ref), then [`dskmi2`](@ref), which builds the spatial index of a plate model, and [`dskw02`](@ref), which writes the type 2 segment; [`dskcls`](@ref) closes the file.
- **EK:** [`ekopn`](@ref) for a file or [`ekops`](@ref) in memory, then [`ekbseg`](@ref) to start a segment. Rows go in one at a time with [`ekappr`](@ref) and [`ekacec`](@ref), [`ekaced`](@ref) or [`ekacei`](@ref), or whole columns at once with [`ekifld`](@ref), [`ekacld`](@ref) and [`ekffld`](@ref). [`ekcls`](@ref) closes the file.
- **DAF and DAS**, the containers of all these files: [`dafonw`](@ref) and [`dasonw`](@ref) create one, [`dafada`](@ref) and [`dasadd`](@ref) add data, and [`dafcls`](@ref) and [`dascls`](@ref) close it.

As in CSPICE, an SPK, CK or binary PCK writer puts its segment on disk when it returns, except for SPK type 14, CK type 4 and binary PCK type 3: their calls ending in `b` begin a segment, those ending in `a` add data, and the call ending in `e` writes the segment. A DSK or EK file changes on disk when it is closed.

## Write an SPK

[`spkopn`](@ref) creates a file, which must not exist, and returns the handle that the writers take. A file open for write can be loaded, which CSPICE refuses, and a context sees only the segments written before it loaded the file.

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

[`spkobj`](@ref) and [`spkcov`](@ref) read the bodies and the coverage of a file, which need not be loaded:

```@example write
spkcov(path, -77)
```

SPK, CK and binary PCK files are in the DAF (double precision array file) format, and the DAF calls reach their segments directly. The summary of an SPK segment holds 2 doubles (the coverage) and 6 integers (body, center, frame, type and two addresses).

```@example write
daf = dafopr(path)
dafbfs(daf)                                  # begin a forward search
while daffna(daf)                            # move to the next segment
    doubles, integers = dafus(dafgs(daf), 2, 6)
    println(dafgn(daf), ": body ", integers[1], ", center ", integers[2], ", type ", integers[4])
end
dafcls(daf)
```

After [`furnsh`](@ref) loads the file, queries read it. A body without a name is given by its ID code, as an integer or as a string. The epoch is a number, so no leap-seconds kernel is needed.

```@example write
furnsh(path)
state, _ = spkezr("-77", 3600.0, "J2000", "NONE", "399")
kclear()
state[1:3]                                   # km
```

## Build a kernel in memory

A kernel can also live in memory, with no file. This suits states that a program computes (a numerical propagator) or that exist as samples: unlike [`add_ephemeris!`](@ref), which defines a body by a Julia function that runs at every query, a kernel in memory costs at each query what an SPK file costs. The examples use a circular orbit of radius 8000 km around the Earth:

```@example write
r = 8000.0                                   # km
n = sqrt(mu / r^3)                           # rad/s
circular(et) = [r * cos(n * et), r * sin(n * et), 0.0,
                -r * n * sin(n * et), r * n * cos(n * et), 0.0]
nothing # hide
```

[`load_samples!`](@ref) and [`load_function!`](@ref) take the name of the kernel first, unlike `add_ephemeris!`, which takes the function first and the name as a keyword: `load_samples!(name, body, center, frame, ets, states)` and `load_function!(name, f, body, center, frame, t0, t1)`. [`load_samples!`](@ref) loads states at epochs, which queries interpolate with SPK type 13 (Hermite, which uses the velocities; `method = :hermite`, the default) or type 9 (Lagrange; `method = :lagrange`), with polynomials of degree `degree` (7 by default):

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
