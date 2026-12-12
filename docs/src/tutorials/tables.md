# Ephemeris and rotation tables

An inner loop that needs the position of a body many times over a known interval can read it from a table instead of the kernels. [`ephemeris_table`](@ref) stores the position in an [`EphemerisTable`](@ref), an array of Chebyshev coefficients on equal intervals, whose evaluation needs no loaded kernels and no search for a segment, and which can be copied to a GPU.

## Build and evaluate an ephemeris table

```@example tab
using Almanac, SPICEKernels

furnsh(naif0012_tls())
furnsh(de440s())
furnsh(pck00011())

t0 = str2et("2025 MAR 01 12:00:00 UTC")
t1 = t0 + 86400.0
tab = ephemeris_table("MOON", t0, t1, "J2000", "NONE", "EARTH")
(tab.nint, tab.ncoef, tab.maxerr)           # intervals, coefficients per interval, measured error (km)
```

[`table_position`](@ref), [`table_state`](@ref) and [`table_jet`](@ref) return the position, the state, and the jet: the position with its time derivatives of orders 0 to `N`.

```@example tab
et = t0 + 3600.0
table_state(tab, et) - spkezr("MOON", et, "J2000", "NONE", "EARTH")[1]
```

```@example tab
position, velocity, acceleration = table_jet(tab, et, Val(2))
acceleration                                # km/s²
```

Epochs can be `ForwardDiff.Dual` numbers, also on the GPU.

An epoch outside the table throws a [`SpiceKindError`](@ref) of kind `:spkinsuffdata`. For an epoch outside the kernels, `spkezr` throws a [`SpkInsufficientDataError`](@ref) of the same kind, so a handler for both tests `kind`.

!!! warning "Bounds check"
    For one epoch, the test of the epoch is a bounds check, and `@inbounds` removes it, as GPU code requires. `table_position`, `table_state` and `table_jet` propagate `@inbounds` to it, so under `@inbounds` an epoch outside the table gives a wrong value, the extrapolation of the nearest interval, without an error. The calls on an array of epochs test the smallest and the largest epoch once, before they evaluate each epoch without the bounds check, and need no `@inbounds`.

## Exact and interpolated tables

For a geometric position in an inertial frame from SPK type 2 data, as in the planetary ephemerides, the table takes the time intervals of the [records](@ref "Differentiate with spkder and pxder") of the kernel and interpolates on each a polynomial of their degree, which reproduces the record and agrees with `spkpos` to rounding, about 1e-15 relative; the keywords `tol`, `ncoef` and `maxintervals` then have no effect. Where the position is the sum of several segments, such as the Moon relative to the Earth through the Earth-Moon barycenter in the example above, the table does the same on the intervals of the shortest record, provided that every record boundary of the segments falls on one of them, as in the DE ephemerides. Such a table covers whole records, so it can be wider than `t0` to `t1`; [`table_span`](@ref) gives its bounds.

In the other cases (a rotating frame, an aberration correction, other SPK types), the table interpolates, and `maxerr` is its measured error in km. With `tol` (km), the result has `maxerr <= tol` or the call throws a [`SpiceError`](@ref) of kind `:noconvergence`; without `tol`, `maxerr` can be above the default goal where the kernels limit the accuracy. The docstring of [`ephemeris_table`](@ref) gives the goal and the stopping rule.

The velocity of a table is always the derivative of its position, so it can differ from the velocity of `spkezr` with an `LT` correction, in the frames where `sxform` takes its rate from the formulas of CSPICE and not from the derivative of the rotation (CK frames, binary PCK type 3 frames, some dynamic frames), or for the SPK types whose velocity is not the derivative of their position ([Differences from `spkezr` and `sxform`](@ref "Differences from spkezr and sxform")).

## Rotation tables

[`rotation_table`](@ref) does for `pxform` what `ephemeris_table` does for `spkpos`, by interpolating the nine elements of the matrix. [`table_rotation`](@ref) returns the matrix, and [`table_rotation_jet`](@ref) the matrix and its derivatives.

```@example tab
rtab = rotation_table("J2000", "IAU_EARTH", t0, t1)
maximum(abs, table_rotation(rtab, et) - pxform("J2000", "IAU_EARTH", et))
```

The matrix is not orthogonalized again, so its distance from orthogonality is of the order of the error of the table. Over 400 days with the default arguments, the Frobenius norm of the error was about 2e-12 for `IAU_MOON` and 4e-11 for `IAU_EARTH`, both relative to J2000 ([Known limits of accuracy](@ref)).

## Measured accuracy

The table below gives the largest difference from the kernels over 400 days of `de440s.bsp`, with the default tolerance unless stated.

| Case | Intervals | Error (km) |
|---|---:|---:|
| Moon relative to Earth, J2000, `NONE` | 101 | 2.4e-10 |
| Earth relative to Sun, ECLIPJ2000, `NONE` | 101 | 1.2e-7 |
| Moon relative to Earth, J2000, `LT+S` | 128 | 4.3e-6 |
| Earth relative to Moon, MOON_PA (principal axes of the Moon), `NONE`, `tol=1e-6` | 1024 | 4.2e-7 |
| Sun relative to Earth, IAU_EARTH, `NONE` | 1024 | 3.3e-3 |
| Earth relative to Sun, J2000, `Float32` coefficients | 101 | 16 |

The first two rows reproduce the records, and their error is the rounding of a distance of up to 1.5e8 km. The `IAU_EARTH` and `LT+S` rows stop at the limits in [Known limits of accuracy](@ref), and the `Float32` row at the precision of the coefficients.

## Save a table as a kernel

[`table_to_spk`](@ref) writes a table built with the correction `"NONE"` to an SPK file as one segment of type 2. The `spkezr` of Almanac.jl or of CSPICE then returns the state of the table to rounding: 2e-16 relative, measured for the Moon seen from the Earth over 200 days.

```@example tab
path = joinpath(mktempdir(), "table.bsp")
handle = spkopn(path, "from a table", 0)
table_to_spk(handle, tab, "Moon from a table")
spkcls(handle)
spkobj(path)
```

## Evaluate on a GPU

Adapt.jl copies a table to a device array, and its evaluation compiles in a GPU kernel. `adapt` keeps the element type of the coefficients, whereas `CUDA.cu` converts them to `Float32`, with the error of the last row of the table above. Pass the epochs as `Float64` even with `Float32` coefficients: a `Float32` count of seconds past J2000 resolves only about a minute, so the table keeps its bounds and computes the offset of an epoch in `Float64`. Given an array of epochs, `table_position`, `table_state`, `table_jet` and the calls of rotation tables return an array of the same type, here a `CuArray` of `SVector`s, whereas a kernel written by hand calls the form on one epoch under `@inbounds`.

```julia
using CUDA, Adapt

gpu = adapt(CuArray, tab)                   # Float64 coefficients
gpu32 = cu(tab)                             # Float32 coefficients
epochs = CuArray(collect(range(t0, t1; length = 10_000)))   # Float64, inside the table
states = table_state(gpu, epochs)
```
