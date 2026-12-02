# Ephemeris and rotation tables

An inner loop or a GPU kernel that needs the position of a body many times over a known interval does not have to touch the kernels. A kernel stores the data of a body or a frame in segments, each of which covers one time span, and a segment holds records, each of which holds the coefficients or states of one interval of the time grid of the segment. [`ephemeris_table`](@ref) extracts the position into an [`EphemerisTable`](@ref): one flat array of Chebyshev coefficients on equal intervals, evaluated without loaded kernels, without a search for the segment and the record that cover the epoch, and without the sum over the intermediate centers (from the Moon to the Earth-Moon barycenter to the Earth) that `spkezr` makes.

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

An epoch outside the table throws a [`SpiceError`](@ref) of kind `:spkinsuffdata`, as `spkezr` does for an epoch outside the kernels, so one `catch` with a test of `err.kind` serves both.

!!! warning "Bounds check"
    The test of the epoch is a bounds check, and `@inbounds` removes it, as GPU code requires. `table_position`, `table_state` and `table_jet` propagate `@inbounds` to it, so under `@inbounds` an epoch outside the table gives a wrong value, the extrapolation of the nearest interval, without an error.

## Exact and interpolated tables

For a geometric position in an inertial frame from SPK type 2 data, as in the planetary ephemerides, the table copies the records of the kernel and agrees with `spkpos` to rounding, about 1e-15 relative; the keywords `tol`, `ncoef` and `maxintervals` then have no effect, which is the case of the example above. For a chain of several segments, such as the Moon relative to the Earth (the Moon and the Earth relative to the Earth-Moon barycenter), the table adds their records in this way when every record boundary of the chain falls on a boundary of the shortest record, as in the DE ephemerides.

In the other cases (a rotating frame, an aberration correction, other SPK types), the table interpolates, doubling the number of intervals until the measured error is below `tol` (km), and `maxerr` records that error. With `tol` given, the call throws when `maxintervals` intervals do not bring the error below `tol`. Without `tol`, the goal is 1e-12 times the largest distance in the table, and the call also stops when one more doubling no longer divides the error by four, because the source limits the accuracy; `maxerr` can then be above that goal. [`ephemeris_table`](@ref) gives the exact conditions.

The velocity of a table is always the derivative of its position, so it can differ from the velocity of `spkezr` with an `LT` correction, or for the SPK types whose velocity is not the derivative of their position ([Differences from `spkezr` and `sxform`](@ref "Differences from spkezr and sxform")).

## Rotation tables

[`rotation_table`](@ref) does for `pxform` what `ephemeris_table` does for `spkpos`, by interpolating the nine elements of the matrix. [`table_rotation`](@ref) returns the matrix, and [`table_rotation_jet`](@ref) the matrix and its derivatives.

```@example tab
rtab = rotation_table("J2000", "IAU_EARTH", t0, t1)
maximum(abs, table_rotation(rtab, et) - pxform("J2000", "IAU_EARTH", et))
```

The matrix is not orthogonalized again, so its distance from orthogonality is of the order of the error of the table. Over 400 days with the default arguments, as for the position tables below, the error, the Frobenius norm of the difference of the matrices, was about 2e-12 for `IAU_MOON` relative to J2000 and about 4e-11 for `IAU_EARTH` ([Known limits of accuracy](@ref)).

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

The first two rows copy the records, and their error is the rounding of a distance of up to 1.5e8 km. The `IAU_EARTH` and `LT+S` rows stop at the limits in [Known limits of accuracy](@ref), and the `Float32` row at the precision of the coefficients. On one CPU thread, a table was 4 to 15 times faster than `spkezr` for the same state.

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

The type of the coefficient array is a parameter of the table type, so Adapt.jl can replace a `Vector` with a device array, and its evaluation is plain arithmetic that compiles in a GPU kernel. The stored bounds stay `Float64` even with `Float32` coefficients, and the offset of a `Float64` epoch from its interval is computed in `Float64`, because a `Float32` count of seconds past J2000 resolves only about a minute. `adapt` keeps the element type of the coefficients, whereas `CUDA.cu` converts them to `Float32`, with the error of the last row of the table above. Below, `epochs` is a vector of `Float64`.

```julia
using CUDA, Adapt

gpu = adapt(CuArray, tab)                   # Float64 coefficients
gpu32 = cu(tab)                             # Float32 coefficients
states = map(et -> @inbounds(table_state(gpu, et)), CuArray(epochs))
```
