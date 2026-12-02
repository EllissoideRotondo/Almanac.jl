# Time derivatives

CSPICE gives a position and its velocity. Almanac.jl gives derivatives of any order, either from a direct call or by automatic differentiation of the ordinary calls. The direct calls and automatic differentiation agree to rounding.

## Differentiate with `spkder` and `pxder`

[`spkder`](@ref) returns a position and its first `N` derivatives with respect to the epoch, in seconds past J2000 TDB, and [`pxder`](@ref) a rotation and its first `N` derivatives. The order is passed as `Val(N)`, so the result is a tuple of static arrays and the call does not allocate.

```@example der
using Almanac, SPICEKernels

furnsh(naif0012_tls())
furnsh(de440s())
furnsh(pck00011())

et = str2et("2025 MAR 01 12:00:00 UTC")
position, velocity, acceleration = spkder("MOON", et, "J2000", "EARTH", Val(2))
acceleration                                # geometric, km/s²
```

An aberration correction goes before the observer:

```@example der
spkder("MOON", et, "J2000", "LT+S", "EARTH", Val(2))[3]    # apparent, km/s²
```

```@example der
rotation, rate = pxder("J2000", "IAU_EARTH", et, Val(1))
rate[1, 1]                                  # 1/s
```

## Differentiate with ForwardDiff

With ForwardDiff.jl loaded, the epoch can be a `ForwardDiff.Dual` in these calls:

- states: `spkezr`, `spkpos`, `spkgeo`, `spkssb`, `spkez`, `spkezp` and `spkgps`, `spkltc`, `spkaps`, `spkapo`, `spkacs`, `spkcpo`, `spkcpt`, `spkcvo`, `spkcvt`;
- rotations: `pxform`, `sxform`, `pxfrm2`;
- `spkder`, `pxder`, and the evaluation of an [`EphemerisTable`](@ref) or a [`RotationTable`](@ref);
- surface calls: `subpnt`, `subslr`, `sincpt`, `ilumin`, `illumg`, `illumf`, `phaseq`, `azlcpo`;
- time conversions: `unitim`, `deltet` (its derivative is 0: as in CSPICE, `deltet` rounds the epoch to the nearest second before it evaluates the periodic term);
- ellipsoid and conic calls: `nearpt` with a dual point or semi-axes, `prop2b` and `conics` with a dual time.

The other calls (`limbpt`, `termpt`, `tangpt`, `occult`, `fovtrg`, `et2lst`, ...) throw a [`SpiceError`](@ref) of kind `:badarg` for a `Dual`. An event search cannot be differentiated: its windows hold `Float64` epochs.

A function built from these calls can be differentiated as a whole. The derivative below includes the change of the light time:

```@example der
using ForwardDiff

apparent(t) = spkpos("MOON", t, "IAU_EARTH", "LT+S", "EARTH")[1]
ForwardDiff.derivative(apparent, et)        # km/s in the rotating frame
```

## Differentiate with other AD packages

The same calls can be differentiated with Enzyme.jl, Mooncake.jl, Zygote.jl (and other users of ChainRulesCore.jl), ReverseDiff.jl and Tracker.jl. Loading the package is enough: a package extension of Almanac.jl, code that Julia loads when both packages are loaded, gives it the analytical derivatives, and every package returns the derivative that ForwardDiff returns. [DifferentiationInterface.jl](https://github.com/JuliaDiff/DifferentiationInterface.jl) selects a package by its backend type:

```julia
import DifferentiationInterface as DI
using ADTypes: AutoEnzyme, AutoForwardDiff, AutoZygote
import Enzyme, ForwardDiff, Zygote
using LinearAlgebra: norm

range_km(t) = norm(spkpos("MOON", t, "J2000", "LT+S", "EARTH")[1])
DI.derivative(range_km, AutoEnzyme(), et)   # km/s
DI.gradient(ts -> sum(range_km, ts), AutoZygote(), [et, et + 3600])
DI.second_derivative(range_km, DI.SecondOrder(AutoForwardDiff(), AutoZygote()), et)  # km/s²
```

Reverse mode is faster when one number depends on many epochs, as in the gradient over two epochs above. For a second derivative, as in the last line, ForwardDiff differentiates the first derivative that another package computes, and that package must accept dual numbers: Zygote, ReverseDiff or Enzyme in forward mode, but not Mooncake, Tracker or Enzyme in reverse mode. ReverseDiff must record the operations again at each call, which `AutoReverseDiff()` does by default. A tape that it records once and compiles (`AutoReverseDiff(compile = true)`) repeats the operations of the first epoch at every later epoch, with the same segment (the block of data of one body or frame over one time span in a kernel) and the same record (a set of coefficients or states for one time step of a segment), and so gives wrong values at an epoch in another record.

## Differences from `spkezr` and `sxform`

Order 0 of [`spkder`](@ref) and [`pxder`](@ref) is the result of `spkpos` and `pxform`, and each higher order is the derivative of that result with respect to the epoch, except for the SPK types that store the velocity separately, such as type 9: there order 1 of a geometric position is the stored velocity, as in `spkezr`, and the higher orders are its derivatives. The docstring of [`spkder`](@ref) gives the function that is differentiated for each aberration correction.

Where CSPICE approximates a rate, its result differs from order 1. With the `LT` corrections, CSPICE takes the rate of the light time from the converged light-time equation, although it does not iterate to convergence, so the velocity of `spkezr` differed from order 1 by up to 8e-9 relative in inertial frames and 7e-8 in body-fixed frames with `de440s.bsp`; with `+S`, it takes the acceleration of the observer from a difference of velocities 1 s apart, which gave less than 1e-13 relative. The derivative block of `sxform` follows the rates of CSPICE for CK frames, some dynamic frames and switch frames, which the docstring of [`pxder`](@ref) lists.

### Smoothness at record boundaries

For polynomial data (SPK types 2, 3, 8, 9, 12, 13, 14, 18, 19, 20 and binary PCK), every order is the exact derivative of a polynomial of the segment: of the position polynomial, or, for the types that store the velocity separately, of the velocity polynomial from order 1 on. For other types and for frames defined by formulas, the algorithm is evaluated on truncated Taylor series, which gives its derivatives without finite differences.

Either way, a derivative is only as smooth as the data. At the boundary between two SPK records, the geometric position is continuous to rounding, and higher derivatives can jump. Aberration-corrected positions also have small steps there; see [Known limits of accuracy](@ref).
