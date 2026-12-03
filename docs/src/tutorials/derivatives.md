# Time derivatives

CSPICE gives a position and its velocity. Almanac.jl gives derivatives of any order, either from a direct call or by automatic differentiation of the ordinary calls, and the two agree to rounding. Both give the derivative of the result of the call, except for the SPK types whose velocity is not the derivative of their position, where order 1 of a geometric position is that velocity ([Differences from `spkezr` and `sxform`](@ref "Differences from spkezr and sxform")).

## Differentiate with `spkder` and `pxder`

[`spkder`](@ref)`(targ, et, ref, [abcorr,] obs, Val(N))` returns a position and its first `N` derivatives with respect to the epoch, in seconds past J2000 TDB; the aberration correction `abcorr` is optional and goes before the observer. [`pxder`](@ref)`(from, to, et, Val(N))` returns a rotation and its first `N` derivatives. The order is passed as `Val(N)`, so the result is a tuple of static arrays, and with a `Float64` epoch the call allocates no memory under the condition that the docstring of [`spkezr`](@ref) gives.

```@example der
using Almanac, SPICEKernels

furnsh(naif0012_tls())
furnsh(de440s())
furnsh(pck00011())

et = str2et("2025 MAR 01 12:00:00 UTC")
position, velocity, acceleration = spkder("MOON", et, "J2000", "EARTH", Val(2))
acceleration                                # geometric, km/s²
```

With an aberration correction:

```@example der
spkder("MOON", et, "J2000", "LT+S", "EARTH", Val(2))[3]    # apparent, km/s²
```

```@example der
rotation, rate = pxder("J2000", "IAU_EARTH", et, Val(1))
rate[1, 1]                                  # 1/s
```

For polynomial data, every order is the exact derivative of a polynomial: of the Chebyshev polynomials that SPK types 2, 3, 14 and 20 and binary PCK store, of the interpolating polynomial that the evaluation builds from the states that types 8, 9, 12, 13, 18 and 19 store, and of the polynomial that it builds from the difference lines (modified difference arrays) of types 1 and 21. For the types that give the velocity separately ([listed below](@ref "Differences from spkezr and sxform")), the derivatives from order 1 on are those of the velocity polynomial. For the other types and for frames defined by formulas, the algorithm is evaluated on truncated Taylor series ([Taylor numbers](@ref "Epoch types and thread safety")), which gives its derivatives without finite differences.

## Differentiate with ForwardDiff

With ForwardDiff.jl loaded, the epoch can be a `ForwardDiff.Dual` in these calls:

- states: `spkezr`, `spkpos`, `spkgeo`, `spkssb`, `spkez`, `spkezp`, `spkgps`, `spkltc`, `spkaps`, `spkapo`, `spkacs`, `spkcpo`, `spkcpt`, `spkcvo`, `spkcvt`;
- rotations: `pxform`, `sxform`, `pxfrm2`;
- `spkder`, `pxder`, and the evaluation of an [`EphemerisTable`](@ref) or a [`RotationTable`](@ref);
- prepared queries: `q(t)` and `spkpos(q, t)` for a [`StateQuery`](@ref), `rq(t)` and `sxform(rq, t)` for a [`RotationQuery`](@ref);
- surface calls: `subpnt`, `subslr`, `sincpt`, `ilumin`, `illumg`, `illumf`, `phaseq`, `azlcpo`;
- time conversions: `unitim`, whose derivative includes the rate of the periodic term of TDB − TT, and `deltet`, whose derivative is 0, because, as in CSPICE, it evaluates the periodic term at the epoch rounded to the nearest second;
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
DI.derivative(range_km, AutoEnzyme(), et)   # km/s, Enzyme in forward mode
DI.derivative(range_km, AutoEnzyme(mode = Enzyme.Reverse), et)
DI.gradient(ts -> sum(range_km, ts), AutoZygote(), [et, et + 3600])
DI.second_derivative(range_km, DI.SecondOrder(AutoForwardDiff(), AutoZygote()), et)  # km/s²
```

For `DI.derivative`, `AutoEnzyme()` selects the forward mode of Enzyme, and `AutoEnzyme(mode = Enzyme.Reverse)` the reverse mode. Reverse mode is faster when one number depends on many epochs, as in the gradient over two epochs above.

For a second derivative, as in the last line, ForwardDiff differentiates the first derivative that another package computes, and that package must accept dual numbers: Zygote, ReverseDiff or Enzyme in forward mode, but not Mooncake, Tracker or Enzyme in reverse mode.

!!! warning "Compiled tapes of ReverseDiff"
    ReverseDiff must record the operations again at each call, which `AutoReverseDiff()` does by default. A tape that it records once and compiles (`AutoReverseDiff(compile = true)`) repeats the operations of the first epoch at every later epoch, with the same record of the kernel (the block of data that covers one time interval), and so gives wrong values at an epoch in another record.

## Differences from `spkezr` and `sxform`

Order 0 of [`spkder`](@ref) is the position of `spkezr`, and order 0 of [`pxder`](@ref) is the result of `pxform`; each higher order is the derivative of that result with respect to the epoch, except for the SPK types whose velocity is not the derivative of their position: types 3, 8, 9 and 14, and the subtypes 0 and 1 of types 18 and 19, which store or interpolate the velocity separately, and types 10 (SGP4) and 15 (precessing conic, a conic orbit whose node and periapsis turn at constant rates), whose formulas give a velocity of their own. For these types, order 1 of a geometric position is that velocity, as in `spkezr`, and the higher orders are its derivatives.

!!! warning "Velocity of these SPK types"
    For SPK types 3, 8, 9, 10, 14 and 15, and the subtypes 0 and 1 of types 18 and 19, automatic differentiation of `spkpos` returns the stored or computed velocity, not the derivative of the position.

The docstring of [`spkder`](@ref) gives the function that is differentiated for each aberration correction.

Where CSPICE approximates a rate, its result differs from order 1. With the `LT` corrections, CSPICE takes the rate of the light time from the light-time equation as if the light time had converged, so the velocity of `spkezr` differed from order 1 by up to 8e-9 relative in inertial frames and 7e-8 in body-fixed frames with `de440s.bsp`; with `+S`, it takes the acceleration of the observer from a difference of velocities 1 s apart, which gave less than 1e-13 relative.

The derivative block of `sxform` follows the rates of CSPICE, not the derivative of the rotation, for CK frames, some dynamic frames and switch frames; the docstring of [`pxder`](@ref) lists them. A *dynamic frame* is a frame that a frame kernel defines from the geometry of bodies, such as a frame aligned with the direction to the Sun. A *switch frame* is aligned, at each epoch, with the first frame of a list that has data at that epoch.

### Smoothness at record boundaries

A derivative is only as smooth as the data. At the boundary between two SPK records, the geometric position is continuous to rounding, and higher derivatives can jump. Aberration-corrected positions also have small steps there; see [Known limits of accuracy](@ref).
