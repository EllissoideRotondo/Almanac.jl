# Time derivatives

Almanac.jl gives time derivatives of any order, either from a direct call or by automatic differentiation (AD) of the ordinary calls; the derivatives of the two agree to rounding. [Differences from `spkezr` and `sxform`](@ref "Differences from spkezr and sxform") gives the cases where the velocity of `spkezr` or the rate of `sxform` is not the derivative of the position or of the rotation.

## Differentiate with `spkder` and `pxder`

[`spkder`](@ref)`(targ, et, ref, [abcorr,] obs, Val(N))` returns a position and its first `N` derivatives with respect to the epoch, in seconds past J2000 TDB; the aberration correction `abcorr` is optional and goes before the observer. [`pxder`](@ref)`(from, to, et, Val(N))` returns a rotation and its first `N` derivatives. The result is a tuple of static arrays.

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

Each order above 0 is the exact derivative of the evaluation of a *record* of the kernel, the block of data that covers one time interval, computed without finite differences; [Differences from `spkezr` and `sxform`](@ref "Differences from spkezr and sxform") gives the exceptions.

## Differentiate with ForwardDiff

With ForwardDiff.jl loaded, the epoch can be a `ForwardDiff.Dual` in these calls:

- states: `spkezr`, `spkpos`, `spkgeo`, `spkssb`, `spkez`, `spkezp`, `spkgps`, `spkltc`, `spkaps`, `spkapo`, `spkacs`, `spkcpo`, `spkcpt`, `spkcvo`, `spkcvt`;
- rotations: `pxform`, `sxform`, `pxfrm2`;
- `spkder`, `pxder`, and the evaluation of an [`EphemerisTable`](@ref) or a [`RotationTable`](@ref);
- prepared queries: `q(t)` and `spkpos(q, t)` for a [`StateQuery`](@ref), `rq(t)` (the matrix of `pxform`) and `sxform(rq, t)` for a [`RotationQuery`](@ref);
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

The same calls can be differentiated with Enzyme.jl, Mooncake.jl, Zygote.jl (and other users of ChainRulesCore.jl), ReverseDiff.jl and Tracker.jl. Loading the AD package is enough, and every package returns the derivative that ForwardDiff returns. [DifferentiationInterface.jl](https://github.com/JuliaDiff/DifferentiationInterface.jl) selects a package by its backend type:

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

Reverse mode is faster when one number depends on many epochs, as in the gradient above. For a second derivative, as in the last line, ForwardDiff differentiates the first derivative that another package computes, and that package must accept dual numbers: Zygote, ReverseDiff or Enzyme in forward mode, but not Mooncake, Tracker or Enzyme in reverse mode. Mooncake gives a second derivative in forward mode over its own reverse mode, `DI.SecondOrder(AutoMooncakeForward(), AutoMooncake())`.

!!! warning "Compiled tapes of ReverseDiff"
    A tape compiled with `AutoReverseDiff(compile = true)` repeats the operations of the first epoch, with its record of the kernel, and gives wrong values at an epoch in another record. Use `AutoReverseDiff()`, which records the operations again at each call.

!!! warning "Broadcasts under Tracker"
    A broadcast whose results are not numbers, such as `spkpos.(q, ts)` over a vector of epochs, returns an array that Tracker does not track, and the gradient then leaves out the result. Use `map(t -> spkpos(q, t), ts)` or a comprehension. The array methods of the tables are not affected.

## Differences from `spkezr` and `sxform`

Order 0 of [`spkder`](@ref) is the position of `spkezr`, and order 0 of [`pxder`](@ref) is the result of `pxform`; each higher order is the derivative of that result with respect to the epoch, except for the SPK types whose velocity is not the derivative of their position. These are types 3, 8, 9 and 14 and the subtypes 0 and 1 of types 18 and 19, which store or interpolate the velocity separately, and types 10 (SGP4) and 15 (precessing conic), whose formulas give a velocity of their own. For these types, order 1 of a geometric position is that velocity, as in `spkezr`, and the higher orders are its derivatives.

!!! warning "Velocity of these SPK types"
    For the SPK types listed above, automatic differentiation of `spkpos` returns the stored or computed velocity, not the derivative of the position.

The docstring of [`spkder`](@ref) gives the function that is differentiated for each aberration correction. Where CSPICE approximates a rate, the velocity of `spkezr` differs from order 1; with `de440s.bsp`, the largest relative differences were these:

| Correction | Approximation in CSPICE | Relative difference |
|:---|:---|:---|
| `LT` corrections | rate of the light time as if the light time had converged | 8e-9 in inertial frames, 7e-8 in body-fixed frames |
| `+S` | acceleration of the observer from velocities 1 s apart | below 1e-13 |

A *dynamic frame* is a time-dependent frame that a frame kernel defines by parameters or formulas, such as a frame aligned with the direction to the Sun or the true equator and equinox of date; a *switch frame* takes, at each epoch, the orientation of the highest-priority frame of its list (the last listed) whose time interval holds the epoch and that has data there. In CK frames, binary PCK type 3 frames, some dynamic frames and the switch frames over these, which the table of [`pxder`](@ref) lists, the lower-left 3×3 block of the state transformation matrix of `sxform`, the rate of the rotation, follows the rates of CSPICE and is not the derivative of the rotation. Automatic differentiation of `sxform` returns that block as its value and order 2 of `pxder` as its derivative.

A state in these frames takes the same rate, so the velocity of `spkezr` is not the derivative of its position. Order 1 of `spkder` and automatic differentiation of `spkpos` give the exact derivative; automatic differentiation of `spkezr` returns the velocity of `spkezr` as its value and the exact acceleration as its derivative.

### Smoothness at record boundaries

A derivative is only as smooth as the data. At the boundary between two SPK records, the geometric position and velocity are continuous to rounding in kernels whose records are fitted to agree there, such as the DE ephemerides, and the acceleration and higher derivatives can jump. Aberration-corrected positions also have small steps there; see [Validation](@ref).
