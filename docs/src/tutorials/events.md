# Find events

The geometry finder (GF) finds the times when a geometric condition is met: a quantity is equal to, less than or greater than a reference value, or is at a local or absolute extremum. Each search runs over a confinement window and returns a result window, the times at which the condition holds.

## Load the kernels

```@example gf
using Almanac, SPICEKernels

furnsh(naif0012_tls())
furnsh(de440s())
furnsh(pck00011())
```

## Define the search window

A [`Window`](@ref) is a sorted list of disjoint intervals of epochs, in seconds past J2000 TDB. [`wninsd!`](@ref) adds an interval, [`wncard`](@ref) counts the intervals, and [`wnfetd`](@ref) returns the interval at a given 1-based index.

```@example gf
start = str2et("2025 MAR 01 00:00:00 TDB")
search = Window()
wninsd!(search, start, start + 31 * 86400.0)
wncard(search)
```

## Choose the step

A search samples each interval of the confinement window at the step size: for a
quantity, the sign of its rate of change; for a condition such as an occultation, its
state. A change between two samples brackets a root, which a refinement process locates
to within the convergence tolerance `tol` (s), 1 µs by default. The keyword `tol` sets it
for one search, as in `gfdist(...; tol = 1e-3)`, and [`gfstol`](@ref) changes the default
of a context. The step size affects the completeness of the results, not their
precision: a step that is too long misses events without warning. The step must be
shorter than:

- for a search on a quantity (`gfdist`, `gfposc`, `gfuds`, ..., with any relation):
  the shortest interval on which the quantity is monotone increasing or decreasing;
- for a search on a condition that is true or false (`gfoclt`, `gftfov`, `gfudb`, ...):
  the shortest interval on which the condition is true, and the shortest gap between
  two such intervals.

## Find perigees

[`gfdist`](@ref) searches on the distance between two bodies. The relation `"LOCMIN"` finds its local minima, here the perigees of the Moon. `"LOCMIN"` uses neither the reference value nor the adjustment. The distance of the Moon is monotone for about two weeks at a time, so a step of one day is enough:

```@example gf
# target, correction, observer, relation, reference value, adjustment, step (s), window
perigees = gfdist("MOON", "NONE", "EARTH", "LOCMIN", 0.0, 0.0, 86400.0, search)

for i in 1:wncard(perigees)
    t, _ = wnfetd(perigees, i)
    distance = vnorm(spkpos("MOON", t, "J2000", "NONE", "EARTH")[1])
    println(timout(t, "YYYY Mon DD HR:MN ::TDB"), "   ", round(distance; digits=1), " km")
end
```

## Find eclipses

[`gfoclt`](@ref) finds when one body hides another from an observer. The Moon is in the shadow of the Earth when the Earth occults the Sun as seen from the Moon. The type `"ANY"` finds when the center of the Moon is in the penumbra or the umbra, and `"FULL"` when it is in the umbra; [`wnsumd`](@ref)`(w)[1]` is the total duration of a window `w`:

```@example gf
shadow = gfoclt("ANY", "EARTH", "ELLIPSOID", "IAU_EARTH",
    "SUN", "ELLIPSOID", "IAU_SUN", "LT", "MOON", 600.0, search)
umbra = gfoclt("FULL", "EARTH", "ELLIPSOID", "IAU_EARTH",
    "SUN", "ELLIPSOID", "IAU_SUN", "LT", "MOON", 600.0, search)
(umbra_start = timout(wnfetd(umbra, 1)[1], "YYYY Mon DD HR:MN ::TDB"),
    shadow_hours = wnsumd(shadow)[1] / 3600, umbra_hours = wnsumd(umbra)[1] / 3600)
```

## Search on a coordinate

[`gfposc`](@ref) searches on one coordinate of a position, here a declination of the Moon above 20°. The arguments after the relation are the reference value, the adjustment and the step size.

```@example gf
north = gfposc("MOON", "J2000", "NONE", "EARTH", "RA/DEC", "DECLINATION",
    ">", deg2rad(20), 0.0, 21600.0, search)
(wncard(north), wnsumd(north)[1] / 86400)    # intervals, days
```

## Search on a function of your own

[`gfuds`](@ref) searches on any scalar function of time. It also needs a function that tells whether the first one decreases at an epoch. [`uddc`](@ref) derives it from a numerical derivative over the given interval.

```@example gf
speed(t) = vnorm(spkezr("MOON", t, "J2000", "NONE", "EARTH")[1][4:6])
fast = gfuds(speed, t -> uddc(speed, t, 60.0), ">", 1.05, 0.0, 21600.0, search)
wncard(fast)                                # intervals with a speed above 1.05 km/s
```

## Find when the Moon is above the horizon

[`azlcpo`](@ref) gives the range, azimuth and elevation of a target seen from a site on a body, and their rates. Its elevation rate tells whether the elevation decreases, so [`gfuds`](@ref) needs no numerical derivative. The site below is at 35.25° N, 116.79° W, 1 km above the ellipsoid of the Earth, the flags `false, true` measure the azimuth from north toward east and the elevation upward from the horizon, and the search finds when the Moon is more than 10° above its horizon:

```@example gf
radii = bodvrd("EARTH", "RADII")
site = georec(deg2rad(-116.79), deg2rad(35.25), 1.0, radii[1], (radii[1] - radii[3]) / radii[1])
azel(t) = azlcpo("ELLIPSOID", "MOON", t, "LT+S", false, true, site, "EARTH", "IAU_EARTH")[1]
up = gfuds(t -> azel(t)[3], t -> azel(t)[6] < 0, ">", deg2rad(10), 0.0, 3600.0, search)
(wncard(up), wnsumd(up)[1] / 86400)          # intervals, days
```

## Search on several threads

Every search takes the keyword `threads`, `false` by default. With `threads=true` a search processes intervals on separate threads, and its result does not change.

- Every search runs the intervals of its confinement window in parallel.
- `"="`, `"<"`, `">"`, and `"ABSMIN"` or `"ABSMAX"` with a nonzero adjustment, first find the intervals on which the quantity only increases or only decreases, and then run in parallel on those, so they gain even on a window of one interval.
- Other extrema, occultations and field-of-view searches gain nothing on a window of one interval.

The functions given to `gfuds` or `gfudb` are then called concurrently, so they must be thread-safe.
