# Contexts and threads

Every call that reads kernels takes an optional [`SpiceContext`](@ref), and uses [`default_context`](@ref) without one. In place of a context, it also accepts a [`KernelSet`](@ref), the immutable snapshot that `KernelSet(ctx)` returns; the exceptions are the calls that change a context or its settings, which [Kernels, contexts and the kernel pool](@ref) lists. A program with one set of kernels never needs to name a context, on any number of threads.

## Create a context

Contexts are independent of each other. Use one per version of an ephemeris, or one per mission.

```@example ctx
using Almanac, SPICEKernels

kernels = [naif0012_tls(), de440s(), pck00011()]
mission = SpiceContext()
other = SpiceContext()
foreach(k -> furnsh(mission, k), kernels)

(ktotal(mission, "ALL"), ktotal(other, "ALL"))  # the other context is still empty
```

## Call from many threads

A call reads an immutable snapshot of the context and takes no lock, so any number of threads can use one context at once:

```@example ctx
et = str2et(mission, "2025 MAR 01 12:00:00 UTC")
epochs = et .+ range(0, 86400; length=10_000)
distance = Vector{Float64}(undef, length(epochs))

Threads.@threads for i in eachindex(epochs)
    position, _ = spkpos(mission, "MOON", epochs[i], "J2000", "LT+S", "EARTH")
    distance[i] = vnorm(position)
end

extrema(distance)                           # km
```

[`furnsh`](@ref), [`unload`](@ref) and the calls that change the pool ([`pdpool`](@ref), [`ldpool`](@ref), ...) may run while other threads make calls. Each of them replaces the snapshot in one step, so a call sees the kernels before or after the change, never a mixture, and two changes of one context from different threads run one after the other, so that both take effect. Two consecutive calls can therefore see different kernels; to make several calls see the same kernels, take `ks = KernelSet(ctx)` once and pass `ks` to each of them. A snapshot holds the kernels and the pool but not the settings of the context ([`timdef`](@ref), [`gfstol`](@ref), [`dskstl`](@ref)): a call on `ks` uses the default value of each setting, whatever `ctx` holds, and leaves the settings of `ctx` unchanged.

## Prepare a query for many epochs

[`state_query`](@ref) and [`rotation_query`](@ref) resolve the names, the frame and the correction once, on the current snapshot. A state query `q` gives the result of [`spkezr`](@ref) as `q(t)` and that of [`spkpos`](@ref) as `spkpos(q, t)`, bit for bit, as a tuple `(state, lt)` or `(position, lt)` with the light time `lt` (s), and a rotation query `rq` gives the matrix of [`pxform`](@ref) as `rq(t)`; the docstrings of the two queries give the other calls that take them. The query keeps its snapshot even if another thread loads a kernel.

```@example ctx
q = state_query(mission, "MOON", "J2000", "LT+S", "EARTH")

positions = [spkpos(q, t)[1] for t in epochs]
q(epochs[1]) == spkezr(mission, "MOON", epochs[1], "J2000", "LT+S", "EARTH")
```

To see kernels loaded later, make a new query.

## Share objects between threads

A file handle (from `dafopr`, `dasopr`, `spkopn`, ...) and a [`Window`](@ref) that is being changed must not be used from two threads at once. Snapshots ([`KernelSet`](@ref)), queries ([`StateQuery`](@ref), [`RotationQuery`](@ref)) and tables ([`EphemerisTable`](@ref), [`RotationTable`](@ref)) are immutable, and safe to share.
