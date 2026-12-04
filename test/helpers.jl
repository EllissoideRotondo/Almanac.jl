# Shared helpers of the test groups. CSPICE has one process-wide kernel state and is not
# thread safe, so each group calls `oracle_load` once and never calls SPICE.jl from a task.

using Test, Random, LinearAlgebra, Printf
using StaticArrays
using Almanac
import SPICE

include("kernels.jl")
using .Kernels: Kernels

"Seed of every random sample; change it with the environment variable ALMANAC_TEST_SEED."
const SEED = parse(Int, get(ENV, "ALMANAC_TEST_SEED", "20261011"))

"""
True for the exhaustive run (environment variable ALMANAC_TEST_FULL=1). The default
run has a budget of 120 s for all groups together; a group keeps its large samples,
long search spans and large files for the exhaustive run.
"""
const FULL = get(ENV, "ALMANAC_TEST_FULL", "0") == "1"

"""
True with `--check-bounds=yes` (the default of `julia-actions/julia-runtest`, and of
`Pkg.test` on Julia 1.10). The bounds check of a `StaticArrays.MVector` work buffer then
lets the buffer escape to the heap, so the routines with such a buffer (Lagrange and
Hermite interpolation, the SPK types that use them, CK interpolation) allocate. Their
allocation checks are skipped; the other allocation checks run.
"""
const STACK_BUFFERS_ESCAPE = Base.JLOptions().check_bounds == 1
STACK_BUFFERS_ESCAPE && @info "--check-bounds=yes: the allocation checks of routines " *
    "with MVector work buffers are skipped."

"""
    nsample(fast, full)

Size of a sample: `fast` in the default run, `full` in the exhaustive run
(`ALMANAC_TEST_FULL=1`). Requires `0 <= fast <= full`.
"""
function nsample(fast::Integer, full::Integer)
    @assert 0 <= fast <= full
    return FULL ? Int(full) : Int(fast)
end

"""
True on x86-64, where CSPICE, the oracle, converts a double outside the 32-bit integers
to `typemin(Int32)`, as Almanac does on every machine (`_cint`). The conversion is
undefined in C, and CSPICE on other processors gives other values (ARM saturates).
"""
const ORACLE_CAST_X86 = Sys.ARCH === :x86_64

"""
    cast_dependent(s)

True if the result of CSPICE for the string `s` depends on the processor: `s` holds a
whole number outside the 32-bit integers and the machine is not x86-64.
"""
cast_dependent(s::AbstractString) = !ORACLE_CAST_X86 &&
    any(m -> parse(BigInt, m.match) > typemax(Int32), eachmatch(r"\d+", s))

"""
True where the C library under CSPICE, the oracle, computes `sin`, `cos`, `exp`, `log`
and `pow` to within about one unit in the last place: Linux (glibc) and macOS. The limits
of the comparisons with CSPICE assume this accuracy there. The two libraries are not
equal bit for bit: Julia and glibc give different last bits of `sin`, `cos`, `sinh`,
`cosh` and `atan` for a few percent of random arguments. A comparison is exact only where
the computed path calls no elementary function other than `sqrt`, which both round
correctly; otherwise its limit is a number of units in the last place.

The Windows build of CSPICE_jll links the C library of mingw-w64, which computes these
functions with x87 instructions. `sin` and `cos` reduce the argument with a 66-bit π, so
their absolute error is about 1.3e-21 |x| plus rounding: CSPICE gives 6.123031769111886e-17
for `cos(π/2)`, where the correctly rounded value is 6.123233995736766e-17. Windows sets
the x87 precision to 53 bits, so `exp`, `log` and `pow` round the intermediate
`y log2(x)` to a double, and a result near `2^t` has an error of about `|t|/2 + 1` units
in the last place.
"""
const ORACLE_LIBM_ACCURATE = !Sys.iswindows()

"""
Factor of the limits of the comparisons with CSPICE in `mathoracle.jl` where
`ORACLE_LIBM_ACCURATE` is false. A result near `2^t` of `exp`, `log` or `pow` is off by
about `|t|/2 + 1` units in the last place, and the results in the samples lie between
`2^-126` and `2^126`, so 64 units cover them.
"""
const ORACLE_LIBM_FACTOR = ORACLE_LIBM_ACCURATE ? 1.0 : 64.0

"""
    oracle_equal(a, b, scale) -> Bool

True if every element of `a` and `b` differs by at most `4 * eps() * scale`. Use it for a
result that is a product of `scale` and at most two values of `sin` or `cos` with
arguments in [-2π, 2π]: on each side such a value is off by at most one unit in the last
place of 1, and the product adds two roundings. The bound holds for the C library of
every platform, including the x87 functions of Windows.
"""
oracle_equal(a, b, scale::Real) =
    length(a) == length(b) && all(abs(x - y) <= 4 * eps() * scale for (x, y) in zip(a, b))

"""
    file_held(path) -> Bool

True if this process has the file `path` open or memory-mapped; Windows cannot delete or
replace such a file. The answer comes from `/proc/self/fd` and `/proc/self/maps`, so it is
`false` on a system other than Linux, where only `rm` itself tests a deletion.
"""
function file_held(path::AbstractString)
    Sys.islinux() || return false
    target = realpath(path)
    for fd in readdir("/proc/self/fd")   # invariant: no descriptor before `fd` is `target`
        link = try
            readlink(joinpath("/proc/self/fd", fd))
        catch
            ""                           # the descriptor of `readdir` itself is gone
        end
        link == target && return true
    end
    return any(l -> endswith(l, " " * target), eachline("/proc/self/maps"))
end

"""
    remove_temp(path)

Remove the temporary file or directory `path` and everything in it. A kernel that a
context loaded keeps its memory map until the garbage collector frees the snapshot, and
Windows cannot delete a mapped file; there a failed removal runs `GC.gc()` and tries once
more. Unload the files from CSPICE first: CSPICE keeps a loaded binary kernel open.
"""
function remove_temp(path::AbstractString)
    try
        rm(path; recursive = true, force = true)
    catch e
        (Sys.iswindows() && e isa Base.IOError) || rethrow()
        GC.gc()
        rm(path; recursive = true, force = true)
    end
    return nothing
end

"Names of the groups that were skipped, with the reason, for the summary of `runtests.jl`."
const SKIPPED = Tuple{String, String}[]

"Measured values that `runtests.jl` prints again at the end, so thresholds can be tightened."
const MEASURED = String[]

"Print `line` now and keep it for the summary."
function measured(line::AbstractString)
    println(line)
    push!(MEASURED, String(line))
    return nothing
end

"""
    Failures()

The failed checks of a sampling loop. The loop calls `check!` or `within!` for each
sample, and one `@test isempty(f)` after the loop takes the place of an assertion per
sample; when it fails, the test prints the count and the first failures with their
inputs.
"""
struct Failures
    list::Vector{String}
    count::Base.RefValue{Int}
end
Failures() = Failures(String[], Ref(0))
Base.isempty(f::Failures) = f.count[] == 0
function Base.show(io::IO, f::Failures)
    print(io, "Failures(", f.count[], ")")
    for line in f.list
        print(io, "\n  ", line)
    end
    return nothing
end

"""
    check!(f::Failures, ok, label, inputs...) -> ok

Record `label` with `inputs` in `f` unless `ok` is `true`. The first 10 failures are kept.
"""
function check!(f::Failures, ok::Bool, label, inputs...)
    if !ok
        f.count[] += 1
        length(f.list) < 10 && push!(f.list, string(label, isempty(inputs) ? "" : ": ", join(inputs, ", ")))
    end
    return ok
end

"""
    within!(f::Failures, x, tol, label, inputs...) -> x

`check!` of `x <= tol` (a NaN fails); the value `x` is returned for a running maximum.
"""
function within!(f::Failures, x::Real, tol::Real, label, inputs...)
    check!(f, x <= tol, label, "$x > $tol", inputs...)
    return x
end

"""
    group(body, name, kernels...)

Run `body()` inside `@testset name`, or print a skip notice if one of `kernels` is not
on disk; with ALMANAC_REQUIRE_KERNELS=1 a missing kernel throws an error instead.
A skipped group is listed in `SKIPPED`.
"""
function group(body, name::AbstractString, kernels...)
    gone = Kernels.missing_kernels(kernels...)
    if !isempty(gone)
        reason = "missing kernels: " * join(gone, ", ")
        Kernels.REQUIRED && error("$name: $reason (ALMANAC_REQUIRE_KERNELS=1)")
        printstyled("SKIP  ", name, "  (", reason, ")\n"; color = :yellow, bold = true)
        push!(SKIPPED, (String(name), reason))
        return nothing
    end
    printstyled("GROUP ", name, "\n"; color = :cyan, bold = true)
    @testset "$name" begin
        body()
    end
    return nothing
end

"Skip notice for a part of a group that cannot run (threads, optional kernel)."
function skip_notice(name::AbstractString, reason::AbstractString)
    printstyled("SKIP  ", name, "  (", reason, ")\n"; color = :yellow, bold = true)
    push!(SKIPPED, (String(name), String(reason)))
    return nothing
end

"Clear CSPICE and load `paths` in order."
function oracle_load(paths)
    SPICE.kclear()
    for p in paths
        SPICE.furnsh(p)
    end
    @assert SPICE.ktotal("ALL") >= length(paths)
    return nothing
end

"New explicit Almanac context with `paths` loaded in order."
function neo_context(paths)
    ctx = SpiceContext()
    for p in paths
        furnsh(ctx, p)
    end
    @assert ktotal(ctx) >= length(paths)
    return ctx
end

"""
    quantile_of(v, q) -> Float64

Nearest-rank quantile `q` in [0, 1] of the non-empty vector `v` (which is not modified).
"""
function quantile_of(v::AbstractVector{<:Real}, q::Real)
    @assert !isempty(v) "quantile of an empty sample"
    @assert 0 <= q <= 1
    s = sort(v)
    return Float64(s[clamp(ceil(Int, q * length(s)), 1, length(s))])
end

"Quantiles q50, q75, q99 and the maximum of `v`."
qstats(v) = (
    q50 = quantile_of(v, 0.5), q75 = quantile_of(v, 0.75), q99 = quantile_of(v, 0.99),
    max = Float64(maximum(v)),
)

"Print one line of measured quantiles with the label `what` and return the statistics."
function report_quantiles(what::AbstractString, v)
    s = qstats(v)
    measured(
        @sprintf(
            "  %-58s n=%-7d q50=%.3e q75=%.3e q99=%.3e max=%.3e", what, length(v),
            s.q50, s.q75, s.q99, s.max
        )
    )
    return s
end

"`n` random epochs, uniform in [`t0`, `t1`] (ET seconds)."
function random_epochs(rng::AbstractRNG, n::Integer, t0::Real, t1::Real)
    @assert t1 > t0 && n > 0
    return [t0 + (t1 - t0) * rand(rng) for _ in 1:n]
end

"""
    record_safe_epochs(rng, n; init, record, span, margin=0.1)

`n` random epochs `init + record * (m + u)` with `u` in [`margin`, 1 - `margin`] and
`|epoch| <= span`. Every Chebyshev record of `de440s.bsp` and of the lunar binary PCK
starts at `init` plus a multiple of `record` (4 days), so `epoch ± h` stays inside one
record of every segment if `h < margin * record`. Finite differences are then not
taken across a record boundary, where the high derivatives of a piecewise polynomial
jump.
"""
function record_safe_epochs(
        rng::AbstractRNG, n::Integer; init::Float64 = -4.734072e9,
        record::Float64 = 345600.0, span::Float64 = 6.3e8, margin::Float64 = 0.1
    )
    @assert 0 < margin < 0.5
    mlo = ceil(Int, (-span - init) / record)
    mhi = floor(Int, (span - init) / record) - 1
    @assert mhi > mlo
    out = Float64[]
    for _ in 1:n
        m = rand(rng, mlo:mhi)
        u = margin + (1 - 2margin) * rand(rng)
        push!(out, init + record * (m + u))
    end
    @assert all(t -> abs(t) <= span + record, out)
    return out
end

"Common SPK coverage of `de440s.bsp` in ET seconds (all bodies share it), with a margin."
const DE440S_COVERAGE = (-4.734072e9 + 86400.0, 4.735368e9 - 86400.0)
"Coverage of `de430.bsp` in ET seconds, with a margin."
const DE430_COVERAGE = (-1.42007472e10 + 86400.0, 2.05140816e10 - 86400.0)

"Body IDs that `spkobj` of CSPICE reports for the SPK file `path`."
function spk_bodies(path::AbstractString)
    ids = SPICE.spkobj!(SPICE.SpiceIntCell(1000), path)
    return sort!(Int[i for i in ids])
end

"True if `f()` throws a `SpiceError` of Almanac with `kind`."
function throws_kind(f, kind::Symbol)
    try
        f()
    catch e
        e isa Almanac.SpiceError || rethrow()
        e.kind === kind || @info "SpiceError of another kind" expected = kind got = e.kind msg = e.msg
        return e.kind === kind
    end
    return false
end

"""
`bodc2n_c` with room for a name of 36 characters and the NUL, or `nothing`: `SPICE.bodc2n`
passes a buffer of 36, which cuts a name of 36 characters to 35.
"""
function c_bodc2n(code)
    buf = zeros(UInt8, 37)
    found = Ref{Cint}(0)
    ccall(
        (:bodc2n_c, SPICE.libcspice), Cvoid, (Cint, Cint, Ptr{UInt8}, Ref{Cint}),
        code, 37, buf, found
    )
    found[] == 0 && return nothing
    return String(buf[1:(findfirst(==(0x00), buf) - 1)])
end

"The short message of the error that CSPICE signalled, as a lower-case symbol (`:none` without one); resets the error state."
function cspice_kind()
    ccall((:failed_c, SPICE.libcspice), Cint, ()) == 0 && return :none
    buf = zeros(UInt8, 64)
    ccall((:getmsg_c, SPICE.libcspice), Cvoid, (Cstring, Cint, Ptr{UInt8}), "SHORT", 64, buf)
    ccall((:reset_c, SPICE.libcspice), Cvoid, ())
    return Symbol(lowercase(replace(unsafe_string(pointer(buf)), "SPICE(" => "", ")" => "")))
end

"The kind of the CSPICE error that `f()` raises, `:none` without one. Direct calls that end with `c_check` give their error as an `ErrorException`."
function c_kind(f)
    try
        f()
    catch e
        e isa ErrorException || rethrow()
        m = match(r"CSPICE error: (\w+)", e.msg)
        m === nothing && rethrow()
        return Symbol(m.captures[1])
    end
    return cspice_kind()
end

"Allocation that `f(args...)` reports on its second call (the first call compiles)."
function warm(f, args...)
    f(args...)
    return f(args...)
end

const FIXTURE_DIR = Ref("")

"Directory of the kernels that the fixtures write (made once per process)."
function fixture_dir()
    isdir(FIXTURE_DIR[]) || (FIXTURE_DIR[] = mktempdir())
    return FIXTURE_DIR[]
end

"An array with indices from 0, whose `getindex` drops its bounds check under `@inbounds`."
struct ZeroBased{T, N} <: AbstractArray{T, N}
    data::Array{T, N}
end
Base.size(z::ZeroBased) = size(z.data)
Base.axes(z::ZeroBased) = map(n -> 0:(n - 1), size(z.data))
Base.@propagate_inbounds Base.getindex(z::ZeroBased{T, N}, i::Vararg{Int, N}) where {T, N} =
    z.data[(i .+ 1)...]

"The kind of the `Almanac.SpiceError` that `f()` throws, `:none` without one."
function neo_kind(f)
    try
        f()
    catch e
        e isa Almanac.SpiceError || rethrow()
        return e.kind
    end
    return :none
end

"The exception of `cspice_throw`; the oracle modules `CS` and `GFO` alias it as `CError`."
struct CSpiceError <: Exception
    kind::Symbol
end

"Throw a `CSpiceError` if CSPICE has signalled an error, and reset the error state."
function cspice_throw()
    kind = cspice_kind()
    kind === :none || throw(CSpiceError(kind))
    return nothing
end

"Pool variable names of CSPICE that match `template`, in the order of CSPICE."
function oracle_names(template::AbstractString)
    out = String[]
    start = 1
    while true
        part = SPICE.gnpool(template, start, 500)
        part === nothing && break
        append!(out, part)
        length(part) < 500 && break
        start += 500
    end
    return unique!(out)
end

"""
    with_furnsh_cycles(f, ctx, file) -> Int

Call `f()` while a spawned task loads `file` into `ctx` and unloads it again in a loop;
return the number of cycles.
"""
function with_furnsh_cycles(f, ctx, file)
    stop = Threads.Atomic{Bool}(false)
    writer = Threads.@spawn begin
        cycles = 0
        while !stop[]
            furnsh(ctx, file)
            yield()
            unload(ctx, file)
            cycles += 1
        end
        cycles
    end
    try
        f()
    finally
        stop[] = true
    end
    return fetch(writer)
end

"""
    spksub_both(src, dir, tag, ident, t0, t1; descr=identity) -> (pc, kc, pn, kn)

Write the subset `[t0, t1]` of the first segment of the SPK file `src` with `spksub`
into `pn` and with `spksub_c` into `pc`, two new files of `dir`. `descr` maps the
descriptor before the call. `kn` and `kc` are the error kinds, `:none` without one.
CSPICE is not called when Almanac gives `:spkstructureerror` (`kc` is `:skipped`):
for such a type 19 segment CSPICE N0067 reads `data[0]` in `spks19_` and aborts.
"""
function spksub_both(
        src::AbstractString, dir::AbstractString, tag::AbstractString,
        ident::AbstractString, t0::Real, t1::Real; descr = identity
    )
    pc, pn = joinpath(dir, "sub_c_" * tag * ".bsp"), joinpath(dir, "sub_n_" * tag * ".bsp")
    h = dafopr(src)
    dafbfs(h)
    @assert daffna(h)
    nn = spkopn(pn, "SUBSET", 0)
    kn = try
        spksub(h, descr(dafgs(h)), ident, t0, t1, nn)
        :none
    catch e
        e isa Almanac.SpiceError || rethrow()
        e.kind
    end
    dafcls(nn)
    dafcls(h)
    kn === :spkstructureerror && return pc, :skipped, pn, kn
    hc = SPICE.dafopr(src)
    SPICE.dafbfs(hc)
    @assert SPICE.daffna()
    nc = SPICE.spkopn(pc, "SUBSET", 0)
    ccall(
        (:spksub_c, SPICE.libcspice), Cvoid, (Cint, Ptr{Cdouble}, Cstring, Cdouble, Cdouble, Cint),
        hc, descr(SPICE.dafgs(5)), ident, t0, t1, nc
    )
    kc = cspice_kind()
    SPICE.dafcls(nc)
    SPICE.dafcls(hc)
    return pc, kc, pn, kn
end

# Tolerances of the state comparison.

"Thresholds of one comparison class. `rel_*` are relative to the vector norm."
struct StateTol
    rel_q75::Float64
    rel_q99::Float64
    max_pos_km::Float64
    max_vel_kms::Float64
end

# Where the vector norm is so small that `max_pos_km` is above its rounding, the bound is
# `ULP_ALLOWANCE` units in the last place of the norm (one ulp of a Neptune or Pluto
# coordinate is 9.5e-7 km).
const ULP_ALLOWANCE = 4

# Chebyshev sums use the CSPICE operations, so the states equal CSPICE to the last bit; the
# bound allows one rounding for a CSPICE build with other floating-point contraction.
const TOL_J2000 = StateTol(3.0e-16, 1.0e-15, 1.0e-6, 1.0e-12)
# A constant rotation adds one matrix product.
const TOL_INERTIAL = StateTol(3.0e-16, 1.0e-15, 1.0e-6, 1.0e-12)
# Body-fixed frames: only the matrix products differ in rounding (measured relative
# position 3.3e-16, relative velocity 9.0e-15, velocity 2.9e-11 km/s).
const TOL_BODYFIXED = StateTol(3.0e-16, 2.0e-14, 1.0e-6, 1.0e-9)

"Lowest norm used as the divisor of a relative difference (km, km/s)."
const POS_FLOOR = 1.0
const VEL_FLOOR = 1.0e-6

"""
    compare_states(ctx, pairs, epochs, ref) -> NamedTuple

Query every (target, observer) pair of `pairs` at every epoch of `epochs` in frame
`ref` with Almanac (integer-ID form on `ctx`) and with CSPICE, and return the vectors
of absolute and relative component differences and of light-time differences.
CSPICE must have the same kernels loaded as `ctx`.
"""
function compare_states(ctx, pairs, epochs, ref::AbstractString)
    @assert !isempty(pairs) && !isempty(epochs)
    abs_pos = Float64[]; abs_vel = Float64[]
    rel_pos = Float64[]; rel_vel = Float64[]
    rel_lt = Float64[]
    excess_pos = Float64[]      # absolute difference above the rounding allowance
    for (targ, obs) in pairs
        st, so = string(targ), string(obs)
        for et in epochs
            ref_state, ref_lt = SPICE.spkezr(st, et, ref, "NONE", so)
            state, lt = spkezr(ctx, targ, et, ref, "NONE", obs)
            nr = max(norm(@view ref_state[1:3]), POS_FLOOR)
            nv = max(norm(@view ref_state[4:6]), VEL_FLOOR)
            for i in 1:3
                d = abs(state[i] - ref_state[i])
                push!(abs_pos, d); push!(rel_pos, d / nr)
                push!(excess_pos, max(d - ULP_ALLOWANCE * eps(nr), 0.0))
                d = abs(state[i + 3] - ref_state[i + 3])
                push!(abs_vel, d); push!(rel_vel, d / nv)
            end
            push!(rel_lt, abs(lt - ref_lt) / max(ref_lt, POS_FLOOR / 299792.458))
        end
    end
    @assert length(abs_pos) == 3 * length(pairs) * length(epochs)
    return (; abs_pos, abs_vel, rel_pos, rel_vel, rel_lt, excess_pos)
end

"Print the measured quantiles of `d` under `label` and assert them against `tol`."
function assert_states(label::AbstractString, d, tol::StateTol)
    rp = report_quantiles("$label: position, relative", d.rel_pos)
    rv = report_quantiles("$label: velocity, relative", d.rel_vel)
    ap = report_quantiles("$label: position, absolute km", d.abs_pos)
    av = report_quantiles("$label: velocity, absolute km/s", d.abs_vel)
    lt = report_quantiles("$label: light time, relative", d.rel_lt)
    @testset "$label" begin
        @test rp.q75 <= tol.rel_q75
        @test rp.q99 <= tol.rel_q99
        @test maximum(d.excess_pos) <= tol.max_pos_km
        @test rv.q75 <= tol.rel_q75
        @test rv.q99 <= tol.rel_q99
        @test av.max <= tol.max_vel_kms
        # Light time is |r|/c: the relative error of the norm plus a square root and a
        # division.
        @test lt.q99 <= max(tol.rel_q99, 4eps())
        @test lt.max <= max(10 * tol.rel_q99, 4eps())
    end
    return nothing
end
