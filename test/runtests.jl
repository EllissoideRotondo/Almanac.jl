# Almanac.jl verification suite; CSPICE (through SPICE.jl) is the oracle. Commands and
# environment variables: AGENTS.md. A group name is a file name without `test_` and `.jl`.

include("helpers.jl")
Kernels.fetch_kernels()

const GROUPS = [
    "states", "rotations", "derivatives", "identities", "pool", "management",
    "threads", "quality", "aberration", "spktypes", "time", "sclk", "ck", "dafwrite",
    "windows", "roundtrip", "sgp4", "math_vectors", "math_rotations", "math_coordinates",
    "math_ellipsoid", "math_conics", "math_polynomials", "dynframes", "poolwrite", "frameinfo", "das", "dsk",
    "gf_solver", "gf_quantities", "gf_posc", "gf_threads", "gf_surface", "gf_illum", "gf_occult",
    "gf_fov",
    "geom_subpoints", "geom_illum", "geom_occult", "geom_limbterm", "geom_fov", "geom_constobs",
    "geom_azel", "table",
    "ek_file", "ek_parse", "ek_query", "ek_threads", "ek_write", "jsonkernel", "providers", "queries",
    "memkernels", "emptystring", "alloccheck", "ad_enzyme", "ad_mooncake", "ad_zygote", "ad_tracked", "static",
]

"Wall time of each group of this run, in the order of the run."
const GROUP_SECONDS = Pair{String, Float64}[]

excluded = split(get(ENV, "ALMANAC_TEST_EXCLUDE", ""))
selected = isempty(ARGS) ? setdiff(GROUPS, excluded) : ARGS
unknown = setdiff(union(selected, excluded), GROUPS)
isempty(unknown) || error("unknown test group(s) $(unknown); the groups are $(GROUPS)")
isempty(ARGS) && foreach(g -> push!(SKIPPED, (g, "left out by ALMANAC_TEST_EXCLUDE")), intersect(GROUPS, excluded))

println("Almanac tests: Julia ", VERSION, ", ", Threads.nthreads(), " thread(s), seed ", SEED)
Threads.nthreads() == 1 && printstyled(
    "NOTE  one thread only: the groups threads, gf_threads and ek_threads will be skipped; " *
        "run with `julia --threads=8 --project=test test/runtests.jl`\n"; color = :yellow, bold = true
)

try
    @testset "Almanac" begin
        for g in selected
            push!(GROUP_SECONDS, g => @elapsed include(joinpath(@__DIR__, "test_$g.jl")))
        end
    end
finally
    SPICE.kclear()
    kclear()
    println("\nMeasured values (for tightening the thresholds):")
    foreach(println, MEASURED)
    println("\nTime of each group (s), longest first:")
    for (g, t) in sort(GROUP_SECONDS; by = last, rev = true)
        println("  ", rpad(g, 18), lpad(round(t; digits = 1), 7))
    end
    println("  ", rpad("all", 18), lpad(round(sum(last, GROUP_SECONDS; init = 0.0); digits = 1), 7))
    if !isempty(SKIPPED)
        printstyled("\nSkipped:\n"; color = :yellow, bold = true)
        for (name, reason) in SKIPPED
            println("  ", name, ": ", reason)
        end
    end
end
