# Compare the output of the C driver of the trimmed library with the same entry points
# run in Julia.
#
#     julia --project=test/trim test/trim/check.jl DRIVER_OUTPUT DATADIR
#
# Every value must be equal to the last bit, and no entry point may fail (NaN or -Inf).

using AlmanacTrimProbe: AlmanacTrimProbe as P

function main(outfile::String, datadir::String)
    lib = Dict{String, Float64}()
    for line in eachline(outfile)
        name, value = split(line)
        lib[name] = parse(Float64, value)
    end
    ref = Pair{String, Float64}["init" => P.guarded(() -> P.init(datadir, mktempdir()))]
    for (name, f) in pairs(P.ENTRIES)
        push!(ref, String(name) => P.guarded(f))
    end
    bad = 0
    for (name, r) in ref
        l = get(lib, name, NaN)
        ok = isfinite(r) && l === r
        ok || (bad += 1)
        println(rpad(name, 12), ok ? "equal     " : "DIFFERENT ", "library ", l, ", Julia ", r)
    end
    length(lib) == length(ref) || (bad += 1; println("the driver printed ", length(lib), " values"))
    return bad
end

exit(main(ARGS[1], ARGS[2]) == 0 ? 0 : 1)
