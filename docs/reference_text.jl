# Writes the reference pages as plain Markdown with each `@docs` entry replaced by its
# docstring: `julia --project=docs docs/reference_text.jl <output directory>`.

using Almanac, Markdown, REPL

function reference_text(outdir::AbstractString)
    src = joinpath(@__DIR__, "src", "reference")
    mkpath(outdir)
    pages = [relpath(joinpath(d, f), src) for (d, _, fs) in walkdir(src) for f in fs if endswith(f, ".md")]
    for page in pages
        io = IOBuffer()
        inblock = false
        for line in eachline(joinpath(src, page))
            if startswith(line, "```@docs")
                inblock = true
            elseif inblock && startswith(line, "```")
                inblock = false
            elseif inblock
                name = strip(line)
                isempty(name) && continue
                binding = Docs.Binding(Almanac, Symbol(replace(name, "Almanac." => "")))
                println(io, "---\n\n### `", name, "`\n\n", Markdown.plain(Docs.doc(binding)), "\n")
            else
                println(io, line)
            end
        end
        mkpath(dirname(joinpath(outdir, page)))
        write(joinpath(outdir, page), take!(io))
    end
    return outdir
end

reference_text(only(ARGS))
