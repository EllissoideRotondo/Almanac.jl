# Group: Aqua and ExplicitImports checks of the package code, and the call macro forms.

import Aqua
import ExplicitImports as EI

# One signature per class of `@_context_forms` and `@_default_context_form`; the module is at the
# top level so that the group calls its methods in their world.
module CallForms
    using Almanac: Almanac, KernelSet, SpiceContext, gfstol, @_context_forms, @_default_context_form
    probe(ks::KernelSet, x::Integer, y::Real = 2.0; scale = 1) = (ks, x, y, scale)
    @_context_forms probe(x::Integer, y::Real = 2.0; scale = 1)
    tolerance(ks::KernelSet, x; tol) = (ks, x, tol)
    gather(ks::KernelSet, xs::T...) where {T <: Number} = (ks, xs)
    @_context_forms begin
        tolerance(x; tol = gfstol(ctx))
        gather(xs::T...) where {T <: Number}
    end
    written(ctx::SpiceContext, x) = (ctx, x)
    @_default_context_form written(x)
end

group("static checks: Aqua and ExplicitImports") do
    @testset "Aqua" begin
        Aqua.test_all(Almanac)
    end
    @testset "ExplicitImports" begin
        @test EI.check_no_implicit_imports(Almanac) === nothing
        @test EI.check_no_stale_explicit_imports(Almanac) === nothing
        @test EI.check_all_explicit_imports_via_owners(Almanac) === nothing
        deps = (Base, Core, Almanac.StaticArrays, Almanac.LinearAlgebra, Almanac.Mmap)
        @test EI.check_all_explicit_imports_are_public(Almanac; from = deps) === nothing
        @test EI.check_all_qualified_accesses_via_owners(Almanac) === nothing
        @test EI.check_no_self_qualified_accesses(Almanac) === nothing
        # Names that Base does not declare public, each kept for a reason: `broadcastable`
        # (broadcasting interface), `RefValue` (type of `Ref(x)` for a field without boxing),
        # `setindex` (tuple copy with one element replaced),
        # `Filesystem.open` (the only open with O_EXCL), `indexed_iterate` (`st, lt =
        # spkezr(...)`, named in `precompile.jl`), `IOError` (failed write to a `Filesystem.File`,
        # reported as `SpiceError`),
        # `StringVector` (bytes to a `String` without a copy), `literal_pow` (`x^-3`, which
        # `Taylor` defines so that its value is that of the plain number).
        # Julia 1.10 has no `public` declaration, so names such as `Base.tail` count as internal
        # there.
        @test VERSION < v"1.11" || EI.check_all_qualified_accesses_are_public(
            Almanac; from = deps,
            ignore = (:broadcastable, :RefValue, :setindex, :open, :indexed_iterate, :IOError, :StringVector, :literal_pow)
        ) === nothing
    end
    @testset "every public call on a KernelSet has a form on a context and one without" begin
        # A method with a `TimeDefaults` argument is the one that the form on a context
        # calls with `timedefaults(ctx)`; it has no forms of its own.
        missing = String[]
        for n in names(Almanac)
            f = getfield(Almanac, n)
            f isa Function || continue
            sigs = [m.sig for m in methods(f)]
            for m in methods(f)
                ps = collect(Base.unwrap_unionall(m.sig).parameters)
                i = findfirst(==(Almanac.KernelSet), ps)
                (i === nothing || Almanac.TimeDefaults in ps) && continue
                before, after = ps[1:(i - 1)], ps[(i + 1):end]
                for form in (Tuple{before..., SpiceContext, after...}, Tuple{before..., after...})
                    sig = Base.rewrap_unionall(form, m.sig)
                    any(s -> sig <: s, sigs) || push!(missing, string(sig))
                end
            end
        end
        @test isempty(missing)
    end
    @testset "the macros of the forms forward to the KernelSet method" begin
        m = CallForms
        ctx = SpiceContext()
        gfstol(ctx, 1.0e-3)
        ks, dks = KernelSet(ctx), KernelSet(default_context())
        @test m.probe(ctx, 3) === (ks, 3, 2.0, 1)
        @test m.probe(3, 4.0; scale = 5) === (dks, 3, 4.0, 5)
        @test_throws MethodError m.probe(ctx, 3.5)
        @test m.tolerance(ctx, 1) === (ks, 1, 1.0e-3)
        @test m.tolerance(1) === (dks, 1, gfstol())
        @test m.gather(ctx, 1, 2) === (ks, (1, 2))
        @test_throws MethodError m.gather(1, 2.0)
        @test m.written(7) === (default_context(), 7)
        @test_throws AssertionError macroexpand(m, :(@_context_forms g(ctx::Int)))
        @test_throws ArgumentError macroexpand(m, :(@_context_forms g(::Int)))
    end
end
