# Group 10: CK types 1-6 and CK frames (class 3) against CSPICE; rates relative to
# `CK_RATE`. CSPICE keeps state between CK queries; `oracle_ck_reset` clears it.

# The default run compiles the test code at `@optlevel 0` (until the end of the file),
# because compilation is most of its run time.
FULL || @eval Base.Experimental.@optlevel 0
isdefined(@__MODULE__, Symbol("@apart")) || include("apart.jl")

isdefined(@__MODULE__, :CKFix) || include("ckfixtures.jl")
import ForwardDiff
import Random

const CK_RATE = 2.0e-3
# Measured: 7e-16 (C-matrix), 2e-16 relative (angular velocity), 0 (clock time).
const CK_TOL_CMAT = 5.0e-15
const CK_TOL_AV = 5.0e-15
# Measured: 8e-16 (pxform), 4e-13 relative (sxform derivative block), 9e-16 (spkezr).
const CK_TOL_ROT = 5.0e-15
const CK_TOL_DROT = 1.0e-13
const CK_TOL_STATE = 5.0e-15

"One CK instrument of the fixture: frame name, CK ID, clock, data type, has angular velocity."
const CK_CASES = [
    (label = "type 1", frame = "TESTSC_T1", inst = -77001, sc = CKFix.SC_TDB, dtype = 1, av = true),
    (label = "type 1, no av", frame = "TESTSC_T1_NOAV", inst = -77011, sc = CKFix.SC_TDB, dtype = 1, av = false),
    (label = "type 2", frame = "TESTSC_T2", inst = -77002, sc = CKFix.SC_TDB, dtype = 2, av = true),
    (label = "type 3", frame = "TESTSC_T3", inst = -77003, sc = CKFix.SC_TDB, dtype = 3, av = true),
    (label = "type 3, no av", frame = "TESTSC_T3_NOAV", inst = -77013, sc = CKFix.SC_TDB, dtype = 3, av = false),
    (label = "type 3, base IAU_EARTH", frame = "TESTSC_T3_EARTH", inst = -77030, sc = CKFix.SC_TDB, dtype = 3, av = true),
    (label = "type 3, base ECLIPJ2000", frame = "TESTSC_OTHERCLOCK", inst = -99001, sc = CKFix.SC_TDB, dtype = 3, av = true),
    (label = "type 3, TDT clock", frame = "TESTSC_TDT", inst = -78100, sc = CKFix.SC_TDT, dtype = 3, av = true),
    (label = "type 4", frame = "TESTSC_T4", inst = -77004, sc = CKFix.SC_TDB, dtype = 4, av = true),
    (label = "type 5 subtype 0", frame = "TESTSC_T5S0", inst = -77050, sc = CKFix.SC_TDB, dtype = 5, av = true),
    (label = "type 5 subtype 1", frame = "TESTSC_T5S1", inst = -77051, sc = CKFix.SC_TDB, dtype = 5, av = true),
    (label = "type 5 subtype 2", frame = "TESTSC_T5S2", inst = -77052, sc = CKFix.SC_TDB, dtype = 5, av = true),
    (label = "type 5 subtype 3", frame = "TESTSC_T5S3", inst = -77053, sc = CKFix.SC_TDB, dtype = 5, av = true),
    (label = "type 6", frame = "TESTSC_T6", inst = -77006, sc = CKFix.SC_TDB, dtype = 6, av = true),
]

"Time tags of the segments of `case` in ticks of its clock."
ck_tags(case) = case.sc == CKFix.SC_TDT ? [3000.0 * (10 + i) for i in 1:80] : CKFix.ticks_tdb()

"Instruments of the type 5 segments of the fixture."
const CK5_INSTS = (-77050, -77051, -77052, -77053)

"Clock value strictly inside the first interpolation interval of the type 5 segments."
const CK5_RESET_TICK = CKFix.ticks_tdb()[2] + 1.0

"""
    oracle_ck_reset(inst)

Clear the state that CSPICE keeps for the instrument `inst` between CK queries: a
search far outside the coverage replaces the saved segment of `ckbsr`, and a query in a
gap of the type 6 segment with tolerance zero makes `ckr06` forget its saved
mini-segment.

For a type 5 segment a query inside the first interpolation interval follows (it finds
pointing), because `ckr05_` keeps the interval of the last request and keeps it wrong
in one case. A request in a gap that is nearer to the next interval is moved to the
start of that interval (ckr05.c, lines 1187 and 1188: `start = nstart`,
`nstart = nnstrt`), and the routine then saves `nnstrt` as the start after the next
one (line 1300), which is now equal to the saved next start. If the next request
reuses the saved interval (line 1017) and lies in the following gap, nearer to its end,
the window of epochs is empty (line 1257) and CSPICE finds no pointing, although the
same request finds pointing after any other request. A request inside the first
interval saves three correct starts.
"""
function oracle_ck_reset(inst::Integer)
    r = SPICE.ckgp(inst, 1.0e11, 0.0, "J2000")
    @assert r === nothing
    if inst == -77006
        r = SPICE.ckgp(inst, CKFix.ticks_tdb()[125], 0.0, "J2000")
        @assert r === nothing
    elseif inst in CK5_INSTS
        r = SPICE.ckgp(inst, CK5_RESET_TICK, 0.0, "J2000")
        @assert r !== nothing
    end
    return nothing
end

"Reset CSPICE for every instrument that a frame chain of the fixture can reach."
oracle_frame_reset(inst::Integer) = (oracle_ck_reset(inst); oracle_ck_reset(-77003))

"Result of `f()`, or `nothing` if it throws the error type `E`."
function try_or_nothing(f, ::Type{E}) where {E}
    try
        return f()
    catch e
        e isa E || rethrow()
        return nothing
    end
end
alm_try(f) = try_or_nothing(f, Almanac.SpiceError)
oracle_try(f) = try_or_nothing(f, SPICE.SpiceError)

"Random clock value of `case`: inside or just outside the coverage, or exactly a time tag."
function ck_random_tick(rng, case, tags)
    rand(rng) < 0.2 && return tags[rand(rng, eachindex(tags))]
    margin = 0.02 * (tags[end] - tags[1])
    return tags[1] - margin + (tags[end] - tags[1] + 2margin) * rand(rng)
end

"""
    ck_interior_tick(rng, case, tags, range) -> Float64

Clock value strictly inside one piece of the interpolation of `case`, between the tags
`i` and `i + 1` with `i` in `range`, at least a quarter of the spacing from both: for
type 2 inside a stored interval and for type 4 at least 5 s inside a Chebyshev interval.
"""
function ck_interior_tick(rng, case, tags, range)
    while true
        i = rand(rng, range)
        case.dtype == 2 && iseven(i) && continue
        t = tags[i] + (0.25 + 0.35 * rand(rng)) * (tags[i + 1] - tags[i])
        if case.dtype == 4
            m = 5 * CKFix.TICKS_PER_SEC
            any(iv -> iv[1] + m <= t <= iv[2] - m, CKFix.type4_intervals()) || continue
        end
        return t
    end
    return
end

"`ckmeta_c` of CSPICE (SPICE.jl has no wrapper of it)."
function oracle_ckmeta(ckid::Integer, meta::AbstractString)
    out = Ref{Cint}(0)
    ccall((:ckmeta_c, SPICE.libcspice), Cvoid, (Cint, Cstring, Ref{Cint}), ckid, meta, out)
    SPICE.handleerror()
    return Int(out[])
end

"`ckfrot_c` of CSPICE (SPICE.jl has no wrapper): `(rotation, ref)`, or `nothing` if not found."
function oracle_ckfrot(inst::Integer, et::Float64)
    r = zeros(3, 3)
    ref = Ref{Cint}(0)
    found = Ref{Cint}(0)
    ccall(
        (:ckfrot_c, SPICE.libcspice), Cvoid, (Cint, Cdouble, Ptr{Cdouble}, Ref{Cint}, Ref{Cint}),
        inst, et, r, ref, found
    )
    SPICE.handleerror()
    return found[] == 0 ? nothing : (permutedims(r), Int(ref[]))    # row-major in C
end

"`ckfxfm_c` of CSPICE: `(transformation, ref)`, or `nothing` if not found."
function oracle_ckfxfm(inst::Integer, et::Float64)
    x = zeros(6, 6)
    ref = Ref{Cint}(0)
    found = Ref{Cint}(0)
    ccall(
        (:ckfxfm_c, SPICE.libcspice), Cvoid, (Cint, Cdouble, Ptr{Cdouble}, Ref{Cint}, Ref{Cint}),
        inst, et, x, ref, found
    )
    SPICE.handleerror()
    return found[] == 0 ? nothing : (permutedims(x), Int(ref[]))
end

"`cknr02_c` (`type == 2`) or `cknr03_c` of CSPICE on the CSPICE handle `h`."
function oracle_cknr(type::Integer, h::Integer, descr::Vector{Float64})
    n = Ref{Cint}(0)
    if type == 2
        ccall((:cknr02_c, SPICE.libcspice), Cvoid, (Cint, Ptr{Cdouble}, Ref{Cint}), h, descr, n)
    else
        ccall((:cknr03_c, SPICE.libcspice), Cvoid, (Cint, Ptr{Cdouble}, Ref{Cint}), h, descr, n)
    end
    SPICE.handleerror()
    return Int(n[])
end

"`ckgr02_c` (`type == 2`, 10 doubles) or `ckgr03_c` (5 or 8 doubles) of CSPICE."
function oracle_ckgr(type::Integer, h::Integer, descr::Vector{Float64}, recno::Integer, len::Integer)
    rec = zeros(10)
    if type == 2
        ccall(
            (:ckgr02_c, SPICE.libcspice), Cvoid, (Cint, Ptr{Cdouble}, Cint, Ptr{Cdouble}),
            h, descr, recno, rec
        )
    else
        ccall(
            (:ckgr03_c, SPICE.libcspice), Cvoid, (Cint, Ptr{Cdouble}, Cint, Ptr{Cdouble}),
            h, descr, recno, rec
        )
    end
    SPICE.handleerror()
    return rec[1:len]
end

# Record readers of types 1, 4, 5 and 6: SPICELIB routines without a C wrapper (`cknr01_`,
# ...).
cfun(name::Symbol) = Base.Libc.Libdl.dlsym(Base.Libc.Libdl.dlopen(SPICE.libcspice), name)
function oracle_cknr_f(name::Symbol, h::Integer, descr::Vector{Float64})
    n = Ref{Cint}(0)
    ccall(cfun(name), Cint, (Ref{Cint}, Ptr{Cdouble}, Ref{Cint}), h, descr, n)
    SPICE.handleerror()
    return Int(n[])
end
function oracle_ckgr_f(name::Symbol, h::Integer, descr::Vector{Float64}, recno::Integer, len::Integer)
    rec = zeros(400)
    ccall(cfun(name), Cint, (Ref{Cint}, Ptr{Cdouble}, Ref{Cint}, Ptr{Cdouble}), h, descr, recno, rec)
    SPICE.handleerror()
    return rec[1:len]
end
function oracle_ckgr06(h::Integer, descr::Vector{Float64}, msno::Integer, recno::Integer, len::Integer)
    rec = zeros(400)
    ccall(
        (:ckgr06_, SPICE.libcspice), Cint, (Ref{Cint}, Ptr{Cdouble}, Ref{Cint}, Ref{Cint}, Ptr{Cdouble}),
        h, descr, msno, recno, rec
    )
    SPICE.handleerror()
    return rec[1:len]
end
function oracle_ckmp06(h::Integer, descr::Vector{Float64}, msno::Integer)
    rate, lstepc = Ref(0.0), Ref(0.0)
    subtyp, winsiz, nrec = Ref{Cint}(0), Ref{Cint}(0), Ref{Cint}(0)
    ivlbds = zeros(2)
    ccall(
        (:ckmp06_, SPICE.libcspice), Cint, (
            Ref{Cint}, Ptr{Cdouble}, Ref{Cint}, Ref{Cdouble}, Ref{Cint}, Ref{Cint}, Ref{Cint},
            Ptr{Cdouble}, Ref{Cdouble},
        ), h, descr, msno, rate, subtyp, winsiz, nrec, ivlbds, lstepc
    )
    SPICE.handleerror()
    return rate[], Int(subtyp[]), Int(winsiz[]), Int(nrec[]), ivlbds, lstepc[]
end

alloc_ckgp(ks, inst, t, tol, ref) = @allocated ckgp(ks, inst, t, tol, ref)
alloc_ckgpav(ks, inst, t, tol, ref) = @allocated ckgpav(ks, inst, t, tol, ref)
alloc_ck_pxform(ctx, from, to, et) = @allocated pxform(ctx, from, to, et)
alloc_ck_sxform(ctx, from, to, et) = @allocated sxform(ctx, from, to, et)
alloc_ck_pxder(ctx, from, to, et, ::Val{N}) where {N} = @allocated pxder(ctx, from, to, et, Val(N))
alloc_ck_spkezr(ctx, et, ref) = @allocated spkezr(ctx, 301, et, ref, "NONE", 399)
alloc_ckfrot(ctx, inst, et) = @allocated ckfrot(ctx, inst, et)
alloc_ckfxfm(ctx, inst, et) = @allocated ckfxfm(ctx, inst, et)

group(
    "10. CK kernels and CK frames against CSPICE", Kernels.LSK, Kernels.PCK11,
    Kernels.DE440S
) do
    rng = MersenneTwister(SEED + 10)
    generated = CKFix.all_kernels()
    set = [Kernels.LSK, Kernels.PCK11, Kernels.DE440S, generated...]
    oracle_load(set)
    ctx = alm_context(set)
    ks = KernelSet(ctx)
    ckpaths = CKFix.ck_files()

    @apart @testset "CK files are recognised and listed" begin
        for p in ckpaths
            @test Almanac.kernel_arch(p) === :CK
            daf = Almanac.open_daf(p)
            @test daf.kind === :CK
            @test isempty(daf.segments) && !isempty(daf.cksegments)
            @test all(
                s -> 1 <= s.baddr <= s.eaddr <= length(daf.data) && s.t0 <= s.t1,
                daf.cksegments
            )
            @test ckobj(p) == Int[i for i in SPICE.ckobj(p)]
        end
        @test sort(collect(keys(ks.ck))) == sort([c.inst for c in CK_CASES])
        # Priority order: later file first, and inside a file the later segment first.
        @test [s.avflag for s in ks.ck[Int32(-77003)]] == [true, false, true]
        @test [s.t1 - s.t0 for s in ks.ck[Int32(-77003)]] ==
            sort([s.t1 - s.t0 for s in ks.ck[Int32(-77003)]])
        @test throws_kind(() -> ckobj(Kernels.DE440S), :invalidfiletype)
        @test throws_kind(() -> ckobj("/no/such/file.bc"), :filenotfound)
        # `ckobj!` adds to IDs that need not be sorted, and changes nothing on an error.
        p = first(ckpaths)
        @test ckobj!([7, -1, 7], p) == sort!(unique!([7; -1; ckobj(p)]))
        ids = [3, 1]
        @test throws_kind(() -> ckobj!(ids, Kernels.DE440S), :invalidfiletype)
        @test ids == [3, 1]
    end

    @apart @testset "ckmeta" begin
        fails = Failures()
        for id in (
                    -77001, -77003, -77053, -78100, -99001, -77099, -5, 0, 12, -1000, -999,
                    -2147483000,
                ), item in ("SCLK", "SPK", " sclk ")
            check!(fails, ckmeta(ctx, id, item) == oracle_ckmeta(id, item), "ckmeta", id, repr(item))
        end
        @test isempty(fails)
        @test ckmeta(ctx, -99001, "SCLK") == CKFix.SC_TDB
        @test ckmeta(ctx, -77003, "SCLK") == -77           # the default rule
        @test throws_kind(() -> ckmeta(ctx, -77001, "CLOCK"), :unknownckmeta)
        # Regression: a zero-padded ID in the name was read as the ID.
        padded = SpiceContext()
        pipool(padded, "CK_-077950_SCLK", [-5])
        @test ckmeta(padded, -77950, "SCLK") == -77
    end

    @apart @testset "ckgp and ckgpav" begin
        for case in CK_CASES
            tags = ck_tags(case)
            dcm = Float64[]; dav = Float64[]; dclk = Float64[]
            nfound = 0; nmiss = 0
            agree_found = true
            spacing = tags[2] - tags[1]
            # Clock values for each tolerance; each one is asked in three frames.
            nq = nsample(150, 400)
            for tol in (0.0, 0.3 * spacing, 4.0 * spacing), _ in 1:nq
                t = ck_random_tick(rng, case, tags)
                for ref in ("J2000", "ECLIPJ2000", "IAU_EARTH")
                    oracle_ck_reset(case.inst)
                    # `nothing` where CSPICE has found = false
                    r = SPICE.ckgp(case.inst, t, tol, ref)
                    ours = ckgp(ctx, case.inst, t, tol, ref)
                    agree_found &= (ours === nothing) == (r === nothing)
                    if ours !== nothing && r !== nothing
                        nfound += 1
                        cmat, clkout = ours
                        append!(dcm, abs.(cmat .- r[1]))
                        push!(dclk, abs(clkout - r[2]))
                    else
                        nmiss += 1
                    end
                    oracle_ck_reset(case.inst)
                    r = SPICE.ckgpav(case.inst, t, tol, ref)
                    ours = ckgpav(ctx, case.inst, t, tol, ref)
                    agree_found &= (ours === nothing) == (r === nothing)
                    if ours !== nothing && r !== nothing
                        cmat, av, clkout = ours
                        append!(dcm, abs.(cmat .- r[1]))
                        append!(dav, abs.(av .- r[2]) ./ CK_RATE)
                        push!(dclk, abs(clkout - r[3]))
                    end
                end
            end
            @test agree_found
            @test nfound > 3nq ÷ 4 && nmiss > nq ÷ 20
            a = report_quantiles("ckgp/ckgpav $(case.label): C-matrix", dcm)
            @test a.max <= CK_TOL_CMAT
            @test maximum(dclk) == 0.0
            if case.av
                b = report_quantiles("ckgpav $(case.label): av / $CK_RATE", dav)
                @test b.max <= CK_TOL_AV
            else
                @test isempty(dav)          # no segment with angular velocity: never found
            end
        end
    end

    @apart @testset "ckgp at the pointing instances and with a wrong tolerance" begin
        for case in CK_CASES
            tags = ck_tags(case)
            ok = true
            for i in eachindex(tags)
                oracle_ck_reset(case.inst)
                r = SPICE.ckgp(case.inst, tags[i], 0.0, "J2000")
                ours = ckgp(ctx, case.inst, tags[i], 0.0, "J2000")
                ok &= (ours === nothing) == (r === nothing)
                ours !== nothing && r !== nothing &&
                    (ok &= maximum(abs.(ours[1] .- r[1])) <= CK_TOL_CMAT && ours[2] == r[2])
            end
            @test ok
        end
        # Saved interval of `ckr05_` (see `oracle_ck_reset`): two requests in gaps before
        # two intervals; CSPICE finds no pointing for the second unless reset, Almanac does.
        tk = CKFix.ticks_tdb()
        ia, ib = CKFix.START_INDEX[end - 1], CKFix.START_INDEX[end]
        ta = tk[ia] - 0.25 * (tk[ia] - tk[ia - 1])
        tb = tk[ib] - 0.25 * (tk[ib] - tk[ib - 1])
        wide = 4.0 * (tk[2] - tk[1])
        for inst in CK5_INSTS
            oracle_ck_reset(inst)
            @test SPICE.ckgp(inst, ta, wide, "J2000") !== nothing
            @test SPICE.ckgp(inst, tb, wide, "J2000") === nothing      # the CSPICE defect
            oracle_ck_reset(inst)
            r = SPICE.ckgp(inst, tb, wide, "J2000")
            cmat, clkout = ckgp(ctx, inst, tb, wide, "J2000")
            @test r !== nothing && clkout == r[2] == tk[ib]
            @test maximum(abs.(cmat .- r[1])) <= CK_TOL_CMAT
        end
        @test ckgp(ctx, -77003, 1.0e6, -1.0, "J2000") === SPICE.ckgp(-77003, 1.0e6, -1.0, "J2000") === nothing
        @test ckgpav(ctx, -77003, 1.0e6, -1.0, "J2000") === SPICE.ckgpav(-77003, 1.0e6, -1.0, "J2000") === nothing
        @test throws_kind(() -> ckgp(ctx, -77003, 1.0e6, 0.0, "NO_SUCH_FRAME"), :unknownframe)
        @test ckgp(ctx, -12345, 1.0e6, 10.0, "J2000") === nothing
        @test ckgp(ctx, -77003, 1.0e11, 10.0, "J2000") === nothing
        @test ckgpav(ctx, -77003, 1.0e11, 10.0, "J2000") === nothing
    end

    @apart @testset "priority, tolerance and the angular-velocity rule" begin
        tk = CKFix.ticks_tdb()
        inst = -77003
        base, noav, withav = ks.ck[Int32(inst)][3], ks.ck[Int32(inst)][2], ks.ck[Int32(inst)][1]
        data(seg) = ks.daf[seg.file]
        # Inside the two later segments: `ckgp` takes the one with the highest priority.
        t = tk[150] + 100.0
        @test ckgp(ctx, inst, t, 0.0, 1)[1] == Almanac._ck_eval(data(withav), withav, t, 0.0, false)[2]
        # In the later segment without angular velocity only: `ckgp` takes it, `ckgpav`
        # passes over it.
        t = tk[125] + 100.0
        @test ckgp(ctx, inst, t, 0.0, 1)[1] == Almanac._ck_eval(data(noav), noav, t, 0.0, false)[2]
        @test ckgpav(ctx, inst, t, 0.0, 1)[1] == Almanac._ck_eval(data(base), base, t, 0.0, true)[2]
        @test ckgp(ctx, inst, t, 0.0, 1)[1] != ckgpav(ctx, inst, t, 0.0, 1)[1]
        # Just outside a segment of higher priority, with a tolerance that reaches it: its
        # end point is returned, and the clock time of the answer is that end point.
        t = tk[140] - 50.0
        cmat, av, clkout = ckgpav(ctx, inst, t, 100.0, 1)
        @test clkout == tk[140]
        @test cmat == Almanac._ck_eval(data(withav), withav, tk[140], 0.0, true)[2]
        oracle_ck_reset(inst)
        r = SPICE.ckgpav(inst, t, 100.0, "J2000")
        @test r[3] == clkout && maximum(abs.(r[1] .- cmat)) <= CK_TOL_CMAT
        # `pxform` follows the rule of `ckgp`, `sxform` the rule of `ckgpav`.
        t = tk[125] + 100.0
        et = sct2e(ctx, CKFix.SC_TDB, t)
        R = pxform(ctx, "J2000", "TESTSC_T3", et)
        X = sxform(ctx, "J2000", "TESTSC_T3", et)
        @test maximum(abs.(R .- ckgp(ctx, inst, t, 0.0, 1)[1])) <= 1.0e-13
        @test maximum(abs.(X[SOneTo(3), SOneTo(3)] .- ckgpav(ctx, inst, t, 0.0, 1)[1])) <= 1.0e-13
        @test maximum(abs.(R .- X[SOneTo(3), SOneTo(3)])) > 0.1
    end

    @apart @testset "a BigFloat epoch through CK types 5 and 6" begin
        # Regression: the work vectors of the interpolation were MVectors, which
        # StaticArrays cannot leave uninitialized for BigFloat.
        for case in CK_CASES
            (case.dtype in (5, 6) && case.sc !== nothing) || continue
            et = sct2e(ctx, case.sc, ck_tags(case)[2] + 0.25)
            r = pxform(ctx, "J2000", case.frame, et)
            @test maximum(abs.(Float64.(pxform(ctx, "J2000", case.frame, big(et))) - r)) <= 1.0e-12
        end
        # Regression: a BigFloat epoch gave the exact derivative, not the angular velocity
        # of the segment (here a type 3 segment, piecewise constant).
        case = only(c for c in CK_CASES if c.frame == "TESTSC_T3")
        et = sct2e(ctx, case.sc, ck_tags(case)[2] + 0.25)
        @test sxform(ctx, "J2000", case.frame, big(et))[4:6, 1:3] == sxform(ctx, "J2000", case.frame, et)[4:6, 1:3]
    end

    @apart @testset "pxform, sxform and spkezr with CK frames" begin
        others = ("J2000", "IAU_EARTH", CKFix.TK_FRAME, "TESTSC_T5S1")
        for case in CK_CASES
            tags = ck_tags(case)
            dpx = Float64[]; dsx = Float64[]; dds = Float64[]; dst = Float64[]
            agree_avail = true
            structure_ok = true
            navail = 0
            navail_off = 0      # rotations that exist at a tick that is not a time tag
            nticks = nsample(100, 300)
            for _ in 1:nticks
                t = ck_random_tick(rng, case, tags)
                0 <= t || continue
                ontag = t in tags
                et = sct2e(ctx, case.sc, t)
                for other in others
                    other == case.frame && continue
                    oracle_frame_reset(case.inst)
                    Rc = oracle_try(() -> SPICE.pxform(other, case.frame, et))
                    R = alm_try(() -> pxform(ctx, other, case.frame, et))
                    agree_avail &= (R === nothing) == (Rc === nothing)
                    if R !== nothing && Rc !== nothing
                        navail += 1
                        navail_off += !ontag
                        append!(dpx, abs.(R .- Rc))
                        Rb = pxform(ctx, case.frame, other, et)
                        structure_ok &= maximum(abs.(Rb .- R')) <= 1.0e-14
                    end
                    oracle_frame_reset(case.inst)
                    Xc = oracle_try(() -> SPICE.sxform(other, case.frame, et))
                    X = alm_try(() -> sxform(ctx, other, case.frame, et))
                    agree_avail &= (X === nothing) == (Xc === nothing)
                    if X !== nothing && Xc !== nothing
                        append!(dsx, abs.(X[SOneTo(3), SOneTo(3)] .- Xc[1:3, 1:3]))
                        append!(dds, abs.(X[SVector(4, 5, 6), SOneTo(3)] .- Xc[4:6, 1:3]) ./ CK_RATE)
                        structure_ok &= X[SVector(4, 5, 6), SVector(4, 5, 6)] == X[SOneTo(3), SOneTo(3)]
                        structure_ok &= all(iszero, X[SOneTo(3), SVector(4, 5, 6)])
                    end
                end
                oracle_frame_reset(case.inst)
                sc = oracle_try(() -> SPICE.spkezr("MOON", et, case.frame, "NONE", "EARTH"))
                s = alm_try(() -> spkezr(ctx, "MOON", et, case.frame, "NONE", "EARTH"))
                agree_avail &= (s === nothing) == (sc === nothing)
                if s !== nothing && sc !== nothing
                    r = norm(sc[1][1:3])
                    append!(dst, abs.(s[1][SOneTo(3)] .- sc[1][1:3]) ./ r)
                    append!(dst, abs.(s[1][SVector(4, 5, 6)] .- sc[1][4:6]) ./ (r * CK_RATE))
                    structure_ok &= abs(s[2] - sc[2]) <= 1.0e-14 * abs(sc[2])
                    oracle_frame_reset(case.inst)
                    pc = SPICE.spkpos("MOON", et, case.frame, "NONE", "EARTH")
                    p = spkpos(ctx, "MOON", et, case.frame, "NONE", "EARTH")
                    append!(dst, abs.(p[1] .- pc[1]) ./ r)
                end
            end
            @test agree_avail
            @test structure_ok
            if case.dtype == 1
                # Tolerance zero: a type 1 frame exists at the pointing instances only, so
                # `navail` has no fixed bound; no rotation exists away from a time tag.
                @test navail_off == 0
                continue
            end
            @test navail > nticks
            a = report_quantiles("pxform $(case.label)", dpx)
            @test a.max <= CK_TOL_ROT
            if case.av
                b = report_quantiles("sxform dR / $CK_RATE $(case.label)", dds)
                c = report_quantiles("spkezr, relative, $(case.label)", dst)
                @test maximum(dsx) <= CK_TOL_ROT
                @test b.max <= CK_TOL_DROT
                @test c.max <= CK_TOL_STATE
            else
                @test isempty(dds)
            end
        end
    end

    @apart @testset "chains meet at the reference frame of the CK segment" begin
        # `zzrefch0_` and `zzfrmch0_` follow the chain through the CK segment frame, so the
        # result is the C-matrix alone; the interpolation angle at time tags is zero.
        tags = CKFix.ticks_tdb()
        same = true
        for i in 1:13:length(tags)
            et = SPICE.sct2e(CKFix.SC_TDB, tags[i])
            oracle_frame_reset(-77030)
            same &= Matrix(pxform(ctx, "IAU_EARTH", "TESTSC_T3_EARTH", et)) ==
                SPICE.pxform("IAU_EARTH", "TESTSC_T3_EARTH", et)
            oracle_frame_reset(-77030)
            same &= Matrix(sxform(ctx, "TESTSC_T3_EARTH", "IAU_EARTH", et)) ==
                SPICE.sxform("TESTSC_T3_EARTH", "IAU_EARTH", et)
        end
        @test same
    end

    # `cke04_` normalizes the quaternion with `vhatg_`, whose norm is that of `vnormg_`
    # (components divided by the largest); the plain norm changes the last bit.
    @apart @testset "type 4: the CSPICE rotation to the bit" begin
        case = only(c for c in CK_CASES if c.dtype == 4)
        tags = ck_tags(case)
        fails = Failures()
        for _ in 1:60
            tick = ck_interior_tick(rng, case, tags, 1:(length(tags) - 1))
            et = SPICE.sct2e(case.sc, tick)
            oracle_frame_reset(case.inst)
            check!(fails, isequal(pxform(ctx, "J2000", case.frame, et), SPICE.pxform("J2000", case.frame, et)), "pxform", tick)
            oracle_frame_reset(case.inst)
            check!(fails, isequal(sxform(ctx, "J2000", case.frame, et), SPICE.sxform("J2000", case.frame, et)), "sxform", tick)
            oracle_ck_reset(case.inst)
            a, c = ckgpav(ctx, case.inst, tick, 0.0, "J2000"), SPICE.ckgpav(case.inst, tick, 0.0, "J2000")
            check!(fails, isequal(a[1], c[1]) && isequal(a[2], c[2]) && a[3] === c[3], "ckgpav", tick)
        end
        @test isempty(fails)
    end

    @apart @testset "type 1 frames at their pointing instances" begin
        for case in CK_CASES[1:2]
            tags = ck_tags(case)
            n = 0
            ok = true
            for i in eachindex(tags)
                et = sct2e(ctx, case.sc, tags[i])
                oracle_frame_reset(case.inst)
                Rc = oracle_try(() -> SPICE.pxform("J2000", case.frame, et))
                R = alm_try(() -> pxform(ctx, "J2000", case.frame, et))
                ok &= (R === nothing) == (Rc === nothing)
                R === nothing && continue
                Rc === nothing && continue
                n += 1
                ok &= maximum(abs.(R .- Rc)) <= CK_TOL_ROT
                oracle_frame_reset(case.inst)
                Xc = oracle_try(() -> SPICE.sxform("J2000", case.frame, et))
                X = alm_try(() -> sxform(ctx, "J2000", case.frame, et))
                ok &= (X === nothing) == (Xc === nothing) == !case.av
                X === nothing || Xc === nothing ||
                    (ok &= maximum(abs.(X .- Xc)) <= CK_TOL_ROT)
                # The exact derivative of a stored instance is zero.
                ok &= all(iszero, pxder(ctx, "J2000", case.frame, et, Val(1))[2])
            end
            @test ok
            @test n > 100       # the clock conversion returns most of the tags exactly
        end
    end

    @apart @testset "derivatives of the interpolated rotation, and the CSPICE angular velocity" begin
        measured("  exact derivative (pxder) against CSPICE angular velocity (sxform), |ΔdR| / $CK_RATE:")
        for case in CK_CASES
            (case.dtype == 1 || !case.av) && continue
            tags = ck_tags(case)
            tdt = case.sc == CKFix.SC_TDT
            # Two ranges of tags: the clock runs at its nominal rate in the first, 1e-5
            # faster in the second.
            ranges = tdt ? (2:28, 31:78) : (2:35, 181:225)
            h = 0.05
            fd1 = Float64[]; fd2 = Float64[]
            dav = (Float64[], Float64[])
            consistent = true
            for (k, range) in enumerate(ranges), _ in 1:60
                t = ck_interior_tick(rng, case, tags, range)
                et = sct2e(ctx, case.sc, t)
                J = pxder(ctx, "J2000", case.frame, et, Val(2))
                Jp = pxder(ctx, "J2000", case.frame, et + h, Val(1))
                Jm = pxder(ctx, "J2000", case.frame, et - h, Val(1))
                consistent &= maximum(abs.(J[1] .- pxform(ctx, "J2000", case.frame, et))) <= 1.0e-14
                consistent &= maximum(abs.(pxder(ctx, "J2000", case.frame, et, Val(1))[2] .- J[2])) <= 1.0e-14 * CK_RATE
                append!(fd1, abs.(J[2] .- (Jp[1] .- Jm[1]) ./ 2h) ./ CK_RATE)
                append!(fd2, abs.(J[3] .- (Jp[2] .- Jm[2]) ./ 2h) ./ CK_RATE^2)
                X = sxform(ctx, "J2000", case.frame, et)
                append!(dav[k], abs.(J[2] .- X[SVector(4, 5, 6), SOneTo(3)]) ./ CK_RATE)
                # The rotation stays a rotation to first order: Rᵀ dR is antisymmetric.
                w = J[1]' * J[2]
                consistent &= maximum(abs.(w .+ w')) <= 1.0e-12 * CK_RATE * 1.0e3
            end
            @test consistent
            a = report_quantiles("pxder order 1 against finite difference, $(case.label)", fd1)
            b = report_quantiles("pxder order 2 against finite difference, $(case.label)", fd2)
            @test a.max <= 1.0e-6
            @test b.max <= 1.0e-5
            measured(
                @sprintf(
                    "    %-26s nominal clock rate: max %.2e   clock 1e-5 fast: max %.2e",
                    case.label, maximum(dav[1]), maximum(dav[2])
                )
            )
            # The derivatives differ by the interpolation error of the data type, less than
            # 1 percent.
            @test max(maximum(dav[1]), maximum(dav[2])) <= 1.0e-2
            if case.dtype == 2 || case.label in ("type 5 subtype 0", "type 5 subtype 1")
                # The CSPICE angular velocity is the derivative with respect to the nominal
                # clock, so the two agree where the clock runs at the nominal rate.
                @test maximum(dav[1]) <= 1.0e-9
                @test 1.0e-6 <= maximum(dav[2]) <= 2.0e-5
            end
        end
    end

    # Regression: order 1 was the velocity of `spkezr`, which takes the angular velocity of
    # the segment (4e-4 relative off the derivative).
    @apart @testset "spkder in a CK frame: order 1 is the derivative of the position" begin
        case = CK_CASES[4]
        et = sct2e(ctx, case.sc, ck_interior_tick(rng, case, ck_tags(case), 2:35))
        pos(t) = spkpos(ctx, "MOON", t, case.frame, "NONE", "EARTH")[1]
        h = 0.05
        fd = (8 .* (pos(et + h) .- pos(et - h)) .- (pos(et + 2h) .- pos(et - 2h))) ./ (12h)
        r, v = spkder(ctx, "MOON", et, case.frame, "EARTH", Val(1))
        @test r == spkezr(ctx, "MOON", et, case.frame, "NONE", "EARTH")[1][SOneTo(3)]
        @test isapprox(v, fd; rtol = 1.0e-9)
    end

    @apart @testset "no allocation, inferred types" begin
        tk = CKFix.ticks_tdb()
        for case in CK_CASES
            tags = ck_tags(case)
            t = case.dtype == 1 ? tags[17] : ck_interior_tick(rng, case, tags, 2:28)
            @test CKFix.warm(alloc_ckgp, ks, case.inst, t, 0.0, 1) == 0 skip = STACK_BUFFERS_ESCAPE
            @test CKFix.warm(alloc_ckgp, ks, case.inst, t, 5000.0, 17) == 0 skip = STACK_BUFFERS_ESCAPE
            @test CKFix.warm(alloc_ckgpav, ks, case.inst, t, 5000.0, 17) == 0 skip = STACK_BUFFERS_ESCAPE
            @test (@inferred Nothing ckgp(ks, case.inst, t, 0.0, 1)) isa
                Tuple{SMatrix{3, 3, Float64, 9}, Float64}
            @test (@inferred Nothing ckgpav(ks, case.inst, t, 0.0, 1)) isa
                (case.av ? Tuple{SMatrix{3, 3, Float64, 9}, SVector{3, Float64}, Float64} : Nothing)
            case.dtype == 1 && continue
            et = sct2e(ctx, case.sc, t)
            id = Int(namfrm(ctx, case.frame))
            iau = Int(namfrm(ctx, "IAU_EARTH"))
            @test CKFix.warm(alloc_ck_pxform, ctx, 1, id, et) == 0 skip = STACK_BUFFERS_ESCAPE
            @test CKFix.warm(alloc_ckfrot, ctx, case.inst, et) == 0 skip = STACK_BUFFERS_ESCAPE
            @test CKFix.warm(alloc_ck_pxform, ctx, id, iau, et) == 0 skip = STACK_BUFFERS_ESCAPE
            @test CKFix.warm(alloc_ck_pxder, ctx, 1, id, et, Val(1)) == 0 skip = STACK_BUFFERS_ESCAPE
            @test CKFix.warm(alloc_ck_pxder, ctx, iau, id, et, Val(3)) == 0 skip = STACK_BUFFERS_ESCAPE
            @test (@inferred pxform(ctx, 1, id, et)) isa SMatrix{3, 3, Float64, 9}
            @test (@inferred pxder(ctx, 1, id, et, Val(2))) isa NTuple{3, SMatrix{3, 3, Float64, 9}}
            @test (
                @inferred Almanac.frame_rotation(
                    ks, Int32(1), Int32(id),
                    Almanac.taylor_var(et, Val(2))
                )
            ) isa SMatrix{3, 3, Almanac.Taylor{2, Float64}, 9}
            case.av || continue
            @test CKFix.warm(alloc_ck_sxform, ctx, 1, id, et) == 0 skip = STACK_BUFFERS_ESCAPE
            @test CKFix.warm(alloc_ckfxfm, ctx, case.inst, et) == 0 skip = STACK_BUFFERS_ESCAPE
            @test CKFix.warm(alloc_ck_sxform, ctx, iau, id, et) == 0 skip = STACK_BUFFERS_ESCAPE
            @test CKFix.warm(alloc_ck_spkezr, ctx, et, id) == 0 skip = STACK_BUFFERS_ESCAPE
            @test (@inferred sxform(ctx, 1, id, et)) isa SMatrix{6, 6, Float64, 36}
            @test (@inferred spkezr(ctx, 301, et, id, "NONE", 399)) isa Tuple{SVector{6, Float64}, Float64}
        end
        # A fixed-offset frame on top of a CK frame, and two CK frames.
        et = sct2e(ctx, CKFix.SC_TDB, tk[20] + 1000.0)
        cam = Int(namfrm(ctx, CKFix.TK_FRAME))
        t5 = Int(namfrm(ctx, "TESTSC_T5S1"))
        @test CKFix.warm(alloc_ck_pxform, ctx, cam, t5, et) == 0 skip = STACK_BUFFERS_ESCAPE
        @test CKFix.warm(alloc_ck_sxform, ctx, cam, t5, et) == 0 skip = STACK_BUFFERS_ESCAPE
        @test CKFix.warm(alloc_ck_pxder, ctx, cam, t5, et, Val(2)) == 0 skip = STACK_BUFFERS_ESCAPE
    end

    @apart @testset "ckcov" begin
        nwindows = 0
        fails = Failures()
        for p in ckpaths, id in ckobj(p), needav in (false, true),
                level in ("SEGMENT", "INTERVAL"), tol in (0.0, 700.0), timsys in ("SCLK", "TDB")
            c = Float64[x for x in SPICE.ckcov(p, id, needav, level, tol, timsys)]
            n = ckcov(ctx, p, id, needav, level, tol, timsys)
            same = n isa Window && length(c) == length(n) && all(abs.(c .- n) .<= 1.0e-6)
            same || @info "ckcov differs" p id needav level tol timsys length(c) length(n)
            check!(fails, same, "ckcov", basename(p), id, needav, level, tol, timsys)
            nwindows += !isempty(n)
        end
        @test isempty(fails)
        @test nwindows > 100
        p = ckpaths[1]
        @test ckcov(ctx, p, -77003, false, "segment", 0.0, "sclk") ==
            Window([CKFix.ticks_tdb()[1], CKFix.ticks_tdb()[end]])
        @test wncard(ckcov(ctx, p, -77002, false, "INTERVAL", 0.0, "SCLK")) ==
            length(CKFix.type2_intervals())
        # `ckcov!` adds the coverage to the intervals already in the window, as
        # `ckcov_c` does with its cell.
        pre = Window([-2.0, -1.0, 1.0e12, 2.0e12])
        cell = SPICE.SpiceDoubleCell(2000)
        SPICE.wninsd!(cell, -2.0, -1.0)
        SPICE.wninsd!(cell, 1.0e12, 2.0e12)
        SPICE.ckcov!(p, -77003, false, "INTERVAL", 0.0, "SCLK", cell)
        @test ckcov!(pre, ctx, p, -77003, false, "INTERVAL", 0.0, "SCLK") === pre
        @test collect(pre) == Float64[x for x in cell] && wncard(pre) > 2
        @test isempty(ckcov(ctx, p, -77011, true, "INTERVAL", 0.0, "SCLK"))
        @test isempty(ckcov(ctx, p, -4242, false, "INTERVAL", 0.0, "SCLK"))
        @test throws_kind(() -> ckcov(ctx, p, -77003, false, "RECORD", 0.0, "SCLK"), :invalidoption)
        @test throws_kind(() -> ckcov(ctx, p, -77003, false, "SEGMENT", 0.0, "UTC"), :notsupported)
        @test throws_kind(() -> ckcov(ctx, p, -77003, false, "SEGMENT", -1.0, "SCLK"), :valueoutofrange)
        @test throws_kind(
            () -> ckcov(ctx, Kernels.DE440S, 399, false, "SEGMENT", 0.0, "SCLK"),
            :invalidfiletype
        )
    end

    # `ckr06_` signals INVALIDSUBTYPE for a mini-segment subtype outside 0:3; `ckr05_`
    # signals NOTSUPPORTED for the same fault of a type 5 segment.
    @apart @testset "a type 6 mini-segment of an unknown subtype" begin
        src = only(p for p in ckpaths if -77006 in ckobj(p))
        daf = Almanac.open_daf(src)
        seg = only(s for s in daf.cksegments if s.inst == -77006)
        d, e = daf.data, seg.eaddr
        n = round(Int, d[e])
        ptrbas = e - 2 - (n + 1)
        minie = round(Int, d[ptrbas + 2]) + seg.baddr - 2    # end of the first mini-segment
        bad = joinpath(mktempdir(), basename(src))
        cp(src, bad)
        open(bad, "r+") do io
            seek(io, 8 * (minie - 2 - 1))
            write(io, 9.0)                                 # the subtype word
        end
        c2 = alm_context([filter(!=(src), set); bad])
        @test throws_kind(() -> ckgp(c2, -77006, seg.t0, 0.0, "J2000"), :invalidsubtype)
    end

    @apart @testset "frames without data" begin
        tk = CKFix.ticks_tdb()
        et = sct2e(ctx, CKFix.SC_TDB, tk[20] + 1000.0)
        # A CK frame without any segment, an epoch outside the coverage, a frame whose
        # segments have no angular velocity, and an epoch outside the clock.
        @test throws_kind(() -> pxform(ctx, "J2000", "TESTSC_NODATA", et), :noframeconnect)
        @test_throws SPICE.SpiceError SPICE.pxform("J2000", "TESTSC_NODATA", et)
        @test throws_kind(() -> pxform(ctx, "J2000", "TESTSC_T3", et + 5.0e4), :noframeconnect)
        @test_throws SPICE.SpiceError SPICE.pxform("J2000", "TESTSC_T3", et + 5.0e4)
        @test pxform(ctx, "J2000", "TESTSC_T3_NOAV", et) isa SMatrix
        @test throws_kind(() -> sxform(ctx, "J2000", "TESTSC_T3_NOAV", et), :noframeconnect)
        @test throws_kind(
            () -> spkezr(ctx, "MOON", et, "TESTSC_T3_NOAV", "NONE", "EARTH"),
            :noframeconnect
        )
        @test spkpos(ctx, "MOON", et, "TESTSC_T3_NOAV", "NONE", "EARTH")[1] isa SVector
        @test throws_kind(() -> pxform(ctx, "J2000", "TESTSC_T3", -1.0e6), :valueoutofrange)
        @test_throws SPICE.SpiceError SPICE.pxform("J2000", "TESTSC_T3", -1.0e6)
        # The CK frame to itself and to the frame fixed to it need no CK data.
        @test pxform(ctx, "TESTSC_NODATA", "TESTSC_NODATA", et) == one(SMatrix{3, 3, Float64})
        Rc = SPICE.pxform(CKFix.TK_FRAME, "TESTSC_T3", et + 5.0e4)
        @test maximum(abs.(pxform(ctx, CKFix.TK_FRAME, "TESTSC_T3", et + 5.0e4) .- Rc)) <= CK_TOL_ROT
        Xc = SPICE.sxform(CKFix.TK_FRAME, "TESTSC_T3", et + 5.0e4)
        @test maximum(abs.(sxform(ctx, CKFix.TK_FRAME, "TESTSC_T3", et + 5.0e4) .- Xc)) <= CK_TOL_ROT
        # Without the SCLK kernel, and without the CK files, the frame has no connection.
        noclock = alm_context([Kernels.LSK, CKFix.frame_kernel(), ckpaths...])
        @test throws_kind(() -> pxform(noclock, "J2000", "TESTSC_T3", et), :noframeconnect)
        @test ckgp(noclock, -77003, tk[20], 0.0, "J2000") !== nothing
        @test throws_kind(() -> ckgp(noclock, -77003, tk[20], 0.0, "IAU_EARTH"), :kernelvarnotfound)
        nock = alm_context([Kernels.LSK, CKFix.sclk_kernel(), CKFix.frame_kernel()])
        @test throws_kind(() -> pxform(nock, "J2000", "TESTSC_T3", et), :noframeconnect)
        @test throws_kind(() -> sxform(nock, "J2000", "TESTSC_T3", et), :noframeconnect)
        # The single link: `nothing` without the SCLK kernel, without any CK (checked first,
        # as in `ckfrot_`), for clock ID 0 of a CK ID above -1000, and outside the coverage.
        @test ckfrot(noclock, -77003, et) === nothing && ckfxfm(noclock, -77003, et) === nothing
        @test ckfrot(nock, -77003, -1.0e6) === nothing && ckfxfm(nock, -77003, -1.0e6) === nothing
        @test ckfrot(ctx, -5, et) === nothing && oracle_ckfrot(-5, et) === nothing
        @test ckfrot(ctx, -77003, et + 5.0e4) === nothing
        @test throws_kind(() -> ckfrot(ctx, -77003, -1.0e6), :valueoutofrange)
        @test_throws SPICE.SpiceError oracle_ckfrot(-77003, -1.0e6)
        # Unloading the CK file of higher priority gives the first profile back.
        t = tk[150] + 100.0
        e150 = sct2e(ctx, CKFix.SC_TDB, t)
        two = alm_context(set)
        before = pxform(two, "J2000", "TESTSC_T3", e150)
        unload(two, ckpaths[3])
        after = pxform(two, "J2000", "TESTSC_T3", e150)
        @test maximum(abs.(before .- after)) > 0.1
        @test after == pxform(two, "J2000", "TESTSC_T3_NOAV", e150)
    end

    @apart @testset "CSPICE answers that depend on the call history" begin
        tk = CKFix.ticks_tdb()
        # 1. `ckr06` keeps the mini-segment of the last call: after a gap request it keeps a
        # clock rate rounded to 0, so the next request has wrong derivatives.
        t = tk[192] + 0.4 * (tk[193] - tk[192])
        oracle_ck_reset(-77006)
        fresh = SPICE.ckgpav(-77006, t, 300.0, "J2000")
        SPICE.ckgpav(-77006, tk[130] - 100.0, 300.0, "J2000")
        stale = SPICE.ckgpav(-77006, t, 300.0, "J2000")
        ours = ckgpav(ctx, -77006, t, 300.0, "J2000")
        @test maximum(abs.(ours[1] .- fresh[1])) <= CK_TOL_CMAT
        @test ours == ckgpav(ctx, -77006, t, 300.0, "J2000")
        measured(
            @sprintf(
                "  CSPICE type 6, same request after a gap request: C-matrix changes by %.2e",
                maximum(abs.(stale[1] .- fresh[1]))
            )
        )
        # 2. `ckbsr` keeps the segment of the last search: after a search that needs angular
        # velocity, one that does not takes it though a higher-priority segment covers.
        t = tk[125] + 100.0
        oracle_ck_reset(-77003)
        fresh = SPICE.ckgp(-77003, t, 0.0, "J2000")
        SPICE.ckgpav(-77003, t, 0.0, "J2000")
        stale = SPICE.ckgp(-77003, t, 0.0, "J2000")
        ours = ckgp(ctx, -77003, t, 0.0, "J2000")
        @test maximum(abs.(ours[1] .- fresh[1])) <= CK_TOL_CMAT
        measured(
            @sprintf(
                "  CSPICE ckgp after ckgpav, same request: C-matrix changes by %.2e",
                maximum(abs.(stale[1] .- fresh[1]))
            )
        )
        oracle_ck_reset(-77003)
        oracle_ck_reset(-77006)
    end

    @apart @testset "ckfrot and ckfxfm: one link of a CK frame" begin
        drot = Float64[]; dxf = Float64[]
        agree = true
        nrot = 0; nxf = 0; nq = 0
        for case in CK_CASES
            tags = ck_tags(case)
            for _ in 1:nsample(20, 100)
                et = sct2e(ctx, case.sc, ck_random_tick(rng, case, tags))
                nq += 1
                oracle_ck_reset(case.inst)
                c = oracle_ckfrot(case.inst, et)
                r = ckfrot(ctx, case.inst, et)
                agree &= (r === nothing) == (c === nothing)
                if r !== nothing && c !== nothing
                    nrot += 1
                    agree &= r[2] == c[2]
                    append!(drot, abs.(r[1] .- c[1]))
                end
                oracle_ck_reset(case.inst)
                c = oracle_ckfxfm(case.inst, et)
                x = ckfxfm(ctx, case.inst, et)
                agree &= (x === nothing) == (c === nothing)
                if x !== nothing && c !== nothing
                    nxf += 1
                    agree &= x[2] == c[2]
                    # Rotation blocks absolute, derivative block relative to the rate.
                    scale = [i > 3 && j <= 3 ? CK_RATE : 1.0 for i in 1:6, j in 1:6]
                    append!(dxf, abs.(x[1] .- c[1]) ./ scale)
                end
            end
        end
        @test agree
        # Type 1 gives pointing at its time tags only, and four of the fourteen cases
        # have no angular velocity (or no pointing between the tags), so fewer are found.
        @test nrot > nq ÷ 2 && nxf > nq ÷ 3
        a = report_quantiles("ckfrot: rotation", drot)
        b = report_quantiles("ckfxfm: blocks, derivative block / $CK_RATE", dxf)
        @test a.max <= CK_TOL_CMAT
        @test b.max <= CK_TOL_CMAT
        # The rotation is generic over the number type of the epoch: with a dual number
        # its derivative is the exact derivative of `pxder`.
        tk = CKFix.ticks_tdb()
        et = sct2e(ctx, CKFix.SC_TDB, tk[10] + 0.4 * (tk[11] - tk[10]))
        R = ckfrot(ctx, -77003, ForwardDiff.Dual(et, 1.0))[1]
        J = pxder(ctx, "TESTSC_T3", "J2000", et, Val(1))
        @test maximum(abs.(map(e -> ForwardDiff.partials(e, 1), R) .- J[2])) <= 1.0e-14 * CK_RATE
        # Regression: calls without derivatives gave a MethodError for a dual number.
        @test throws_kind(() -> ckfxfm(ctx, -77003, ForwardDiff.Dual(et, 1.0)), :badarg)
        @test throws_kind(() -> ckgp(ctx, -77003, ForwardDiff.Dual(tk[10], 1.0), 0.0, "J2000"), :badarg)
        @test throws_kind(() -> ckgpav(ctx, -77003, tk[10], ForwardDiff.Dual(0.5, 1.0), "J2000"), :badarg)
    end

    @apart @testset "records of type 2 and type 3 segments" begin
        h = dafopr(ckpaths[1])
        hc = SPICE.dafopr(ckpaths[1])
        d2 = d3 = Float64[]
        try
            dafbfs(h)
            SPICE.dafbfs(hc)
            same = true
            nseg = 0
            while daffna(h)
                @assert SPICE.daffna()
                d = dafgs(h)
                same &= d == collect(SPICE.dafgs(5))
                _, ic = dafus(d, 2, 6)
                ic[3] in (2, 3) || continue
                nseg += 1
                if ic[3] == 2
                    d2 = d
                    n = cknr02(h, d)
                    same &= n == oracle_cknr(2, hc, d)
                    same &= all(i -> ckgr02(h, d, i) == oracle_ckgr(2, hc, d, i, 10), 1:n)
                else
                    d3 = d
                    n = cknr03(h, d)
                    len = ic[4] == 1 ? 8 : 5
                    same &= n == oracle_cknr(3, hc, d)
                    same &= all(i -> ckgr03(h, d, i) == oracle_ckgr(3, hc, d, i, len), 1:n)
                end
            end
            @test same
            @test nseg == 6                    # one type 2 and five type 3 segments
            @test cknr02(h, d2) == length(CKFix.type2_intervals())
            # The kinds of CSPICE: a descriptor of the other type, a record number outside.
            n3 = cknr03(h, d3)
            @test throws_kind(() -> cknr02(h, d3), :ckwrongdatatype)
            @test_throws SPICE.SpiceError oracle_cknr(2, hc, d3)
            @test throws_kind(() -> ckgr03(h, d2, 1), :ckwrongdatatype)
            @test_throws SPICE.SpiceError oracle_ckgr(3, hc, d2, 1, 5)
            @test throws_kind(() -> ckgr02(h, d2, 0), :cknonexistrec)
            @test_throws SPICE.SpiceError oracle_ckgr(2, hc, d2, 0, 10)
            @test throws_kind(() -> ckgr03(h, d3, n3 + 1), :cknonexistrec)
            @test_throws SPICE.SpiceError oracle_ckgr(3, hc, d3, n3 + 1, 8)
        finally
            dafcls(h)
            SPICE.dafcls(hc)
        end
        @test throws_kind(() -> ckgr02(h, d2, 1), :dafnosuchhandle)
    end

    @apart @testset "records of type 1, 4, 5 and 6 segments" begin
        same = true
        types = Int[]
        d = Dict{Int, Vector{Float64}}()
        for p in ckpaths[1:2]
            h = dafopr(p)
            hc = SPICE.dafopr(p)
            try
                dafbfs(h)
                SPICE.dafbfs(hc)
                while daffna(h)
                    @assert SPICE.daffna()
                    descr = dafgs(h)
                    _, ic = dafus(descr, 2, 6)
                    t = ic[3]
                    t in (1, 4, 5, 6) || continue
                    push!(types, t)
                    d[t] = descr
                    if t == 6
                        nm = cknm06(h, descr)
                        same &= nm == oracle_cknr_f(:cknm06_, hc, descr)
                        for m in 1:nm
                            mp = ckmp06(h, descr, m)
                            same &= isequal(mp, oracle_ckmp06(hc, descr, m))
                            same &= all(r -> (x = ckgr06(h, descr, m, r); x == oracle_ckgr06(hc, descr, m, r, length(x))), 1:mp[4])
                        end
                    else
                        n = Dict(1 => cknr01, 4 => cknr04, 5 => cknr05)[t](h, descr)
                        same &= n == oracle_cknr_f(Symbol("cknr0$(t)_"), hc, descr)
                        get = Dict(1 => ckgr01, 4 => ckgr04, 5 => ckgr05)[t]
                        same &= all(i -> (x = get(h, descr, i); x == oracle_ckgr_f(Symbol("ckgr0$(t)_"), hc, descr, i, length(x))), 1:n)
                    end
                end
            finally
                dafcls(h)
                SPICE.dafcls(hc)
            end
        end
        @test same
        @test sort(types) == [1, 1, 4, 5, 5, 5, 5, 6]       # subtypes 0 to 3 of type 5
        # The kinds of SPICELIB, provoked on both: a descriptor of another type, a record
        # or mini-segment number outside, a closed handle.
        h = dafopr(ckpaths[2])
        hc = SPICE.dafopr(ckpaths[2])
        try
            for (f, t) in ((cknr01, 4), (cknr04, 5), (cknr05, 6), (cknm06, 4))
                @test throws_kind(() -> f(h, d[t]), :ckwrongdatatype)
            end
            @test_throws SPICE.SpiceError oracle_cknr_f(:cknr04_, hc, d[5])
            for (f, t) in ((ckgr01, 4), (ckgr04, 5), (ckgr05, 6))
                @test throws_kind(() -> f(h, d[t], 1), :ckwrongdatatype)
            end
            @test throws_kind(() -> ckmp06(h, d[4], 1), :ckwrongdatatype)
            @test throws_kind(() -> ckgr06(h, d[4], 1, 1), :ckwrongdatatype)
            n4, n5 = cknr04(h, d[4]), cknr05(h, d[5])
            @test throws_kind(() -> ckgr04(h, d[4], n4 + 1), :cknonexistrec)
            @test_throws SPICE.SpiceError oracle_ckgr_f(:ckgr04_, hc, d[4], n4 + 1, 1)
            @test throws_kind(() -> ckgr05(h, d[5], 0), :cknonexistrec)
            @test_throws SPICE.SpiceError oracle_ckgr_f(:ckgr05_, hc, d[5], 0, 1)
            nm = cknm06(h, d[6])
            @test throws_kind(() -> ckmp06(h, d[6], nm + 1), :indexoutofrange)
            @test_throws SPICE.SpiceError oracle_ckmp06(hc, d[6], nm + 1)
            @test throws_kind(() -> ckgr06(h, d[6], 0, 1), :indexoutofrange)
            @test_throws SPICE.SpiceError oracle_ckgr06(hc, d[6], 0, 1, 1)
            nr = ckmp06(h, d[6], 1)[4]
            @test throws_kind(() -> ckgr06(h, d[6], 1, nr + 1), :cknonexistrec)
            @test_throws SPICE.SpiceError oracle_ckgr06(hc, d[6], 1, nr + 1, 1)
        finally
            SPICE.dafcls(hc)
        end
        h1 = dafopr(ckpaths[1])
        d1 = d[1]
        n1 = cknr01(h1, d1)
        @test throws_kind(() -> ckgr01(h1, d1, n1 + 1), :cknonexistrec)
        dafcls(h1)
        @test throws_kind(() -> ckgr01(h1, d1, 1), :dafnosuchhandle)
        # Segments the writers do not make, with one word changed: 14, 15, 16 meta data
        # items (type 4), subtype 7 (types 5, 6), fixed-size packets of type 4.
        words(t) = (ic = dafus(d[t], 2, 6)[2]; dafgda(h, ic[5], ic[6]))
        w4, w5, w6 = words(4), words(5), words(6)
        nint6 = Int(w6[end])
        ptrbas = length(w6) - 2 - (nint6 + 1)
        bad6 = copy(w6)
        bad6[Int(w6[ptrbas + 2]) - 1 - 2] = 7.0       # subtype of the first mini-segment
        bad5 = copy(w5)
        bad5[end - 3] = 7.0
        cases = [
            (4, [w4[1:(end - 3)]; 14.0]), (4, [w4[1:(end - 2)]; 15.0]), (4, [w4[1:(end - 2)]; 16.0]),
            (5, bad5), (6, bad6),
        ]
        counts = [2, 1, 1, 1, 1, 1, 0]
        packed = sum(counts[k] * 128.0^(k - 1) for k in 1:7)
        pkts = [[10.0, 5.0, packed, 0.5, 0.1, 0.5, 0.5, 0.5, 0.01, 0.02], [30.0, 15.0, packed, 0.6, -0.1, 0.4, 0.5, 0.5, 0.03, 0.04]]
        meta = [0, 0, 22, 0, 3, 20, 2, 22, 0, 0, 0, 2, 0, 0, 10, 0, 17]
        push!(cases, (4, [pkts[1]; pkts[2]; 5.0; 15.0; Float64.(meta)]))
        # Regression: counts of 50 coefficients in a packet of 10 doubles gave a BoundsError.
        push!(cases, (4, [pkts[1][1:2]; 50.0; pkts[1][4:end]; pkts[2]; 5.0; 15.0; Float64.(meta)]))
        p = joinpath(mktempdir(), "ck_odd_segments.bc")
        hw = ckopn(p, "ODD")
        for (t, data) in cases
            dafbna(hw, dafps([0.0, 1.0], [-77900 - t, 1, t, 1, 0, 0]), "odd type $t")
            dafada(hw, data)
            dafena(hw)
        end
        ckcls(hw)
        dafcls(h)
        h = dafopr(p)
        hc = SPICE.dafopr(p)
        try
            dafbfs(h)
            descrs = Vector{Float64}[]
            while daffna(h)
                push!(descrs, dafgs(h))
            end
            @test throws_kind(() -> cknr04(h, descrs[1]), :invalidmetadata)
            @test_throws SPICE.SpiceError oracle_cknr_f(:cknr04_, hc, descrs[1])
            for k in (2, 3)
                n = cknr04(h, descrs[k])
                @test n == oracle_cknr_f(:cknr04_, hc, descrs[k])
                x = ckgr04(h, descrs[k], 1)
                @test x == oracle_ckgr_f(:ckgr04_, hc, descrs[k], 1, length(x))
            end
            @test throws_kind(() -> ckgr05(h, descrs[4], 1), :notsupported)
            @test_throws SPICE.SpiceError oracle_ckgr_f(:ckgr05_, hc, descrs[4], 1, 1)
            @test throws_kind(() -> ckgr06(h, descrs[5], 1, 1), :notsupported)
            @test_throws SPICE.SpiceError oracle_ckgr06(hc, descrs[5], 1, 1, 1)
            @test cknr04(h, descrs[6]) == oracle_cknr_f(:cknr04_, hc, descrs[6]) == 2
            for k in 1:2
                x = ckgr04(h, descrs[6], k)
                @test x == oracle_ckgr_f(:ckgr04_, hc, descrs[6], k, length(x))
                @test x == [pkts[k][1:2]; counts; pkts[k][4:end]]
            end
            @test throws_kind(() -> ckgr04(h, descrs[7], 1), :baddaf)
        finally
            dafcls(h)
            SPICE.dafcls(hc)
        end
    end

    # Regression: the type 1 pointing search takes the last of equal time tags, as `lstcld_`
    # does.
    @apart @testset "closest time tag of a type 1 segment, as lstcld" begin
        c_lstcld(x, a) = Int(
            ccall(
                (:lstcld_, SPICE.libcspice), Cint, (Ref{Cdouble}, Ref{Cint}, Ptr{Cdouble}),
                x, length(a), a
            )
        )
        arrays = ([1.0, 2.0, 2.0, 3.0], [1.0, 1.0, 2.0], [1.0, 2.0, 3.0, 3.0], [5.0, 5.0, 5.0], [1.0, 3.0])
        for a in arrays, x in (0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 5.0, 6.0)
            # The array starts after two other words, as the times of a segment do.
            @test Almanac._lstcld([-9.0; -9.0; a], 2, length(a), x) == c_lstcld(x, a)
        end
        @test Almanac._lstcld([1.0, 2.0, 2.0, 3.0], 0, 4, 2.0) == 3
        @test Almanac._lstcld([1.0, 1.0, 2.0], 0, 3, 0.5) == 2
    end

    # Regression: a type 1 segment with a non-numeric record count is refused (as `ckr01_`).
    # CSPICE is not called: it would read outside the segment.
    @apart @testset "a type 1 segment with a record count that is not a number" begin
        p = joinpath(mktempdir(), "ck01_nan_count.bc")
        hw = ckopn(p, "NAN")
        dafbna(hw, dafps([0.0, 10.0], [-77001, 1, 1, 0, 0, 0]), "NAN COUNT")
        dafada(hw, [1.0, 0.0, 0.0, 0.0, 5.0, NaN])
        dafena(hw)
        ckcls(hw)
        nanctx = SpiceContext()
        furnsh(nanctx, p)
        @test throws_kind(() -> ckgp(nanctx, -77001, 5.0, 0.0, 1), :baddaf)
    end

    # Regression: damaged type 4, 5, 6 segments throw instead of reading outside the
    # segment. CSPICE is not called: it would read outside the segment.
    @apart @testset "damaged type 4, 5 and 6 segments" begin
        p = joinpath(mktempdir(), "ck_damaged.bc")
        hw = ckopn(p, "DAMAGED")
        packed = sum([2, 1, 1, 1, 1, 1, 0] .* 128.0 .^ (0:6))
        pkts = [10.0, 5.0, packed, 0.5, 0.1, 0.5, 0.5, 0.5, 0.01, 0.02]
        meta = Float64[0, 0, 12, 0, 3, 1.0e9, 1, 12, 0, 0, 0, 1, 0, 0, 10, 0, 17]
        dafbna(hw, dafps([0.0, 100.0], [-77904, 1, 4, 0, 0, 0]), "TYPE 4")
        dafada(hw, [pkts; 5.0; meta])
        dafena(hw)
        dafbna(hw, dafps([0.0, 100.0], [-77905, 1, 5, 0, 0, 0]), "TYPE 5")
        dafada(hw, [1.0, 2.0])
        dafena(hw)
        hm = ckops()
        ticks = [0.0, 10.0, 20.0, 30.0]
        ckw06(hm, -77906, "J2000", false, 0.0, 30.0, "T6", [4], [1], [1], repeat([1.0, 0.0, 0.0, 0.0], 4), [1.0], ticks, [0.0, 30.0], false)
        dafbfs(hm)
        daffna(hm)
        dc, ic = dafus(dafgs(hm), 2, 6)
        d6 = dafgda(hm, ic[5], ic[6])
        minie = Int(d6[end - 2]) - 1           # the last mini-segment pointer, before 2 words
        d6[minie] = 1.0e12                      # its packet count
        dafbna(hw, dafps(dc, [-77906, 1, 6, 0, 0, 0]), "TYPE 6")
        dafada(hw, d6)
        dafena(hw)
        ckcls(hw)
        dctx = SpiceContext()
        furnsh(dctx, p)
        @test throws_kind(() -> ckgp(dctx, -77904, 20.0, 0.0, 1), :baddaf)
        @test throws_kind(() -> ckgp(dctx, -77905, 20.0, 0.0, 1), :baddaf)
        @test throws_kind(() -> ckgp(dctx, -77906, 15.0, 0.0, 1), :baddaf)
    end

    # Regression: `ckcov` at the level INTERVAL refuses the damaged type 1, 2, 3, 5 and 6
    # segments that `ckgp` refuses, instead of reading outside the segment.
    @apart @testset "coverage of damaged type 1, 2, 3, 5 and 6 segments" begin
        # type 2: 9 words give one record by the size formula of `ckr02_`, which needs 10
        p2 = joinpath(mktempdir(), "ck02_short.bc")
        hw = ckopn(p2, "SHORT")
        dafbna(hw, dafps([0.0, 10.0], [-77902, 1, 2, 1, 0, 0]), "SHORT")
        dafada(hw, [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0])
        dafena(hw)
        ckcls(hw)
        @test throws_kind(() -> ckcov(ctx, p2, -77902, false, "INTERVAL", 0.0, "SCLK"), :baddaf)
        c2 = SpiceContext()
        furnsh(c2, p2)
        @test throws_kind(() -> ckgp(c2, -77902, 5.0, 0.0, 1), :baddaf)
        mini6(d, s) = (n = round(Int, d[s.eaddr]); round(Int, d[s.eaddr - 1 - n]) + s.baddr - 2)
        cases = (
            (-77001, (d, s) -> s.eaddr),        # record count
            (-77003, (d, s) -> s.eaddr),        # record count
            (-77050, (d, s) -> s.eaddr),        # packet count
            (-77006, (d, s) -> s.eaddr),        # mini-segment count
            (-77006, mini6),                    # packet count of the first mini-segment
        )
        for (inst, word) in cases
            src = first(p for p in ckpaths if inst in ckobj(p))
            daf = Almanac.open_daf(src)
            seg = only(s for s in daf.cksegments if s.inst == inst)
            addr = word(daf.data, seg)
            bad = joinpath(mktempdir(), basename(src))
            cp(src, bad)
            open(io -> (seek(io, 8 * (addr - 1)); write(io, 1.0e6)), bad, "r+")
            @test throws_kind(() -> ckcov(ctx, bad, inst, false, "INTERVAL", 0.0, "SCLK"), :baddaf)
            c2 = alm_context([filter(!=(src), set); bad])
            @test throws_kind(() -> ckgp(c2, inst, seg.t0, 0.0, "J2000"), :baddaf)
        end
    end

    # Regression: type 5 interval starts out of order gave a window ending before its start
    # (DAFBEGGTEND). The Hermite and Lagrange subtypes take separate paths.
    @apart @testset "a type 5 segment with interval starts out of order" begin
        dir = mktempdir()
        for subtyp in (0, 1)
            packet = zeros((8, 4, 14, 7)[subtyp + 1])
            packet[1] = 1.0
            epochs = [0.0, 10.0, 20.0, 30.0, 40.0, 50.0]
            starts = [0.0, 5.0, 30.0, 14.0, 50.0]
            p = joinpath(dir, "ck05_starts_$subtyp.bc")
            hw = ckopn(p, "STARTS")
            dafbna(hw, dafps([0.0, 50.0], [-77907, 1, 5, 1, 0, 0]), "STARTS")
            dafada(hw, [repeat(packet, 6); epochs; starts; 1.0; subtyp; 4.0; 5.0; 6.0])
            dafena(hw)
            ckcls(hw)
            sctx = SpiceContext()
            furnsh(sctx, p)
            @test throws_kind(() -> ckgp(sctx, -77907, 28.0, 5.0, 1), :dafbeggtend)
            SPICE.furnsh(p)
            cmat, clkout, found = zeros(3, 3), Ref(0.0), Ref{Cint}(0)
            ccall(
                (:ckgp_c, SPICE.libcspice), Cvoid,
                (Cint, Cdouble, Cdouble, Cstring, Ptr{Cdouble}, Ref{Cdouble}, Ref{Cint}),
                -77907, 28.0, 5.0, "J2000", cmat, clkout, found
            )
            @test cspice_kind() === :dafbeggtend
            SPICE.unload(p)
        end
    end

    # Regression: the window of `ckr05_` around a one-packet segment holds packet 2,
    # which was read past the memory map when the segment ends the file (SIGSEGV). The
    # window stops at the last packet, so the moved segment gives the same pointing.
    @apart @testset "a type 5 window past the end of the file" begin
        p = joinpath(mktempdir(), "ck05_end.bc")
        hw = ckopn(p, "END")
        packet = reshape([0.5, 0.5, 0.5, 0.5, fill(0.1, 10)...], 14, 1)
        ckw05(hw, 2, 3, 100.0, 100.0, -77908, "J2000", true, "END", [100.0], packet, 1.0, 1, [100.0])
        ckcls(hw)
        before = SpiceContext()
        furnsh(before, cp(p, joinpath(dirname(p), "ck05_before.bc")))
        # Move the segment to the last words of the file and point its summary there.
        raw = read(p)
        s = (reinterpret(Int32, raw[77:80])[1] - 1) * 1024 + 40
        b, e = Int.(reinterpret(Int32, raw[(s + 1):(s + 24)])[5:6])
        nw = length(raw) ÷ 8
        raw[(8 * (nw - (e - b)) - 7):(8nw)] .= raw[(8b - 7):(8e)]
        raw[(s + 17):(s + 24)] .= reinterpret(UInt8, Int32[nw - (e - b), nw])
        write(p, raw)
        sctx = SpiceContext()
        furnsh(sctx, p)
        want = ckgpav(before, -77908, 100.0, 0.0, "J2000")
        @test want !== nothing && ckgpav(sctx, -77908, 100.0, 0.0, "J2000") == want
    end

    # Regression: a request that the tolerance moved to the start of a short last interval
    # took the word after the last epoch as a packet (angular velocity 2e7 relative off).
    @apart @testset "a type 5 request moved to a short last interval" begin
        p = joinpath(mktempdir(), "ck05_short_last.bc")
        hw = ckopn(p, "SHORT")
        ticks = [10.0 * (k - 1) + (k >= 19 ? 50.0 : 0.0) for k in 1:20]
        quats = [[cos(1.0e-3 * t), 0.0, 0.0, sin(1.0e-3 * t)] for t in ticks]
        ckw05(hw, 1, 7, ticks[1], ticks[end], -77960, "J2000", true, "SHORT", ticks, quats, 1.0, 2, ticks[[1, 19]])
        ckcls(hw)
        sctx = SpiceContext()
        furnsh(sctx, p)
        cmat, av, clkout = ckgpav(sctx, -77960, ticks[19] - 0.5, 2.0, "J2000")
        @test (cmat, av, clkout) == ckgpav(sctx, -77960, ticks[19], 0.0, "J2000")
    end

    # Regression: a type 5 subtype 3 quaternion that interpolates to zero gives the
    # identity; the scalar parts lie on 4(t - 1.5)^2, zero at tick 1.5.
    @apart @testset "a type 5 quaternion that interpolates to zero" begin
        p = joinpath(mktempdir(), "ck05_zero_quaternion.bc")
        hw = ckopn(p, "ZERO")
        ticks = [0.0, 1.0, 2.0, 3.0]
        scalar = [9.0, 1.0, 1.0, 9.0]
        av = [1.0e-3, 2.0e-3, 3.0e-3]
        ckw05(hw, 3, 3, 0.0, 3.0, -77950, "J2000", true, "SUBTYPE 3", ticks, [[s, 0.0, 0.0, 0.0, av...] for s in scalar], 1.0, 1, [0.0])
        ckw05(hw, 1, 3, 0.0, 3.0, -77951, "J2000", false, "SUBTYPE 1", ticks, [[s, 0.0, 0.0, 0.0] for s in scalar], 1.0, 1, [0.0])
        ckcls(hw)
        zctx = SpiceContext()
        furnsh(zctx, p)
        SPICE.furnsh(p)
        try
            cmat, avz, _ = ckgpav(zctx, -77950, 1.5, 0.0, "J2000")
            r = SPICE.ckgpav(-77950, 1.5, 0.0, "J2000")
            @test cmat == r[1] == [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]
            @test avz == r[2]
            @test throws_kind(() -> ckgp(zctx, -77951, 1.5, 0.0, "J2000"), :dividebyzero)
            @test_throws SPICE.SpiceError SPICE.ckgp(-77951, 1.5, 0.0, "J2000")
        finally
            SPICE.unload(p)
        end
    end

    @apart @testset "a type 4 component with no coefficients" begin
        # Regression: a count of zero read an empty view (a BoundsError with bounds checks).
        iv = CKFix.type4_intervals()
        recs = [CKFix.chebyshev_record(a, b, 0, (9, 8, 9, 0, 7, 7, 6)) for (a, b) in iv]
        p = CKFix.write_ck("ck04_zero_count.bc") do h
            CKFix.ckw04(h, iv[1][1], iv[end][2], -77960, "J2000", true, "ZERO Q3", first.(iv), recs)
        end
        zctx = SpiceContext()
        furnsh(zctx, p)
        SPICE.furnsh(p)
        try
            s = (iv[3][1] + iv[3][2]) / 2 + 17.0
            a, c = ckgpav(zctx, -77960, s, 0.0, "J2000"), SPICE.ckgpav(-77960, s, 0.0, "J2000")
            @test isequal(a[1], c[1]) && isequal(a[2], c[2])
        finally
            SPICE.unload(p)
        end
    end

    @apart @testset "concurrent readers" begin
        if Threads.nthreads() == 1
            skip_notice("10. concurrent CK readers", "one thread only")
        else
            jobs = Tuple{String, Float64}[]
            for case in CK_CASES, _ in 1:40
                (case.dtype == 1 || !case.av) && continue
                tags = ck_tags(case)
                push!(jobs, (case.frame, sct2e(ctx, case.sc, ck_interior_tick(rng, case, tags, 2:28))))
            end
            serial = [(pxform(ctx, "IAU_EARTH", f, et), sxform(ctx, "J2000", f, et)) for (f, et) in jobs]
            results = Vector{Bool}(undef, 16)
            @sync for k in 1:16
                Threads.@spawn begin
                    good = true
                    for rep in 1:20, (i, (f, et)) in enumerate(jobs)
                        good &= pxform(ctx, "IAU_EARTH", f, et) == serial[i][1]
                        good &= sxform(ctx, "J2000", f, et) == serial[i][2]
                    end
                    results[k] = good
                end
            end
            @test all(results)
        end
    end

    # Regression: the derivatives came from the segment of `pxform`, while the values of
    # `sxform` and `spkezr` come from the earlier segment, which has angular velocity.
    @apart @testset "ForwardDiff of sxform and spkezr over a later segment without angular velocity" begin
        tk = CKFix.ticks_tdb()
        q = [CKFix.attitude(CKFix.seconds(x), 3)[1] for x in tk]
        p = CKFix.write_ck("noav_later.bc") do h
            CKFix.ckw03(h, tk[1], tk[end], -77003, "J2000", "no av", tk, q, nothing, tk[CKFix.START_INDEX])
        end
        own = alm_context([set..., p])
        et = sct2e(own, CKFix.SC_TDB, (tk[60] + tk[61]) / 2)
        @assert pxform(own, "J2000", "TESTSC_T3", et) != sxform(own, "J2000", "TESTSC_T3", et)[SOneTo(3), SOneTo(3)]
        # The rotation and the position; the derivatives of the rate and of the velocity are
        # exact, not those of the angular velocity of the segment.
        h = 0.01
        for f in (
                t -> sxform(own, "J2000", "TESTSC_T3", t)[SOneTo(3), SOneTo(3)],
                t -> spkezr(own, "MOON", t, "TESTSC_T3", "NONE", "EARTH")[1][SOneTo(3)],
            )
            @test isapprox(ForwardDiff.derivative(f, et), (f(et + h) - f(et - h)) / 2h; rtol = 1.0e-8)
        end
    end

    @apart @testset "many segments of one instrument: the later one with a pointing" begin
        # 40 type 3 segments of one instrument, constant rotations over random ranges, even
        # ones with a gap; the reference is the priority rule of the CK Required Reading.
        lrng = Random.Xoshiro(SEED)
        own = SpiceContext()
        path = joinpath(mktempdir(), "many.bc")
        h = ckopn(path, "many", 0)
        quat(k) = [cos(k / 200), 0.0, 0.0, sin(k / 200)]
        cover = Tuple{Int, Int, Int, Int}[]          # (begin, gap begin, gap end, end)
        for k in 1:40
            q = quat(k)
            if isodd(k)
                a, b = sort(Random.randperm(lrng, 101)[1:2] .- 1)
                ckw03(own, h, a, b, -88001, "J2000", "s$k", [a, b], [q, q], nothing, [a])
                push!(cover, (a, b, b, b))
            else
                a, g1, g2, b = sort(Random.randperm(lrng, 101)[1:4] .- 1)
                ckw03(own, h, a, b, -88001, "J2000", "s$k", [a, g1, g2, b], [q, q, q, q], nothing, [a, g2])
                push!(cover, (a, g1, g2, b))
            end
        end
        ckcls(h)
        furnsh(own, path)
        @test length(KernelSet(own).ck[Int32(-88001)]) == 40
        bad = Float64[]
        for t in [0:100; 0.5:1:99.5; -1; 101]
            k = findlast(c -> c[1] <= t <= c[4] && !(c[2] < t < c[3]), cover)
            r = ckgp(own, -88001, t, 0.0, "J2000")
            ok = k === nothing ? r === nothing : r !== nothing && isapprox(r[1], q2m(quat(k)); atol = 1.0e-14)
            ok || push!(bad, t)
        end
        @test isempty(bad)
    end

    # Regression: without a CK or a clock, the chain threw at the CK frame instead of
    # meeting there, as `ckfrot_` reports no pointing then.
    @apart @testset "TK frames on a CK frame without CK or SCLK data" begin
        c = SpiceContext()
        lmpool(
            c, [
                "FRAME_SC_BUS = -77000", "FRAME_-77000_NAME = 'SC_BUS'", "FRAME_-77000_CLASS = 3",
                "FRAME_-77000_CLASS_ID = -77000", "FRAME_-77000_CENTER = -77",
                "FRAME_CAM1 = -77001", "FRAME_-77001_NAME = 'CAM1'", "FRAME_-77001_CLASS = 4",
                "FRAME_-77001_CLASS_ID = -77001", "FRAME_-77001_CENTER = -77",
                "TKFRAME_-77001_RELATIVE = 'SC_BUS'", "TKFRAME_-77001_SPEC = 'ANGLES'",
                "TKFRAME_-77001_UNITS = 'DEGREES'", "TKFRAME_-77001_AXES = ( 3, 1, 3 )",
                "TKFRAME_-77001_ANGLES = ( 10, 20, 30 )",
                "FRAME_CAM2 = -77002", "FRAME_-77002_NAME = 'CAM2'", "FRAME_-77002_CLASS = 4",
                "FRAME_-77002_CLASS_ID = -77002", "FRAME_-77002_CENTER = -77",
                "TKFRAME_-77002_RELATIVE = 'SC_BUS'", "TKFRAME_-77002_SPEC = 'ANGLES'",
                "TKFRAME_-77002_UNITS = 'DEGREES'", "TKFRAME_-77002_AXES = ( 1, 2, 3 )",
                "TKFRAME_-77002_ANGLES = ( -5, 15, 40 )",
            ]
        )
        want = transpose(pxform(c, "CAM2", "SC_BUS", 0.0)) * pxform(c, "CAM1", "SC_BUS", 0.0)
        @test pxform(c, "CAM1", "CAM2", 0.0) ≈ want rtol = 1.0e-15
        @test alm_kind(() -> pxform(c, "CAM1", "J2000", 0.0)) === :noframeconnect
        # Regression: `ckgp` without a CK gave `nothing`, where `ckbss_` signals.
        @test alm_kind(() -> ckgp(c, -77000, 0.0, 0.0, "J2000")) === :noloadedfiles
        # A CK file without segments counts as loaded, as in `ckbss_`.
        pe = joinpath(mktempdir(), "empty.bc")
        dafcls(ckopn(pe, "empty"))
        furnsh(c, pe)
        @test ckgp(c, -77000, 0.0, 0.0, "J2000") === nothing
    end
end

FULL || @eval Base.Experimental.@optlevel -1    # the level of the session again
