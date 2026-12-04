# Group 6: kernel management.

# Compile time: in the default run the test code is compiled without optimization
# (`@optlevel 0` until the end of the file).
FULL || @eval Base.Experimental.@optlevel 0
isdefined(@__MODULE__, Symbol("@apart")) || include("apart.jl")

"Write a meta-kernel that loads `files` (all in one directory `dir`) and return its path."
function write_metakernel(tmp::AbstractString, dir::AbstractString, files)
    @assert all(f -> dirname(f) == dir, files)
    @assert length(dir) <= 80 "PATH_VALUES entry longer than the CSPICE limit"
    path = joinpath(tmp, "almanac_test.tm")
    list = join(("'\$K/" * basename(f) * "'" for f in files), ",\n                        ")
    write(
        path, """
        KPL/MK

        Meta-kernel written by test_management.jl.

        \\begindata

           PATH_VALUES     = ( '$dir' )
           PATH_SYMBOLS    = ( 'K' )
           KERNELS_TO_LOAD = ( $list )

        \\begintext
        """
    )
    return path
end

group("6. kernel management", Kernels.FULL_SET_FILES..., Kernels.DE430, Kernels.PCK10) do
    rng = MersenneTwister(SEED + 6)
    # Epochs inside both ephemerides.
    epochs = random_epochs(rng, 20, DE440S_COVERAGE...)
    query(ctx, et) = spkezr(ctx, 301, et, "J2000", "NONE", 10)
    cquery(et) = SPICE.spkezr("301", et, "J2000", "NONE", "10")

    @apart @testset "furnsh then unload restores the earlier answers" begin
        ctx = neo_context([Kernels.LSK, Kernels.DE440S])
        @test ktotal(ctx) == 2
        before = [query(ctx, et) for et in epochs]
        furnsh(ctx, Kernels.DE430)
        @test ktotal(ctx) == 3
        during = [query(ctx, et) for et in epochs]
        @test all(during[i] != before[i] for i in eachindex(epochs))
        unload(ctx, Kernels.DE430)
        @test ktotal(ctx) == 2
        @test [query(ctx, et) for et in epochs] == before
        # The same for a text kernel: the pool goes back to the earlier values.
        furnsh(ctx, Kernels.PCK11)
        r11 = bodvrd(ctx, "NEPTUNE", "PM")
        R11 = pxform(ctx, "J2000", "IAU_NEPTUNE", epochs[1])
        M11 = pxform(ctx, "J2000", "IAU_MARS", epochs[1])
        furnsh(ctx, Kernels.PCK10)
        @test bodvrd(ctx, "NEPTUNE", "PM") != r11
        @test pxform(ctx, "J2000", "IAU_NEPTUNE", epochs[1]) != R11
        # pck00010 after pck00011 leaves the 26 Mars amplitudes of pck00011 with the one
        # angle pair of pck00010; CSPICE signals SPICE(INSUFFICIENTANGLES) for that pool.
        @test throws_kind(() -> pxform(ctx, "J2000", "IAU_MARS", epochs[1]), :insufficientangles)
        unload(ctx, Kernels.PCK10)
        @test bodvrd(ctx, "NEPTUNE", "PM") == r11
        @test pxform(ctx, "J2000", "IAU_NEPTUNE", epochs[1]) == R11
        @test pxform(ctx, "J2000", "IAU_MARS", epochs[1]) == M11
        # Unloading a kernel that is not loaded changes nothing, as in CSPICE.
        unload(ctx, "/no/such/kernel.bsp")
        @test ktotal(ctx) == 3
        @test [query(ctx, et) for et in epochs] == before
    end

    @apart @testset "kclear" begin
        ctx = neo_context(Kernels.full_set())
        @test ktotal(ctx) == length(Kernels.full_set())
        kclear(ctx)
        @test ktotal(ctx) == 0
        @test_throws Almanac.SpiceError query(ctx, epochs[1])
        @test_throws Almanac.SpiceError pxform(ctx, "J2000", "MOON_PA", epochs[1])
        @test throws_kind(() -> gdpool(ctx, "BODY399_RADII"), :kernelvarnotfound)
        @test bodn2c(ctx, "EARTH") == 399
        @test namfrm(ctx, "ECLIPJ2000") == 17
        @test pxform(ctx, "J2000", "ECLIPJ2000", 0.0) isa SMatrix{3, 3, Float64, 9}
        furnsh(ctx, Kernels.DE440S)
        @test ktotal(ctx) == 1
        @test query(ctx, epochs[1])[1] isa SVector{6, Float64}
    end

    @apart @testset "loading order decides precedence" begin
        for order in ([Kernels.DE430, Kernels.DE440S], [Kernels.DE440S, Kernels.DE430])
            oracle_load(order)
            ctx = neo_context(order)
            label = join(basename.(order), " then ")
            d = compare_states(
                ctx, [(301, 10), (399, 10), (301, 399), (5, 0), (4, 399)],
                epochs, "J2000"
            )
            assert_states("precedence, $label", d, TOL_J2000)
        end
        first430 = neo_context([Kernels.DE430, Kernels.DE440S])     # de440s wins
        first440 = neo_context([Kernels.DE440S, Kernels.DE430])     # de430 wins
        only440 = neo_context([Kernels.DE440S])
        only430 = neo_context([Kernels.DE430])
        fails = Failures()
        for et in epochs
            check!(fails, query(first430, et) == query(only440, et), "de440s loaded last wins", et)
            check!(fails, query(first440, et) == query(only430, et), "de430 loaded last wins", et)
            check!(fails, query(first430, et) != query(first440, et), "the orders differ", et)
        end
        @test isempty(fails)
        # Outside the coverage of the later file the earlier file answers.
        late = DE430_COVERAGE[2] - 86400.0 * 100          # year 2649: only in de430
        @test late > DE440S_COVERAGE[2]
        @test query(first430, late) == query(only430, late)
        oracle_load([Kernels.DE430, Kernels.DE440S])
        @test isapprox(query(first430, late)[1], cquery(late)[1]; rtol = 1.0e-13)
        # Text kernels: the later assignment of a variable wins.
        a = neo_context([Kernels.PCK10, Kernels.PCK11])
        b = neo_context([Kernels.PCK11, Kernels.PCK10])
        oracle_load([Kernels.PCK10, Kernels.PCK11])
        for body in ("NEPTUNE", "MERCURY", "MARS", "JUPITER")
            @test bodvrd(a, body, "PM") == SPICE.bodvrd(body, "PM")
            @test isapprox(
                pxform(a, "J2000", "IAU_" * body, 1.0e8),
                SPICE.pxform("J2000", "IAU_" * body, 1.0e8); atol = 1.0e-10
            )
        end
        oracle_load([Kernels.PCK11, Kernels.PCK10])
        for body in ("NEPTUNE", "MERCURY", "JUPITER")
            @test bodvrd(b, body, "PM") == SPICE.bodvrd(body, "PM")
            @test isapprox(
                pxform(b, "J2000", "IAU_" * body, 1.0e8),
                SPICE.pxform("J2000", "IAU_" * body, 1.0e8); atol = 1.0e-10
            )
        end
        @test bodvrd(a, "NEPTUNE", "PM") != bodvrd(b, "NEPTUNE", "PM")
        @test maximum(abs.(pxform(a, "J2000", "IAU_NEPTUNE", 1.0e8) - pxform(b, "J2000", "IAU_NEPTUNE", 1.0e8))) > 1.0e-3
        # The mixed Mars constants are an error in CSPICE and in Almanac.
        @test_throws SPICE.SpiceError SPICE.pxform("J2000", "IAU_MARS", 1.0e8)
        @test throws_kind(() -> pxform(b, "J2000", "IAU_MARS", 1.0e8), :insufficientangles)
    end

    @apart @testset "meta-kernel in a temporary directory" begin
        mktempdir() do tmp
            files = [Kernels.LSK, Kernels.PCK11, Kernels.MOON_TF, Kernels.MOON_BPC]
            dir = Kernels.DIR
            if length(dir) > 80         # CSPICE limit of a PATH_VALUES entry
                dir = mkdir(joinpath(tmp, "k"))
                files = [cp(f, joinpath(dir, basename(f))) for f in files]
            end
            mk = write_metakernel(tmp, dir, files)
            oracle_load([mk, Kernels.DE440S])
            ctx = neo_context([mk, Kernels.DE440S])
            direct = neo_context([files..., Kernels.DE440S])
            # CSPICE counts the meta-kernel and each file that it lists.
            @test ktotal(ctx) == SPICE.ktotal("ALL")
            @test ktotal(ctx) == length(files) + 2
            # The meta-kernel variables do not stay in the pool.
            @test SPICE.gcpool("KERNELS_TO_LOAD") === nothing
            @test throws_kind(() -> gcpool(ctx, "KERNELS_TO_LOAD"), :kernelvarnotfound)
            @test throws_kind(() -> gcpool(ctx, "PATH_VALUES"), :kernelvarnotfound)
            fails = Failures()
            for et in epochs[1:5]
                equal = spkezr(ctx, "MOON", et, "MOON_PA_DE440", "NONE", "EARTH") ==
                    spkezr(direct, "MOON", et, "MOON_PA_DE440", "NONE", "EARTH")
                check!(fails, equal, "meta-kernel == direct", et)
                cs, _ = SPICE.spkezr("MOON", et, "MOON_PA_DE440", "NONE", "EARTH")
                near = isapprox(spkezr(ctx, "MOON", et, "MOON_PA_DE440", "NONE", "EARTH")[1], cs; rtol = 1.0e-9)
                check!(fails, near, "meta-kernel against CSPICE", et)
            end
            @test isempty(fails)
            @test utc2et(ctx, "2020-01-01T00:00:00") ≈ SPICE.utc2et("2020-01-01T00:00:00") atol = 1.0e-6
            @test bodvrd(ctx, "EARTH", "RADII") == SPICE.bodvrd("EARTH", "RADII")
            # Unloading the meta-kernel unloads everything that it loaded.
            unload(ctx, mk)
            SPICE.unload(mk)
            @test ktotal(ctx) == SPICE.ktotal("ALL") == 1
            @test throws_kind(() -> gdpool(ctx, "BODY399_RADII"), :kernelvarnotfound)
            @test spkezr(ctx, 301, epochs[1], "J2000", "NONE", 399)[1] isa SVector{6, Float64}
            @test_throws Almanac.SpiceError pxform(ctx, "J2000", "MOON_PA_DE440", epochs[1])
            # A missing file gives an error and leaves the context unchanged.
            @test throws_kind(() -> furnsh(ctx, joinpath(tmp, "absent.bsp")), :nosuchfile)
            # a name longer than the system allows is a missing file, not an IOError
            @test throws_kind(() -> furnsh(ctx, "B"^300), :nosuchfile)
            @test ktotal(ctx) == 1
            # A meta-kernel that lists a meta-kernel is an error, as in CSPICE.
            outer = joinpath(tmp, "outer.tm")
            write(outer, "KPL/MK\n\\begindata\nKERNELS_TO_LOAD = ( '$mk' )\n\\begintext\n")
            @test_throws SPICE.SpiceError SPICE.furnsh(outer)
            @test throws_kind(() -> furnsh(ctx, outer), :recursiveloading)
            @test ktotal(ctx) == 1
        end
    end

    @apart @testset "furnsh: meta-kernels and file types as in keeper.c and zzldker.c" begin
        oracle_load(String[])
        cfurnsh(p) = (ccall((:furnsh_c, SPICE.libcspice), Cvoid, (Cstring,), p); cspice_kind())
        nfurnsh(ctx, p) = try
            furnsh(ctx, p); :none
        catch e
            e isa Almanac.SpiceError ? e.kind : rethrow()
        end
        files(ctx) = [kdata(ctx, i)[1:2] for i in 1:ktotal(ctx)]
        cfiles() = [SPICE.kdata(i, "ALL")[1:2] for i in 1:SPICE.ktotal("ALL")]
        mktempdir() do tmp
            @assert length(tmp) <= 70 "PATH_VALUES entry longer than a pool string"
            cp(Kernels.LSK, joinpath(tmp, "naif0012.tls"))
            mk(name, body) = (p = joinpath(tmp, name); write(p, "KPL/MK\n\\begindata\n$body\n\\begintext\n"); p)
            raw(name, bytes) = (p = joinpath(tmp, name); write(p, bytes); p)
            tk = raw("tk.tpc", "KPL/PCK\n\\begindata\nKERNELS_TO_LOAD = ( 'q'\n")
            raw("tv.tpc", "KPL/PCK\n\\begindata\nPATH_VALUES = ( 'zz'\n")
            cases = [
                # A symbol inside an inserted value is replaced too.
                mk("nested.tm", "PATH_SYMBOLS = ('A', 'B')\nPATH_VALUES = ('/\$B', '$tmp')\nKERNELS_TO_LOAD = ('\$A/naif0012.tls')"),
                # A value that holds its own symbol ends in a missing file.
                mk("self.tm", "PATH_SYMBOLS = ('A')\nPATH_VALUES = ('x\$A')\nKERNELS_TO_LOAD = ('\$A/f')"),
                # PATH_VALUES alone makes a meta-kernel; PATH_SYMBOLS alone, or
                # counts that differ, is :pathmismatch.
                mk("values.tm", "PATH_VALUES = ('x')"),
                mk("symbols.tm", "PATH_SYMBOLS = ('x')"),
                # A blank symbol is one blank, as RTRIM gives it, so `\$ ` matches.
                mk("blank.tm", "PATH_SYMBOLS = (' ')\nPATH_VALUES = ('$tmp/naif0012.tls')\nKERNELS_TO_LOAD = ('\$ ')"),
                # Transfer files, a short file and unknown binary types.
                raw("transfer.xsp", "DAFETF NAIF DAF ENCODED TRANSFER FILE\n"),
                raw("empty.tls", ""),
                raw("unknown.bin", "DAF/XYZ " * " "^1016),
                # A vector still open at the end of the file keeps its values but makes no
                # meta-kernel, so the file loads as a text kernel and lists no file. The
                # second case is open because the line is cut at 132 characters.
                mk("open.tm", "KERNELS_TO_LOAD = ('$tmp/naif0012.tls'"),
                mk("cut.tm", "KERNELS_TO_LOAD = ('$tmp/naif0012.tls'" * " "^132 * ")"),
                # A file that leaves KERNELS_TO_LOAD or PATH_VALUES open changes
                # the files after it, as the loop of `furnsh` reads the live pool.
                mk("m6.tm", "KERNELS_TO_LOAD = ('$tk', '$tmp/naif0012.tls')"),
                mk("m8.tm", "PATH_SYMBOLS = ('D')\nPATH_VALUES = ('$tmp')\nKERNELS_TO_LOAD = ('\$D/tv.tpc', '\$D/naif0012.tls')"),
                # A blank file name in the list is :blankfilename, as in getfat.
                mk("blankname.tm", "KERNELS_TO_LOAD = ('$tmp/naif0012.tls', '  ')"),
            ]
            for p in cases
                ctx = SpiceContext()
                SPICE.kclear()
                kind = nfurnsh(ctx, p)
                @test kind === cfurnsh(p)
                kind === :none && @test files(ctx) == cfiles()
            end
            # The open vector of a text kernel stays in the pool.
            ctx = SpiceContext()
            SPICE.kclear()
            p = joinpath(tmp, "cut.tm")
            furnsh(ctx, p)
            SPICE.furnsh(p)
            @test gcpool(ctx, "KERNELS_TO_LOAD") == SPICE.gcpool("KERNELS_TO_LOAD") == ["$tmp/naif0012.tls"]
            # A failed file of a meta-kernel leaves the context unchanged; CSPICE keeps
            # the meta-kernel, the files before it and the meta-kernel variables.
            p = mk("partial.tm", "KERNELS_TO_LOAD = ('$tmp/naif0012.tls',\n'$tmp/absent.tls')")
            ctx = SpiceContext()
            SPICE.kclear()
            @test nfurnsh(ctx, p) === :nosuchfile === cfurnsh(p)
            @test ktotal(ctx) == 0 && SPICE.ktotal("ALL") == 2
            @test SPICE.gcpool("KERNELS_TO_LOAD") !== nothing
            @test throws_kind(() -> gcpool(ctx, "KERNELS_TO_LOAD"), :kernelvarnotfound)
            # A meta-kernel loads 5300 files with itself, as CSPICE; one more is
            # :nomoreroom.
            t = raw("x.tpc", "KPL/PCK\n\\begindata\nX = 1\n")
            for (n, want) in ((5299, :none), (5300, :nomoreroom))
                p = mk("m$n.tm", "KERNELS_TO_LOAD = (\n" * join(fill("'$t'", n), "\n") * " )")
                ctx = SpiceContext()
                SPICE.kclear()
                @test nfurnsh(ctx, p) === want === cfurnsh(p)
                @test ktotal(ctx) == (want === :none ? 5300 : 0)
            end
            SPICE.kclear()
        end
    end

    @apart @testset "unload loads the text kernels again as keeper.c" begin
        # The reload after an unload deletes the meta-kernel variables only
        # after a meta-kernel, so a file of the meta-kernel keeps a vector left open.
        oracle_load(String[])
        ctx = SpiceContext()
        mktempdir() do tmp
            sub = joinpath(tmp, "sub.tpc")
            write(sub, "KPL/PCK\n\\begindata\nZ = 1\nKERNELS_TO_LOAD = ( 'q'\n")
            mk = joinpath(tmp, "g.tm")
            write(mk, "KPL/MK\n\\begindata\nKERNELS_TO_LOAD = ( '$sub' )\n")
            w = joinpath(tmp, "w.tpc")
            write(w, "KPL/PCK\n\\begindata\nW = 1\n")
            x = joinpath(tmp, "x.tpc")
            write(x, "KPL/PCK\n\\begindata\nX = 1\n")
            steps = (
                () -> (SPICE.furnsh(mk); furnsh(ctx, mk)), () -> (SPICE.furnsh(w); furnsh(ctx, w)),
                () -> (SPICE.unload(w); unload(ctx, w)), () -> (SPICE.furnsh(x); furnsh(ctx, x)),
            )
            @test all(steps) do step
                step()
                gnpool(ctx, "*") == sort!(oracle_names("*"))
            end
            @test gcpool(ctx, "KERNELS_TO_LOAD") == ["q"]
        end
    end

    @apart @testset "errors" begin
        ctx = neo_context(Kernels.full_set())
        lo, hi = -4.734072e9, 4.735368e9
        # Out of coverage: on both sides, and after the end in every form of the call.
        @test throws_kind(() -> spkezr(ctx, 301, lo - 1.0e6, "J2000", "NONE", 399), :spkinsuffdata)
        et = hi + 1.0e6
        @test throws_kind(() -> spkezr(ctx, 301, et, "J2000", "NONE", 399), :spkinsuffdata)
        @test throws_kind(() -> spkezr(ctx, "MOON", et, "J2000", "NONE", "EARTH"), :spkinsuffdata)
        @test throws_kind(() -> spkpos(ctx, 10, et, "J2000", "NONE", 0), :spkinsuffdata)
        @test throws_kind(() -> spkgeo(ctx, 399, et, "J2000", 10), :spkinsuffdata)
        @test throws_kind(() -> spkder(ctx, 301, et, "J2000", 399, Val(2)), :spkinsuffdata)
        # The ends of the coverage are inside it, as in CSPICE.
        oracle_load(Kernels.full_set())
        for et in (lo, hi)
            cs, _ = SPICE.spkezr("301", et, "J2000", "NONE", "399")
            @test isapprox(spkezr(ctx, 301, et, "J2000", "NONE", 399)[1], cs; rtol = 1.0e-12)
        end
        @test_throws SPICE.SpiceError SPICE.spkezr("301", hi + 1.0e6, "J2000", "NONE", "399")
        # Unknown body, by name; a body with no ephemeris data, by ID.
        @test throws_kind(() -> spkezr(ctx, "NO_SUCH_BODY", 0.0, "J2000", "NONE", "EARTH"), :idcodenotfound)
        @test throws_kind(() -> spkezr(ctx, "EARTH", 0.0, "J2000", "NONE", "NO_SUCH_BODY"), :idcodenotfound)
        @test throws_kind(() -> spkder(ctx, "NO_SUCH_BODY", 0.0, "J2000", "EARTH", Val(1)), :idcodenotfound)
        @test_throws Almanac.SpiceError spkezr(ctx, 599, 0.0, "J2000", "NONE", 399)
        @test_throws Almanac.SpiceError spkezr(ctx, "PHOBOS", 0.0, "J2000", "NONE", "EARTH")
        # A geometric state of a body relative to itself is zero before the frame is
        # checked, as in CSPICE; a corrected one checks the frame.
        oracle_load(Kernels.full_set())
        @test spkgeo(ctx, 399, 0.0, "NO_SUCH_FRAME", 399) == SPICE.spkgeo(399, 0.0, "NO_SUCH_FRAME", 399)
        @test spkpos(ctx, 399, 0.0, "NO_SUCH_FRAME", "NONE", 399) == SPICE.spkpos("399", 0.0, "NO_SUCH_FRAME", "NONE", "399")
        @test throws_kind(() -> spkezr(ctx, 399, 0.0, "NO_SUCH_FRAME", "LT", 399), :unknownframe)
        @test_throws SPICE.SpiceError SPICE.spkezr("399", 0.0, "NO_SUCH_FRAME", "LT", "399")
        # Unknown frame.
        @test throws_kind(() -> spkezr(ctx, 301, 0.0, "NO_SUCH_FRAME", "NONE", 399), :unknownframe)
        @test throws_kind(() -> pxform(ctx, "J2000", "NO_SUCH_FRAME", 0.0), :unknownframe)
        @test throws_kind(() -> sxform(ctx, "NO_SUCH_FRAME", "J2000", 0.0), :unknownframe)
        @test throws_kind(() -> pxder(ctx, "J2000", "NO_SUCH_FRAME", 0.0, Val(1)), :unknownframe)
        # By frame ID
        @test throws_kind(() -> pxform(ctx, 1, 987654, 0.0), :unknownframe)
        # A correction string that is not valid (group 9 has the full list).
        @test throws_kind(() -> spkezr(ctx, 301, 0.0, "J2000", "RL+S", 399), :invalidoption)
        @test spkezr(ctx, 301, 0.0, "J2000", " none ", 399) == spkezr(ctx, 301, 0.0, "J2000", "NONE", 399)
        # A frame whose data are not loaded (binary PCK of DE421 is not on disk).
        if isfile(Kernels.MOON_TF_OLD)
            old = neo_context([Kernels.text_set()..., Kernels.MOON_TF_OLD, Kernels.MOON_BPC])
            @test_throws Almanac.SpiceError pxform(old, "J2000", "MOON_PA_DE421", 0.0)
        end
        # The error is printable and names the kind.
        err = try
            spkezr(ctx, 301, 1.0e11, "J2000", "NONE", 399)
        catch e
            e
        end
        @test err isa Almanac.SpiceError
        @test occursin("spkinsuffdata", sprint(showerror, err))
        @test !isempty(err.msg)
        # Missing SPK data carry the query and the body; `loaded` tells an epoch outside the
        # data from a body in no file (`:nopath`).
        caught(f) = try
            f(); nothing
        catch e
            e
        end
        data(e) = (e.kind, e.target, e.observer, e.et, e.body, e.loaded)
        err = caught(() -> spkezr(ctx, 301, 1.0e11, "J2000", "NONE", 399))
        @test err isa SpkInsufficientDataError
        @test data(err) == (:spkinsuffdata, 301, 399, 1.0e11, 399, true)
        err = caught(() -> spkpos(ctx, "JUPITER", 0.0, "J2000", "NONE", "EARTH"))
        @test err isa SpkInsufficientDataError
        @test data(err) == (:spkinsuffdata, 599, 399, 0.0, 599, false)
        err = caught(() -> spkgeo(SpiceContext(), 301, 0.0, "J2000", 399))
        @test err isa SpkInsufficientDataError
        @test data(err) == (:noloadedfiles, 301, 399, 0.0, nothing, false)
        # Every other failure has the kind and the message only.
        err = caught(() -> spkezr(ctx, 301, 0.0, "NO_SUCH_FRAME", "NONE", 399))
        @test err isa SpiceKindError && err isa SpiceError
        @test SpiceError(:badarg, "text") isa SpiceKindError
        @test sprint(showerror, SpiceError(:badarg, "text")) == "SpiceError(badarg): text"
    end

    @apart @testset "an SPK chain of any length, as SPKGEO" begin
        # Body 1000 + k is centered on 1000 + k + 1, the last on the barycenter, with
        # different offsets, so that a segment taken twice or left out changes the answer.
        n, T = 30, 1000.0
        epochs = collect(range(-T - 100, T + 100; length = 9))
        dir = mktempdir()
        spk = joinpath(dir, "chain.bsp")
        h = SPICE.spkopn(spk, "chain", 0)
        for k in 1:n
            states = [[2.0^k, 0, 0, 0, k, 0] for _ in epochs]
            SPICE.spkw08(
                h, 1000 + k, k == n ? 0 : 1000 + k + 1, "J2000", -T, T, "c$k", 1,
                states, epochs[1], epochs[2] - epochs[1]
            )
        end
        SPICE.spkcls(h)
        oracle_load([spk])
        ctx = neo_context([spk])
        bodies = [0; 1001:(1000 + n)]
        worst = maximum(
            maximum(
                abs, spkgeo(ctx, t, 1.0, "J2000", o)[1] .-
                    SPICE.spkgeo(t, 1.0, "J2000", o)[1]
            )
                for t in bodies, o in bodies
        )
        @test worst == 0
        # A cycle: CSPICE does not return.
        cyc = joinpath(dir, "cycle.bsp")
        h = SPICE.spkopn(cyc, "cycle", 0)
        states = [[1.0, 0, 0, 0, 0, 0] for _ in epochs]
        for (body, center) in ((2001, 2002), (2002, 2001))
            SPICE.spkw08(h, body, center, "J2000", -T, T, "c", 1, states, epochs[1], epochs[2] - epochs[1])
        end
        SPICE.spkcls(h)
        furnsh(ctx, cyc)
        @test spkgeo(ctx, 2001, 0.0, "J2000", 2002)[1][1] == 1.0
        @test throws_kind(() -> spkgeo(ctx, 2001, 0.0, "J2000", 1001), :spkinsuffdata)
        @test throws_kind(() -> spkgeo(ctx, 1001, 0.0, "J2000", 2001), :spkinsuffdata)
    end

    @apart @testset "the kind of an error is the short message of CSPICE" begin
        # The same failure has one kind in sibling calls. One case for each
        # kind.
        oracle_load(Kernels.full_set())
        ctx = neo_context(Kernels.full_set())
        SPICE.pcpool("BODY399_MGMT_TEXT", ["a"]); pcpool(ctx, "BODY399_MGMT_TEXT", ["a"])
        none = joinpath(mktempdir(), "none.bc")
        st, lt, n = zeros(6), Ref(0.0), Ref{Cint}(0)
        ids = SPICE.SpiceIntCell(10); cover = SPICE.SpiceDoubleCell(10)
        ezr(targ, corr) = ccall(
            (:spkezr_c, SPICE.libcspice), Cvoid, (
                Cstring, Cdouble, Cstring, Cstring,
                Cstring, Ptr{Cdouble}, Ptr{Cdouble},
            ), targ, 0.0, "J2000", corr, "EARTH", st, lt
        )
        pos(targ, corr) = ccall(
            (:spkpos_c, SPICE.libcspice), Cvoid, (
                Cstring, Cdouble, Cstring, Cstring,
                Cstring, Ptr{Cdouble}, Ptr{Cdouble},
            ), targ, 0.0, "J2000", corr, "EARTH", st, lt
        )
        value(body, item) = ccall(
            (:bodvrd_c, SPICE.libcspice), Cvoid, (
                Cstring, Cstring, Cint, Ptr{Cint},
                Ptr{Cdouble},
            ), body, item, 6, n, st
        )
        cases = (
            (:nosuchfile, () -> furnsh(ctx, none), () -> ccall((:furnsh_c, SPICE.libcspice), Cvoid, (Cstring,), none)),
            (:blankfilename, () -> furnsh(ctx, " "), () -> ccall((:furnsh_c, SPICE.libcspice), Cvoid, (Cstring,), " ")),
            (:fileopenfailed, () -> ldpool(ctx, none), () -> ccall((:ldpool_c, SPICE.libcspice), Cvoid, (Cstring,), none)),
            # a new file over an existing one: FILEOPENFAIL, not the FILEOPENFAILED of
            # ldpool
            (
                :fileopenfail, () -> spkopn(Kernels.LSK, "x", 0),
                () -> ccall((:spkopn_c, SPICE.libcspice), Cvoid, (Cstring, Cstring, Cint, Ref{Cint}), Kernels.LSK, "x", 0, Ref{Cint}(0)),
            ),
            (
                :filenotfound, () -> eklef(ctx, none),
                () -> ccall((:eklef_c, SPICE.libcspice), Cvoid, (Cstring, Ptr{Cint}), none, n),
            ),
            (
                :filenotfound, () -> ckobj(none),
                () -> ccall((:ckobj_c, SPICE.libcspice), Cvoid, (Cstring, Ref{SPICE.Cell{SPICE.SpiceInt}}), none, ids.cell),
            ),
            (
                :invalidarchtype, () -> ckobj(Kernels.LSK), () -> ccall(
                    (:ckobj_c, SPICE.libcspice), Cvoid,
                    (Cstring, Ref{SPICE.Cell{SPICE.SpiceInt}}), Kernels.LSK, ids.cell
                ),
            ),
            (
                :idcodenotfound, () -> spkezr(ctx, "NO_SUCH_BODY", 0.0, "J2000", "NONE", "EARTH"),
                () -> ezr("NO_SUCH_BODY", "NONE"),
            ),
            (
                :invalidoption, () -> spkezr(ctx, "MOON", 0.0, "J2000", "RL+S", "EARTH"),
                () -> ezr("MOON", "RL+S"),
            ),
            (
                :spkinvalidoption, () -> spkpos(ctx, "MOON", 0.0, "J2000", "RL+S", "EARTH"),
                () -> pos("MOON", "RL+S"),
            ),
            (
                :spkinvalidoption, () -> spkapo(ctx, 301, 0.0, "J2000", zeros(6), "RL+S"),
                () -> ccall(
                    (:spkapo_c, SPICE.libcspice), Cvoid, (
                        Cint, Cdouble, Cstring, Ptr{Cdouble}, Cstring,
                        Ptr{Cdouble}, Ptr{Cdouble},
                    ), 301, 0.0, "J2000", zeros(6), "RL+S", st, lt
                ),
            ),
            (:notranslation, () -> bodvrd(ctx, "NO_SUCH_BODY", "RADII"), () -> value("NO_SUCH_BODY", "RADII")),
            (:kernelvarnotfound, () -> bodvrd(ctx, "EARTH", "NO_SUCH_ITEM"), () -> value("EARTH", "NO_SUCH_ITEM")),
            (:typemismatch, () -> bodvrd(ctx, "EARTH", "MGMT_TEXT"), () -> value("EARTH", "MGMT_TEXT")),
        )
        for (kind, neo, c) in cases
            @test neo_kind(neo) === c_kind(c) === kind
        end
        SPICE.dvpool("BODY399_MGMT_TEXT")
        # Missing SPK data and missing leap seconds have the kind of the CSPICE
        # message: with SPK files loaded one message covers an epoch outside the data and a
        # body in no file, with no SPK file another, and without leap seconds it depends on
        # the call.
        geo(targ, et) = ccall(
            (:spkgeo_c, SPICE.libcspice), Cvoid, (
                Cint, Cdouble, Cstring, Cint,
                Ptr{Cdouble}, Ptr{Cdouble},
            ), targ, et, "J2000", 399, st, lt
        )
        @test neo_kind(() -> spkgeo(ctx, 301, 1.0e11, "J2000", 399)) === c_kind(() -> geo(301, 1.0e11)) === :spkinsuffdata
        @test neo_kind(() -> spkgeo(ctx, 599, 0.0, "J2000", 399)) === c_kind(() -> geo(599, 0.0)) === :spkinsuffdata
        SPICE.kclear()
        bare = SpiceContext()
        buf = zeros(UInt8, 40)
        bare_cases = (
            (:noloadedfiles, () -> spkgeo(bare, 301, 0.0, "J2000", 399), () -> geo(301, 0.0)),
            (
                :noleapseconds, () -> str2et(bare, "2000 JAN 1"),
                () -> ccall((:str2et_c, SPICE.libcspice), Cvoid, (Cstring, Ptr{Cdouble}), "2000 JAN 1", lt),
            ),
            (
                :missingtimeinfo, () -> et2utc(bare, 0.0, "C", 3), () -> ccall(
                    (:et2utc_c, SPICE.libcspice), Cvoid,
                    (Cdouble, Cstring, Cint, Cint, Ptr{UInt8}), 0.0, "C", 3, 40, buf
                ),
            ),
            (
                :missingtimeinfo, () -> timout(bare, 0.0, "YYYY"), () -> ccall(
                    (:timout_c, SPICE.libcspice), Cvoid,
                    (Cdouble, Cstring, Cint, Ptr{UInt8}), 0.0, "YYYY", 40, buf
                ),
            ),
            (
                :missingtimeinfo, () -> unitim(bare, 0.0, "TDB", "TAI"), () -> ccall(
                    (:unitim_c, SPICE.libcspice),
                    Cdouble, (Cdouble, Cstring, Cstring), 0.0, "TDB", "TAI"
                ),
            ),
            (
                :kernelvarnotfound, () -> deltet(bare, 0.0, "ET"), () -> ccall(
                    (:deltet_c, SPICE.libcspice), Cvoid,
                    (Cdouble, Cstring, Ptr{Cdouble}), 0.0, "ET", lt
                ),
            ),
        )
        for (kind, neo, c) in bare_cases
            @test neo_kind(neo) === c_kind(c) === kind
        end
        # `et2utc` with the format J is NOLEAPSECONDS: its Julian date comes
        # from `ttrans_`, which signals it.
        @test neo_kind(() -> et2utc(bare, 0.0, "J", 3)) === :noleapseconds === c_kind(
                () -> ccall(
                    (:et2utc_c, SPICE.libcspice), Cvoid,
                    (Cdouble, Cstring, Cint, Cint, Ptr{UInt8}), 0.0, "J", 3, 40, buf
                )
            )
        # An empty string as a name gives EMPTYSTRING first (CHKFSTR, in the C
        # wrappers), also before the leap-second check of `deltet` and `unitim`.
        found, m = Ref{Cint}(0), Ref{Cint}(0)
        cbuf = zeros(UInt8, 40, 2)
        ibuf = zeros(Cint, 6)
        empty_cases = (
            (() -> deltet(bare, 0.0, ""), () -> ccall((:deltet_c, SPICE.libcspice), Cvoid, (Cdouble, Cstring, Ptr{Cdouble}), 0.0, "", lt)),
            (() -> unitim(bare, 0.0, "", "TAI"), () -> ccall((:unitim_c, SPICE.libcspice), Cdouble, (Cdouble, Cstring, Cstring), 0.0, "", "TAI")),
            (() -> unitim(bare, 0.0, "TDB", ""), () -> ccall((:unitim_c, SPICE.libcspice), Cdouble, (Cdouble, Cstring, Cstring), 0.0, "TDB", "")),
            (() -> dvpool(bare, ""), () -> ccall((:dvpool_c, SPICE.libcspice), Cvoid, (Cstring,), "")),
            (() -> ktotal(bare, ""), () -> ccall((:ktotal_c, SPICE.libcspice), Cvoid, (Cstring, Ref{Cint}), "", n)),
            (
                () -> kdata(bare, 1, ""), () -> ccall(
                    (:kdata_c, SPICE.libcspice), Cvoid,
                    (Cint, Cstring, Cint, Cint, Cint, Ptr{UInt8}, Ptr{UInt8}, Ptr{UInt8}, Ref{Cint}, Ref{Cint}),
                    0, "", 40, 40, 40, buf, buf, buf, m, found
                ),
            ),
            (
                () -> et2lst(bare, 0.0, 399, 0.0, ""), () -> ccall(
                    (:et2lst_c, SPICE.libcspice), Cvoid,
                    (Cdouble, Cint, Cdouble, Cstring, Cint, Cint, Ref{Cint}, Ref{Cint}, Ref{Cint}, Ptr{UInt8}, Ptr{UInt8}),
                    0.0, 399, 0.0, "", 40, 40, n, m, found, buf, buf
                ),
            ),
            (
                () -> gdpool(bare, ""), () -> ccall(
                    (:gdpool_c, SPICE.libcspice), Cvoid,
                    (Cstring, Cint, Cint, Ref{Cint}, Ptr{Cdouble}, Ref{Cint}), "", 0, 6, n, st, found
                ),
            ),
            (
                () -> gipool(bare, ""), () -> ccall(
                    (:gipool_c, SPICE.libcspice), Cvoid,
                    (Cstring, Cint, Cint, Ref{Cint}, Ptr{Cint}, Ref{Cint}), "", 0, 6, n, ibuf, found
                ),
            ),
            (
                () -> gcpool(bare, ""), () -> ccall(
                    (:gcpool_c, SPICE.libcspice), Cvoid,
                    (Cstring, Cint, Cint, Cint, Ref{Cint}, Ptr{UInt8}, Ref{Cint}), "", 0, 2, 40, n, cbuf, found
                ),
            ),
            (
                () -> gnpool(bare, ""), () -> ccall(
                    (:gnpool_c, SPICE.libcspice), Cvoid,
                    (Cstring, Cint, Cint, Cint, Ref{Cint}, Ptr{UInt8}, Ref{Cint}), "", 0, 2, 40, n, cbuf, found
                ),
            ),
            (() -> expool(bare, ""), () -> ccall((:expool_c, SPICE.libcspice), Cvoid, (Cstring, Ref{Cint}), "", found)),
            (
                () -> dtpool(bare, ""), () -> ccall(
                    (:dtpool_c, SPICE.libcspice), Cvoid, (Cstring, Ref{Cint}, Ref{Cint}, Ptr{UInt8}), "", found, n, buf
                ),
            ),
            (
                () -> stpool(bare, "", 1, "+"), () -> ccall(
                    (:stpool_c, SPICE.libcspice), Cvoid,
                    (Cstring, Cint, Cstring, Cint, Ptr{UInt8}, Ref{Cint}, Ref{Cint}), "", 0, "+", 40, buf, n, found
                ),
            ),
            (
                () -> stpool(bare, "X", 1, ""), () -> ccall(
                    (:stpool_c, SPICE.libcspice), Cvoid,
                    (Cstring, Cint, Cstring, Cint, Ptr{UInt8}, Ref{Cint}, Ref{Cint}), "X", 0, "", 40, buf, n, found
                ),
            ),
            (() -> szpool(""), () -> ccall((:szpool_c, SPICE.libcspice), Cvoid, (Cstring, Ref{Cint}, Ref{Cint}), "", n, found)),
            (() -> bods2c(bare, ""), () -> ccall((:bods2c_c, SPICE.libcspice), Cvoid, (Cstring, Ref{Cint}, Ref{Cint}), "", n, found)),
            (() -> bodn2c(bare, ""), () -> ccall((:bodn2c_c, SPICE.libcspice), Cvoid, (Cstring, Ref{Cint}, Ref{Cint}), "", n, found)),
            (() -> bodvrd(bare, "", "RADII"), () -> value("", "RADII")),
            (() -> bodvrd(bare, "EARTH", ""), () -> value("EARTH", "")),
            (
                () -> swpool(bare, "", ["X"]), () -> ccall(
                    (:swpool_c, SPICE.libcspice), Cvoid, (Cstring, Cint, Cint, Ptr{UInt8}), "", 1, 2, UInt8[UInt8('X'), 0x00]
                ),
            ),
            (() -> cvpool(bare, ""), () -> ccall((:cvpool_c, SPICE.libcspice), Cvoid, (Cstring, Ref{Cint}), "", found)),
        )
        for (i, (neo, c)) in enumerate(empty_cases)
            @test (i, neo_kind(neo), c_kind(c)) == (i, :emptystring, :emptystring)
        end
        # ALL selects every kernel anywhere in the list (`keeper_`), not only as
        # the whole kind.
        oracle_load([Kernels.LSK, Kernels.PCK11])
        loaded = neo_context([Kernels.LSK, Kernels.PCK11])
        try
            @test ktotal(loaded, "SPK ALL") == SPICE.ktotal("SPK ALL") == ktotal(loaded)
            @test ktotal(loaded, "spk all") == SPICE.ktotal("spk all") == ktotal(loaded)
        finally
            SPICE.kclear()
        end
    end

    @apart @testset "the registry of kinds holds the kinds that the source throws" begin
        # The kinds are the lower-case symbols of the syntax trees of `src/` in the first
        # argument of `SpiceError(...)`, in arguments handed on to it, and right of
        # `kind = ...`. A kind from a table or a field is not seen; the constructor refuses
        # an unregistered kind, so the suite fails where one is thrown.
        name(f) = f isa Symbol ? f : f isa Expr && f.head === :. && f.args[end] isa QuoteNode ?
            f.args[end].value : nothing
        islower(s) = all(c -> islowercase(c) || isdigit(c), string(s))
        function symbols!(out, x)
            x isa QuoteNode && x.value isa Symbol && islower(x.value) && push!(out, x.value)
            x isa Expr && foreach(a -> symbols!(out, a), x.head === :. ? x.args[1:1] : x.args)
            return out
        end
        mentions(x, s) = x === s || (x isa Expr && any(a -> mentions(a, s), x.args))
        positional(x) = filter(a -> !(a isa Expr && a.head === :parameters), x.args[2:end])
        argname(a) = a isa Symbol ? a : a isa Expr && a.head in (:(::), :kw) && !isempty(a.args) ?
            argname(a.args[1]) : nothing
        # the positions of the arguments of a call of `x.args[1]` that hold a kind
        errtypes = (:SpiceError, :SpiceKindError, :SpkInsufficientDataError)
        kindargs(x, helpers) = name(x.args[1]) in errtypes ? (1,) : get(helpers, name(x.args[1]), ())
        hands_on(x, arg, helpers) = x isa Expr && (
            (
                x.head === :call && any(
                    p -> p <= length(positional(x)) &&
                        mentions(positional(x)[p], arg), kindargs(x, helpers)
                )
            ) || any(a -> hands_on(a, arg, helpers), x.args)
        )
        function helpers!(helpers, x)             # true if a helper or a position was added
            x isa Expr || return false
            added = false
            if x.head in (:function, :(=)) && x.args[1] isa Expr && length(x.args) == 2
                sig = x.args[1]
                while sig isa Expr && sig.head in (:where, :(::))
                    sig = sig.args[1]
                end
                if sig isa Expr && sig.head === :call && !(name(sig.args[1]) in errtypes)
                    for (pos, a) in enumerate(positional(sig))
                        an = argname(a)
                        (an === nothing || pos in get(helpers, name(sig.args[1]), ())) && continue
                        if hands_on(x.args[2], an, helpers)
                            helpers[name(sig.args[1])] = (get(helpers, name(sig.args[1]), ())..., pos)
                            added = true
                        end
                    end
                end
            end
            for a in x.args
                added |= helpers!(helpers, a)
            end
            return added
        end
        function kinds!(out, other, x, helpers)
            x isa Expr || return out
            if x.head === :call
                args = positional(x)
                for pos in kindargs(x, helpers)
                    pos <= length(args) || continue
                    symbols!(out, args[pos])
                    k = args[pos]
                    !(name(x.args[1]) in errtypes) || k isa QuoteNode || argname(k) isa Symbol ||
                        (k isa Expr && k.head === :if) || push!(other, k)
                end
            elseif x.head === :(=) && x.args[1] === :kind
                symbols!(out, x.args[2])
            end
            foreach(a -> kinds!(out, other, a, helpers), x.args)
            return out
        end
        trees = [
            Meta.parseall(read(joinpath(root, f), String)) for (root, _, files) in
                walkdir(joinpath(pkgdir(Almanac), "src")) for f in files if endswith(f, ".jl")
        ]
        helpers = Dict{Any, Tuple}()
        # Until no function hands a kind on to a new one
        while any(t -> helpers!(helpers, t), trees)
        end
        thrown, other = Set{Symbol}(), Any[]
        foreach(t -> kinds!(thrown, other, t, helpers), trees)
        # A first argument of a form that is not read
        @test isempty(other)
        @test issorted(Almanac.ERROR_KINDS) && allunique(Almanac.ERROR_KINDS)
        # Thrown, not registered
        @test sort!(collect(setdiff(thrown, Almanac.ERROR_KINDS))) == Symbol[]
        # Registered, never thrown
        @test sort!(collect(setdiff(Almanac.ERROR_KINDS, thrown))) == Symbol[]
        @test_throws ArgumentError SpiceError(:nosuchkind, "a kind that is not registered")
        # The manual names `Almanac.ERROR_KINDS` and `Almanac.det`: public, not exported.
        if VERSION >= v"1.11"
            @test Base.ispublic(Almanac, :ERROR_KINDS) && Base.ispublic(Almanac, :det)
            @test !Base.isexported(Almanac, :det)
        end
    end

    @apart @testset "contexts are independent" begin
        kclear()                                         # default context: nothing loaded
        c440 = neo_context([Kernels.DE440S])
        c430 = neo_context([Kernels.DE430])
        @test ktotal() == 0
        @test_throws Almanac.SpiceError spkezr(301, epochs[1], "J2000", "NONE", 399)
        a = [query(c440, et) for et in epochs]
        b = [query(c430, et) for et in epochs]
        @test all(a[i] != b[i] for i in eachindex(epochs))
        # Loading into the default context changes neither explicit context.
        furnsh(Kernels.DE430)
        @test ktotal() == 1 && ktotal(c440) == 1 && ktotal(c430) == 1
        @test [query(c440, et) for et in epochs] == a
        @test [spkezr(301, et, "J2000", "NONE", 10) for et in epochs] == b
        # Changing one explicit context changes neither the other nor the default.
        furnsh(c440, Kernels.PCK11)
        @test throws_kind(() -> gdpool(c430, "BODY399_RADII"), :kernelvarnotfound)
        @test throws_kind(() -> gdpool("BODY399_RADII"), :kernelvarnotfound)
        kclear(c440)
        @test ktotal(c440) == 0 && ktotal(c430) == 1 && ktotal() == 1
        @test [query(c430, et) for et in epochs] == b
        @test [spkezr(301, et, "J2000", "NONE", 10) for et in epochs] == b
        kclear()
        @test [query(c430, et) for et in epochs] == b
        @test default_context() === default_context()
        @test default_context() !== c430
    end
end

FULL || @eval Base.Experimental.@optlevel -1    # the level of the session again
