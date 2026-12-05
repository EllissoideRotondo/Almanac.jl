# Group: kernel pool and names against CSPICE (the time conversions are in group `time`).
# For an absent item `gdpool`, `gcpool`, `gipool` and `bodvrd` throw
# `SpiceError(:kernelvarnotfound)`; `bodn2c`, `bods2c` and `bodc2n` return `nothing`;
# `namfrm` returns 0 and `frmnam` returns "".

# Compile time: in the default run the test code is compiled without optimization
# (`@optlevel 0` until the end of the file).
FULL || @eval Base.Experimental.@optlevel 0
isdefined(@__MODULE__, Symbol("@apart")) || include("apart.jl")

group(
    "5. kernel pool and names against CSPICE", Kernels.TEXT_SET_FILES...,
    Kernels.MOON_TF_OLD
) do
    rng = MersenneTwister(SEED + 5)
    set = [Kernels.text_set()..., Kernels.MOON_TF_OLD]
    have_gm = isfile(Kernels.GM_TPC)
    have_gm ? push!(set, Kernels.GM_TPC) :
        skip_notice("5. GM values", "missing kernel: " * Kernels.GM_TPC)
    oracle_load(set)
    ctx = neo_context(set)

    @apart @testset "every pool variable of CSPICE" begin
        names = oracle_names("*")
        println("  ", length(names), " pool variables in CSPICE")
        @test length(names) > 500
        nnum = 0; nchr = 0; bad = String[]
        for name in names
            n, type = SPICE.dtpool(name)
            if type === :N
                ref = SPICE.gdpool(name; room = n)
                got = try
                    gdpool(ctx, name)
                catch e
                    e
                end
                (got isa Vector{Float64} && got == ref) || push!(bad, name)
                nnum += 1
            else
                ref = SPICE.gcpool(name; room = n, lenout = 1024)
                got = try
                    gcpool(ctx, name)
                catch e
                    e
                end
                (got isa Vector{String} && got == ref) || push!(bad, name)
                nchr += 1
            end
        end
        println("  numeric: ", nnum, ", character: ", nchr, ", different: ", length(bad))
        isempty(bad) || println("  first different variables: ", first(bad, 10))
        @test isempty(bad)
        @test nnum > 0 && nchr > 0
    end

    @apart @testset "gdpool, gcpool, gipool samples" begin
        @test gdpool(ctx, "BODY399_RADII") == [6378.1366, 6378.1366, 6356.7519]
        @test gdpool(ctx, "BODY399_RADII") isa Vector{Float64}
        fails = Failures()
        for name in (
                "BODY301_PM", "BODY499_POLE_RA", "BODY5_NUT_PREC_ANGLES",
                "DELTET/DELTA_AT", "DELTET/DELTA_T_A", "TKFRAME_31009_ANGLES",
                "BODY399_N_GEOMAG_CTR_DIPOLE_LAT",
            )
            check!(fails, gdpool(ctx, name) == SPICE.gdpool(name; room = 1000), "gdpool", name)
        end
        for name in (
                "FRAME_31008_NAME", "TKFRAME_31009_SPEC", "TKFRAME_31009_UNITS",
                "TKFRAME_31009_RELATIVE", "TKFRAME_31000_RELATIVE", "FRAME_31006_NAME",
            )
            check!(fails, gcpool(ctx, name) == SPICE.gcpool(name), "gcpool", name)
        end
        for name in (
                "FRAME_MOON_PA_DE440", "TKFRAME_31009_AXES", "FRAME_31008_CLASS",
                "BODY399_RADII",
            )
            check!(fails, gipool(ctx, name) == SPICE.gipool(name), "gipool", name)
        end
        @test isempty(fails)
        # `NINT` rounds a tie away from zero inside the 32-bit range (ends included);
        # outside it, NaN included, CSPICE signals SPICE(INTOUTOFRANGE).
        ties = [2.5, -2.5, 0.5, -0.5, 2147483646.5, -2147483647.5, 2147483647.0, -2147483648.0]
        try
            pdpool(ctx, "GI_TIES", ties); SPICE.pdpool("GI_TIES", ties)
            @test gipool(ctx, "GI_TIES") == [3, -3, 1, -1, 2147483647, -2147483648, 2147483647, -2147483648]
            @test gipool(ctx, "GI_TIES") == SPICE.gipool("GI_TIES")
            for (k, x) in enumerate((2147483647.4, -2147483648.3, 3.0e9, NaN))
                pdpool(ctx, "GI_BIG$k", [1.0, x])
                @test throws_kind(() -> gipool(ctx, "GI_BIG$k"), :intoutofrange)
            end
        finally
            SPICE.dvpool("GI_TIES")
            foreach(n -> dvpool(ctx, n), ("GI_TIES", "GI_BIG1", "GI_BIG2", "GI_BIG3", "GI_BIG4"))
        end
        # The result is a copy: changing it does not change the pool.
        v = gdpool(ctx, "BODY399_RADII"); v[1] = -1.0
        @test gdpool(ctx, "BODY399_RADII")[1] == 6378.1366
        # Absent variable and wrong type.
        @test SPICE.gdpool("NO_SUCH_VARIABLE") === nothing
        @test throws_kind(() -> gdpool(ctx, "NO_SUCH_VARIABLE"), :kernelvarnotfound)
        @test throws_kind(() -> gcpool(ctx, "NO_SUCH_VARIABLE"), :kernelvarnotfound)
        @test throws_kind(() -> gipool(ctx, "NO_SUCH_VARIABLE"), :kernelvarnotfound)
        @test throws_kind(() -> gcpool(ctx, "BODY399_RADII"), :typemismatch)
        @test throws_kind(() -> gdpool(ctx, "TKFRAME_31009_SPEC"), :typemismatch)
    end

    @apart @testset "bodvrd" begin
        fails = Failures()
        for body in ("EARTH", "MOON", "SUN", "MARS", "JUPITER", "399", "earth")
            check!(fails, bodvrd(ctx, body, "RADII") == SPICE.bodvrd(body, "RADII"), "RADII", body)
        end
        @test bodvrd(ctx, 399, "RADII") == SPICE.bodvrd("399", "RADII")
        for (body, item) in (
                ("EARTH", "POLE_RA"), ("MOON", "NUT_PREC_PM"), ("MARS", "PM"),
                ("JUPITER", "NUT_PREC_RA"), ("SATURN", "POLE_DEC"),
            )
            check!(fails, bodvrd(ctx, body, item) == SPICE.bodvrd(body, item, 100), "bodvrd", body, item)
        end
        if have_gm
            for body in ("EARTH", "MOON", "SUN", "EARTH BARYCENTER", "JUPITER BARYCENTER", "3")
                check!(fails, bodvrd(ctx, body, "GM") == SPICE.bodvrd(body, "GM"), "GM", body)
            end
            @test bodvrd(ctx, "EARTH", "GM") isa Vector{Float64}
        end
        @test isempty(fails)
        @test_throws SPICE.SpiceError SPICE.bodvrd("EARTH", "NO_SUCH_ITEM")
        # An empty name is SPICE(EMPTYSTRING) of `bodn2c_c` and `namfrm_c`.
        @test throws_kind(() -> bodn2c(ctx, ""), :emptystring)
        @test throws_kind(() -> namfrm(ctx, ""), :emptystring)
        @test throws_kind(() -> bodvrd(ctx, "EARTH", "NO_SUCH_ITEM"), :kernelvarnotfound)
        @test throws_kind(() -> bodvrd(ctx, "NO_SUCH_BODY", "RADII"), :notranslation)
        # The item is appended with its leading blanks (`BODY399_ RADII`).
        for item in (" RADII", "RADII ", " RADII ")
            dim, v = Ref{Cint}(0), zeros(3)
            ccall(
                (:bodvrd_c, SPICE.libcspice), Cvoid, (Cstring, Cstring, Cint, Ref{Cint}, Ptr{Float64}),
                "EARTH", item, 3, dim, v
            )
            want = cspice_kind()
            @test want === :none ? bodvrd(ctx, "EARTH", item) == v : throws_kind(() -> bodvrd(ctx, "EARTH", item), want)
            @test bodfnd(ctx, 399, item) == SPICE.bodfnd(399, item)
        end
        # Allocation: the returned vector and the key String; upper bounds, because the
        # count differs between Julia versions.
        let ks = KernelSet(ctx)
            fs = (
                () -> gdpool(ks, "BODY399_RADII"), () -> gdpool(ks, " BODY399_RADII "),
                () -> bodvrd(ks, "EARTH", "RADII"), () -> bodvcd(ks, 399, "RADII"),
            )
            foreach(f -> f(), fs)
            @test all([@allocations(f()) for f in fs] .<= [2, 2, 5, 5])
        end
    end

    @apart @testset "bodn2c, bods2c, bodc2n, bodc2s" begin
        names = [
            "EARTH", "earth", "  Earth  ", "MOON", "SUN", "SSB", "SOLAR SYSTEM BARYCENTER",
            "EMB", "EARTH BARYCENTER", "Earth-Moon   Barycenter", "MARS", "PHOBOS", "IO",
            "JUPITER BARYCENTER", "PLUTO", "CHARON", "CERES", "CASSINI", "VOYAGER 1", "MRO",
            "JUICE", "DSS-14", "TEMPEL 1", "NO_SUCH_BODY", "399", "-82",
        ]
        fails = Failures()
        for name in names
            check!(fails, bodn2c(ctx, name) == SPICE.bodn2c(name), "bodn2c", repr(name))
            check!(fails, bods2c(ctx, name) == SPICE.bods2c(name), "bods2c", repr(name))
        end
        codes = [
            0, 1, 3, 10, 199, 299, 301, 399, 401, 499, 501, 599, 699, 799, 899, 999, 901,
            2000001, -82, -31, -32, -74, 399014, 1000005, 123456789, -99999,
        ]
        for code in codes
            check!(fails, bodc2n(ctx, code) == SPICE.bodc2n(code), "bodc2n", code)
            check!(fails, bodc2s(ctx, code) == SPICE.bodc2s(code), "bodc2s", code)
        end
        @test isempty(fails)
        # scn2id and scid2n (`sctran` of SPICELIB, no C wrapper): the last "SCLK" among the
        # first 32 characters is removed.
        function c_scn2id(name)
            id, found = Ref{Cint}(0), Ref{Cint}(0)
            ccall((:scn2id_, SPICE.libcspice), Cint, (Ptr{UInt8}, Ref{Cint}, Ref{Cint}, Cint), name, id, found, ncodeunits(name))
            return found[] == 0 ? nothing : Int(id[])
        end
        function c_scid2n(id)
            buf, found = fill(UInt8(' '), 64), Ref{Cint}(0)
            ccall((:scid2n_, SPICE.libcspice), Cint, (Ref{Cint}, Ptr{UInt8}, Ref{Cint}, Cint), id, buf, found, 64)
            return found[] == 0 ? nothing : String(rstrip(String(buf)))
        end
        clocks = [
            "CASSINI SCLK", "cassini sclk", "CASSINI", "  mgs   sclk ", "MARS GLOBAL SURVEYOR SCLK",
            "SCLK", "", "SCLK CASSINI", "CASSINISCLK", "CASSINI SCLK SCLK", "NO SUCH CLOCK SCLK",
            "VOYAGER 1" * " "^25 * "SCLK", "-82 SCLK", "MRO SCL",
        ]
        for name in clocks
            check!(fails, scn2id(ctx, name) == c_scn2id(name), "scn2id", repr(name))
        end
        for code in codes
            check!(fails, scid2n(ctx, code) == c_scid2n(code), "scid2n", code)
        end
        @test isempty(fails)
        @test bodc2s(ctx, typemin(Int32)) == SPICE.bodc2s(typemin(Int32)) == "-2147483648"
        # Round trip for a random sample of the built-in codes.
        fails = Failures()
        for code in rand(rng, 1:999, 200)
            name = SPICE.bodc2n(code)
            check!(fails, bodc2n(ctx, code) == name, "bodc2n", code)
            name === nothing || check!(fails, bodn2c(ctx, name) == SPICE.bodn2c(name), "bodn2c", code, repr(name))
        end
        @test isempty(fails)
    end

    @apart @testset "namfrm, frmnam" begin
        names = [
            "J2000", "j2000", "ECLIPJ2000", "B1950", "FK4", "GALACTIC", "MARSIAU",
            "ECLIPB1950", "DE-118", "IAU_EARTH", "IAU_MOON", "IAU_MARS", "IAU_JUPITER",
            "IAU_SUN", "IAU_PHOBOS", "ITRF93", "EARTH_FIXED", "MOON_PA", "MOON_ME",
            "MOON_PA_DE440", "MOON_ME_DE440_ME421", "MOON_PA_DE421", "MOON_ME_DE421",
            "NO_SUCH_FRAME",
        ]
        fails = Failures()
        for name in names
            check!(fails, namfrm(ctx, name) == SPICE.namfrm(name), "namfrm", name)
        end
        for id in [
                1:21..., 10001:10020..., 10081, 13000, 31000, 31001, 31006, 31007, 31008,
                31009, 0, -5, 123456,
            ]
            check!(fails, frmnam(ctx, id) == SPICE.frmnam(id), "frmnam", id)
        end
        @test isempty(fails)
    end

    # An integer ID outside the 32-bit range throws `SpiceError(:badarg)`. The
    # `SpiceInt` of CSPICE is 32-bit, so no such call reaches CSPICE; each public call with
    # an integer ID or count checks it before it reports a missing file.
    @apart @testset "integer IDs outside 32 bits" begin
        ks = KernelSet(ctx)
        nofile = "no_such_file.bsp"
        calls = Pair{String, Function}[
            "bodc2n" => id -> bodc2n(ks, id),
            "bodc2s" => id -> bodc2s(ks, id),
            "bodfnd" => id -> bodfnd(ks, id, "RADII"),
            "bodvcd" => id -> bodvcd(ks, id, "RADII"),
            "bodvrd" => id -> bodvrd(ks, id, "RADII"),
            "scid2n" => id -> scid2n(ks, id),
            "boddef" => id -> boddef(SpiceContext(), "X", id),
            "srfc2s surface" => id -> srfc2s(ks, id, 499),
            "srfc2s body" => id -> srfc2s(ks, 1, id),
            "srfcss" => id -> srfcss(ks, id, "MARS"),
            "srfscc" => id -> srfscc(ks, "X", id),
            "frmnam" => id -> frmnam(ks, id),
            "frinfo" => id -> frinfo(ks, id),
            "cidfrm" => id -> cidfrm(ks, id),
            "ccifrm class" => id -> ccifrm(ks, id, 1),
            "ccifrm class ID" => id -> ccifrm(ks, 2, id),
            "tkfram" => id -> tkfram(ks, id),
            "kplfrm" => id -> kplfrm(ks, id),
            "bltfrm" => id -> bltfrm(id),
            "tipbod frame" => id -> tipbod(ks, id, 399, 0.0),
            "tisbod body" => id -> tisbod(ks, "J2000", id, 0.0),
            "pxform" => id -> pxform(ks, id, "J2000", 0.0),
            "sxform" => id -> sxform(ks, "J2000", id, 0.0),
            "pxfrm2" => id -> pxfrm2(ks, id, "J2000", 0.0, 0.0),
            "pxder" => id -> pxder(ks, "J2000", id, 0.0, Val(1)),
            "rotation_query" => id -> rotation_query(ks, id, "J2000"),
            "rotation_table" => id -> rotation_table(ks, "J2000", id, 0.0, 1.0),
            "spkezr target" => id -> spkezr(ks, id, 0.0, "J2000", "NONE", 399),
            "spkezr frame" => id -> spkezr(ks, 301, 0.0, id, "NONE", 399),
            "spkezr observer" => id -> spkezr(ks, 301, 0.0, "J2000", "LT+S", id),
            "spkpos" => id -> spkpos(ks, id, 0.0, "J2000", "NONE", 399),
            "spkder" => id -> spkder(ks, id, 0.0, "J2000", 399, Val(2)),
            "spkez" => id -> spkez(ks, id, 0.0, "J2000", "NONE", 399),
            "spkezp" => id -> spkezp(ks, 301, 0.0, "J2000", "NONE", id),
            "spkgeo" => id -> spkgeo(ks, id, 0.0, "J2000", 399),
            "spkgps" => id -> spkgps(ks, 301, 0.0, "J2000", id),
            "spkssb" => id -> spkssb(ks, id, 0.0, "J2000"),
            "spkacs" => id -> spkacs(ks, 301, 0.0, "J2000", "LT", id),
            "spkapo" => id -> spkapo(ks, id, 0.0, "J2000", zeros(6), "LT"),
            "spkaps" => id -> spkaps(ks, id, 0.0, "J2000", "LT", zeros(6), zeros(3)),
            "spkltc" => id -> spkltc(ks, id, 0.0, "J2000", "LT", zeros(6)),
            "spksfs" => id -> spksfs(ks, id, 0.0),
            "ltime" => id -> ltime(ks, 0.0, 399, "->", id),
            "state_query" => id -> state_query(ks, id, "J2000", "NONE", 399),
            "ephemeris_table" => id -> ephemeris_table(ks, 301, 0.0, 1.0, "J2000", "NONE", id),
            "ckgp" => id -> ckgp(ks, id, 0.0, 0.0, "J2000"),
            "ckgpav" => id -> ckgpav(ks, id, 0.0, 0.0, "J2000"),
            "ckfrot" => id -> ckfrot(ks, id, 0.0),
            "ckfxfm" => id -> ckfxfm(ks, id, 0.0),
            "ckmeta" => id -> ckmeta(ks, id, "SCLK"),
            "sctype" => id -> sctype(ks, id),
            "scpart" => id -> scpart(ks, id),
            "sce2c" => id -> sce2c(ks, id, 0.0),
            "sce2s" => id -> sce2s(ks, id, 0.0),
            "sct2e" => id -> sct2e(ks, id, 0.0),
            "scdecd" => id -> scdecd(ks, id, 0.0),
            "scfmt" => id -> scfmt(ks, id, 0.0),
            "scencd" => id -> scencd(ks, id, "1/0"),
            "scs2e" => id -> scs2e(ks, id, "1/0"),
            "sctiks" => id -> sctiks(ks, id, "0"),
            "spkcov" => id -> spkcov(nofile, id),
            "pckcov" => id -> pckcov(nofile, id),
            "ckcov" => id -> ckcov(ks, nofile, id, false, "SEGMENT", 0.0, "TDB"),
            "dsksrf" => id -> dsksrf(nofile, id),
            "dskxsi surface list" => id -> dskxsi(ks, false, 499, [1, id], 0.0, "IAU_MARS", zeros(3), ones(3)),
            "dskxv surface list" => id -> dskxv(ks, false, 499, [id], 0.0, "IAU_MARS", [zeros(3)], [ones(3)]),
            "getfov" => id -> getfov(ks, id),
            "et2lst" => id -> et2lst(ks, 0.0, id, 0.0, "PLANETOCENTRIC"),
            "lspcn" => id -> lspcn(ks, id, 0.0, "NONE"),
            "srfrec" => id -> srfrec(ks, id, 0.0, 0.0),
            "pgrrec" => id -> pgrrec(ks, id, 0.0, 0.0, 0.0, 1.0, 0.0),
            "xfmsta" => id -> xfmsta(ks, ones(6), "PLANETOGRAPHIC", "RECTANGULAR", id),
            "latsrf" => id -> latsrf(ks, "ELLIPSOID", id, 0.0, "IAU_EARTH", [(0.0, 0.0)]),
            "subpnt" => id -> subpnt(ks, "INTERCEPT/ELLIPSOID", 399, 0.0, "IAU_EARTH", "NONE", id),
            "sincpt" => id -> sincpt(ks, "ELLIPSOID", 399, 0.0, "IAU_EARTH", "NONE", 301, id, [1.0, 0, 0]),
            "tangpt" => id -> tangpt(ks, "ELLIPSOID", 399, 0.0, "IAU_EARTH", "NONE", "TANGENT POINT", id, "J2000", [1.0, 0, 0]),
            "edterm" => id -> edterm(ks, "UMBRAL", id, 399, 0.0, "IAU_EARTH", "NONE", 301, 3),
            "azlcpo" => id -> azlcpo(ks, "ELLIPSOID", id, 0.0, "NONE", false, false, zeros(3), 399, "IAU_EARTH"),
            "spkcpo" => id -> spkcpo(ks, 301, 0.0, "J2000", "OBSERVER", "NONE", zeros(3), id, "IAU_EARTH"),
            "fovtrg" => id -> fovtrg(ks, id, 301, "POINT", " ", "NONE", 399, 0.0),
            "phaseq" => id -> phaseq(ks, 0.0, 301, id, 399, "NONE"),
            "occult" => id -> occult(ks, id, "POINT", " ", 10, "POINT", " ", "NONE", 399, 0.0),
            "gfsep" => id -> gfsep(ks, 301, "POINT", " ", 10, "POINT", " ", "NONE", id, "=", 0.0, 0.0, 1.0, Window([0.0, 1.0])),
            # counts that CSPICE holds in 32 bits
            "spkops comment characters" => n -> spkops("x", n),
            "dafops reserved records" => n -> dafops("SPK", 2, 6, "x", n),
            "dasonw comment records" => n -> dasonw(nofile, "DSK", "x", n),
            "dlaopn comment characters" => n -> dlaopn(nofile, "DSK", "x", n),
        ]
        bad = [(name, id) for (name, f) in calls, id in (2^40, -2^40) if !throws_kind(() -> f(id), :badarg)]
        @test isempty(bad)
        # The limits of the 32-bit range are IDs that CSPICE takes: an unknown ID.
        for id in (typemax(Int32), typemin(Int32))
            @test bodc2n(ctx, id) == SPICE.bodc2n(id)
            @test frmnam(ctx, id) == SPICE.frmnam(id)
            @test frinfo(ctx, id) == SPICE.frinfo(id)
            @test cidfrm(ctx, id) == SPICE.cidfrm(id)
            @test ccifrm(ctx, 4, id) == SPICE.ccifrm(4, id)
            @test bodfnd(ctx, id, "RADII") == SPICE.bodfnd(id, "RADII")
            @test throws_kind(() -> bodvcd(ctx, id, "RADII"), :kernelvarnotfound)
            @test_throws r"could not be found in the kernel pool" SPICE.bodvcd(id, "RADII")
        end
    end

    # A count of 2^40 gives a `SpiceError`. A count that sets the size of a
    # result, and that CSPICE holds in a 32-bit `SpiceInt`, throws the kind of the CSPICE
    # check where one rejects it, and `SpiceError(:badarg)` otherwise.
    @apart @testset "counts outside 32 bits" begin
        ks = KernelSet(ctx)
        dir = mktempdir()
        spk = joinpath(dir, "empty.bsp")
        dafcls(spkopn(spk, "x", 0))
        daf = dafopr(spk)
        ek = ekops()
        verts = [[0.0, 0, 0], [1.0, 0, 0], [0.0, 1, 0], [0.0, 0, 1]]
        plates = [[1, 3, 2], [1, 2, 4], [1, 4, 3], [2, 3, 4]]
        n = 2^40
        cases = [
            ("chbder", () -> chbder([1.0, 2.0], [0.0, 1.0], 0.5, n), :badarg),
            ("polyds", () -> polyds([1.0, 2.0], n, 0.5), :badarg),
            ("edterm", () -> edterm(ks, "UMBRAL", 10, 301, 0.0, "IAU_MOON", "NONE", 399, n), :badarg),
            ("limbpt maxn", () -> limbpt(ks, "TANGENT/ELLIPSOID", 301, 0.0, "IAU_MOON", "NONE", "CENTER", 399, [0.0, 0, 1], 0.1, 1, 1.0e-4, 1.0e-7, n), :badarg),
            ("limbpt ncuts", () -> limbpt(ks, "TANGENT/ELLIPSOID", 301, 0.0, "IAU_MOON", "NONE", "CENTER", 399, [0.0, 0, 1], 0.1, n, 1.0e-4, 1.0e-7, 10), :invalidcount),
            ("termpt maxn", () -> termpt(ks, "UMBRAL/TANGENT/ELLIPSOID", 10, 301, 0.0, "IAU_MOON", "NONE", "CENTER", 399, [0.0, 0, 1], 0.1, 1, 1.0e-4, 1.0e-7, n), :badarg),
            ("dafgda", () -> dafgda(daf, 1, n), :badarg),
            ("dskmi2 worksz", () -> dskmi2(verts, plates, 1.0, 1, n, 100, 100, false, 200000), :badarg),
            ("dskmi2 spxisz", () -> dskmi2(verts, plates, 1.0, 1, 100, 100, 100, false, n), :badarg),
            ("ekopn", () -> ekopn(joinpath(dir, "x.bes"), "x", n), :badarg),
            ("ekifld", () -> ekifld(ek, "T", n, ["ID"], ["DATATYPE = INTEGER"]), :badarg),
        ]
        bad = [name for (name, f, kind) in cases if !throws_kind(f, kind)]
        @test isempty(bad)
        dafcls(daf)
        # Regression: a room of type UInt above typemax(Int) gave an InexactError.
        @test gnpool(ks, "BODY399*", 1, typemax(UInt)) == gnpool(ks, "BODY399*")
        # Regression: a code out of range after the 14983rd was taken as typemin(Int32).
        @test throws_kind(() -> pdpool(SpiceContext(), "NAIF_BODY_CODE", [Float64.(1:15000); 1.0e20]), :intoutofrange)
    end

    @apart @testset "no leap-second kernel" begin
        empty = SpiceContext()
        @test_throws Almanac.SpiceError utc2et(empty, "2000-01-01T12:00:00")
    end
end

group("5b. body names that later pool entries take over, against CSPICE") do
    # From the tspice replay (F_BODCOD): a name given in the pool to a second code takes the
    # name away from the first code (`zzbodker`), and from the code of `boddef` or of the
    # built-in table (`zzbodc2n`).
    cases = [
        ["NAIF_BODY_CODE = ( 1011 1012 )", "NAIF_BODY_NAME = ( 'F_X' 'F_X' )"],
        ["NAIF_BODY_CODE = ( 1011 1012 1011 )", "NAIF_BODY_NAME = ( 'F_X' 'f_x' 'F_Y' )"],
        ["NAIF_BODY_CODE = ( 1011 1012 1013 )", "NAIF_BODY_NAME = ( 'A' 'B' 'A' )"],
        ["NAIF_BODY_CODE = ( 1012 )", "NAIF_BODY_NAME = ( 'EARTH' )"],
        # leading blanks of a name are kept (F_ZZBDTRN)
        ["NAIF_BODY_CODE = ( 1013 )", "NAIF_BODY_NAME = ( '   A' )"],
        # Names are put in upper case with ASCII rules ('über' does not take
        # 'ÜBER' from 1011); `ucase_` changes ASCII letters only.
        ["NAIF_BODY_CODE = ( 1011 1012 )", "NAIF_BODY_NAME = ( 'ÜBER' 'über' )"],
        # A name counts by its first 36 characters (`gcpool_` reads 36), then
        # blanks are compressed; the name of a code is those 36 characters.
        [
            "NAIF_BODY_CODE = ( 1011 1012 1013 )",
            "NAIF_BODY_NAME = ( 'F  LONG  NAME  OF  MORE  THAN  36  CHARACTERS  1'",
            "                   'F LONG NAME OF MORE THAN 36 CHARACTERS 2'",
            "                   '      F LONG NAME OF MORE THAN 36 CHARACTERS 3' )",
        ],
    ]
    longnames = (
        "F LONG NAME OF MORE THAN 36 CHARACTERS 1", "F LONG NAME OF MORE THAN 36 C",
        "F LONG NAME OF MORE THAN 36 CHARACTERS 2", "f long name of more than 36 characte x",
        "F LONG NAME OF MORE THAN 36 CHARACTERS 3", "F LONG NAME OF MORE THAN 36 CH",
    )
    # `lmpool_c` on the bytes of the lines: `SPICE.lmpool` sizes its buffer by characters,
    # not bytes, and fails on a line that is not ASCII.
    function c_lmpool(lines)
        len = maximum(ncodeunits, lines) + 1
        buf = zeros(UInt8, len * length(lines))
        for (i, l) in enumerate(lines)
            copyto!(buf, (i - 1) * len + 1, codeunits(l), 1, ncodeunits(l))
        end
        ccall((:lmpool_c, SPICE.libcspice), Cvoid, (Ptr{UInt8}, Cint, Cint), buf, len, length(lines))
        return nothing
    end
    fails = Failures()
    try
        for (k, cv) in enumerate(cases)
            SPICE.clpool()
            c_lmpool(cv)
            ctx = SpiceContext()
            Almanac.lmpool(ctx, cv)
            for code in (399, 1011, 1012, 1013)
                expected = c_bodc2n(code)
                check!(fails, Almanac.bodc2n(ctx, code) == expected, "bodc2n", k, code)
            end
            for name in ("F_X", "F_Y", "A", "B", "EARTH", "ÜBER", "über", "üBER", longnames...)
                check!(fails, Almanac.bodn2c(ctx, name) == SPICE.bodn2c(name), "bodn2c", k, name)
            end
        end
        @test isempty(fails)
    finally
        SPICE.clpool()
    end
    # `boddef` cannot be undone in CSPICE, so these cases take the results that tspice
    # recorded from SPICELIB instead of the oracle.
    ctx = SpiceContext()
    Almanac.boddef(ctx, "F_M", 1013)
    Almanac.lmpool(ctx, ["NAIF_BODY_CODE = 1014", "NAIF_BODY_NAME = 'F_M'"])
    @test Almanac.bodc2n(ctx, 1013) === nothing && Almanac.bodn2c(ctx, "F_M") == 1014
    ctx = SpiceContext()
    Almanac.boddef(ctx, "EARTH", 1017)
    @test Almanac.bodc2n(ctx, 399) === nothing && Almanac.bodc2n(ctx, 1017) == "EARTH"
    Almanac.boddef(ctx, "EARTH", 399)
    @test Almanac.bodc2n(ctx, 399) == "EARTH"
    # Regression: a boddef name masked the built-in names of its old code, and a pool name
    # did not mask the boddef name of a built-in code (the rules of `zzboddef`, `zzbodc2n`).
    ctx = SpiceContext()
    Almanac.boddef(ctx, "EARTH BARYCENTER", 1000)
    @test Almanac.bodc2n(ctx, 3) == "EARTH-MOON BARYCENTER" && Almanac.bodc2n(ctx, 1000) == "EARTH BARYCENTER"
    ctx = SpiceContext()
    Almanac.boddef(ctx, "FOO", 499)
    Almanac.lmpool(ctx, ["NAIF_BODY_CODE = 1015", "NAIF_BODY_NAME = 'FOO'"])
    @test Almanac.bodc2n(ctx, 499) === nothing && Almanac.bodn2c(ctx, "FOO") == 1015
end

FULL || @eval Base.Experimental.@optlevel -1    # the level of the session again
