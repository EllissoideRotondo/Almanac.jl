# Group: bodies and frames from functions (`add_ephemeris!`, `add_frame!`,
# src/queries/providers.jl). Each provider is linear motion, held by SPK type 9 degree 1.

using ForwardDiff, LinearAlgebra, StaticArrays
import Random

@testset "ephemeris providers" begin
    dir = mktempdir()
    # Earth relative to the barycenter and a probe relative to the Earth, as linear motion.
    earth(et) = [1.5e8 + 1.0e-3 * et, -2.0e7 + 29.0 * et, 3.0e6 - 0.5 * et, 1.0e-3, 29.0, -0.5]
    probe(et) = [7000.0 + 0.002 * et, -1200.0 + 7.4 * et, 300.0 + 0.1 * et, 0.002, 7.4, 0.1]
    t0, t1 = -86400.0, 86400.0
    function rotating!(ctx)          # IAU_EARTH from three pool variables
        pdpool(ctx, "BODY399_POLE_RA", [10.0, 0.1, 0.0])
        pdpool(ctx, "BODY399_POLE_DEC", [80.0, -0.05, 0.0])
        pdpool(ctx, "BODY399_PM", [190.0, 360.9856, 0.0])
        return ctx
    end

    spk = joinpath(dir, "linear.bsp")
    let h = spkopn(spk, "linear", 0), ep = [t0, t1]
        for (body, center, f) in ((399, 0, earth), (-1000, 399, probe))
            spkw09(h, body, center, "J2000", t0, t1, "linear", 1, reduce(hcat, f.(ep)), ep)
        end
        spkcls(h)
    end
    file = rotating!(SpiceContext())
    furnsh(file, spk)
    prov = rotating!(SpiceContext())
    add_ephemeris!(earth, prov, 399, 0, "J2000", t0, t1; name = "earth")
    add_ephemeris!(probe, prov, -1000, "EARTH", "J2000", t0, t1)

    @testset "the same states as the SPK" begin
        # A corrected state is a difference of states relative to the barycenter at 1.6e8
        # km: contexts differ by 2 ulps of that (position), 4e-12 km/s (velocity).
        ap, av, al = 4 * eps(1.6e8), 1.0e-11, 4 * eps(1.6e8) / Almanac.CLIGHT
        ets = range(t0 + 1000, t1 - 1000; length = 7)
        fails = Failures()
        for corr in ("NONE", "LT", "LT+S", "CN", "CN+S", "XLT", "XLT+S", "XCN+S"),
                ref in ("J2000", "ECLIPJ2000", "IAU_EARTH"), (targ, obs) in ((-1000, 399), (399, -1000))
            for et in ets
                a, la = spkezr(file, targ, et, ref, corr, obs)
                b, lb = spkezr(prov, targ, et, ref, corr, obs)
                agree = maximum(abs, b[1:3] - a[1:3]) <= ap && maximum(abs, b[4:6] - a[4:6]) <= av &&
                    abs(lb - la) <= al
                check!(fails, agree, "provider state", corr, ref, targ, obs, et)
            end
        end
        @test isempty(fails)
        @test spkpos(prov, -1000, 10.0, "J2000", "NONE", 399)[1] ≈ probe(10.0)[1:3] rtol = 1.0e-15
        @test spkgeo(prov, -1000, 10.0, "J2000", 0)[1] ≈ probe(10.0) + earth(10.0) rtol = 1.0e-15
        # order 2 and 3 through Taylor numbers: the velocity is constant
        @test all(iszero, spkder(prov, -1000, 5.0, "J2000", 399, Val(3))[3])
        # the result types do not depend on the function, so `spkgeo` stays type-stable
        @test (@inferred spkgeo(prov, -1000, 5.0, 1, 399)) isa Tuple{SVector{6, Float64}, Float64}
        @test (@inferred spkder(prov, -1000, 5.0, 1, 399, Val(3))) isa NTuple{4, SVector{3, Float64}}
    end

    @testset "dual-number epochs" begin
        g(et) = spkpos(prov, -1000, et, "IAU_EARTH", "LT+S", 399)[1]
        h(et) = spkpos(file, -1000, et, "IAU_EARTH", "LT+S", 399)[1]
        @test ForwardDiff.derivative(g, 100.0) ≈ ForwardDiff.derivative(h, 100.0) rtol = 1.0e-12
    end

    @testset "a function that branches on the epoch" begin
        # A table search, as in an interpolation: the derivative is that of the piece taken.
        knots = [-10.0, 0.0, 10.0]
        piece(et) = (k = searchsortedlast(knots, et); [7000.0 + k * et, 0, 0, k, 0, 0])
        ctx = SpiceContext()
        add_ephemeris!(ctx, piece, -1000, 399, "J2000", -10.0, 10.0)
        x(et) = spkpos(ctx, -1000, et, "J2000", "NONE", 399)[1][1]
        @test ForwardDiff.derivative(x, -5.0) == 1 && ForwardDiff.derivative(x, 5.0) == 2
    end

    @testset "the rules of a file" begin
        ctx = SpiceContext()
        furnsh(ctx, spk)
        @test spkezr(ctx, -1000, 0.0, "J2000", "NONE", 399)[1] == probe(0.0)
        shifted(et) = probe(et) .+ [1.0, 0, 0, 0, 0, 0]
        add_ephemeris!(ctx, shifted, -1000, 399, "J2000", -10.0, 10.0; name = "shift")
        # Later wins
        @test spkezr(ctx, -1000, 0.0, "J2000", "NONE", 399)[1][1] == probe(0.0)[1] + 1
        # Outside: the file
        @test spkezr(ctx, -1000, 20.0, "J2000", "NONE", 399)[1] == probe(20.0)
        @test kinfo(ctx, "shift")[1] == "SPK" && ktotal(ctx, "SPK") == 2
        # Regression: a state with offset indices gave a BoundsError.
        c1 = SpiceContext()
        add_ephemeris!(et -> ZeroBased(collect(probe(et))), c1, -1001, 399, "J2000", -10.0, 10.0)
        @test spkezr(c1, -1001, 1.0, "J2000", "NONE", 399)[1] == probe(1.0)
        file2, descr, ident = spksfs(ctx, -1000, 0.0)
        @test (file2, ident) == ("shift", "shift")
        @test spkpvn(ctx, file2, descr, 0.0) == (1, shifted(0.0), 399)
        # A later file wins
        furnsh(ctx, spk)
        @test spkezr(ctx, -1000, 0.0, "J2000", "NONE", 399)[1] == probe(0.0)
        unload(ctx, spk)
        @test spkezr(ctx, -1000, 0.0, "J2000", "NONE", 399)[1][1] == probe(0.0)[1] + 1
        unload(ctx, "shift")
        @test spkezr(ctx, -1000, 0.0, "J2000", "NONE", 399)[1] == probe(0.0)
        add_ephemeris!(shifted, ctx, -1000, 399, "J2000", -10.0, 10.0)
        @test kdata(ctx, 2)[1:2] == ("ephemeris of body -1000", "SPK")
        # Regression: two providers of one name made spkpvn read the later for either.
        add_ephemeris!(probe, ctx, -1000, 399, "J2000", -10.0, 10.0)
        @test kdata(ctx, 3)[1] == "ephemeris of body -1000 (2)"
        @test throws_kind(() -> add_ephemeris!(probe, ctx, -1001, 399, "J2000", -10.0, 10.0; name = "ephemeris of body -1000"), :badarg)
        # Regression: a file loaded under the name of a provider made spkpvn read the provider.
        unload(ctx, spk)
        add_ephemeris!(probe, ctx, -1001, 399, "J2000", -10.0, 10.0; name = spk)
        @test throws_kind(() -> furnsh(ctx, spk), :badarg)
        kclear(ctx)
        @test ktotal(ctx) == 0
        @test_throws SpiceError spkezr(ctx, -1000, 0.0, "J2000", "NONE", 399)
    end

    @testset "errors" begin
        ctx = SpiceContext()
        kind = alm_kind
        ok(et) = probe(et)
        @test kind(() -> add_ephemeris!(ok, ctx, "NO SUCH BODY", 399, "J2000", 0, 1)) === :idcodenotfound
        @test kind(() -> add_ephemeris!(ok, ctx, -1000, 399, "NO_FRAME", 0, 1)) === :unknownframe
        @test kind(() -> add_ephemeris!(ok, ctx, -1000, 399, "J2000", 1, 0)) === :baddescrtimes
        # The kinds of `spkpds`, for body 0 and for a body that is its own center.
        @test kind(() -> add_ephemeris!(ok, ctx, 399, "EARTH", "J2000", 0, 1)) === :bodyandcentersame
        @test kind(() -> add_ephemeris!(ok, ctx, "SSB", 399, "J2000", 0, 1)) === :barycenterephem
        # A code outside 32 bits is `:badarg`.
        @test kind(() -> add_ephemeris!(ok, ctx, 2^40, 399, "J2000", 0, 1)) === :badarg
        # Regression: a pair `code => name` of `bodies` gave a raw MethodError.
        @test kind(() -> add_ephemeris!(ok, ctx, -1000, 399, "J2000", 0, 1; bodies = [-1000 => "X"])) === :badarg
        @test ktotal(ctx) == 0
        add_ephemeris!(et -> [1.0, 2.0], ctx, -1000, 399, "J2000", 0, 1)
        @test kind(() -> spkezr(ctx, -1000, 0.5, "J2000", "NONE", 399)) === :badarraysize
        @test kind(() -> spkezr(ctx, -1000, 2.0, "J2000", "NONE", 399)) === :spkinsuffdata
    end

    @testset "an event search" begin
        # The probe's distance from the Earth falls below 300000 km once in [t0, t1].
        w = gfdist(prov, -1000, "NONE", 399, ">", 3.0e5, 0.0, 3600.0, Window([t0 + 1, t1 - 1]))
        crossing = w[2]
        @test norm(spkpos(file, -1000, crossing, "J2000", "NONE", 399)[1]) ≈ 3.0e5 rtol = 1.0e-9
    end

    @testset "queries from threads" begin
        ets = collect(range(t0 + 1000, t1 - 1000; length = 4000))
        serial = [spkezr(prov, -1000, et, "IAU_EARTH", "CN+S", 399)[1] for et in ets]
        par = similar(serial)
        Threads.@threads for i in eachindex(ets)
            par[i] = spkezr(prov, -1000, ets[i], "IAU_EARTH", "CN+S", 399)[1]
        end
        @test par == serial
    end

    @testset "many segments of one body: the later one that covers the epoch" begin
        # A body with many segments is searched through an index of the segment bounds
        # (`SegmentList`), against the first covering segment in priority order.
        rng = Random.Xoshiro(SEED)
        grid = [-Inf, -3.0, -1.0, -0.0, 0.0, 0.5, 1.0, 2.0, 2.0e9, Inf, NaN]
        seg(t0, t1) = Almanac.Segment(Int32(5), Int32(0), Int32(1), Int32(2), t0, t1, Int32(1), 0, 0, 0.0, 1.0, Int32(0), Int32(0))
        for m in (0, 1, 2, 15, 16, 17, 40, 400)
            segs = [seg(sort(rand(rng, grid, 2))...) for _ in 1:m]
            # Empty, never covers
            m > 3 && (segs[3] = seg(1.0, -1.0); segs[4] = seg(NaN, 1.0))
            list = Almanac.SegmentList(segs)
            @test list == segs
            ets = [grid; prevfloat.(grid); nextfloat.(grid); 4 .* rand(rng, 200) .- 2]
            @test all(et -> Almanac.find_segment(list, et) == Almanac.find_segment(segs, et), ets)
        end
        # The same rule through `add_ephemeris!`: 300 overlapping coverages of one body.
        ctx = SpiceContext()
        cover = [sort(rand(rng, 0:100, 2)) for _ in 1:300]
        for (k, (a, b)) in enumerate(cover)
            add_ephemeris!(et -> fill(Float64(k), 6), ctx, -7, 0, "J2000", a, b; name = "p$k")
        end
        @test length(KernelSet(ctx).spk[Int32(-7)]) == 300
        for t in [0:100; 0.5:1:99.5; -1; 101]
            k = findlast(c -> c[1] <= t <= c[2], cover)
            if k === nothing   # regression: only providers are loaded, which count as SPK files
                @test spksfs(ctx, -7, t) === nothing
            else
                @test spksfs(ctx, -7, t)[1] == "p$k"
            end
        end
    end

    @testset "frames" begin
        ω = 2π / 86400                                        # one turn per day about Z
        # `local`: the testset assigns `s` below, and a closure that assigns an outer
        # local shares it between the threads that call it.
        spin(et) = (local c = cos(ω * et); local sn = sin(ω * et); [c -sn 0; sn c 0; 0 0 1])
        tilt = [1 0 0; 0 cosd(30) -sind(30); 0 sind(30) cosd(30)]
        ctx = SpiceContext()
        add_frame!(spin, ctx, "SPIN", 1_400_001, 399, "J2000")
        add_frame!(ctx, et -> tilt, "TILT", 1_400_002, 399, "SPIN"; path = "tilt frame")
        lmpool(
            ctx, [
                "FRAME_TK_TILT = 1400003", "FRAME_1400003_NAME = 'TK_TILT'",
                "FRAME_1400003_CLASS = 4", "FRAME_1400003_CLASS_ID = 1400003",
                "FRAME_1400003_CENTER = 399", "TKFRAME_1400003_RELATIVE = 'SPIN'",
                "TKFRAME_1400003_SPEC = 'MATRIX'",
                "TKFRAME_1400003_MATRIX = ( $(join(vec(tilt), ' ')) )",
            ]
        )
        et = 5000.0
        @test pxform(ctx, "SPIN", "J2000", et) ≈ spin(et) rtol = 1.0e-15
        @test pxform(ctx, "J2000", "SPIN", et) ≈ transpose(spin(et)) rtol = 1.0e-15
        @test pxform(ctx, "TILT", "J2000", et) ≈ spin(et) * tilt rtol = 1.0e-15
        @test pxform(ctx, "TILT", "J2000", et) ≈ pxform(ctx, "TK_TILT", "J2000", et) rtol = 1.0e-15
        x = sxform(ctx, "TILT", "J2000", et)
        dspin = ω * [-sin(ω * et) -cos(ω * et) 0; cos(ω * et) -sin(ω * et) 0; 0 0 0]
        @test x[4:6, 1:3] ≈ dspin * tilt rtol = 1.0e-14
        @test x ≈ sxform(ctx, "TK_TILT", "J2000", et) rtol = 1.0e-14
        @test ForwardDiff.derivative(t -> pxform(ctx, "TILT", "J2000", t)[2, 1], et) ≈ x[5, 1] rtol = 1.0e-14
        @test frinfo(ctx, 1_400_001)[1:2] == (399, 7)
        @test namfrm(ctx, "SPIN") == 1_400_001 && frmnam(ctx, 1_400_002) == "TILT"
        # Regression: `cidfrm` and `cnmfrm` did not find a frame of `add_frame!`.
        pipool(ctx, "OBJECT_399_FRAME", [1_400_001])
        @test cidfrm(ctx, 399) == (1_400_001, "SPIN")
        pcpool(ctx, "OBJECT_399_FRAME", ["SPIN"])
        @test cnmfrm(ctx, "EARTH") == (1_400_001, "SPIN")
        dvpool(ctx, "OBJECT_399_FRAME")
        # a state in the frame, a body defined in the frame
        add_ephemeris!(et -> [7000.0, 0, 0, 0, 0, 0], ctx, -1000, 399, "SPIN", t0, t1)
        r = spkpos(ctx, -1000, et, "J2000", "NONE", 399)[1]
        @test r ≈ spin(et) * [7000.0, 0, 0] rtol = 1.0e-15
        s = spkezr(ctx, -1000, et, "SPIN", "NONE", 399)[1]
        @test isapprox(s[1:3], [7000.0, 0, 0]; rtol = 1.0e-15)
        @test maximum(abs, s[4:6]) < 1.0e-12
        # the load list
        @test kinfo(ctx, "tilt frame")[1] == "TEXT"
        unload(ctx, "tilt frame")
        @test_throws SpiceError pxform(ctx, "TILT", "J2000", et)
        @test pxform(ctx, "SPIN", "J2000", et) ≈ spin(et)
        # threads
        ets = collect(range(0.0, 86400.0; length = 2000))
        serial = [sxform(ctx, "SPIN", "J2000", t) for t in ets]
        par = similar(serial)
        Threads.@threads for i in eachindex(ets)
            par[i] = sxform(ctx, "SPIN", "J2000", ets[i])
        end
        @test par == serial
        # Regression: a second frame of the same name took the name of the first kernel,
        # so `unload` of that name left the first frame defined.
        add_frame!(et -> -spin(et), ctx, "SPIN", 1_400_001, 399, "J2000")
        @test kdata(ctx, ktotal(ctx))[1] == "frame SPIN (2)"
        @test pxform(ctx, "SPIN", "J2000", et) ≈ -spin(et)
        unload(ctx, "frame SPIN (2)")
        @test pxform(ctx, "SPIN", "J2000", et) ≈ spin(et)
        @test throws_kind(() -> add_frame!(spin, ctx, "S2", 1_400_009, 399, "J2000"; path = "frame SPIN"), :badarg)
        kclear(ctx)
        @test_throws SpiceError pxform(ctx, "SPIN", "J2000", et)
    end

    # A provider function that calls `exp`, `log` or `atan` works for the Taylor
    # epoch of `sxform`.
    @testset "elementary functions of Base on a Taylor epoch" begin
        ctx = SpiceContext()
        ang(t) = 1.0e-5 * t * exp(-1.0e-6 * t) + atan(1.0e-4 * t) + log(1 + 1.0e-6 * t)
        add_frame!(ctx, "ROT", 1_400_001, 399, "J2000") do t
            local c = cos(ang(t))
            local sn = sin(ang(t))
            [c -sn 0; sn c 0; 0 0 1]
        end
        et = 2000.0
        @test sxform(ctx, "ROT", "J2000", et)[5, 1] ≈
            ForwardDiff.derivative(t -> pxform(ctx, "ROT", "J2000", t)[2, 1], et) rtol = 1.0e-14

        # Every function against nested ForwardDiff to order 3; order 0 must be the plain
        # value bitwise. Recurrences round differently: 1e-14 is 40x the largest difference.
        u(t, x0) = x0 + 0.3 * sin(t) + 0.1 * t * t
        v(t) = 0.8 + 0.2 * cos(t)
        cases = [
            "exp" => (exp, 0.3), "expm1" => (expm1, 0.3), "exp2" => (exp2, 0.3),
            "exp10" => (exp10, 0.3), "log" => (log, 0.7), "log1p" => (log1p, 0.7),
            "log2" => (log2, 0.7), "log10" => (log10, 0.7), "x^1.5" => (x -> x^1.5, 0.7),
            "x^(1//3)" => (x -> x^(1 // 3), 0.7), "x^-2" => (x -> x^-2, 0.7),
            # A literal power below -2 has an order 0 equal to the plain power.
            "x^-3" => (x -> x^-3, 1.3), "x^-4" => (x -> x^-4, 1.3),
            "cbrt" => (cbrt, -0.7), "abs" => (abs, -0.7), "deg2rad" => (x -> sin(deg2rad(x)), 30.0), "float" => (x -> sin(float(x)), 0.3),
            "tan" => (tan, 0.3), "sinpi" => (sinpi, 0.3), "cospi" => (cospi, 0.3),
            "asin" => (asin, 0.3), "acos" => (acos, 0.3), "atan" => (atan, 0.3),
            "sinh" => (sinh, 0.3), "cosh" => (cosh, 0.3), "tanh" => (tanh, 0.3),
            "asinh" => (asinh, 0.3), "acosh" => (acosh, 1.5), "atanh" => (atanh, 0.3),
            "atan(y, x)" => (t -> atan(t, v(t)), nothing), "atan(y, 1.0)" => (t -> atan(t, 1.0), nothing),
            "hypot" => (t -> hypot(t, v(t)), nothing), "hypot(x, 0.5)" => (t -> hypot(t, 0.5), nothing),
            "hypot(x, y, 0.5)" => (t -> hypot(t, v(t), 0.5), nothing),
            "x^y" => (t -> t^v(t), nothing),
            "2.0^x" => (t -> 2.0^t, nothing),
            # Comparisons take the branch of the value.
            "clamp" => (x -> clamp(x, 0.0, 0.5), 0.3), "min" => (x -> min(x, 0.5), 0.3),
            "x <= 0.5 ?" => (x -> x <= 0.5 ? sin(x) : cos(x), 0.3),
        ]
        d(f, k, t) = k == 0 ? f(t) : ForwardDiff.derivative(s -> d(f, k - 1, s), t)
        t0 = 0.4
        fails = Failures()
        for (name, (f, x0)) in cases
            g = x0 === nothing ? (t -> f(u(t, 0.7))) : (t -> f(u(t, x0)))
            jet = Almanac.derivatives(g(Almanac.taylor_var(t0, Val(3))))
            ref = [d(g, k, t0) for k in 0:3]
            check!(fails, jet[1] == ref[1] && isapprox(collect(jet), ref; rtol = 1.0e-14), name, jet, ref)
        end
        @test isempty(fails)
    end

    @testset "frame errors" begin
        ctx = SpiceContext()
        kind = alm_kind
        id3(et) = [1.0 0 0; 0 1 0; 0 0 1]
        @test kind(() -> add_frame!(id3, ctx, "IAU_EARTH", 1_400_001, 399, "J2000")) === :badframe
        @test kind(() -> add_frame!(id3, ctx, "X", 1, 399, "J2000")) === :badframe
        @test kind(() -> add_frame!(id3, ctx, "X", 1_400_001, 399, 1_400_001)) === :badframe
        @test kind(() -> add_frame!(id3, ctx, "X", 1_400_001, 399, "NO_FRAME")) === :unknownframe
        @test kind(() -> add_frame!(id3, ctx, "X", 1_400_001, "NO BODY", "J2000")) === :idcodenotfound
        @test kind(() -> add_frame!(id3, ctx, " ", 1_400_001, 399, "J2000")) === :emptystring
        # An ID outside 32 bits is `:badarg`.
        @test kind(() -> add_frame!(id3, ctx, "X", 2^40, 399, "J2000")) === :badarg
        @test ktotal(ctx) == 0
        add_frame!(et -> [1.0 0; 0 1], ctx, "BAD", 1_400_001, 399, "J2000")
        @test kind(() -> pxform(ctx, "BAD", "J2000", 0.0)) === :badarraysize
    end

    # A provider holds no C pointers of its function (valid in one process only), so a
    # package that adds providers at its top level can be saved in a package image.
    @testset "providers saved in a package image" begin
        root = mktempdir()
        name = "AlmanacProviderImage"
        mkpath(joinpath(root, name, "src"))
        # Without a project file, the package loads Almanac from the environment of the
        # tests.
        write(
            joinpath(root, name, "src", "$name.jl"), """
            module $name
            using Almanac: SpiceContext, add_ephemeris!, add_frame!
            const CTX = SpiceContext()
            probe(et) = (7000.0 + et, 0.0, 0.0, 1.0, 7.5, 0.0)
            spin(et) = [cos(et) -sin(et) 0.0; sin(et) cos(et) 0.0; 0.0 0.0 1.0]
            add_ephemeris!(probe, CTX, -999, 399, "J2000", -1.0e6, 1.0e6)
            add_frame!(spin, CTX, "IMAGE_SPIN", 1_400_001, 399, "J2000")
            end
            """
        )
        pushfirst!(LOAD_PATH, root)
        pushfirst!(DEPOT_PATH, mktempdir())     # the image of the fixture goes there
        try
            m = Base.require(Main, Symbol(name))
            ctx = Base.invokelatest(getfield, m, :CTX)::SpiceContext
            ref = SpiceContext()
            add_ephemeris!(et -> (7000.0 + et, 0.0, 0.0, 1.0, 7.5, 0.0), ref, -999, 399, "J2000", -1.0e6, 1.0e6)
            add_frame!(et -> [cos(et) -sin(et) 0.0; sin(et) cos(et) 0.0; 0.0 0.0 1.0], ref, "IMAGE_SPIN", 1_400_001, 399, "J2000")
            state(c) = Base.invokelatest(() -> spkezr(c, -999, 10.0, "IMAGE_SPIN", "NONE", 399)[1])
            @test state(ctx) == state(ref)
        finally
            popfirst!(DEPOT_PATH)
            popfirst!(LOAD_PATH)
        end
    end
end
