# Group: ephemeris and rotation tables against CSPICE at random epochs. On the native grid
# (geometric, inertial, SPK type 2) the table is the kernel polynomial.

# Compile time: in the default run the test code is compiled without optimization
# (`@optlevel 0` until the end of the file).
FULL || @eval Base.Experimental.@optlevel 0
isdefined(@__MODULE__, Symbol("@apart")) || include("apart.jl")

import ForwardDiff
import Adapt
import JLArrays

struct ToFloat32 end
Adapt.adapt_storage(::ToFloat32, x::Array{Float64}) = Float32.(x)

table_unchecked(tab, et) = @inbounds table_position(tab, et)
table_alloc(tab, et) = @allocated table_state(tab, et)

group("ephemeris table", Kernels.FULL_SET_FILES...) do
    rng = MersenneTwister(SEED + 41)
    set = Kernels.full_set()
    oracle_load(set)
    ctx = alm_context(set)
    t0, t1 = 7.0e8 + 1234.5, 7.0e8 + 200 * 86400.0
    rel(a, b) = norm(a - b) / norm(b)

    @apart @testset "native grid" begin
        # The Sun has records of 16 days in de440s.bsp; the Earth and the Moon, 4 days.
        for (targ, obs, ref, days) in [
                (301, 399, "J2000", 4), (399, 10, "ECLIPJ2000", 4),
                (4, 399, "J2000", 4), (10, 0, "J2000", 16), (399, 301, "ECLIPJ2000", 4),
            ]
            tab = ephemeris_table(ctx, targ, t0, t1, ref, "NONE", obs)
            lo, hi = table_span(tab)
            @test lo <= t0 && t1 <= hi
            @test tab.dt == days * 86400.0 && 8 <= tab.ncoef <= 13 && length(tab.coef) == 3 * tab.ncoef * tab.nint
            @test (tab.target, tab.observer) == (targ, obs)
            ep = ev = 0.0
            for et in random_epochs(rng, 2000, lo, hi)
                ref_state, _ = SPICE.spkezr(string(targ), et, ref, "NONE", string(obs))
                x = table_state(tab, et)
                ep = max(ep, rel(x[1:3], ref_state[1:3]))
                ev = max(ev, rel(x[4:6], ref_state[4:6]))
            end
            measured(
                @sprintf(
                    "  table native %3d rel %3d %-10s nint=%d  position %.2e  velocity %.2e (relative)  maxerr %.2e km",
                    targ, obs, ref, tab.nint, ep, ev, tab.maxerr
                )
            )
            @test ep <= 5.0e-15 && ev <= 1.0e-11
            @test tab.maxerr <= 5.0e-15 * norm(table_position(tab, lo))
        end
        # Names and the default context give the same table.
        a = ephemeris_table(ctx, "MOON", t0, t1, "J2000", "NONE", "EARTH")
        @test a.coef == ephemeris_table(ctx, 301, t0, t1, "J2000", Aberration("NONE"), 399).coef
        # Regression: an epoch with derivatives gave a raw MethodError.
        @test throws_kind(() -> ephemeris_table(ctx, 301, ForwardDiff.Dual(t0, 1.0), t1, "J2000", "NONE", 399), :badarg)

        # Files of one record of type 2 for body -1000 relative to 399; `x` holds the
        # Chebyshev coefficients of the x component.
        dir = mktempdir()
        function one_body_spk(name, first, last, intlen, x)
            p = joinpath(dir, name)
            h = spkopn(p, name, 0)
            cdata = zeros(3 * length(x), round(Int, (last - first) / intlen))
            cdata[1:length(x), :] .= x
            spkw02(h, -1000, 399, "J2000", first, last, name, intlen, cdata, first)
            spkcls(h)
            return p
        end
        pos(c, et) = spkpos(c, -1000, et, "J2000", "NONE", 399)[1]
        # A higher-priority segment over part of an interval is found, not only
        # one at the middle of the interval (the second file differs by 2000 km at 32).
        c2 = SpiceContext()
        furnsh(c2, one_body_spk("long.bsp", 0.0, 128.0, 128.0, [7000.0, 10.0, 0.0]))
        furnsh(c2, one_body_spk("short.bsp", 16.0, 48.0, 32.0, [7995.0, 2.5, -1000.0]))
        tab = ephemeris_table(c2, -1000, 0.0, 128.0, "J2000", "NONE", 399)
        @test rel(table_position(tab, 32.0), pos(c2, 32.0)) <= 1.0e-12
        # A segment of degree 0 gives at least the two coefficients of a fit.
        c0 = SpiceContext()
        furnsh(c0, one_body_spk("degree0.bsp", 0.0, 200.0, 100.0, [7000.0]))
        tab = ephemeris_table(c0, -1000, 0.0, 200.0, "J2000", "NONE", 399)
        @test rel(table_position(tab, 150.0), pos(c0, 150.0)) <= 5.0e-15
        # Regression: an INTLEN word far below the record length gives an interpolated table.
        bytes = read(one_body_spk("intlen.bsp", 0.0, 100.0, 100.0, [7000.0, 1.0]))
        at = findlast(i -> bytes[i:(i + 31)] == reinterpret(UInt8, [0.0, 100.0, 8.0, 1.0]), 1:(length(bytes) - 31))
        bytes[(at + 8):(at + 15)] .= reinterpret(UInt8, [1.0e-9])
        write(joinpath(dir, "intlen.bsp"), bytes)
        ci = SpiceContext()
        furnsh(ci, joinpath(dir, "intlen.bsp"))
        tab = ephemeris_table(ci, -1000, 10.0, 20.0, "J2000", "NONE", 399)
        @test table_span(tab) == (10.0, 20.0)
        # Regression: an epoch one ulp before or after a record boundary of the Moon.
        moon = first(s for s in KernelSet(ctx).spk[301] if s.center == 3 && s.t0 < -2.2e9 < s.t1)
        edge = moon.init + 7485 * moon.intlen
        for (a, b) in ((prevfloat(edge), edge + 86400.0), (edge - 86400.0, nextfloat(edge)))
            lo, hi = table_span(ephemeris_table(ctx, 301, a, b, "J2000", "NONE", 399))
            @test lo <= a && b <= hi
        end
    end

    @apart @testset "interpolation" begin
        tab = ephemeris_table(ctx, 399, t0, t1, "MOON_PA", "NONE", 301; tol = 1.0e-6)
        @test table_span(tab) == (t0, t0 + tab.nint * tab.dt) && table_span(tab)[2] ≈ t1
        @test tab.maxerr <= 1.0e-6 && tab.ncoef == 16
        e = maximum(
            et -> norm(table_position(tab, et) - SPICE.spkpos("399", et, "MOON_PA", "NONE", "301")[1]),
            random_epochs(rng, 2000, t0, t1)
        )
        measured(@sprintf("  table MOON_PA tol=1e-6: nint=%d maxerr %.2e km, against CSPICE %.2e km", tab.nint, tab.maxerr, e))
        @test e <= 3.0e-6
        # Without a tolerance the function stops at the noise of the source.
        for (targ, obs, ref, ab, limit) in [
                (301, 399, "J2000", "LT+S", 1.0e-4), (4, 399, "J2000", "CN", 1.0e-3),
                (10, 399, "IAU_EARTH", "NONE", 2.0e-2), (301, 399, "IAU_EARTH", "XLT", 1.0e-4),
            ]
            tab = ephemeris_table(ctx, targ, t0, t1, ref, ab, obs)
            e = maximum(
                et -> norm(table_position(tab, et) - SPICE.spkpos(string(targ), et, ref, ab, string(obs))[1]),
                random_epochs(rng, 2000, t0, t1)
            )
            measured(
                @sprintf(
                    "  table %3d rel %3d %-9s %-4s nint=%d maxerr %.2e km, against CSPICE %.2e km",
                    targ, obs, ref, ab, tab.nint, tab.maxerr, e
                )
            )
            @test tab.maxerr <= limit && e <= 3 * limit
        end
        tab2 = ephemeris_table(ctx, 301, t0, t1, "IAU_EARTH", "NONE", 399; tol = 1.0e-3, ncoef = 8)
        @test tab2.ncoef == 8 && tab2.maxerr <= 1.0e-3
        # Regression: a jump of 1 km to a segment after the last node was not measured,
        # and the table was accepted with an error of 0 km.
        c2 = SpiceContext()
        add_ephemeris!(t -> [7000.0, 0, 0, 0, 0, 0], c2, -1000, 399, "J2000", 0.0, 2000.0)
        add_ephemeris!(t -> [7001.0, 0, 0, 0, 0, 0], c2, -1000, 399, "J2000", 1999.9, 2000.0)
        @test throws_kind(
            () -> ephemeris_table(c2, -1000, 0.0, 2000.0, "J2000", "NONE", 399; tol = 0.1, ncoef = 5, maxintervals = 64),
            :noconvergence
        )
        # The same for a jump of a CK frame, in both kinds of table.
        lmpool(
            c2, [
                "FRAME_SC_BUS = -77000", "FRAME_-77000_NAME = 'SC_BUS'", "FRAME_-77000_CLASS = 3",
                "FRAME_-77000_CLASS_ID = -77000", "FRAME_-77000_CENTER = -77", "CK_-77000_SCLK = -77",
                "SCLK_DATA_TYPE_77 = 1", "SCLK01_TIME_SYSTEM_77 = 1", "SCLK01_N_FIELDS_77 = 1",
                "SCLK01_MODULI_77 = 1000000000", "SCLK01_OFFSETS_77 = 0", "SCLK01_OUTPUT_DELIM_77 = 1",
                "SCLK_PARTITION_START_77 = 0.0", "SCLK_PARTITION_END_77 = 1.0E9",
                "SCLK01_COEFFICIENTS_77 = ( 0.0 0.0 1.0 )",
            ]
        )
        q(a) = [cos(a / 2), 0.0, 0.0, sin(a / 2)]
        hm = ckops()
        ckw03(hm, 0.0, 2000.0, -77000, "J2000", "LONG", [0.0, 2000.0], [q(0.0), q(0.2)], [zeros(3), zeros(3)], [0.0])
        ckw03(hm, 1999.9, 2000.0, -77000, "J2000", "SHORT", [1999.9, 2000.0], [q(0.7), q(0.7)], [zeros(3), zeros(3)], [1999.9])
        furnsh(c2, hm; name = "bus pointing")
        kw = (tol = 1.0e-6, ncoef = 5, maxintervals = 64)
        @test throws_kind(() -> rotation_table(c2, "SC_BUS", "J2000", 0.0, 2000.0; kw...), :noconvergence)
        add_ephemeris!(t -> [7000.0, 0, 0, 0, 0, 0], c2, -1001, 399, "J2000", 0.0, 2000.0)
        @test throws_kind(() -> ephemeris_table(c2, -1001, 0.0, 2000.0, "SC_BUS", "NONE", 399; kw...), :noconvergence)
    end

    @apart @testset "errors" begin
        @test throws_kind(() -> ephemeris_table(ctx, 301, t0, t1, "J2000", "LT+S", 399; tol = 1.0e-9, maxintervals = 64), :noconvergence)
        @test throws_kind(() -> ephemeris_table(ctx, 301, t1, t0, "J2000", "NONE", 399), :badarg)
        @test throws_kind(() -> ephemeris_table(ctx, 301, t0, t0, "J2000", "NONE", 399), :badarg)
        @test throws_kind(() -> ephemeris_table(ctx, 301, t0, Inf, "J2000", "NONE", 399), :badarg)
        # Regression: a span with fewer distinct epochs than nodes, a span that overflows, and
        # refinement down to intervals whose nodes coincide.
        @test throws_kind(() -> ephemeris_table(ctx, 301, t0, nextfloat(t0, 4), "J2000", "LT", 399), :badarg)
        @test throws_kind(() -> ephemeris_table(ctx, 301, -floatmax(), floatmax(), "J2000", "LT", 399), :badarg)
        @test throws_kind(() -> ephemeris_table(ctx, 301, t0, t0 + 1.0e-3, "J2000", "LT", 399; tol = 1.0e-300), :noconvergence)
        @test throws_kind(() -> ephemeris_table(ctx, 301, t0, t1, "J2000", "NONE", 399; ncoef = 1), :badarg)
        @test throws_kind(() -> ephemeris_table(ctx, 301, t0, t1, "J2000", "NONE", 399; tol = 0.0), :badarg)
        @test throws_kind(() -> ephemeris_table(ctx, 301, t0, t1, "J2000", "NONE", 399; maxintervals = 0), :badarg)
        @test throws_kind(() -> ephemeris_table(ctx, 301, t0, t1, "J2000", "BAD", 399), :invalidoption)
        @test_throws SpiceError ephemeris_table(ctx, 301, t0, 1.0e11, "J2000", "NONE", 399)
        @test_throws SpiceError ephemeris_table(ctx, 499, t0, t1, "J2000", "NONE", 399)
        @test throws_kind(() -> Almanac.EphemerisTable(zeros(5), 0.0, 1.0, 1, 2, 1, 2, 1, 0.0), :badarg)
        @test throws_kind(() -> Almanac.EphemerisTable(zeros(6), 0.0, 1.0, 1, 2, 2^40, 2, 1, 0.0), :badarg)
        # Regression: a size product that wraps, an infinite step and a NaN start.
        @test throws_kind(() -> Almanac.EphemerisTable(collect(1.0:12.0), 0.0, 1.0, 1 + 2^62, 4, 1, 2, 1, 0.0), :badarg)
        @test throws_kind(() -> Almanac.RotationTable(collect(1.0:36.0), 0.0, 1.0, 1 + 2^62, 4, 1, 2, 0.0), :badarg)
        @test throws_kind(() -> Almanac.EphemerisTable(zeros(6), 0.0, Inf, 1, 2, 1, 2, 1, 0.0), :badarg)
        @test throws_kind(() -> Almanac.EphemerisTable(zeros(6), NaN, 1.0, 1, 2, 1, 2, 1, 0.0), :badarg)
        # Regression: indices from 0, a negative order and an order that is not an integer.
        @test_throws ArgumentError Almanac.EphemerisTable(ZeroBased(zeros(6)), 0.0, 1.0, 1, 2, 1, 2, 1, 0.0)
        @test_throws ArgumentError Almanac.RotationTable(ZeroBased(zeros(18)), 0.0, 1.0, 1, 2, 1, 2, 0.0)
        tab = ephemeris_table(ctx, 301, t0, t1, "J2000", "NONE", 399)
        @test throws_kind(() -> table_jet(tab, t0, Val(-1)), :badarg)
        @test throws_kind(() -> table_jet(tab, t0, Val(1.5)), :badarg)
        rtab = Almanac.RotationTable(collect(1.0:18.0), 0.0, 1.0, 1, 2, 1, 2, 0.0)
        @test throws_kind(() -> table_rotation_jet(rtab, 0.5, Val(-1)), :badarg)
        lo, hi = table_span(tab)
        @test throws_kind(() -> table_position(tab, lo - 1.0), :spkinsuffdata)
        @test throws_kind(() -> table_state(tab, hi + 1.0), :spkinsuffdata)
        @test throws_kind(() -> table_jet(tab, NaN, Val(2)), :spkinsuffdata)
        @test table_position(tab, lo) isa SVector{3, Float64} && table_position(tab, hi) isa SVector{3, Float64}
        if Base.JLOptions().check_bounds != 1
            # Extrapolation, by contract
            @test all(isfinite, table_unchecked(tab, hi + 1.0))
        end
        @test occursin("EphemerisTable{Float64}", sprint(show, tab))
        # With t0 < 0 < t1 the interpolation path has dt = (t1 - t0) / nint, and
        # t0 + nint * dt rounds below t1 (here by 6e-8 s); a query at t1 does not throw.
        a, b = -693100438.6067185, 99924979.28518063
        @assert a + 32 * ((b - a) / 32) < b
        edge = Almanac.EphemerisTable(collect(1.0:(3 * 2 * 32)), a, (b - a) / 32, 32, 2, 301, 399, 1, 0.0)
        @test table_span(edge) == (a, b)
        @test table_position(edge, b) isa SVector{3, Float64}
        @test throws_kind(() -> table_position(edge, nextfloat(b)), :spkinsuffdata)
        redge = Almanac.RotationTable(collect(1.0:(9 * 2 * 32)), a, (b - a) / 32, 32, 2, 1, 10013, 0.0)
        @test table_span(redge) == (a, b)
        @test table_rotation(redge, b) isa SMatrix{3, 3, Float64}
        @test throws_kind(() -> table_rotation(redge, nextfloat(b)), :spkinsuffdata)
        # Regression: a table that ends near 0 from a large |t0| took up to 1e18 ulp steps.
        for (a, len) in (
                (-86400.0, 86400.0), (-1.0e9, 1.0e9 + 1.0e-3), (-1.0e-3, 1.0e-3), (-5.0e-324, 5.0e-324),
                (-1.0e300, 1.0e300), (0.0, 1.0e-300), (-10.0, 20.0), (1.0e20, 1.0),
                # Regression: across 0 from 1e9 on, the bisection overflowed and gave (t0, t0).
                (-1.2150524458859851e9, 3.497807094313191e9), (-3.0e9, 2.0e9), (-3.0e15, 5.0e15),
                (-3.0e15, 2.0e15), (-1.0e300, 1.7e300), (-1.7e300, 1.0e300),
            )
            hi = table_span(Almanac.EphemerisTable(zeros(6), a, len, 1, 2, 301, 399, 1, 0.0))[2]
            @test hi - a <= len < nextfloat(hi) - a
        end
        span = Almanac.EphemerisTable(zeros(24), -1.2150524458859851e9, 3.497807094313191e9 / 4, 4, 2, 3, 0, 1, 0.0)
        @test table_span(span)[2] == Almanac._tab_last(span.t0, 4 * span.dt) > 2.28e9
        @test table_span(ephemeris_table(ctx, 301, -86400.0, 0.0, "J2000", "NONE", 399))[2] >= 0.0
        @test 0.0 <= table_span(rotation_table(ctx, "J2000", "IAU_EARTH", -86400.0, 0.0))[2] < 1.0e-9
    end

    @apart @testset "derivatives, allocation, types" begin
        tab = ephemeris_table(ctx, 301, t0, t1, "J2000", "NONE", 399)
        et = t0 + 4.56e6
        jet = table_jet(tab, et, Val(3))
        @test jet[1] == table_position(tab, et) && vcat(jet[1], jet[2]) == table_state(tab, et)
        ref_jet = spkder(ctx, 301, et, "J2000", 399, Val(3))
        @test all(k -> rel(jet[k], ref_jet[k]) <= (1.0e-14, 1.0e-11, 1.0e-9, 1.0e-7)[k], 1:4)
        d1 = ForwardDiff.derivative(t -> table_position(tab, t), et)
        d2 = ForwardDiff.derivative(s -> ForwardDiff.derivative(t -> table_position(tab, t), s), et)
        @test rel(d1, jet[2]) <= 1.0e-13 && rel(d2, jet[3]) <= 1.0e-11
        @test (@inferred table_state(tab, et)) isa SVector{6, Float64}
        table_alloc(tab, et)
        @test table_alloc(tab, et) == 0

        single = Almanac.EphemerisTable{Float32}(tab)
        @test single.coef isa Vector{Float32} && table_span(single) == table_span(tab)
        @test table_position(single, et) isa SVector{3, Float32}
        @test rel(table_position(single, et), jet[1]) <= 1.0e-5

        moved = Adapt.adapt(ToFloat32(), tab)
        @test moved.coef isa Vector{Float32} && moved.coef == single.coef
        @test (moved.t0, moved.dt, moved.nint, moved.ncoef, moved.maxerr) ==
            (tab.t0, tab.dt, tab.nint, tab.ncoef, tab.maxerr)
        small = Almanac.EphemerisTable(SVector{6, Float64}(1, 2, 3, 4, 5, 6), 0.0, 2.0, 1, 2, 1, 2, 1, 0.0)
        @test isbits(small) && table_position(small, 1.5) == SVector(2.0, 5.0, 8.0)
    end

    @apart @testset "array of epochs" begin
        tab = ephemeris_table(ctx, 301, t0, t1, "J2000", "NONE", 399)
        rtab = Almanac.RotationTable(collect(1.0:(9 * 4 * 8)), 0.0, 1.0, 8, 4, 1, 2, 0.0)
        lo, hi = table_span(tab)
        ets = collect(range(lo, hi; length = 33))
        rets = collect(range(0.0, 8.0; length = 33))
        @test table_jet(tab, ets, Val(2)) == [table_jet(tab, et, Val(2)) for et in ets] &&
            table_rotation(rtab, rets) == [table_rotation(rtab, et) for et in rets]
        @test throws_kind(() -> table_state(tab, [lo, hi + 1.0]), :spkinsuffdata) &&
            throws_kind(() -> table_rotation(rtab, [-1.0, 0.0]), :spkinsuffdata)
        # A device array in, a device array out, as a CuArray on a GPU
        gpu = table_state(Adapt.adapt(JLArrays.JLArray, tab), JLArrays.JLArray(ets))
        @test gpu isa JLArrays.JLArray{SVector{6, Float64}, 1} && Array(gpu) == table_state(tab, ets)
    end

    @apart @testset "export as an SPK segment" begin
        dir = mktempdir()
        tab = ephemeris_table(ctx, 301, t0, t1, "ECLIPJ2000", "NONE", 399)
        lo, hi = table_span(tab)
        p = joinpath(dir, "table.bsp")
        h = spkopn(p, "TABLE", 0)
        table_to_spk(ctx, h, tab, "moon from the table")
        fit = ephemeris_table(ctx, 399, t0, t1, "MOON_PA", "NONE", 301; tol = 1.0e-6)
        @test throws_kind(() -> table_to_spk(ctx, h, fit, "x"; first = t0 - 10.0), :coveragegap)
        # Table_to_spk refuses a frame ID that no context knows; spkw02_c
        # signals SPICE(INVALIDREFFRAME) for a frame that it cannot resolve.
        unknown = Almanac.EphemerisTable(
            fit.coef, fit.t0, fit.dt, fit.nint, fit.ncoef,
            fit.target, fit.observer, -999, fit.maxerr
        )
        hc = SPICE.spkopn(joinpath(dir, "table_c.bsp"), "TABLE", 0)
        ccall(
            (:spkw02_c, SPICE.libcspice), Cvoid, (
                Cint, Cint, Cint, Cstring, Cdouble, Cdouble,
                Cstring, Cdouble, Cint, Cint, Ptr{Cdouble}, Cdouble,
            ), hc, -9, 399, "NO_SUCH_FRAME",
            0.0, 2.0, "x", 2.0, 1, 1, collect(1.0:6.0), 0.0
        )
        @test cspice_kind() === :invalidrefframe
        SPICE.dafcls(hc)
        @test throws_kind(() -> table_to_spk(ctx, h, unknown, "x"), :invalidrefframe)
        # The frame of `fit`, MOON_PA, is defined by a frame kernel of `ctx` only.
        @test throws_kind(() -> table_to_spk(SpiceContext(), h, fit, "x"), :invalidrefframe)
        spkcls(h)
        # A second file: the Earth from the Moon in the same file would close a loop of
        # bodies.
        p2 = joinpath(dir, "table2.bsp")
        h2 = spkopn(p2, "TABLE", 0)
        table_to_spk(ctx, h2, Almanac.EphemerisTable{Float32}(fit), "earth, single precision")
        spkcls(h2)
        own = alm_context([p])
        SPICE.kclear(); SPICE.furnsh(Kernels.LSK); SPICE.furnsh(p)
        ep = ev = ec = 0.0
        for et in random_epochs(rng, 500, lo, hi)
            x = table_state(tab, et)
            y = spkezr(own, 301, et, "ECLIPJ2000", "NONE", 399)[1]
            c = SPICE.spkezr("301", et, "ECLIPJ2000", "NONE", "399")[1]
            ep = max(ep, rel(y[1:3], x[1:3])); ev = max(ev, rel(y[4:6], x[4:6])); ec = max(ec, rel(c, y))
        end
        measured(@sprintf("  table as SPK type 2: position %.1e, velocity %.1e against the table; %.1e against CSPICE on the file", ep, ev, ec))
        @test ep <= 5.0e-15 && ev <= 1.0e-11 && ec <= 1.0e-13
        # The segment keeps the bodies, the frame and the span of the table.
        seg = only(KernelSet(own).spk[Int32(301)])
        @test (seg.center, seg.dtype, seg.t0, seg.t1) == (399, 2, lo, hi)
        own2 = alm_context([p2])
        seg2 = only(KernelSet(own2).spk[Int32(399)])
        @test (seg2.center, seg2.frame, seg2.dtype) == (301, fit.frame, 2)
        d = KernelSet(own2).daf[seg2.file]
        @test d[seg2.baddr:(seg2.baddr + 3 * fit.ncoef + 1)][3:end] == Float64.(Float32.(fit.coef[1:(3 * fit.ncoef)]))
        oracle_load(set)
    end

    @apart @testset "rotation table" begin
        oracle_load(set)
        days = FULL ? 30 : 6
        r0, r1 = t0, t0 + days * 86400.0
        frob(a, b) = norm(a - b)
        for (from, to, limit) in [
                ("J2000", "IAU_EARTH", 1.0e-9), ("IAU_MOON", "J2000", 1.0e-10),
                ("MOON_PA", "IAU_EARTH", 1.0e-9), ("ECLIPJ2000", "J2000", 1.0e-14),
            ]
            tab = rotation_table(ctx, from, to, r0, r1)
            @test table_span(tab)[1] == r0 && table_span(tab)[2] ≈ r1
            @test length(tab.coef) == 9 * tab.ncoef * tab.nint && tab.maxerr <= limit
            e = eo = 0.0
            for et in random_epochs(rng, 500, r0, r1)
                m = table_rotation(tab, et)
                e = max(e, frob(m, SPICE.pxform(from, to, et)))
                eo = max(eo, frob(m * m', I))
            end
            measured(
                @sprintf(
                    "  rotation table %-10s to %-9s nint=%d maxerr %.1e, against CSPICE %.1e, orthogonality %.1e",
                    from, to, tab.nint, tab.maxerr, e, eo
                )
            )
            @test e <= 3 * limit && eo <= 6 * limit
        end
        tab = rotation_table(ctx, "J2000", "IAU_EARTH", r0, r1; tol = 1.0e-8)
        @test tab.maxerr <= 1.0e-8
        et = r0 + 0.37 * (r1 - r0)
        jet = table_rotation_jet(tab, et, Val(2))
        refj = pxder(ctx, "J2000", "IAU_EARTH", et, Val(2))
        @test jet[1] == table_rotation(tab, et)
        @test frob(jet[2], refj[2]) <= 1.0e-9 && frob(jet[3], refj[3]) <= 1.0e-11
        d1 = ForwardDiff.derivative(t -> table_rotation(tab, t), et)
        @test frob(d1, jet[2]) <= 1.0e-18
        @test (@inferred table_rotation(tab, et)) isa SMatrix{3, 3, Float64, 9}
        rot_alloc(tb, t) = @allocated table_rotation_jet(tb, t, Val(1))
        rot_alloc(tab, et)
        @test rot_alloc(tab, et) == 0
        single = Almanac.RotationTable{Float32}(tab)
        @test table_rotation(single, et) isa SMatrix{3, 3, Float32, 9}
        @test frob(table_rotation(single, et), jet[1]) <= 1.0e-5
        moved = Adapt.adapt(ToFloat32(), tab)
        @test moved.coef == single.coef && (moved.from, moved.to, moved.nint) == (tab.from, tab.to, tab.nint)
        @test occursin("RotationTable{Float64}", sprint(show, tab))
        @test rotation_table(ctx, 1, "IAU_EARTH", r0, r1; tol = 1.0e-8).coef == tab.coef
        @test throws_kind(() -> table_rotation(tab, r1 + 1.0), :spkinsuffdata)
        @test throws_kind(() -> rotation_table(ctx, "J2000", "IAU_EARTH", r1, r0), :badarg)
        @test throws_kind(() -> rotation_table(ctx, "J2000", "IAU_EARTH", r0, r1; ncoef = 1), :badarg)
        @test throws_kind(() -> rotation_table(ctx, "J2000", "IAU_EARTH", r0, r1; tol = -1.0), :badarg)
        @test throws_kind(() -> rotation_table(ctx, "J2000", "IAU_EARTH", r0, r1; maxintervals = 0), :badarg)
        @test throws_kind(() -> rotation_table(ctx, "J2000", "IAU_EARTH", r0, r1; tol = 1.0e-15, maxintervals = 8), :noconvergence)
        @test throws_kind(() -> Almanac.RotationTable(zeros(5), 0.0, 1.0, 1, 2, 1, 2, 0.0), :badarg)
        @test throws_kind(() -> Almanac.RotationTable(zeros(18), 0.0, 1.0, 1, 2, 1, -2^40, 0.0), :badarg)
        @test_throws SpiceError rotation_table(ctx, "J2000", "NO_SUCH_FRAME", r0, r1)
    end
end

FULL || @eval Base.Experimental.@optlevel -1    # the level of the session again
