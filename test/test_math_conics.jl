# Group: two-body calls (Stumpff functions, propagation, conic elements) against CSPICE.

# Compile time: in the default run the test code is compiled without optimization
# (`@optlevel 0` until the end of the file).
FULL || @eval Base.Experimental.@optlevel 0
isdefined(@__MODULE__, Symbol("@apart")) || include("apart.jl")

import ForwardDiff
isdefined(@__MODULE__, :CS) || include("mathoracle.jl")

# The limit of `prop2b` against CSPICE.
const PROP2B_LIMIT = 1.0e-13

"""
    prop2b_scale(mu, s, dt) -> Float64

Scale of the limit of `prop2b` for one case where `ORACLE_LIBM_ACCURATE` is false, from the
conditioning of the case: the largest relative change of the result when one input moves
by one unit in the last place. The case may differ from CSPICE by 16 times that change
or by `PROP2B_LIMIT * ORACLE_LIBM_FACTOR`, whichever is larger.

The errors of the C library of CSPICE on Windows (see `ORACLE_LIBM_ACCURATE`) enter through
`sin`, `cos`, `sinh` and `cosh` in the Stumpff functions. A copy of `prop2b` that adds
errors of that size, with random signs, changed the results of the 202 cases of the
default seed by at most 2.7e-8 (`dt = -2.8e19` s on an ellipse, where Windows CI measured
2.2e-8 against CSPICE), and by at most 11.6 times the change from one unit in the last
place of an input. One unit of that `dt` is 4096 s, so the result is fixed only to a
relative 3e-2.
"""
function prop2b_scale(mu, s, dt)
    ORACLE_LIBM_ACCURATE && return 1.0
    y = outcome(() -> prop2b(mu, s, dt))
    y isa Symbol && return 1.0
    change = 0.0
    # invariant: `change` covers the inputs before i
    for i in 1:7, step in (nextfloat, prevfloat)
        s2 = i <= 6 ? setindex(SVector{6, Float64}(s), step(s[i]), i) : s
        dt2 = i == 7 ? step(dt) : dt
        z = outcome(() -> prop2b(mu, s2, dt2))
        z isa Symbol || (change = max(change, reldiff(z, y)))
    end
    return max(1.0, 16 * change / (PROP2B_LIMIT * ORACLE_LIBM_FACTOR))
end

group("16. math: conics") do
    rng = MersenneTwister(SEED + 16)
    n = nsample(100, 400)
    t = Tally()
    r3() = SVector(randn(rng), randn(rng), randn(rng))
    rmu() = rand(rng, (398600.4418, 1.32712440018e11, 4902.800066, 1.0, 1.0e-3, 3.986e5))
    "Conic elements; with some probability on a boundary of an element range."
    function relts()
        mu = rmu()
        rp = 10.0^(10 * rand(rng) - 2)
        u = rand(rng)
        ecc = u < 0.1 ? 0.0 : u < 0.55 ? rand(rng) : u < 0.65 ? 1.0 : u < 0.7 ? 1.0 - 1.0e-9 * rand(rng) :
            u < 0.75 ? 1.0 + 1.0e-9 * rand(rng) : u < 0.95 ? 1.0 + 3 * rand(rng) : 10.0^(2 * rand(rng))
        v = rand(rng)
        inc = v < 0.1 ? 0.0 : v < 0.15 ? Float64(pi) : v < 0.2 ? pi / 2 : pi * rand(rng)
        lnode, argp = 2pi * rand(rng), 2pi * rand(rng)
        rand(rng) < 0.1 && (argp = 0.0)
        rand(rng) < 0.1 && (lnode = 0.0)
        m0 = rand(rng) < 0.1 ? 0.0 : ecc < 1.0 ? 2pi * rand(rng) : 4 * randn(rng)
        t0 = 1.0e8 * randn(rng)
        w = rand(rng)
        w < 0.02 && (ecc = -ecc - 0.1)
        0.02 <= w < 0.04 && (rp = -rp)
        0.04 <= w < 0.06 && (mu = rand(rng, (0.0, -mu)))
        return SVector(rp, ecc, inc, lnode, argp, m0, t0, mu)
    end
    "Time scale of an orbit: the period of the circular orbit at the perifocal distance."
    scale_of(el) = 2pi * sqrt(abs(el[1])^3 / max(abs(el[8]), 1.0e-300))
    "State about `mu`: speed from 0.1 to 3 times the circular one; some are degenerate."
    function rst(mu)
        r = 10.0^(10 * rand(rng) - 2)
        pos = r * normalize(r3())
        vc = sqrt(abs(mu) / r)
        u = rand(rng)
        vel = u < 0.1 ? vc * normalize(vcrss(pos, r3())) :                 # circular
            # Parabolic at periapsis
            u < 0.15 ? sqrt(2.0) * vc * normalize(vcrss(pos, r3())) :
            vc * (0.1 + 2.9 * rand(rng)) * normalize(r3())
        w = rand(rng)
        w < 0.08 && (pos = SVector(pos[1], pos[2], 0.0); vel = SVector(vel[1], vel[2], 0.0))
        0.08 <= w < 0.11 && (pos = SVector(pos[1], 0.0, 0.0); vel = SVector(0.0, -abs(vel[2]) - vc, 0.0))
        0.11 <= w < 0.13 && (vel = 0.3 * vc * normalize(pos))
        0.13 <= w < 0.15 && (vel = SVector(0.0, 0.0, 0.0))
        0.15 <= w < 0.17 && (pos = SVector(0.0, 0.0, 0.0))
        return vcat(pos, vel)
    end

    @apart @testset "Stumpff functions" begin
        for _ in 1:n
            u = rand(rng)
            x = u < 0.3 ? 2.2 * rand(rng) - 1.1 : u < 0.4 ? rand(rng, (0.0, 1.0, -1.0, 1.0 + eps(), -1.0 - eps())) :
                u < 0.9 ? rmag(rng)^0.5 * randn(rng) : -4.0e5 - 2.0e5 * rand(rng)
            versus!(t, :stmp03, () -> stmp03(x), () -> CS.stmp03_(x)[2:end])
        end
        for x in (-30.0, -1.0, -0.3, 0.0, 0.4, 1.0, 55.0)
            c0, c1, c2, c3 = stmp03(x)
            @test c0 ≈ 1 - x * c2 rtol = 1.0e-14
            @test c1 ≈ 1 - x * c3 rtol = 1.0e-14
        end
        @test stmp03(0.0) == (1.0, 1.0, 0.5, 1 / 6)
        @test throws_kind(() -> stmp03(-1.0e6), :valueoutofrange)
        d = ForwardDiff.derivative(x -> SVector(stmp03(x)), 0.3)
        h = 1.0e-6
        @test d ≈ (SVector(stmp03(0.3 + h)) - SVector(stmp03(0.3 - h))) / 2h rtol = 1.0e-8
    end

    @apart @testset "propagation of a state" begin
        fails = Failures()
        for _ in 1:2n
            mu = rmu()
            rand(rng) < 0.03 && (mu = rand(rng, (0.0, -1.0)))
            s = rst(mu)
            period = 2pi * sqrt(max(vnorm(s[SVector(1, 2, 3)]), 1.0e-3)^3 / max(abs(mu), 1.0e-300))
            u = rand(rng)
            dt = u < 0.05 ? 0.0 : u < 0.6 ? period * 2 * randn(rng) : u < 0.9 ? period * 1.0e-3 * randn(rng) :
                u < 0.97 ? period * 300 * randn(rng) : rmag(rng)^2 * randn(rng)
            d = versus!(
                t, :prop2b, () -> prop2b(mu, s, dt), () -> CS.prop2b(mu, s, dt);
                scale = prop2b_scale(mu, s, dt)
            )
            if isfinite(d) && !(outcome(() -> prop2b(mu, s, dt)) isa Symbol)
                # energy and angular momentum do not change
                q = prop2b(mu, s, dt)
                p0, v0 = s[SVector(1, 2, 3)], s[SVector(4, 5, 6)]
                p1, v1 = q[SVector(1, 2, 3)], q[SVector(4, 5, 6)]
                h0 = vcrss(p0, v0)
                if abs(dt) < 10 * period && vnorm(h0) > 1.0e-3 * vnorm(p0) * vnorm(v0)
                    within!(fails, vdist(vcrss(p1, v1), h0), 1.0e-8 * vnorm(h0), "prop2b angular momentum", mu, s, dt)
                    e0 = (v0 ⋅ v0) / 2 - mu / vnorm(p0)
                    within!(fails, abs((v1 ⋅ v1) / 2 - mu / vnorm(p1) - e0), 1.0e-8 * ((v0 ⋅ v0) / 2 + mu / vnorm(p0)), "prop2b energy", mu, s, dt)
                end
            end
        end
        @test isempty(fails)
        # Fixed cases of the bracket search: for this circular orbit the first Kepler value
        # is on the wrong side by rounding, so the bound is doubled (forward and backward);
        # a random state reaches these loops about once in a hundred.
        sc = SVector(1.0e5, 0.0, 0.0, 0.0, sqrt(1.0e-5), 0.0)
        for dt in (7.0, -7.0)
            versus!(t, :prop2b, () -> prop2b(1.0, sc, dt), () -> CS.prop2b(1.0, sc, dt))
        end
        mu = 398600.4418
        s = SVector(7000.0, 100.0, -300.0, 0.3, 7.2, 1.9)
        @test prop2b(mu, s, 0.0) ≈ s rtol = 4eps()
        # dt = 0 returns the initial state as CSPICE does, signed zeros included (the
        # formulas, which give the derivative of the root to the AD packages, would not)
        z = SVector(-0.0, 7000.0, 0.0, 7.2, -0.0, 1.9)
        @test isequal(prop2b(mu, z, 0.0), z)
        @test ForwardDiff.derivative(τ -> prop2b(mu, s, τ), 0.0)[SVector(1, 2, 3)] ≈ s[SVector(4, 5, 6)] rtol = 4eps()
        @test prop2b(mu, prop2b(mu, s, 5000.0), -5000.0) ≈ s rtol = 1.0e-12
        @test prop2b(mu, prop2b(mu, s, 1234.0), 4321.0) ≈ prop2b(mu, s, 5555.0) rtol = 1.0e-12
        @test throws_kind(() -> prop2b(0.0, s, 1.0), :nonpositivemass)
        @test throws_kind(() -> prop2b(mu, [0.0, 0, 0, 1, 2, 3], 1.0), :zeroposition)
        @test throws_kind(() -> prop2b(mu, [1.0, 2, 3, 0, 0, 0], 1.0), :zerovelocity)
        @test throws_kind(() -> prop2b(mu, [1.0, 2, 3, 2, 4, 6], 1.0), :nonconicmotion)
        # A time interval that is too long: the propagator gets the error kind as an
        # argument, and no catch block converts it.
        @test outcome(() -> prop2b(1.0, [1.0, 0, 0, 0, 1, 0], 1.0e300)) ===
            outcome(() -> CS.prop2b(1.0, [1.0, 0, 0, 0, 1, 0], 1.0e300)) === :dtoutofrange
        # Regression: an infinite GM gives the NaN of the C sine, not a DomainError.
        sinf = [-3.0, 100.0, -50.0, 0.1, 7.5, 0.5]
        @test isequal(prop2b(Inf, sinf, 1.0e12), CS.prop2b(Inf, sinf, 1.0e12))
        # Regression: a GM past floatmax/2 makes the bracket of `brcktd_` reversed, which
        # `clamp` did not swap.
        shyp = [4.393577064770583, 1.4226503402128958, 1.0e154, 0.00028475815506696304, 0.0028158644205402957, -0.009077742880494047]
        @test isequal(prop2b(0.002649033544932605, shyp, 1.0), CS.prop2b(0.002649033544932605, shyp, 1.0))
        # the derivative with respect to the time is the velocity and the acceleration
        for dt in (-9000.0, 0.0, 10.0, 3.0e4)
            q = prop2b(mu, s, dt)
            p1, v1 = q[SVector(1, 2, 3)], q[SVector(4, 5, 6)]
            d = ForwardDiff.derivative(τ -> prop2b(mu, s, τ), dt)
            @test d[SVector(1, 2, 3)] ≈ v1 rtol = 1.0e-12
            @test d[SVector(4, 5, 6)] ≈ -mu * p1 / vnorm(p1)^3 rtol = 1.0e-12
            tt = Almanac.taylor_var(dt, Val(2))
            x = prop2b(mu, s, tt)
            @test map(c -> Almanac.derivatives(c)[1], x) == q
            @test map(c -> Almanac.derivatives(c)[2], x) ≈ d rtol = 1.0e-12
            @test map(c -> Almanac.derivatives(c)[3], x)[SVector(1, 2, 3)] ≈ -mu * p1 / vnorm(p1)^3 rtol = 1.0e-11
        end
        # Regression: a Float32 or integer Dual dt propagated in its own precision.
        pv = [7000.0, 0, 0, 0, 7.5, 0]
        @test prop2b(398600.4418, pv, 1.0f8) == prop2b(398600.4418, pv, 1.0e8)
        @test ForwardDiff.value.(prop2b(398600.4418, pv, ForwardDiff.Dual(100000000, 1))) ==
            prop2b(398600.4418, pv, 1.0e8)
    end

    @apart @testset "state from elements" begin
        for _ in 1:2n
            el = relts()
            u = rand(rng)
            et = el[7] + (u < 0.1 ? 0.0 : u < 0.7 ? 3 * randn(rng) : 1.0e-3 * randn(rng)) * scale_of(el)
            # Sine and cosine of Julia and of the C library differ in the last place for
            # some angles; near a parabola the energy is a small difference, so the period
            # changes by a relative 1e-16 / |1 - ecc|.
            name = abs(el[2] - 1.0) < 1.0e-6 && el[2] != 1.0 ? :conics_nearparabola : :conics
            versus!(t, name, () -> conics(el, et), () -> CS.conics(el, et))
        end
        el = SVector(7000.0, 0.1, 0.5, 1.0, 2.0, 0.0, 100.0, 398600.4418)
        s = conics(el, 100.0)
        # At periapsis
        @test vnorm(s[SVector(1, 2, 3)]) ≈ 7000.0 rtol = 1.0e-14
        @test abs(s[SVector(1, 2, 3)] ⋅ s[SVector(4, 5, 6)]) <= 1.0e-9
        period = 2pi * sqrt((7000.0 / 0.9)^3 / 398600.4418)
        @test conics(el, 100.0 + period) ≈ s rtol = 1.0e-11
        @test throws_kind(() -> conics(setindex(el, -0.1, 2), 0.0), :badeccentricity)
        @test throws_kind(() -> conics(setindex(el, 0.0, 1), 0.0), :badperiapsevalue)
        @test throws_kind(() -> conics(setindex(el, 0.0, 8), 0.0), :badgm)
        @test throws_kind(() -> conics([1.0, 2.0], 0.0), :badarg)
        # A NaN passes the tests of `conics_`, and `prop2b_` returns the initial state for
        # an interval that is NaN (an infinite or NaN `m0` or epoch makes one).
        for (i, x, ecc, et) in (
                (1, NaN, 0.1, 100.0), (2, NaN, 0.1, NaN), (8, NaN, 1.5, 100.0),
                (6, Inf, 0.1, 100.0), (6, NaN, 1.0, 100.0), (7, 0.0, 0.1, NaN),
            )
            e = setindex(setindex(el, ecc, 2), x, i)
            @test isequal(collect(conics(e, et)), collect(CS.conics(e, et)))
        end
        d = ForwardDiff.derivative(τ -> conics(el, τ), 2000.0)
        q = conics(el, 2000.0)
        @test d[SVector(1, 2, 3)] ≈ q[SVector(4, 5, 6)] rtol = 1.0e-12
        @test d[SVector(4, 5, 6)] ≈ -el[8] * q[SVector(1, 2, 3)] / vnorm(q[SVector(1, 2, 3)])^3 rtol = 1.0e-12
    end

    @apart @testset "elements from a state" begin
        # Regression: ecc < 1 with a positive energy gave a DomainError for tau; CSPICE gives NaN.
        sneg = [0.0, 0, 1.0e17, 0, 1.0e-18, 1]
        @test isequal(collect(oscltx(sneg, 0.0, 1.0)), collect(CS.oscltx(sneg, 0.0, 1.0)))
        fails = Failures()
        for _ in 1:2n
            mu = rmu()
            rand(rng) < 0.03 && (mu = rand(rng, (0.0, -1.0)))
            s = rst(mu)
            et = 1.0e8 * randn(rng)
            versus!(t, :oscelt, () -> oscelt(s, et, mu), () -> CS.oscelt(s, et, mu))
            versus!(t, :oscltx, () -> oscltx(s, et, mu), () -> CS.oscltx(s, et, mu))
            el = outcome(() -> oscelt(s, et, mu))
            if !(el isa Symbol)
                check!(fails, el[1] > 0.0 && el[2] >= 0.0 && 0.0 <= el[3] <= pi, "oscelt rp, ecc, inc in range", s, et, mu)
                check!(fails, 0.0 <= el[4] < 2pi + 1.0e-12 && 0.0 <= el[5] < 2pi + 1.0e-12, "oscelt lnode, argp in range", s, et, mu)
                check!(fails, el[7] == et && el[8] == mu, "oscelt epoch and mu", s, et, mu)
                # the round trip; not for an orbit that is almost rectilinear or parabolic,
                # where the elements do not fix the state to full precision
                p0, v0 = s[SVector(1, 2, 3)], s[SVector(4, 5, 6)]
                if vnorm(vcrss(p0, v0)) > 0.05 * vnorm(p0) * vnorm(v0) && abs(el[2] - 1.0) > 1.0e-3
                    back = conics(el, et)
                    within!(fails, vdist(back[SVector(1, 2, 3)], p0), 1.0e-7 * vnorm(p0), "conics of oscelt: position", s, et, mu)
                    within!(fails, vdist(back[SVector(4, 5, 6)], v0), 1.0e-7 * vnorm(v0), "conics of oscelt: velocity", s, et, mu)
                end
            end
        end
        @test isempty(fails)
        mu = 398600.4418
        s = SVector(7000.0, 100.0, -300.0, 0.3, 7.2, 1.9)
        el = oscelt(s, 50.0, mu)
        @test conics(el, 50.0) ≈ s rtol = 1.0e-13
        x = oscltx(s, 50.0, mu)
        @test x[SVector{8}(1:8)] == el
        a = 1 / (2 / vnorm(s[SVector(1, 2, 3)]) - (s[SVector(4, 5, 6)] ⋅ s[SVector(4, 5, 6)]) / mu)
        @test x[10] ≈ a rtol = 1.0e-13
        @test x[11] ≈ 2pi * sqrt(a^3 / mu) rtol = 1.0e-13
        @test x[1] ≈ a * (1 - x[2]) rtol = 1.0e-13
        @test all(iszero, x[SVector{9}(12:20)])
        # a circular equatorial orbit: the node is at the x axis, and the argument of
        # periapsis plus the mean anomaly is the longitude of the body
        c = oscelt([7000.0, 0, 0, 0, sqrt(mu / 7000.0), 0], 0.0, mu)
        @test c[2] < 1.0e-15 && c[3] == 0.0 && c[4] == 0.0 && abs(rem2pi(c[5] + c[6], RoundNearest)) < 1.0e-15
        @test c == CS.oscelt([7000.0, 0, 0, 0, sqrt(mu / 7000.0), 0], 0.0, mu)
        @test throws_kind(() -> oscelt(s, 0.0, 0.0), :nonpositivemass)
        @test throws_kind(() -> oscelt([1.0, 2, 3, 2, 4, 6], 0.0, mu), :degeneratecase)
        @test throws_kind(() -> oscelt([0.0, 0, 0, 2, 4, 6], 0.0, mu), :degeneratecase)
        # the derivative of the elements with respect to the state
        jac = ForwardDiff.jacobian(v -> oscelt(v, 50.0, mu), s)
        for k in 1:6
            h = 1.0e-4 * (k <= 3 ? 1.0 : 1.0e-3)
            e = SVector{6}(ntuple(i -> i == k ? h : 0.0, 6))
            fd = (oscelt(s + e, 50.0, mu) - oscelt(s - e, 50.0, mu)) / 2h
            @test jac[:, k] ≈ fd rtol = 1.0e-6 atol = 1.0e-9
        end
    end

    @apart @testset "equinoctial elements" begin
        "Equinoctial elements of an orbit about the Earth, with secular rates; some are not valid."
        function reqel()
            a = 10.0^(3.8 + 1.5 * rand(rng))
            u = rand(rng)
            e = u < 0.1 ? 0.0 : u < 0.97 ? 0.9 * rand(rng) : 0.9 + 0.1 * rand(rng)
            w, node, inc = 2pi * rand(rng), 2pi * rand(rng), 0.5pi * rand(rng)
            rand(rng) < 0.02 && (a = -rand(rng) * a)
            return [
                a, e * sin(w), e * cos(w), 2pi * rand(rng), tan(inc / 2) * sin(node),
                tan(inc / 2) * cos(node), 1.0e-7 * randn(rng), sqrt(398600.4418 / abs(a)^3), 1.0e-7 * randn(rng),
            ]
        end
        for _ in 1:n
            el = reqel()
            epoch = 1.0e8 * randn(rng)
            et = epoch + (rand(rng) < 0.1 ? 0.0 : 1.0e8 * randn(rng))
            ra, dec = pi * (2 * rand(rng) - 1), pi * (rand(rng) - 0.5)
            versus!(t, :eqncpv, () -> eqncpv(et, epoch, el, ra, dec), () -> CS.eqncpv(et, epoch, el, ra, dec))
            versus!(
                t, :eqncpv_vel, () -> eqncpv(et, epoch, el, ra, dec)[SVector(4, 5, 6)],
                () -> CS.eqncpv(et, epoch, el, ra, dec)[SVector(4, 5, 6)]
            )
        end
        # kpsolv (SPICELIB): eccentricities near 0, near 1, and from 1 on (an error).
        for _ in 1:n
            u = rand(rng)
            e = u < 0.05 ? 1.0 + rand(rng) : u < 0.1 ? 1.0 - 1.0e-6 * rand(rng) : u < 0.15 ? 1.0e-9 * rand(rng) : rand(rng)
            th = 2pi * rand(rng)
            evec = [e * cos(th), e * sin(th)]
            versus!(t, :kpsolv, () -> kpsolv(evec), () -> CS.kpsolv_(evec))
        end
        @test kpsolv([0.0, 0.0]) == 0.0
        @test throws_kind(() -> kpsolv([0.6, 0.8]), :evecoutofrange)
        @test throws_kind(() -> kpsolv([0.1]), :badarg)
        # An eccentricity of exactly 0.9 passes the first check of CSPICE and fails the
        # check of `kepleq` (measured: SPICE(ECCOUTOFBOUNDS)).
        el = [7000.0, 0.9, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0e-3, 0.0]
        @test throws_kind(() -> eqncpv(10.0, 0.0, el, 0.0, 0.0), :eccoutofbounds)
        @test outcome(() -> CS.eqncpv(10.0, 0.0, el, 0.0, 0.0)) === :eccoutofbounds
        @test throws_kind(() -> eqncpv(10.0, 0.0, el[1:8], 0.0, 0.0), :badarg)
        # Regression: an infinite mean longitude gives the NaN of the C sine.
        elinf = [7000.0, 0.01, 0.02, Inf, 0.1, 0.2, 1.0e-6, 1.0e-3, 1.0e-7]
        @test isequal(eqncpv(100.0, 0.0, elinf, 0.0, pi / 2), CS.eqncpv(100.0, 0.0, elinf, 0.0, pi / 2))
        # The velocity is the derivative of the position.
        el = [8000.0, 0.05, -0.1, 1.0, 0.2, -0.1, 2.0e-7, sqrt(398600.4418 / 8000.0^3), -1.0e-7]
        s = eqncpv(5.0e6, 0.0, el, 0.3, 1.2)
        d = ForwardDiff.derivative(τ -> eqncpv(τ, 0.0, el, 0.3, 1.2), 5.0e6)
        @test d[SVector(1, 2, 3)] ≈ s[SVector(4, 5, 6)] rtol = 1.0e-12
        tt = Almanac.taylor_var(5.0e6, Val(1))
        @test map(c -> Almanac.derivatives(c)[2], eqncpv(tt, 0.0, el, 0.3, 1.2)) ≈ d rtol = 1.0e-12
    end

    @apart @testset "differences against CSPICE" begin
        # eqncpv: the sine and the cosine of Julia and of the C library differ in the
        # last place for some angles, and the Kepler equation multiplies a difference by
        # up to 1 / (1 - e) = 10; measured 2.4e-16 (state) and 3e-16 (velocity).
        report!(
            t, "conics"; tol = 4eps(), tols = Dict(
                :prop2b => PROP2B_LIMIT, :conics => 1.0e-10,
                :conics_nearparabola => 1.0e-1, :eqncpv => 1.0e-14, :eqncpv_vel => 1.0e-14
            )
        )
    end

    @apart @testset "inferred types and no allocation for static arguments" begin
        mu = 398600.4418
        s = SVector(7000.0, 100.0, -300.0, 0.3, 7.2, 1.9)
        el = oscelt(s, 50.0, mu)
        calls = Any[
            (stmp03, (0.3,), NTuple{4, Float64}), (stmp03, (-7.0,), NTuple{4, Float64}),
            (prop2b, (mu, s, 5000.0), SVector{6, Float64}), (conics, (el, 900.0), SVector{6, Float64}),
            (oscelt, (s, 50.0, mu), SVector{8, Float64}), (oscltx, (s, 50.0, mu), SVector{20, Float64}),
            (
                eqncpv, (900.0, 0.0, SVector(7000.0, 0.1, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0e-3, 0.0), 0.0, 1.0),
                SVector{6, Float64},
            ),
        ]
        for (fn, args, T) in calls
            @test (@inferred fn(args...)) isa T
            @test alloc_of(fn, args...) == 0
        end
    end
end

FULL || @eval Base.Experimental.@optlevel -1    # the level of the session again
