# Group 15: ellipsoid, plane and ellipse geometry against CSPICE.
#
# The ellipsoids have a random size from 1e-10 to 1e10 and axis ratios up to 10; some
# are spheres or spheroids and a few have a semi-axis that is zero or negative. The
# points are outside, inside, on the surface, on the axes, in the principal planes and
# at the center. The planes and the ellipses include the degenerate ones: a plane
# through the origin, an ellipse that is a segment or a point, a ray parallel to a plane.

# Compile time. In the default run the test code of this group is compiled without
# optimization (`@optlevel 0` for `Main`, until the end of this file), because the
# compilation of the test code is the larger part of the run time of the group. The
# methods of Almanac keep their own optimization level, except where the compiler
# inlines one into test code. The exhaustive run (`ALMANAC_TEST_FULL=1`) is not changed.
FULL || @eval Base.Experimental.@optlevel 0
isdefined(@__MODULE__, Symbol("@apart")) || include("apart.jl")

import ForwardDiff
isdefined(@__MODULE__, :CS) || include("mathoracle.jl")

"A Almanac result with a missing value as the symbol `:none`."
nf(x) = x === nothing ? :none : x
"A CSPICE result with a false found flag (the last output) as the symbol `:none`."
cf(t::Tuple) = t[end] ? (length(t) == 2 ? t[1] : t[1:(end - 1)]) : :none
"An intersection result without the points that CSPICE does not set."
pts(r::Tuple, least::Int) = r[1] >= least ? r : r[1]

"""
    ray_overflows(u, a, b, c) -> Bool

True if `surfpt_c` and `surfpv_c` have no defined result for the ray direction `u` and
the positive semi-axes `a`, `b`, `c`: `surfpt_` divides the direction by the semi-axes
(surfpt.c, lines 384 to 386), and a quotient is infinite (the direction 1e300 with a
semi-axis below about 1e-8). `vperp_` then divides infinity by infinity, and the macro
`max` of f2c (f2c.h, line 392) drops the NaN in `vproj_` (vproj.c, lines 262 and 266), so
CSPICE returns "not found" or the vertex. Almanac returns a point of NaN. Contract: the
function makes the same three divisions and no other call.
"""
ray_overflows(u, a, b, c) = a > 0 && b > 0 && c > 0 && !all(isfinite, (u[1] / a, u[2] / b, u[3] / c))

group("15. math: ellipsoids, planes and ellipses", Kernels.FULL_SET_FILES...) do
    rng = MersenneTwister(SEED + 15)
    n = nsample(100, 400)
    t = Tally()
    r3() = SVector(randn(rng), randn(rng), randn(rng))
    "Semi-axes: triaxial, spheroid or sphere, of any size; rarely not valid."
    function raxes()
        s = rand(rng) < 0.5 ? 1.0 : rmag(rng)
        u = rand(rng)
        ax = u < 0.15 ? (1.0, 1.0, 1.0) : u < 0.3 ? (1.0, 1.0, 0.1 + 2 * rand(rng)) :
            u < 0.4 ? (1.0, 0.1 + 2 * rand(rng), 1.0) : (10.0^(2 * rand(rng) - 1), 10.0^(2 * rand(rng) - 1), 10.0^(2 * rand(rng) - 1))
        v = rand(rng)
        v < 0.02 && (ax = (0.0, ax[2], ax[3]))
        v > 0.98 && (ax = (ax[1], ax[2], -ax[3]))
        return s * ax[1], s * ax[2], s * ax[3]
    end
    "Point relative to an ellipsoid: far, near, inside, on an axis, in a plane, center."
    function rpoint(a, b, c)
        m = max(abs(a), abs(b), abs(c))
        m == 0.0 && (m = 1.0)
        u = rand(rng)
        p = u < 0.35 ? m * (1.0 + 3 * rand(rng)) * normalize(r3()) :
            u < 0.55 ? m * rmag(rng)^0.3 * r3() :
            u < 0.8 ? m * rand(rng) * 0.5 * r3() : m * 2 * r3()
        w = rand(rng)
        w < 0.05 && (p = SVector(0.0, 0.0, 0.0))
        0.05 <= w < 0.1 && (p = SVector(p[1], 0.0, 0.0))
        0.1 <= w < 0.15 && (p = SVector(0.0, 0.0, p[3]))
        0.15 <= w < 0.2 && (p = SVector(0.0, p[2], 0.0))
        0.2 <= w < 0.25 && (p = SVector(p[1], p[2], 0.0))
        0.25 <= w < 0.3 && (p = SVector(0.0, p[2], p[3]))
        0.3 <= w < 0.35 && (p = SVector(p[1], 0.0, p[3]))
        return p
    end
    "Plane (validated constructor): random, through the origin, or normal to an axis."
    function rplane(scale = 1.0)
        u = rand(rng)
        nrm = u < 0.15 ? rand(rng, (SVector(1.0, 0, 0), SVector(0.0, 1, 0), SVector(0.0, 0, -1))) : rmag(rng) * r3()
        k = rand(rng) < 0.15 ? 0.0 : scale * randn(rng) * vnorm(nrm)
        return nvc2pl(nrm, k)
    end
    "Ellipse from generating vectors: general, a circle, a segment or a point."
    function rellipse(scale = 1.0)
        u = rand(rng)
        c = rand(rng) < 0.1 ? SVector(0.0, 0.0, 0.0) : scale * r3()
        v1 = scale * r3()
        v2 = u < 0.1 ? 2.0 * v1 : u < 0.15 ? SVector(0.0, 0.0, 0.0) : scale * r3()
        u > 0.95 && (v1 = SVector(0.0, 0.0, 0.0); v2 = v1)
        return cgv2el(c, v1, v2)
    end

    @apart @testset "surface normal, ray intercept, nearest point" begin
        nover = 0
        fails = Failures()
        for _ in 1:2n
            a, b, c = raxes()
            p = rpoint(a, b, c)
            u = rand(rng) < 0.6 ? -p + 0.7 * max(abs(a), abs(b), abs(c)) * r3() : rvec(rng)
            versus!(t, :surfnm, () -> surfnm(a, b, c, p), () -> CS.surfnm(a, b, c, p))
            # Not compared where a scaled direction is infinite (see `ray_overflows`).
            over = ray_overflows(u, a, b, c)
            nover += over
            over || versus!(t, :surfpt, () -> nf(surfpt(p, u, a, b, c)), () -> cf(CS.surfpt(p, u, a, b, c)))
            versus!(t, :edpnt, () -> edpnt(p, a, b, c), () -> CS.edpnt(p, a, b, c))
            versus!(t, :ednmpt, () -> ednmpt(a, b, c, u), () -> CS.ednmpt(a, b, c, u))
            d = versus!(t, :nearpt, () -> nearpt(p, a, b, c), () -> CS.nearpt(p, a, b, c))
            st = vcat(p, rand(rng) < 0.1 ? SVector(0.0, 0.0, 0.0) : r3())
            versus!(t, :dnearp, () -> nf(dnearp(st, a, b, c)), () -> cf(CS.dnearp(st, a, b, c)))
            sd = vcat(u, rand(rng) < 0.1 ? SVector(0.0, 0.0, 0.0) : vnorm(u) * 1.0e-3 * r3())
            over || versus!(t, :surfpv, () -> nf(surfpv(st, sd, a, b, c)), () -> cf(CS.surfpv(st, sd, a, b, c)))
            versus!(t, :npedln, () -> npedln(a, b, c, p, u), () -> CS.npedln(a, b, c, p, u))
            # `npedln_`, of `tangpt_` and `zzraynp_`, projects with `vperp_` (a division)
            versus!(t, :npedln_, () -> Almanac._m_npedln(a, b, c, SVector{3}(p), SVector{3}(u), false), () -> CS.npedln_(a, b, c, p, u)[2:3])
            if a > 0 && b > 0 && c > 0 && isfinite(d)
                m = max(a, b, c)
                np, alt = nearpt(p, a, b, c)
                level = (np[1] / a)^2 + (np[2] / b)^2 + (np[3] / c)^2
                within!(fails, abs(level - 1.0), 1.0e-12, "nearpt on the ellipsoid", p, a, b, c)
                inside = (p[1] / a)^2 + (p[2] / b)^2 + (p[3] / c)^2 < 1.0
                check!(fails, inside ? alt <= 0.0 : alt >= 0.0, "nearpt sign of alt", p, a, b, c)
                within!(fails, abs(abs(alt) - vdist(p, np)), 1.0e-13 * max(m, vnorm(p)), "nearpt |alt| = |p - np|", p, a, b, c)
                # A zero direction is not a ray: `surfpt` throws `zerovector` for it, and
                # the comparison with CSPICE above has that case.
                x = (iszero(u) || over) ? nothing : surfpt(p, u, a, b, c)
                if x !== nothing
                    within!(fails, abs((x[1] / a)^2 + (x[2] / b)^2 + (x[3] / c)^2 - 1.0), 1.0e-9, "surfpt on the ellipsoid", p, u, a, b, c)
                end
            end
        end
        @test isempty(fails)
        measured("  surfpt, surfpv: $nover of $(2n) inputs not compared (scaled direction not finite in CSPICE)")
        # Fixed case of the guard: the direction divided by a semi-axis is infinite.
        xo = surfpt([0.0, 0.0, 1.0e-7], [1.0e300, 1.0e300, 1.0e300], 2.0e-9, 2.0e-9, 5.0e-8)
        @test ray_overflows([1.0e300, 1.0e300, 1.0e300], 2.0e-9, 2.0e-9, 5.0e-8) &&
            !ray_overflows([1.0e300, 1.0e300, 1.0e300], 3.0, 2.0, 1.0) && (xo === nothing || all(isnan, xo))
        # the foot of the normal: outside, the offset is along the outward normal
        p = SVector(3.0, -4.0, 5.0)
        np, alt = nearpt(p, 3.0, 2.0, 1.0)
        @test vsep(p - np, surfnm(3.0, 2.0, 1.0, np)) <= 1.0e-12
        @test ednmpt(3.0, 2.0, 1.0, surfnm(3.0, 2.0, 1.0, np)) ≈ np rtol = 1.0e-13
        @test nearpt([0.0, 0.0, 0.0], 3.0, 2.0, 1.0) == ([0.0, 0.0, 1.0], -1.0)
        @test nearpt([0.0, 0.0, 7.0], 3.0, 2.0, 1.0) == ([0.0, 0.0, 1.0], 6.0)
        @test surfpt([10.0, 0, 0], [-1.0, 0, 0], 3.0, 2.0, 1.0) == [3.0, 0.0, 0.0]
        @test surfpt([10.0, 0, 0], [1.0, 0, 0], 3.0, 2.0, 1.0) === nothing
        # The scale factor of `ednmpt` is `pow_dd(arg, -0.5)`: one rounding of x^(-1/2).
        @test all(
            x -> Almanac._m_rsqrt(x) == Float64(setprecision(() -> 1 / sqrt(big(x)), 256)),
            (0.3, 2.0, 3.7, 1.0e-300, 7.5e12, 0.9999999999999999)
        )
        # A point on the surface or in the plane is returned as given, as `vequ_` copies it.
        @test signbit(surfpt([3.0, -0.0, 0.0], [-1.0, 0, 0], 3.0, 2.0, 1.0)[2])
        @test signbit(inrypl([1.0, -0.0, 0.0], [0.0, 0.0, 1.0], nvc2pl([0.0, 0.0, 1.0], 0.0))[2][2])
        @test surfpt([10.0, 0, 5.0], [-1.0, 0, 0], 3.0, 2.0, 1.0) === nothing
        @test edpnt([6.0, 0.0, 0.0], 3.0, 2.0, 1.0) == [3.0, 0.0, 0.0]
        @test throws_kind(() -> nearpt(p, 3.0, 0.0, 1.0), :badaxislength)
        @test throws_kind(() -> surfnm(3.0, -2.0, 1.0, p), :badaxislength)
        @test throws_kind(() -> surfpt(p, [0.0, 0, 0], 3.0, 2.0, 1.0), :zerovector)
        @test throws_kind(() -> edpnt([0.0, 0, 0], 3.0, 2.0, 1.0), :zerovector)
        @test throws_kind(() -> ednmpt(3.0, 2.0, 1.0, [0.0, 0, 0]), :zerovector)
        @test throws_kind(() -> npedln(3.0, 2.0, 1.0, p, [0.0, 0, 0]), :zerovector)
        @test throws_kind(() -> surfpv([3.0, 0, 0, 0, 0, 0], [-1.0, 0, 0, 0, 0, 0], 3.0, 2.0, 1.0), :invalidvertex)
        # Fixed case of the operation order: `surfpv_` calls the f2c routine `dvhat_`,
        # which scales by a division, and not `dvhat_c` (a product with a reciprocal).
        sv = [19.7, 0.8, -1.2, 0.2, -1.2, -0.6]
        sdir = [-20.9, -0.8, 2.0, 0.8, 1.2, -1.6]
        @test surfpv(sv, sdir, 3.0, 2.0, 1.0) == CS.surfpv(sv, sdir, 3.0, 2.0, 1.0)[1]
    end

    @apart @testset "derivatives" begin
        a, b, c = 6378.0, 6300.0, 6356.0
        fails = Failures()
        for _ in 1:40
            p = (0.2 + 3 * rand(rng)) * 6378.0 * normalize(r3())
            abs((p[1] / a)^2 + (p[2] / b)^2 + (p[3] / c)^2 - 1.0) < 0.05 && continue
            v = r3()
            # the velocity of the near point is the Jacobian of `nearpt` times the velocity
            jac = ForwardDiff.jacobian(x -> nearpt(x, a, b, c)[1], p)
            dalt = ForwardDiff.gradient(x -> nearpt(x, a, b, c)[2], p)
            dn = dnearp(vcat(p, v), a, b, c)
            check!(fails, dn !== nothing, "dnearp found", p, v)
            check!(fails, isapprox(dn[1][SVector(4, 5, 6)], jac * v; rtol = 1.0e-9), "dnearp velocity = Jacobian * v", p, v)
            check!(fails, isapprox(dn[2][2], dalt ⋅ v; rtol = 1.0e-9, atol = 1.0e-12), "dnearp alt rate = gradient * v", p, v)
            # a central difference of the plain iteration
            h = 1.0e-3
            fd = (nearpt(p + h * v, a, b, c)[1] - nearpt(p - h * v, a, b, c)[1]) / 2h
            check!(fails, isapprox(jac * v, fd; rtol = 1.0e-6, atol = 1.0e-8), "nearpt Jacobian against central difference", p, v)
            # the derivative with respect to the semi-axes
            da = ForwardDiff.derivative(s -> nearpt(p, a + s, b, c)[1], 0.0)
            fda = (nearpt(p, a + h, b, c)[1] - nearpt(p, a - h, b, c)[1]) / 2h
            check!(fails, isapprox(da, fda; rtol = 1.0e-6, atol = 1.0e-8), "nearpt d/da against central difference", p)
            # the velocity of a ray intercept is the time derivative of `surfpt`
            po = 3 * 6378.0 * normalize(r3())
            u = -po + 3000.0 * r3()
            du = 10.0 * r3()
            sv = surfpv(vcat(po, v), vcat(u, du), a, b, c)
            sv === nothing && continue
            d = ForwardDiff.derivative(τ -> surfpt(po + τ * v, u + τ * du, a, b, c), 0.0)
            check!(fails, isapprox(sv[SVector(4, 5, 6)], d; rtol = 1.0e-9), "surfpv velocity = ForwardDiff", po, v, u, du)
            g = ForwardDiff.jacobian(x -> surfnm(a, b, c, x), p)
            within!(fails, norm(g * p), 1.0e-12, "surfnm constant along the ray from the center", p)
            tt = Almanac.taylor_var(0.0, Val(2))
            x = surfpt(po .+ tt .* v, u .+ tt .* du, a, b, c)
            check!(fails, isapprox(map(q -> Almanac.derivatives(q)[2], x), d; rtol = 1.0e-9), "surfpt Taylor rate", po, v, u, du)
            y = nearpt(p .+ tt .* v, a, b, c)[1]
            check!(fails, isapprox(map(q -> Almanac.derivatives(q)[1], y), nearpt(p, a, b, c)[1]; rtol = 1.0e-15), "nearpt Taylor value", p, v)
            check!(fails, isapprox(map(q -> Almanac.derivatives(q)[2], y), jac * v; rtol = 1.0e-9), "nearpt Taylor rate", p, v)
        end
        @test isempty(fails)
    end

    @apart @testset "planes" begin
        fails = Failures()
        for _ in 1:n
            nrm, pnt = rvec(rng), rvec(rng; special = 0.2)
            k = rand(rng) < 0.1 ? 0.0 : rmag(rng) * randn(rng)
            s1, s2 = rpair(rng)
            versus!(t, :nvc2pl, () -> nvc2pl(nrm, k), () -> CS.nvc2pl(nrm, k))
            versus!(t, :nvp2pl, () -> nvp2pl(nrm, pnt), () -> CS.nvp2pl(nrm, pnt))
            versus!(t, :psv2pl, () -> psv2pl(pnt, s1, s2), () -> CS.psv2pl(pnt, s1, s2))
            pl = rplane(rmag(rng))
            q = rplane()
            raw = flat(pl)
            versus!(t, :pl2nvc, () -> pl2nvc(pl), () -> CS.pl2nvc(raw))
            versus!(t, :pl2nvp, () -> pl2nvp(pl), () -> CS.pl2nvp(raw))
            versus!(t, :pl2psv, () -> pl2psv(pl), () -> CS.pl2psv(raw))
            versus!(t, :vprjp, () -> vprjp(pnt, pl), () -> CS.vprjp(pnt, raw))
            versus!(t, :vprjpi, () -> nf(vprjpi(pnt, pl, q)), () -> cf(CS.vprjpi(pnt, raw, flat(q))))
            dir = rand(rng) < 0.15 ? vcrss(pl.normal, r3()) : rvec(rng)
            vtx = rand(rng) < 0.15 ? pl2nvp(pl)[2] : pl.constant * r3() + r3()
            versus!(t, :inrypl, () -> pts(inrypl(vtx, dir, pl), 1), () -> pts(CS.inrypl(vtx, dir, raw), 1))
            versus!(t, :nplnpt, () -> nplnpt(pnt, dir, vtx), () -> CS.nplnpt(pnt, dir, vtx))
            # `nplnpt_`, of `tangpt_` and `zzsfxcor_`, projects with `vproj_` (a division)
            iszero(dir) || versus!(t, :nplnpt_, () -> Almanac._m_nplnpt(SVector{3}(pnt), SVector{3}(dir), SVector{3}(vtx), false), () -> CS.nplnpt_(pnt, dir, vtx)[2:3])
            # invariants: unit normal, constant not negative, the spanning vectors
            check!(fails, abs(vnorm(pl.normal) - 1.0) <= 4eps() && pl.constant >= 0.0, "plane: unit normal, constant >= 0", pl)
            pt, u1, u2 = pl2psv(pl)
            check!(fails, abs(u1 ⋅ u2) <= 4eps() && abs(u1 ⋅ pl.normal) <= 4eps() && abs(u2 ⋅ pl.normal) <= 4eps(), "pl2psv orthogonal vectors", pl)
            within!(fails, abs(pt ⋅ pl.normal - pl.constant), 4eps() * max(1.0, pl.constant), "pl2psv point on the plane", pl)
            pr = vprjp(pnt, pl)
            isfinite(vnorm(pr)) && within!(fails, abs(pr ⋅ pl.normal - pl.constant), 1.0e-13 * max(vnorm(pnt), pl.constant, floatmin()), "vprjp on the plane", pnt, pl)
        end
        @test isempty(fails)
        # A plane with a normal that is not a unit vector: the C code of `vprjp_c` does
        # not check the normal, although its header lists NONUNITNORMAL.
        bad = SpicePlane(SVector(0.0, 0.0, 2.0), 0.0)
        @test vprjp([1, 2, 3], bad) == CS.vprjp([1.0, 2.0, 3.0], flat(bad))
        # Segments (`npsgpt` and `incnsg` of SPICELIB): a degenerate segment, a right angle
        # and a straight angle among them.
        for _ in 1:n
            e1, p = rvec(rng), rvec(rng)
            e2 = rand(rng) < 0.05 ? e1 : rvec(rng)
            versus!(t, :npsgpt, () -> npsgpt(e1, e2, p), () -> CS.npsgpt_(e1, e2, p)[2:3])
            apex, axis = rvec(rng), rvec(rng)
            angle = rand(rng) < 0.1 ? rand(rng, (0.0, pi / 2, pi, -0.1)) : pi * rand(rng)
            # `incnsg_` leaves the points that it does not find as they were.
            versus!(
                t, :incnsg, () -> (r = incnsg(apex, axis, angle, e1, e2); (r[1], r[2:(1 + r[1])]...)),
                () -> (r = CS.incnsg_(apex, axis, angle, e1, e2); (r[2], r[3:(2 + r[2])]...))
            )
        end
        @test npsgpt([0.0, 0, 0], [2.0, 0, 0], [1.0, 3, 0]) == ([1.0, 0.0, 0.0], 3.0)
        @test incnsg([0.0, 0, 0], [0.0, 0, 1], pi / 4, [-2.0, 0, 1], [2.0, 0, 1])[1] == 2
        @test flat(nvc2pl([0.0, 0, 2.0], -6.0)) == [0.0, 0.0, -1.0, 3.0]
        @test throws_kind(() -> nvc2pl([0.0, 0, 0], 1.0), :zerovector)
        @test throws_kind(() -> nvp2pl([0.0, 0, 0], [1.0, 2, 3]), :zerovector)
        @test throws_kind(() -> psv2pl([1.0, 2, 3], [1.0, 0, 0], [2.0, 0, 0]), :degeneratecase)
        @test throws_kind(() -> nplnpt([1.0, 2, 3], [0.0, 0, 0], [2.0, 0, 0]), :zerovector)
        @test inrypl([0.0, 0, 5.0], [0.0, 0, -1.0], nvc2pl([0.0, 0, 1.0], 2.0)) == (1, [0.0, 0.0, 2.0])
        @test inrypl([0.0, 0, 5.0], [0.0, 0, 1.0], nvc2pl([0.0, 0, 1.0], 2.0))[1] == 0
        @test inrypl([0.0, 0, 2.0], [1.0, 0, 0.0], nvc2pl([0.0, 0, 1.0], 2.0))[1] == -1
        @test vprjpi([1.0, 2, 0], nvc2pl([0.0, 0, 1.0], 0.0), nvc2pl([1.0, 0, 0.0], 3.0)) === nothing
        @test nplnpt([0.0, 0, 0], [1.0, 0, 0], [5.0, 3.0, 4.0]) == ([5.0, 0.0, 0.0], 5.0)
    end

    @apart @testset "ellipses" begin
        fails = Failures()
        for _ in 1:n
            ctr = rvec(rng)
            v1, v2 = rpair(rng)
            versus!(t, :saelgv, () -> saelgv(v1, v2), () -> CS.saelgv(v1, v2))
            versus!(t, :cgv2el, () -> cgv2el(ctr, v1, v2), () -> CS.cgv2el(ctr, v1, v2))
            el = rellipse()
            pl = rplane()
            versus!(t, :el2cgv, () -> el2cgv(el), () -> CS.el2cgv(flat(el)))
            versus!(t, :pjelpl, () -> pjelpl(el, pl), () -> CS.pjelpl(flat(el), flat(pl)))
            # The size of the ellipse is a part of both results, so that the difference
            # is relative to the larger of the points and the semi-axes. The angles of
            # the two points differ by a few `eps()` between the engines (arccosine,
            # arctangent, sine and cosine of the C library against those of Julia), and
            # a point is the center plus the semi-axes times a cosine and a sine: the
            # difference is a few `eps()` times the semi-axes, for a point of any size.
            # Measured on 600000 pairs (2026-10-12): 4.2 `eps()` at most with the size,
            # 24 `eps()` without it.
            sz = vnorm(el.semimajor) + vnorm(el.semiminor)
            versus!(t, :inelpl, () -> (pts(inelpl(el, pl), 1), sz), () -> (pts(CS.inelpl(flat(el), flat(pl)), 1), sz))
            p = rand(rng) < 0.1 ? el.center : 2.0 * r3()
            versus!(t, :npelpt, () -> npelpt(p, el), () -> CS.npelpt(p, flat(el)))
            a, b, c = raxes()
            m = max(abs(a), abs(b), abs(c))
            pe = rand(rng) < 0.2 ? nvc2pl(rand(rng, (SVector(1.0, 0, 0), SVector(0.0, 1, 0), SVector(0.0, 0, 1))), m * rand(rng)) :
                nvc2pl(r3(), m * 1.5 * rand(rng))
            versus!(t, :inedpl, () -> nf(inedpl(a, b, c, pe)), () -> cf(CS.inedpl(a, b, c, flat(pe))))
            vp = rpoint(a, b, c)
            versus!(t, :edlimb, () -> edlimb(a, b, c, vp), () -> CS.edlimb(a, b, c, vp))
            # invariants of an ellipse: orthogonal semi-axes, the major one is not shorter
            sma, smi = saelgv(v1, v2)
            if isfinite(vnorm(sma)) && vnorm(sma) < 1.0e150
                within!(fails, abs(sma ⋅ smi), 1.0e-13 * max(vnorm(sma)^2, floatmin()), "saelgv orthogonal semi-axes", v1, v2)
                check!(fails, vnorm(sma) >= vnorm(smi), "saelgv major >= minor", v1, v2)
            end
            e = (a > 0 && b > 0 && c > 0) ? inedpl(a, b, c, pe) : nothing
            if e !== nothing
                for th in (0.3, 2.0, 4.4)
                    x = e.center + cos(th) * e.semimajor + sin(th) * e.semiminor
                    within!(fails, abs((x[1] / a)^2 + (x[2] / b)^2 + (x[3] / c)^2 - 1.0), 1.0e-10, "inedpl on the ellipsoid", a, b, c, pe, th)
                    within!(fails, abs(x ⋅ pe.normal - pe.constant), 1.0e-12 * m, "inedpl on the plane", a, b, c, pe, th)
                end
            end
            if a > 0 && b > 0 && c > 0 && (vp[1] / a)^2 + (vp[2] / b)^2 + (vp[3] / c)^2 > 1.0 + 1.0e-6
                lb = edlimb(a, b, c, vp)
                for th in (0.3, 2.0, 4.4)
                    x = lb.center + cos(th) * lb.semimajor + sin(th) * lb.semiminor
                    within!(fails, abs((x[1] / a)^2 + (x[2] / b)^2 + (x[3] / c)^2 - 1.0), 1.0e-9, "edlimb on the ellipsoid", a, b, c, vp, th)
                    # the line of sight is tangent to the surface at a limb point
                    within!(fails, abs(x[1] * vp[1] / a^2 + x[2] * vp[2] / b^2 + x[3] * vp[3] / c^2 - 1.0), 1.0e-9, "edlimb line of sight tangent", a, b, c, vp, th)
                end
            end
        end
        @test isempty(fails)
        # a plane that is not valid, an ellipse with semi-axes that are not orthogonal
        el = cgv2el([0.0, 0, 0], [2.0, 0, 0], [0.0, 1, 0])
        bad = SpicePlane(SVector(0.0, 0.0, 1.0), -1.0)
        skew = SpiceEllipse(SVector(0.0, 0, 0), SVector(2.0, 0, 0), SVector(1.0, 1, 0))
        versus!(t, :inelpl, () -> pts(inelpl(el, bad), 1), () -> pts(CS.inelpl(flat(el), flat(bad)), 1))
        versus!(t, :inelpl, () -> pts(inelpl(skew, nvc2pl([1.0, 0, 0], 0.5)), 1), () -> pts(CS.inelpl(flat(skew), [1.0, 0, 0, 0.5]), 1))
        @test throws_kind(() -> inelpl(skew, nvc2pl([1.0, 0, 0], 0.5)), :invalidellipse)
        # Fixed cases of the sign of a zero component of a plane normal. For an ellipse
        # that is a segment the sign decides between the angles pi and -pi, and so the
        # order of the two (nearly equal) points that `inelpl_c` returns.
        seg = SpiceEllipse(
            SVector(1.0947977373276123, 1.4981640149990587, 0.30811226308762785),
            SVector(3.824639804443442, -0.3126761132443059, -0.8082684798345424), SVector(0.0, 0.0, 0.0)
        )
        pneg = nvc2pl([1.0, 0.0, 0.0], -0.047468127177226094)
        rn, rc = inelpl(seg, pneg), CS.inelpl(flat(seg), flat(pneg))
        @test all(signbit, pneg.normal) && rn[1] == rc[1] == 1 && rc[2] != rc[3] &&
            maximum(abs, rn[2] - rc[2]) < maximum(abs, rn[2] - rc[3]) &&
            maximum(abs, rn[3] - rc[3]) < maximum(abs, rn[3] - rc[2])
        # `nvp2pl` and `psv2pl` keep the sign of a zero component of the normal.
        nm, pn = [-1.0, -0.0, -0.0], [-2.0, 0.0, 0.0]
        sp1, sp2, pp = [0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 3.0]
        cn, cp = flat(CS.nvp2pl(nm, pn)), flat(CS.psv2pl(pp, sp1, sp2))
        @test signbit(cn[2]) && signbit(cn[3]) && signbit(cp[1]) &&
            signbit.(flat(nvp2pl(nm, pn))) == signbit.(cn) && signbit.(flat(psv2pl(pp, sp1, sp2))) == signbit.(cp)
        @test inelpl(el, nvc2pl([1.0, 0, 0], 1.0))[1] == 2
        @test inelpl(el, nvc2pl([1.0, 0, 0], 2.0))[1] == 1
        @test inelpl(el, nvc2pl([1.0, 0, 0], 3.0))[1] == 0
        @test inelpl(el, nvc2pl([0.0, 0, 1.0], 0.0))[1] == -1
        @test npelpt([5.0, 0, 3.0], el)[1] == [2.0, 0.0, 0.0]
        @test npelpt([5.0, 0, 3.0], el)[2] ≈ sqrt(18.0) rtol = 4eps()
        @test inedpl(3.0, 2.0, 1.0, nvc2pl([0.0, 0, 1.0], 2.0)) === nothing
        e = inedpl(3.0, 2.0, 1.0, nvc2pl([0.0, 0, 1.0], 0.0))
        @test vnorm(e.semimajor) ≈ 3.0 && vnorm(e.semiminor) ≈ 2.0 && vnorm(e.center) == 0.0
        @test throws_kind(() -> edlimb(3.0, 2.0, 1.0, [0.1, 0, 0]), :degeneratecase)
        @test throws_kind(() -> edlimb(3.0, 0.0, 1.0, [9.0, 0, 0]), :degeneratecase)
    end

    @apart @testset "terminator" begin
        oracle_load(Kernels.FULL_SET_FILES)
        ctx = neo_context(Kernels.FULL_SET_FILES)
        cases = (
            ("EARTH", "IAU_EARTH"), ("MOON", "IAU_MOON"), ("MOON", "MOON_PA_DE440"), ("399", "ITRF93"),
            ("SUN", "IAU_SUN"), ("EARTH", "IAU_MOON"), ("NOBODY", "IAU_EARTH"), ("EARTH", "NOFRAME"),
        )
        for _ in 1:150
            target, fixref = rand(rng, cases)
            trmtyp = rand(rng, ("UMBRAL", "PENUMBRAL", " umbral", "Penumbral ", "SHADOW"))
            source = rand(rng, ("SUN", "10", "SUN", "MOON", "NOBODY"))
            obs = rand(rng, ("EARTH", "MOON", "SUN", "EARTH BARYCENTER", "NOBODY", "3"))
            abcorr = rand(rng, ("NONE", "LT", "LT+S", "CN", "CN+S", " lt+s", "XLT", "BAD"))
            et = 6.0e8 * (2 * rand(rng) - 1)
            npts = rand(rng, (1, 2, 7, 40, 0, -3))
            versus!(
                t, :edterm, () -> edterm(ctx, trmtyp, source, target, et, fixref, abcorr, obs, npts),
                () -> CS.edterm(trmtyp, source, target, et, fixref, abcorr, obs, npts)
            )
        end
        trgepc, obspos, trm = edterm(ctx, "UMBRAL", "SUN", "MOON", 1.0e8, "IAU_MOON", "LT+S", "EARTH", 12)
        @test length(trm) == 12 && trm isa Vector{SVector{3, Float64}}
        rad = bodvrd(ctx, "MOON", "RADII")
        sun, _ = spkpos(ctx, "SUN", trgepc, "IAU_MOON", "LT+S", "MOON")
        rsun = maximum(bodvrd(ctx, "SUN", "RADII"))
        for x in trm
            @test abs((x[1] / rad[1])^2 + (x[2] / rad[2])^2 + (x[3] / rad[3])^2 - 1.0) <= 1.0e-12
            # at a point of the umbral terminator the upper limb of the Sun is on the
            # horizon: the center of the Sun is below it by the angular radius
            nrm = surfnm(rad[1], rad[2], rad[3], x)
            @test asin(nrm ⋅ normalize(sun - x)) ≈ -asin(rsun / vnorm(sun - x)) rtol = 1.0e-9
        end
        @test trgepc < 1.0e8
        @test throws_kind(() -> edterm(ctx, "SHADOW", "SUN", "MOON", 0.0, "IAU_MOON", "NONE", "EARTH", 3), :notsupported)
        @test throws_kind(() -> edterm(ctx, "UMBRAL", "SUN", "MOON", 0.0, "IAU_EARTH", "NONE", "EARTH", 3), :invalidfixref)
        @test throws_kind(() -> edterm(ctx, "UMBRAL", "SUN", "MOON", 0.0, "IAU_MOON", "NONE", "EARTH", 0), :invalidsize)
        # Regression: an empty string is SPICE(EMPTYSTRING) of edterm_c, before any other check.
        let args = ("UMBRAL", "SUN", "MOON", 0.0, "IAU_MOON", "NONE", "EARTH", 0)
            for i in (1, 2, 3, 5, 6, 7)
                @test throws_kind(() -> edterm(ctx, Base.setindex(args, "", i)...), :emptystring)
            end
        end
        SPICE.kclear()
    end

    @apart @testset "differences against CSPICE" begin
        # The ports follow the operation order of CSPICE, so most results are equal bit
        # for bit; the others have a sine, a cosine or an arc tangent of the C library
        # (`incnsg`: the cosine of the cone angle, 2.3e-16 on macOS aarch64).
        report!(
            t, "ellipsoid"; tol = 0.0,
            tols = Dict(:ednmpt => 4eps(), :inelpl => 8eps(), :edterm => 4eps(), :incnsg => 4eps())
        )
    end

    @apart @testset "inferred types and no allocation for static arguments" begin
        p = SVector(3.0, -4.0, 5.0)
        u = SVector(-3.0, 4.2, -5.1)
        st = SVector(3.0, -4.0, 5.0, 0.1, 0.2, 0.3)
        sd = SVector(-3.0, 4.2, -5.1, 0.01, 0.0, 0.02)
        a, b, c = 3.0, 2.0, 1.0
        pl = nvc2pl(SVector(1.0, 2.0, 3.0), 0.7)
        q = nvc2pl(SVector(1.0, -2.0, 2.0), 0.2)
        el = cgv2el(SVector(0.1, 0.2, 0.3), SVector(1.0, 1.0, 0.0), SVector(0.0, 0.5, 2.0))
        V3, V6, P, E = SVector{3, Float64}, SVector{6, Float64}, SpicePlane{Float64}, SpiceEllipse{Float64}
        calls = Any[
            (surfnm, (a, b, c, p), V3), (surfpt, (p, u, a, b, c), V3), (edpnt, (p, a, b, c), V3),
            (ednmpt, (a, b, c, u), V3), (nearpt, (p, a, b, c), Tuple{V3, Float64}),
            (dnearp, (st, a, b, c), Tuple{V6, SVector{2, Float64}}), (surfpv, (st, sd, a, b, c), V6),
            (npedln, (a, b, c, p, u), Tuple{V3, Float64}), (nvc2pl, (u, 2.0), P), (nvp2pl, (u, p), P),
            (psv2pl, (p, u, SVector(1.0, 0.0, 0.0)), P), (pl2nvc, (pl,), Tuple{V3, Float64}),
            (pl2nvp, (pl,), Tuple{V3, V3}), (pl2psv, (pl,), Tuple{V3, V3, V3}), (vprjp, (p, pl), V3),
            (vprjpi, (p, pl, q), V3), (inrypl, (p, u, pl), Tuple{Int, V3}), (nplnpt, (p, u, st[SVector(4, 5, 6)]), Tuple{V3, Float64}),
            (saelgv, (p, u), Tuple{V3, V3}), (cgv2el, (p, u, SVector(1.0, 0.0, 0.0)), E), (el2cgv, (el,), Tuple{V3, V3, V3}),
            (pjelpl, (el, pl), E), (inelpl, (el, pl), Tuple{Int, V3, V3}), (npelpt, (p, el), Tuple{V3, Float64}),
            (inedpl, (a, b, c, pl), E), (edlimb, (a, b, c, p), E),
        ]
        for (fn, args, T) in calls
            @test fn(args...) isa T
            @test Base.promote_op(fn, map(typeof, args)...) <: Union{T, Nothing}
            @test alloc_of(fn, args...) == 0
        end
    end
end

FULL || @eval Base.Experimental.@optlevel -1    # the level of the session again
