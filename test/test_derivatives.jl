# Group 3: time derivatives of states and rotations (`spkder`, `pxder`) against
# `spkezr`/`sxform`, central differences, nested `ForwardDiff` (tolerance 40 h^2/6 |f'''|).

FULL || @eval Base.Experimental.@optlevel 0
isdefined(@__MODULE__, Symbol("@apart")) || include("apart.jl")

import ForwardDiff

const FD_CASES_INERTIAL = (h = 2000.0, rtol = 2.0e-4)
const FD_CASES_FAST = (h = 20.0, rtol = 2.0e-5)
const AD_RTOL = (2.0e-15, 1.0e-13, 1.0e-11, 1.0e-9, 1.0e-7)
const MAXORDER = 4
"Nesting depth of ForwardDiff through the generic evaluators, and through the public calls."
const AD_GENERIC_ORDER = nsample(1, MAXORDER)
const AD_PUBLIC_ORDER = nsample(2, MAXORDER)
"Number of epochs of the per-epoch assertions of check (a)."
const EPOCHS_EXACT = nsample(2, 12)

"Relative difference `|a - b| / |b|`; for `b == 0` the absolute difference."
function der_reldiff(a, b)
    nb = norm(b)
    return nb == 0 ? norm(a - b) : norm(a - b) / nb
end

"""
    fd_errors(jet, et, h, N) -> Vector{Float64}

For `jet(t) -> NTuple{N+1}` return, for k = 0..N-1, the relative difference between
order k+1 at `et` and the central difference of order k with step `h`.
"""
function fd_errors(jet, et::Float64, h::Float64, N::Int)
    @assert h > 0 && N >= 1
    j0 = jet(et); jp = jet(et + h); jm = jet(et - h)
    @assert length(j0) == N + 1
    return [der_reldiff((jp[k + 1] - jm[k + 1]) / (2h), j0[k + 2]) for k in 0:(N - 1)]
end

"The function `t -> d^N f / dt^N` by nested forward mode; `f` itself for `N == 0`."
ad_nth(f, ::Val{0}) = f
function ad_nth(f, ::Val{N}) where {N}
    g = ad_nth(f, Val(N - 1))
    return s -> ForwardDiff.derivative(g, s)
end

"""
    ad_jet(f, t, Val(N)) -> NTuple{N+1}

Nested forward-mode derivatives of `f` at `t`, orders 0 to `N`. Requires `0 <= N`.
"""
function ad_jet(f, t::Float64, ::Val{N}) where {N}
    @assert N isa Int && N >= 0
    jet = ntuple(k -> ad_nth(f, Val(k - 1))(t), Val(N + 1))
    @assert length(jet) == N + 1
    return jet
end

"Position through the generic evaluators (no analytical shortcut for a `Dual` epoch)."
generic_pos(ctx, targ, t, ref, obs) = invoke(
    Almanac.spk_jet,
    Tuple{Almanac.KernelSet, Int32, Real, Int32, Int32, Val{0}}, KernelSet(ctx),
    Int32(targ), t, Almanac.frame_id(KernelSet(ctx), ref), Int32(obs), Val(0)
)[1]

"Rotation through the generic evaluators (no analytical shortcut for a `Dual` epoch)."
function generic_rot(ctx, from, to, t)
    ks = KernelSet(ctx)
    return invoke(
        Almanac.frame_rotation, Tuple{Almanac.KernelSet, Int32, Int32, Real}, ks,
        Almanac.frame_id(ks, from), Almanac.frame_id(ks, to), t
    )
end

group("3. derivatives", Kernels.FULL_SET_FILES...) do
    rng = MersenneTwister(SEED + 3)
    set = Kernels.full_set()
    oracle_load(set)
    ctx = alm_context(set)
    epochs = record_safe_epochs(rng, 12)

    state_cases = [
        (301, 399, "J2000", FD_CASES_INERTIAL), (399, 10, "J2000", FD_CASES_INERTIAL),
        (10, 301, "J2000", FD_CASES_INERTIAL), (5, 399, "ECLIPJ2000", FD_CASES_INERTIAL),
        (199, 4, "J2000", FD_CASES_INERTIAL),
        (301, 399, "IAU_EARTH", FD_CASES_FAST), (10, 399, "IAU_EARTH", FD_CASES_FAST),
        (399, 301, "MOON_PA", FD_CASES_INERTIAL), (10, 301, "MOON_PA", FD_CASES_INERTIAL),
        (399, 301, "MOON_ME", FD_CASES_INERTIAL),
    ]

    @apart @testset "spkder: result types and consistency between orders" begin
        et = epochs[1]
        for N in 0:MAXORDER
            jet = spkder(ctx, 301, et, "J2000", 399, Val(N))
            @test jet isa NTuple{N + 1, SVector{3, Float64}}
        end
        # A lower order is a prefix of a higher order, in each class of frame.
        for (targ, obs, ref, _) in state_cases, et in epochs[1:nsample(1, 4)]
            full = spkder(ctx, targ, et, ref, obs, Val(MAXORDER))
            for N in 0:(MAXORDER - 1)
                part = spkder(ctx, targ, et, ref, obs, Val(N))
                @test all(isapprox(part[k], full[k]; rtol = 1.0e-13) for k in 1:(N + 1))
            end
        end
        # Name form equals the integer-ID form (the name form only resolves the names).
        @test spkder(ctx, "301", et, "IAU_EARTH", "399", Val(2)) ==
            spkder(ctx, 301, et, SPICE.namfrm("IAU_EARTH"), 399, Val(2))
    end

    # In these frames the `sxform` rate is the derivative of the rotation, so the velocity
    # of `spkezr` is order 1 to rounding.
    @apart @testset "spkder: orders 0 and 1 against the spkezr state" begin
        worst = 0.0
        for (targ, obs, ref, _) in state_cases, et in epochs[1:EPOCHS_EXACT]
            state, _ = spkezr(ctx, targ, et, ref, "NONE", obs)
            cstate, _ = SPICE.spkezr(string(targ), et, ref, "NONE", string(obs))
            r, v = spkder(ctx, targ, et, ref, obs, Val(1))
            @test r == state[SOneTo(3)]
            @test isapprox(v, state[SVector(4, 5, 6)]; rtol = 1.0e-14)
            (r0,) = spkder(ctx, targ, et, ref, obs, Val(0))
            @test isapprox(r0, r; rtol = 1.0e-14)
            worst = max(worst, der_reldiff(r, cstate[1:3]), der_reldiff(v, cstate[4:6]))
        end
        measured(@sprintf("  %-58s max=%.3e", "spkder orders 0, 1 against CSPICE, relative", worst))
        @test worst <= 1.0e-9
    end

    @apart @testset "spkder: order k+1 against the central difference of order k" begin
        for (targ, obs, ref, fd) in state_cases
            worst = zeros(MAXORDER)
            for et in epochs
                e = fd_errors(
                    t -> spkder(ctx, targ, t, ref, obs, Val(MAXORDER)), et, fd.h,
                    MAXORDER
                )
                worst .= max.(worst, e)
            end
            measured(
                @sprintf(
                    "  FD  %3d rel %3d %-11s h=%-6g orders 1..4: %s (tol %.0e)",
                    targ, obs, ref, fd.h, join((@sprintf("%.2e", w) for w in worst), " "),
                    fd.rtol
                )
            )
            @test all(<=(fd.rtol), worst)
        end
    end

    @apart @testset "spkder: nested ForwardDiff through the generic path" begin
        probe = spkpos(ctx, 301, ForwardDiff.Dual(epochs[1], 1.0), "J2000", "NONE", 399)[1]
        @test eltype(probe) <: ForwardDiff.Dual
        @test ForwardDiff.value.(probe) == spkpos(ctx, 301, epochs[1], "J2000", "NONE", 399)[1]
        # The light time of a Dual epoch has the value of the plain call. "LT+S"
        # takes that path; "NONE" is a guard.
        for et in epochs, (ref, ab) in (("J2000", "NONE"), ("IAU_EARTH", "LT+S"))
            d = ForwardDiff.Dual(et, 1.0)
            @test ForwardDiff.value(spkpos(ctx, 301, d, ref, ab, 399)[2]) == spkpos(ctx, 301, et, ref, ab, 399)[2]
            @test ForwardDiff.value(spkezr(ctx, 301, d, ref, ab, 399)[2]) == spkezr(ctx, 301, et, ref, ab, 399)[2]
        end
        for (targ, obs, ref, _) in state_cases
            generic = t -> generic_pos(ctx, targ, t, ref, obs)
            public = t -> spkpos(ctx, targ, t, ref, "NONE", obs)[1]
            for (label, order) in (("generic", AD_GENERIC_ORDER), ("public", AD_PUBLIC_ORDER))
                worst = zeros(order + 1)
                for et in epochs[1:6]
                    ad = label == "generic" ? collect(ad_jet(generic, et, Val(AD_GENERIC_ORDER))) :
                        collect(ad_jet(public, et, Val(AD_PUBLIC_ORDER)))
                    jet = spkder(ctx, targ, et, ref, obs, Val(MAXORDER))
                    worst .= max.(worst, [der_reldiff(jet[k], ad[k]) for k in 1:(order + 1)])
                end
                measured(
                    @sprintf(
                        "  AD %-7s %3d rel %3d %-11s orders 0..%d: %s", label, targ,
                        obs, ref, order, join((@sprintf("%.2e", w) for w in worst), " ")
                    )
                )
                @test all(worst[k] <= AD_RTOL[k] for k in 1:(order + 1))
            end
        end
        # The velocity part of spkezr with a Dual epoch carries the acceleration.
        et = epochs[2]
        acc = ForwardDiff.derivative(t -> spkezr(ctx, 301, t, "J2000", "NONE", 399)[1][SVector(4, 5, 6)], et)
        @test isapprox(acc, spkder(ctx, 301, et, "J2000", 399, Val(2))[3]; rtol = 1.0e-10)
    end

    rot_cases = [
        ("J2000", "IAU_EARTH", FD_CASES_FAST), ("IAU_EARTH", "J2000", FD_CASES_FAST),
        ("J2000", "IAU_MOON", FD_CASES_INERTIAL), ("J2000", "MOON_PA", FD_CASES_INERTIAL),
        ("MOON_ME", "ECLIPJ2000", FD_CASES_INERTIAL), ("IAU_EARTH", "MOON_PA", FD_CASES_FAST),
        ("IAU_MARS", "IAU_JUPITER", FD_CASES_FAST),
    ]

    @apart @testset "pxder: orders 0 and 1 are pxform and the sxform block" begin
        worst = 0.0
        for N in 0:MAXORDER
            @test pxder(ctx, "J2000", "IAU_EARTH", epochs[1], Val(N)) isa NTuple{N + 1, SMatrix{3, 3, Float64, 9}}
        end
        for (from, to, _) in rot_cases, et in epochs[1:EPOCHS_EXACT]
            R, dR = pxder(ctx, from, to, et, Val(1))
            X = sxform(ctx, from, to, et)
            @test isapprox(R, pxform(ctx, from, to, et); atol = 4eps())
            # `sxform` takes the PCK frame rate with the arithmetic of `tisbod_`, `pxder`
            # the derivative of the evaluated matrix: same function, rounded differently.
            @test der_reldiff(dR, X[SVector(4, 5, 6), SOneTo(3)]) <= 2.0e-15
            Xc = SPICE.sxform(from, to, et)
            worst = max(worst, der_reldiff(dR, Xc[4:6, 1:3]))
        end
        measured(@sprintf("  %-58s max=%.3e", "pxder order 1 against CSPICE sxform, relative", worst))
        # Measured 3.4e-16: the bound above.
        @test worst <= 2.0e-15
        # Between inertial frames every derivative is zero.
        jet = pxder(ctx, "J2000", "GALACTIC", epochs[1], Val(3))
        @test all(all(iszero, jet[k]) for k in 2:4)
    end

    @apart @testset "pxder: order k+1 against the central difference of order k" begin
        for (from, to, fd) in rot_cases
            worst = zeros(MAXORDER)
            for et in epochs
                e = fd_errors(t -> pxder(ctx, from, to, t, Val(MAXORDER)), et, fd.h, MAXORDER)
                worst .= max.(worst, e)
            end
            measured(
                @sprintf(
                    "  FD  %-11s to %-11s h=%-6g orders 1..4: %s (tol %.0e)", from,
                    to, fd.h, join((@sprintf("%.2e", w) for w in worst), " "), fd.rtol
                )
            )
            @test all(<=(fd.rtol), worst)
        end
    end

    @apart @testset "pxder: nested ForwardDiff through the generic path" begin
        for (from, to, _) in rot_cases
            generic = t -> generic_rot(ctx, from, to, t)
            public = t -> pxform(ctx, from, to, t)
            for (label, order) in (("generic", AD_GENERIC_ORDER), ("public", AD_PUBLIC_ORDER))
                worst = zeros(order + 1)
                for et in epochs[1:6]
                    ad = label == "generic" ? collect(ad_jet(generic, et, Val(AD_GENERIC_ORDER))) :
                        collect(ad_jet(public, et, Val(AD_PUBLIC_ORDER)))
                    jet = pxder(ctx, from, to, et, Val(MAXORDER))
                    worst .= max.(worst, [der_reldiff(jet[k], ad[k]) for k in 1:(order + 1)])
                end
                measured(
                    @sprintf(
                        "  AD %-7s %-11s to %-11s orders 0..%d: %s", label, from, to,
                        order, join((@sprintf("%.2e", w) for w in worst), " ")
                    )
                )
                @test all(worst[k] <= AD_RTOL[k] for k in 1:(order + 1))
            end
        end
        # pxder with a Dual epoch: the partial of order k is order k+1.
        et = epochs[3]
        jd = pxder(ctx, "J2000", "IAU_EARTH", ForwardDiff.Dual(et, 1.0), Val(2))
        jp = pxder(ctx, "J2000", "IAU_EARTH", et, Val(3))
        @test all(ForwardDiff.value.(jd[k]) == jp[k] for k in 1:3)
        @test all(ForwardDiff.partials.(jd[k], 1) == jp[k + 1] for k in 1:3)
        # `sxform` with a Dual epoch has the value of the plain `sxform` (rate
        # block as in `tisbod_`). The partials of the rotation block are order 1 of `pxder`.
        Xd = sxform(ctx, "J2000", "IAU_EARTH", ForwardDiff.Dual(et, 1.0))
        @test ForwardDiff.value.(Xd) == sxform(ctx, "J2000", "IAU_EARTH", et)
        @test ForwardDiff.partials.(Xd[SOneTo(3), SOneTo(3)], 1) == jp[2]
        j1 = pxder(ctx, "J2000", "IAU_EARTH", ForwardDiff.Dual(et, 1.0), Val(1))
        @test ForwardDiff.value.(j1[2]) == jp[2]
    end

    @apart @testset "calls without derivatives refuse a Dual epoch" begin
        # Limbpt, termpt, tangpt, occult, et2lst and fovtrg take a plain epoch,
        # so a Dual epoch throws SpiceError(:badarg).
        t = ForwardDiff.Dual(epochs[1], 1.0)
        z = [0.0, 0.0, 1.0]
        calls = (
            () -> limbpt(
                ctx, "TANGENT/ELLIPSOID", 399, t, "IAU_EARTH", "NONE", "CENTER", 301,
                z, 1.0, 1, 0.0, 0.0, 1
            ),
            () -> termpt(
                ctx, "UMBRAL/TANGENT/ELLIPSOID", 10, 399, t, "IAU_EARTH", "NONE",
                "CENTER", 301, z, 1.0, 1, 0.0, 0.0, 1
            ),
            () -> tangpt(
                ctx, "ELLIPSOID", 399, t, "IAU_EARTH", "NONE", "TANGENT POINT", 301,
                "J2000", z
            ),
            () -> occult(
                ctx, 301, "ELLIPSOID", "IAU_MOON", 10, "ELLIPSOID", "IAU_SUN", "NONE",
                399, t
            ),
            () -> et2lst(ctx, t, 399, 0.0, "PLANETOCENTRIC"),
            () -> fovtrg(ctx, -999, 301, "POINT", " ", "NONE", 399, t),
        )
        @test all(f -> throws_kind(f, :badarg), calls)
    end

    @apart @testset "Taylor power with a whole float exponent at a zero base" begin
        # Regression: x^2.0 at x = 0 gave NaN derivatives through exp(y log x).
        x = Almanac.taylor_var(0.0, Val(3))
        @test Almanac.derivatives(x^2.0) == Almanac.derivatives(x^2)
    end

    @apart @testset "jet orders above 18" begin
        # Regression: order 19 gave a raw ArgumentError from inside the evaluator.
        @test throws_kind(() -> spkder(ctx, 301, 0.0, "J2000", "LT+S", 399, Val(19)), :badarg)
        @test throws_kind(() -> pxder(ctx, "J2000", "IAU_EARTH", 0.0, Val(19)), :badarg)
    end

    @apart @testset "tipbod over PCK type 3: the derivative of the rotation" begin
        # Regression: ForwardDiff of tipbod gave the angular-velocity series of the segment
        # (here 5 deg/s against a W of 1 deg/s) for the derivative of the rotation.
        p = joinpath(mktempdir(), "t3.bpc")
        h = pckopn(p, "t3")
        w = pck03b(h, "spin", 3000, "J2000", 0.0, 100.0, 1)
        pck03a(w, [50.0, 50.0, -90.0, 0.0, 90.0, 0.0, 50.0, 50.0, 0.0, 0.0, 0.0, 0.0, 5.0, 0.0], [0.0])
        pck03e(w)
        pckcls(h)
        c = SpiceContext()
        furnsh(c, p)
        d = ForwardDiff.derivative(t -> tipbod(c, "J2000", 3000, t), 30.0)
        @test d ≈ ForwardDiff.derivative(t -> pxform(c, "J2000", "ITRF93", t), 30.0) rtol = 1.0e-12
    end
end

FULL || @eval Base.Experimental.@optlevel -1    # the level of the session again
