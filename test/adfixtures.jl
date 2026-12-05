# Groups `ad_enzyme`, `ad_mooncake`, `ad_zygote` and `ad_tracked`: the derivatives of the AD
# backends other than ForwardDiff equal the ForwardDiff derivatives, to the rounding of the
# chain rule; `subpnt` and `sincpt` amplify it by about 60 and order 2 more, so those cases
# have looser tolerances.

import ForwardDiff
import DifferentiationInterface as DI
using ADTypes: AutoForwardDiff

const AD_BACKEND_RTOL = 1.0e-13
const AD_BACKEND_RTOL2 = 1.0e-11
const AD_BACKEND_RTOL_RAY = 1.0e-12

"Tolerance of the first derivative of the case `cname` (see the header)."
ad_rtol(cname) = cname in ("subpnt", "sincpt") ? AD_BACKEND_RTOL_RAY : AD_BACKEND_RTOL

"Relative difference `|a - b| / |b|`; for `b == 0` the absolute difference."
ad_reldiff(a, b) = (nb = norm(b); nb == 0 ? norm(a - b) : norm(a - b) / nb)

# Weights that fold a vector or matrix result into one number.
const W3 = SVector(0.3, -0.5, 0.8)
const W6 = SVector(0.3, -0.5, 0.8, 1.0e3, -2.0e3, 4.0e3)
const W33 = SMatrix{3, 3}(0.1, -0.2, 0.3, 0.4, -0.5, 0.6, -0.7, 0.8, 0.9)
const W66 = SMatrix{6, 6}(ntuple(k -> sin(1.0 * k), 36))

# Sum from left to right: `dot` of a static `Float64` vector fuses operations, which changed
# `prop2b` by 9e-16 relative. This sum keeps the plain value bit for bit.
wsum(w, x) = sum(w .* x)

"""
    ad_cases(ctx, tab, rtab, ray) -> (default, full)

Scalar functions of the epoch, by name. The default cases reach each derivative point
of `src/ad.jl` once: `spk_jet` (orders 0 and 2), `abcorr_position`, `abcorr_state`,
`abcorr_jet`, `frame_rotation` (PCK, binary PCK and dynamic frames, and `pxfrm2`),
`frame_jet` (`sxform`), `_exact_frame_jet` (`pxder`), the
points of the chain plans of the prepared queries, the
geometry of `subpnt`, the time scales, the tables and lookups by name; and the two root solvers that run on plain
numbers, that of `nearpt` (`subpnt` with `NEAR POINT`) and that of `prop2b`, whose
derivative a `Float64` takes through `_ad_pin`. The full cases add the other calls of
the list in the manual, `subslr` with `NEAR POINT`, `conics` and the 6 by 6 builders of
the state transformations, a dynamic frame, and a body and a frame given by functions.
"""
function ad_cases(ctx, tab, rtab, ray)
    # Prepared queries with chain plans.
    qs = state_query(ctx, "MOON", "J2000", "NONE", "EARTH")
    qr = rotation_query(ctx, "J2000", "MOON_PA")
    qx = rotation_query(ctx, "J2000", "IAU_EARTH")
    default = [
        "spkpos NONE J2000" => t -> wsum(W3, spkpos(ctx, "MOON", t, "J2000", "NONE", "EARTH")[1]),
        "spkpos LT+S IAU_EARTH" => t -> wsum(W3, spkpos(ctx, "MOON", t, "IAU_EARTH", "LT+S", "EARTH")[1]),
        "spkezr CN+S state, lt" => t -> (
            s = spkezr(ctx, "MARS BARYCENTER", t, "ECLIPJ2000", "CN+S", "EARTH");
            wsum(W6, s[1]) + 1.0e6 * s[2]
        ),
        "spkder LT order 2" => t -> wsum(W3, spkder(ctx, "MOON", t, "J2000", "LT", "EARTH", Val(2))[3]),
        "spkder NONE order 2" => t -> wsum(W3, spkder(ctx, "MOON", t, "J2000", "EARTH", Val(2))[3]),
        "pxform MOON_PA" => t -> sum(W33 .* pxform(ctx, "J2000", "MOON_PA", t)),
        "pxform AD_GSE" => t -> sum(W33 .* pxform(ctx, "J2000", "AD_GSE", t)),
        # pxfrm2: `_m_mxm` after two derivative points (Zygote failed on the SMatrix tuple
        # constructor)
        "pxfrm2" => t -> sum(W33 .* pxfrm2(ctx, "IAU_EARTH", "J2000", t, t - 2.0)),
        "pxder order 1" => t -> sum(W33 .* pxder(ctx, "J2000", "IAU_EARTH", t, Val(1))[2]),
        "state_query NONE" => t -> (s = qs(t); wsum(W6, s[1]) + 1.0e6 * s[2]),
        "rotation_query MOON_PA" => t -> sum(W33 .* qr(t)),
        "sxform of rotation_query" => t -> sum(sxform(qx, t)[SVector(4, 5, 6), SVector(1, 2, 3)] .* W33),
        "sxform IAU_EARTH" => t -> sum(sxform(ctx, "J2000", "IAU_EARTH", t)[SVector(4, 5, 6), SVector(1, 2, 3)] .* W33),
        "subpnt" => t -> wsum(W3, subpnt(ctx, "INTERCEPT/ELLIPSOID", "EARTH", t, "IAU_EARTH", "LT+S", "MOON")[1]),
        "unitim" => t -> unitim(ctx, t, "ET", "TDT"),
        "table_position" => t -> wsum(W3, table_position(tab, t)),
        "subpnt NEAR POINT" => t -> wsum(W3, subpnt(ctx, "NEAR POINT/ELLIPSOID", "EARTH", t, "IAU_EARTH", "LT+S", "MOON")[1]),
        # dt = t / 1e7; the factor 1e5 gives the derivative the size of the others in the
        # sum
        "prop2b" => t -> 1.0e5 * wsum(W6, prop2b(1.0, SVector(1.0, 0.0, 0.0, 0.0, 1.1, 0.1), 1.0e-7 * t)),
        # lookups by name and a parsed epoch inside the function (64 s, within the margin
        # of the epochs)
        "lookups" => t -> 1.0e6 * bodvrd(ctx, "EARTH", "GM")[1] / norm(
            spkpos(ctx, bodn2c(ctx, "MOON"), t + str2et(ctx, "2000-01-01T12:00:00"), "J2000", "NONE", "EARTH")[1]
        ),
        # Regressions: tisbod bypassed the derivative points, xfmsta built static arrays
        # from tuples, and string checks and settings were not constants.
        "tisbod, xfmsta, ltime, settings" => t -> sum(W66 .* tisbod(ctx, "J2000", 399, t)) +
            1.0e-5 * xfmsta(spkezr(ctx, "MOON", t, "J2000", "NONE", "EARTH")[1], "RECTANGULAR", "LATITUDINAL", " ")[1] +
            1.0e3 * ltime(ctx, t, 399, "->", 301)[2] + 1.0e-30 * (ktotal(ctx) + dskgtl(ctx, 1)),
    ]
    full = [
        "spkgeo" => t -> wsum(W6, spkgeo(ctx, 301, t, "J2000", 399)[1]),
        "spkezr XCN+S" => t -> wsum(W6, spkezr(ctx, "MOON", t, "IAU_EARTH", "XCN+S", "EARTH")[1]),
        "pxder order 2" => t -> sum(W33 .* pxder(ctx, "J2000", "IAU_EARTH", t, Val(2))[3]),
        # These weights keep the terms from cancelling (with `W3` they cancel to 1/12 and
        # 1/500).
        "sincpt" => t -> wsum(SVector(-0.3, 0.5, 0.8), sincpt(ctx, "ELLIPSOID", "EARTH", t, "IAU_EARTH", "CN+S", "MOON", "J2000", ray(t))[1]),
        "spkcpo" => t -> wsum(
            W6, spkcpo(
                ctx, "MOON", t, "J2000", "OBSERVER", "LT+S",
                SVector(1000.0, 2000.0, 3000.0), "EARTH", "IAU_EARTH"
            )[1]
        ),
        "ilumin" => t -> wsum(
            SVector(1.0, 2.0, 0.5), SVector(
                ilumin(
                    ctx, "ELLIPSOID", "EARTH", t, "IAU_EARTH", "LT+S", "MOON",
                    SVector(6378.0, 0.0, 0.0)
                )[3:5]...
            )
        ),
        "phaseq" => t -> phaseq(ctx, t, "MOON", "SUN", "EARTH", "LT+S"),
        "deltet" => t -> deltet(ctx, t, "ET"),
        "table_rotation" => t -> sum(W33 .* table_rotation(rtab, t)),
        "subslr NEAR POINT" => t -> wsum(W3, subslr(ctx, "NEAR POINT/ELLIPSOID", "MOON", t, "IAU_MOON", "LT+S", "EARTH")[1]),
        "conics" => t -> 1.0e5 * wsum(W6, conics(SVector(1.0, 0.2, 0.3, 0.4, 0.5, 0.6, 0.0, 1.0), 1.0e-7 * t)),
        # 6 by 6 builders (Zygote failed on a tuple of 36 elements) and the factorization of
        # m2eul
        "6 by 6 builders" => t -> (
            x = eul2xf(SVector(3.0e-8 * t, 0.2, 0.3, 3.0e-8, 1.0e-3, 2.0e-3), 3, 1, 3);
            sum(W66 .* xpose6(invstm(Matrix(x)))) + sum(xf2eul(x, 3, 1, 3)[1])
        ),
        # a dynamic frame and the two kinds of provider
        "dynamic frame" => t -> sum(W66 .* sxform(ctx, "J2000", "AD_GSE", t)),
        "providers" => t -> wsum(W6, spkezr(ctx, "AD_PROBE", t, "AD_SPIN", "LT+S", "EARTH")[1]),
    ]
    return default, full
end

"""
    ad_combined(cases) -> function

The sum of the case functions `cases`: one function of the epoch for a backend to
compile, which passes through every derivative point that the cases reach.
"""
function ad_combined(cases)
    fs = Tuple(map(last, cases))    # a tuple, so that the sum is type-stable
    return t -> sum(map(f -> f(t), fs))
end

"Context, epochs, tables and the ray of `sincpt` of the AD groups."
function ad_setup()
    rng = MersenneTwister(SEED + 61)
    ctx = neo_context([Kernels.full_set()..., Kernels.GM_TPC])    # GM_TPC for `orbit`
    epochs = record_safe_epochs(rng, nsample(1, 4); span = 3.0e8)
    t0, t1 = extrema(epochs)
    ad_providers!(ctx, t0 - 1.0e5, t1 + 1.0e5)
    tab = ephemeris_table(ctx, "MOON", t0 - 1.0e5, t1 + 1.0e5, "J2000", "NONE", "EARTH")
    rtab = rotation_table(ctx, "J2000", "IAU_EARTH", t0 - 1.0e5, t1 + 1.0e5)
    # A ray from the Moon to the center of the Earth at each epoch, constant in `t`.
    dirs = [spkpos(ctx, "EARTH", t, "J2000", "NONE", "MOON")[1] for t in epochs]
    ray(t) = dirs[findfirst(==(Almanac.primal(t)), epochs)]
    return ctx, epochs, ad_cases(ctx, tab, rtab, ray)...
end

"""
    ad_providers!(ctx, t0, t1) -> Nothing

Add to `ctx` a TWO-VECTOR dynamic frame `AD_GSE` (X toward the Sun from the Earth, Y
along the velocity of the Earth relative to the Sun), a body `AD_PROBE` that a function
gives on a circular orbit about the Earth over `[t0, t1]`, and a frame `AD_SPIN` that a
function gives, turning about Z relative to J2000.
"""
function ad_providers!(ctx, t0, t1)
    lmpool(
        ctx, [
            "FRAME_AD_GSE = 1850101", "FRAME_1850101_NAME = 'AD_GSE'",
            "FRAME_1850101_CLASS = 5", "FRAME_1850101_CLASS_ID = 1850101",
            "FRAME_1850101_CENTER = 399", "FRAME_1850101_RELATIVE = 'J2000'",
            "FRAME_1850101_DEF_STYLE = 'PARAMETERIZED'", "FRAME_1850101_FAMILY = 'TWO-VECTOR'",
            "FRAME_1850101_PRI_AXIS = 'X'", "FRAME_1850101_PRI_VECTOR_DEF = 'OBSERVER_TARGET_POSITION'",
            "FRAME_1850101_PRI_OBSERVER = 'EARTH'", "FRAME_1850101_PRI_TARGET = 'SUN'",
            "FRAME_1850101_PRI_ABCORR = 'NONE'", "FRAME_1850101_SEC_AXIS = 'Y'",
            "FRAME_1850101_SEC_VECTOR_DEF = 'OBSERVER_TARGET_VELOCITY'",
            "FRAME_1850101_SEC_OBSERVER = 'SUN'", "FRAME_1850101_SEC_TARGET = 'EARTH'",
            "FRAME_1850101_SEC_ABCORR = 'NONE'", "FRAME_1850101_SEC_FRAME = 'J2000'",
        ]
    )
    # 7000 km, period about 6e3 s
    add_ephemeris!(ctx, "AD_PROBE", 399, "J2000", t0, t1; bodies = ["AD_PROBE" => -1_400_101]) do t
        local w = 1.0e-3
        local c = cos(w * t)
        local sn = sin(w * t)
        [7000.0 * c, 7000.0 * sn, 100.0, -7.0 * sn, 7.0 * c, 0.0]
    end
    # period about 6e4 s
    add_frame!(ctx, "AD_SPIN", 1_400_101, 399, "J2000") do t
        local c = cos(1.0e-4 * t)
        local sn = sin(1.0e-4 * t)
        [c -sn 0; sn c 0; 0 0 1]
    end
    return nothing
end

"""
    ad_check(bname, backend, ctx, epochs, default, full; gradient, batched, nested,
        combine=true, skip=(), promote=())

The test sets of one backend: first derivatives and values (in the default run the
combined function, or with `combine=false` each default case on its own; in the
exhaustive run every case on its own; `skip` names default cases that the default run
leaves out, and `promote` full cases that it adds), and, as the flags say, the
gradient over four epochs, a pushforward of two tangents, and the second derivative with
ForwardDiff over the backend.
"""
function ad_check(
        bname, backend, ctx, epochs, default, full; gradient::Bool,
        batched::Bool, nested::Bool, combine::Bool = true, skip = (), promote = ()
    )
    pos(t) = spkpos(ctx, "MOON", t, "IAU_EARTH", "LT+S", "EARTH")[1]
    range_km(t) = norm(pos(t))
    @testset "$bname" begin
        mine = vcat(filter(c -> !(first(c) in skip), default), filter(c -> first(c) in promote, full))
        cases = FULL ? vcat(default, full) : combine ? ["combined" => ad_combined(mine)] : mine
        @testset "first derivatives" begin
            worst = 0.0
            # one test set per case, so that an error does not end the loop
            @testset "$cname" for (cname, f) in cases
                for t in epochs
                    ref = ForwardDiff.derivative(f, t)
                    y, d = DI.value_and_derivative(f, backend, t)
                    err = ad_reldiff(d, ref)
                    worst = max(worst, err)
                    @test err <= ad_rtol(cname) || (@info "derivative" bname cname t d ref; false)
                    @test Almanac.primal(y) == f(t)    # the closures sum with `wsum`
                end
            end
            measured(
                @sprintf(
                    "  %-18s %2d function(s), max relative difference to ForwardDiff %.2e",
                    bname, length(cases), worst
                )
            )
        end
        if batched
            @testset "batched forward" begin
                d = ForwardDiff.derivative(range_km, epochs[1])
                dd = DI.pushforward(range_km, backend, epochs[1], (1.0, 2.0))
                @test ad_reldiff(collect(dd), [d, 2d]) <= AD_BACKEND_RTOL
            end
        end
        if gradient
            @testset "gradient" begin
                ts = collect(epochs[1] .+ 86400.0 .* (0:3))
                total(x) = sum(range_km, x)
                @test ad_reldiff(DI.gradient(total, backend, ts), ForwardDiff.gradient(total, ts)) <= AD_BACKEND_RTOL
            end
        end
        if nested
            @testset "second derivative" begin
                t = epochs[1]
                ref = ForwardDiff.derivative(s -> ForwardDiff.derivative(range_km, s), t)
                d2 = DI.second_derivative(range_km, DI.SecondOrder(AutoForwardDiff(), backend), t)
                @test ad_reldiff(d2, ref) <= AD_BACKEND_RTOL2
            end
        end
    end
    return nothing
end
