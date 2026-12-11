# Group: automatic differentiation with Zygote, which reads the ChainRulesCore rules (see
# `adfixtures.jl`).
isdefined(@__MODULE__, :ad_check) || include("adfixtures.jl")

import Zygote
using ADTypes: AutoZygote

group("ad zygote", Kernels.FULL_SET_FILES..., Kernels.GM_TPC) do
    ctx, epochs, default, full = ad_setup()
    # `deltet` runs by default: Zygote returned `nothing` for its zero derivative. The
    # exhaustive run covers the other Zygote defects (the 6 by 6 builders, `subslr`).
    ad_check(
        "Zygote", AutoZygote(), ctx, epochs, default, full;
        gradient = true, batched = false, nested = true,
        promote = ("deltet",)
    )
    # Regression: one Newton step after the root solve of `nearpt` was one too few for
    # ForwardDiff over Zygote (second derivative 2e-5 relative off).
    near(t) = sum(subpnt(ctx, "NEAR POINT/ELLIPSOID", "EARTH", t, "IAU_EARTH", "NONE", "MOON")[1])
    t = epochs[1]
    ref = ForwardDiff.derivative(s -> ForwardDiff.derivative(near, s), t)
    d2 = DI.second_derivative(near, DI.SecondOrder(AutoForwardDiff(), AutoZygote()), t)
    @test ad_reldiff(d2, ref) <= AD_BACKEND_RTOL2
    # Regression: the Kepler equations of `evsgp4` and `eqncpv` took no Newton step for
    # `Float64`, so Zygote lost the derivative of the root.
    lines = [
        "1 25544U 98067A   25060.50000000  .00016717  00000-0  10270-3 0  9006",
        "2 25544  51.6400 208.9163 0006317  69.9862  25.2906 15.50000000123456",
    ]
    geophs = [1.082616e-3, -2.53881e-6, -1.65597e-6, 7.43669161e-2, 120.0, 78.0, 6378.135, 1.0]
    ep, el = getelm(ctx, 1950, lines)
    eqel = [24420.0, 0.1, -0.05, 0.3, 0.02, -0.1, 1.0e-6, 1.1e-4, 2.0e-6]
    for f in (s -> evsgp4(ctx, s, geophs, el)[1], s -> eqncpv(s, ep - 1.0e5, eqel, 0.1, 1.2)[1])
        @test ad_reldiff(Zygote.gradient(f, ep + 3000.0)[1], ForwardDiff.derivative(f, ep + 3000.0)) <= AD_BACKEND_RTOL
    end
    return nothing
end
