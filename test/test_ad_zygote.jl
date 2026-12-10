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
    return nothing
end
