# Group: automatic differentiation with Mooncake, forward and reverse mode (see
# `adfixtures.jl`). Mooncake takes no `Dual` argument, so ForwardDiff does not run over it.
isdefined(@__MODULE__, :ad_check) || include("adfixtures.jl")

import Mooncake
using ADTypes: AutoMooncake, AutoMooncakeForward

group("ad mooncake", Kernels.FULL_SET_FILES..., Kernels.GM_TPC) do
    ctx, epochs, default, full = ad_setup()
    ad_check(
        "Mooncake forward", AutoMooncakeForward(), ctx, epochs, default, full;
        gradient = false, batched = true, nested = false
    )
    ad_check(
        "Mooncake reverse", AutoMooncake(), ctx, epochs, default, full;
        gradient = true, batched = false, nested = false
    )
    # Regression: one Newton step after the root solve of `prop2b` made the second
    # derivative of Mooncake forward over reverse 50 percent off.
    @testset "Mooncake forward over reverse" begin
        x0 = SVector(1.0e4, 2.0e3, -3.0e3, 0.1, 0.2, -0.3)
        f(t) = prop2b(398600.4418, x0, t)[1][1]
        so = DI.SecondOrder(AutoMooncakeForward(), AutoMooncake())
        # Mooncake 0.5.1, the lower bound, cannot take `log` of a product forward over reverse.
        supported = try
            DI.second_derivative(t -> log(t * t), so, 2.0)
            true
        catch
            false
        end
        if supported
            ref = ForwardDiff.derivative(s -> ForwardDiff.derivative(f, s), 1234.5)
            @test ad_reldiff(DI.second_derivative(f, so, 1234.5), ref) <= AD_BACKEND_RTOL2
        else
            @test_skip false
        end
    end
    return nothing
end
