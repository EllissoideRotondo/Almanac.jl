# Group: AD with Enzyme, forward and reverse mode (see `adfixtures.jl`). Enzyme 0.13 on Julia 1.13
# aborts on a forward Jacobian of an allocating function (so a pushforward of two tangents is
# used) and cannot differentiate a `Dual` in reverse mode; the combined function is declared
# constant (`function_annotation=Enzyme.Const`). The default run omits the cases that Enzyme
# differentiates without a rule (`subpnt`, `unitim`, `table_position`, `subpnt NEAR POINT`; 9.5
# min and 4.4 GB).
isdefined(@__MODULE__, :ad_check) || include("adfixtures.jl")

import Enzyme
using ADTypes: AutoEnzyme

group("ad enzyme", Kernels.FULL_SET_FILES..., Kernels.GM_TPC) do
    ctx, epochs, default, full = ad_setup()
    skip = ("subpnt", "unitim", "table_position", "subpnt NEAR POINT")
    ad_check(
        "Enzyme forward", AutoEnzyme(; mode = Enzyme.Forward, function_annotation = Enzyme.Const), ctx, epochs, default, full;
        gradient = false, batched = true, nested = true, skip
    )
    rev = AutoEnzyme(; mode = Enzyme.Reverse, function_annotation = Enzyme.Const)
    ad_check(
        "Enzyme reverse", rev, ctx, epochs, default, full;
        gradient = true, batched = false, nested = false, skip
    )
    @testset "Enzyme reverse refuses a Dual epoch" begin
        f(t) = norm(spkpos(ctx, "MOON", t, "IAU_EARTH", "LT+S", "EARTH")[1])
        @test_throws ArgumentError DI.second_derivative(
            f, DI.SecondOrder(AutoForwardDiff(), rev),
            epochs[1]
        )
    end
    return nothing
end
