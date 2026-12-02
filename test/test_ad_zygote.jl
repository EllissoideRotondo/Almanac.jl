# Group: automatic differentiation with Zygote, which reads the ChainRulesCore rules.
# See `adfixtures.jl` for the behaviours and the tolerances. Run time of the group (default
# tier, `test/parallel.jl` with 8 threads): 75 s.
isdefined(@__MODULE__, :ad_check) || include("adfixtures.jl")

import Zygote
using ADTypes: AutoZygote

group("ad zygote", Kernels.FULL_SET_FILES..., Kernels.GM_TPC) do
    ctx, epochs, default, full = ad_setup()
    # `deltet` runs by default here: Zygote returned `nothing` for its zero derivative.
    # The exhaustive run covers the other defects that Zygote showed (the 6 by 6
    # builders, and `subslr`, whose ForwardDiff derivative held the moving sub-solar
    # point fixed in the light time to the Sun); in the default run they would add 90 s.
    ad_check(
        "Zygote", AutoZygote(), ctx, epochs, default, full;
        gradient = true, batched = false, nested = true,
        promote = ("deltet",)
    )
    return nothing
end
