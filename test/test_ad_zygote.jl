# Group: automatic differentiation with Zygote, which reads the ChainRulesCore rules (see
# `adfixtures.jl`).
isdefined(@__MODULE__, :ad_check) || include("adfixtures.jl")

import Zygote
using ADTypes: AutoZygote

group("ad zygote", Kernels.FULL_SET_FILES..., Kernels.GM_TPC) do
    ctx, epochs, default, full = ad_setup()
    # `deltet` runs by default: Zygote returned `nothing` for its zero derivative. The exhaustive
    # run covers the other Zygote defects (the 6 by 6 builders, `subslr`).
    ad_check(
        "Zygote", AutoZygote(), ctx, epochs, default, full;
        gradient = true, batched = false, nested = true,
        promote = ("deltet",)
    )
    return nothing
end
