# Group: AD with the tracked numbers of ReverseDiff and Tracker (see `adfixtures.jl`).
# ReverseDiff runs without a compiled tape, which keeps the branches of its first epoch.
isdefined(@__MODULE__, :ad_check) || include("adfixtures.jl")

import ReverseDiff, Tracker
using ADTypes: AutoReverseDiff, AutoTracker

group("ad tracked", Kernels.FULL_SET_FILES..., Kernels.GM_TPC) do
    ctx, epochs, default, full = ad_setup()
    # Tracker has no arithmetic between a `Dual` and a `TrackedReal`: ForwardDiff runs over
    # ReverseDiff only.
    for (bname, backend, nested) in (
            ("ReverseDiff", AutoReverseDiff(), true),
            ("Tracker", AutoTracker(), false),
        )
        ad_check(
            bname, backend, ctx, epochs, default, full;
            gradient = true, batched = false, nested
        )
        @testset "$bname: a plain-epoch call refuses a tracked epoch" begin
            lst(t) = et2lst(ctx, t, 399, 0.0, "PLANETOCENTRIC")[1]
            @test throws_kind(() -> DI.derivative(lst, backend, epochs[1]), :badarg)
        end
    end
    # Regression: the batch methods of the tables lost the tape of Tracker.
    @testset "Tracker: batch table methods" begin
        t0, t1 = extrema(epochs)
        tab = ephemeris_table(ctx, "MOON", t0 - 1.0e5, t1 + 1.0e5, "J2000", "NONE", "EARTH")
        f(ts) = sum(sum, table_position(tab, ts))
        ref = ForwardDiff.gradient(f, epochs)
        @test ad_reldiff(Tracker.data(Tracker.gradient(f, epochs)[1]), ref) <= AD_BACKEND_RTOL
    end
    # Regression: ReverseDiff over ForwardDiff gave a second derivative of 0, because the
    # tracked value of the `Dual` epoch was taken as a constant.
    @testset "ReverseDiff over ForwardDiff" begin
        f(t) = spkpos(ctx, "MOON", t, "J2000", "NONE", "EARTH")[1][1]
        t = epochs[1]
        ref = ForwardDiff.derivative(s -> ForwardDiff.derivative(f, s), t)
        d2 = DI.second_derivative(f, DI.SecondOrder(AutoReverseDiff(), AutoForwardDiff()), t)
        @test ad_reldiff(d2, ref) <= AD_BACKEND_RTOL2
    end
    return nothing
end
