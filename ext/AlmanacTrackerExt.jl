module AlmanacTrackerExt

using Almanac
using Tracker: Tracker, TrackedArray, TrackedReal

# A `TrackedReal` epoch takes the jet at the plain epoch and assembles the tracked result
# (see `src/ad.jl`), so the tape holds a few operations per query.

Almanac.primal(x::TrackedReal) = Almanac.primal(Tracker.data(x))
Almanac._ad_order(::Type{<:TrackedReal{V}}) where {V} = 1 + Almanac._ad_order(V)

Almanac.@_ad_epoch_methods TrackedReal

# The broadcast of Tracker drops the tape when the elements are not numbers, so the
# batch methods of the tables broadcast over the tracked elements instead.
Almanac._tab_batch(f, tab, ets::TrackedArray) = Almanac._tab_batch(f, tab, map(identity, ets))

end # module
