module AlmanacAdaptExt

using Almanac: EphemerisTable, RotationTable
import Adapt

# Adapts the coefficient array of an ephemeris table to another array type: `adapt(CuArray,
# tab)` gives an `isbits` GPU table; `cu(tab)` also converts to `Float32`.
Adapt.adapt_structure(to, tab::EphemerisTable) = EphemerisTable(
    Adapt.adapt(to, tab.coef),
    tab.t0, tab.dt, tab.nint, tab.ncoef, tab.target, tab.observer, tab.frame, tab.maxerr
)
Adapt.adapt_structure(to, tab::RotationTable) = RotationTable(
    Adapt.adapt(to, tab.coef),
    tab.t0, tab.dt, tab.nint, tab.ncoef, tab.from, tab.to, tab.maxerr
)

end # module
