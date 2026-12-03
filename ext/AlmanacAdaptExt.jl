module AlmanacAdaptExt

using Almanac: EphemerisTable, RotationTable
import Adapt

# Adapt the coefficient array of an ephemeris table to another array type, so that
# `adapt(CuArray, tab)` gives a GPU table that CUDA.jl converts to an `isbits` value in a
# kernel. `cu(tab)` also converts the coefficients to `Float32`.
Adapt.adapt_structure(to, tab::EphemerisTable) = EphemerisTable(
    Adapt.adapt(to, tab.coef),
    tab.t0, tab.dt, tab.nint, tab.ncoef, tab.target, tab.observer, tab.frame, tab.maxerr
)
Adapt.adapt_structure(to, tab::RotationTable) = RotationTable(
    Adapt.adapt(to, tab.coef),
    tab.t0, tab.dt, tab.nint, tab.ncoef, tab.from, tab.to, tab.maxerr
)

end # module
