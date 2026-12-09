# Loops shared by the benchmark scripts; the script loads Almanac and SPICE. Every loop
# sums one component (`k`, a linear index, where given), so the calls are not removed.

# `abcorr === nothing` calls the geometric `spkder`.
function loop_alm_spkder(ctx, epochs, targ, ref, abcorr, obs, v::Val{N}) where {N}
    acc = 0.0
    for et in epochs
        jet = abcorr === nothing ? spkder(ctx, targ, et, ref, obs, v) :
            spkder(ctx, targ, et, ref, abcorr, obs, v)
        acc += jet[N + 1][1]
    end
    return acc
end
function loop_cspice_ezr(epochs, targ, ref, abcorr, obs)
    acc = 0.0
    for et in epochs
        s, _ = SPICE.spkezr(targ, et, ref, abcorr, obs)
        acc += s[1]
    end
    return acc
end
function loop_cspice_geo(epochs, targ, ref, obs, k)
    acc = 0.0
    for et in epochs
        s, _ = SPICE.spkgeo(targ, et, ref, obs)
        acc += s[k]
    end
    return acc
end
function loop_cspice_pxform(epochs, from, to, k)
    acc = 0.0
    for et in epochs
        acc += SPICE.pxform(from, to, et)[k]
    end
    return acc
end
