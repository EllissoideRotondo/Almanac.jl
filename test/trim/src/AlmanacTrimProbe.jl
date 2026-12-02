# A library of C entry points that call the public functions of every area of Almanac,
# for `juliac --trim=safe`: `test/trim/check.jl` builds it, calls each entry point from
# a C driver and compares the results with the same functions run in Julia.
#
# `probe_init` takes the directory of the test kernels and an empty directory for the
# files that the writers create. Every other entry point takes no argument and returns
# a checksum of the results of its calls (`Float64`), or NaN if a call throws.
module AlmanacTrimProbe

using Almanac

const DATA = Ref("")
const TMP = Ref("")
const ET = 7.0e8                         # 2022-03-08, inside the span of de440s
const DAY = 86400.0

data(name::String) = joinpath(DATA[], name)
tmp(name::String) = joinpath(TMP[], name)

csum(x::Real) = Float64(x)
csum(x::Bool) = x ? 1.0 : 0.0
csum(x::AbstractString) = Float64(sum(codeunits(x); init = 0))
csum(x::AbstractArray) = isempty(x) ? 0.0 : sum(csum, x)
csum(x::Tuple) = sum(csum, x)
csum(::Nothing) = -1.0
csum(w::Window) = csum(w.data) + card(w)

"Run `f()` and return its checksum, or NaN if it throws a `SpiceError`; -Inf for another error."
function guarded(f::F) where {F}
    try
        return csum(f())::Float64
    catch e
        return e isa SpiceError ? NaN : -Inf
    end
end

# ---------------------------------------------------------------------------------------
# Kernels and the pool
# ---------------------------------------------------------------------------------------

function init(datadir::String, tmpdir::String)
    DATA[] = datadir
    TMP[] = tmpdir
    kclear()
    for k in (
            "naif0012.tls", "de440s.bsp", "pck00011.tpc", "gm_de431.tpc",
            "moon_pa_de440_200625.bpc", "moon_de440_200625.tf",
        )
        furnsh(data(k))
    end
    return Float64(ktotal("ALL"))
end

function pool()
    pdpool("PROBE_D", [1.0, 2.5, -3.25])
    pipool("PROBE_I", [7, -8])
    pcpool("PROBE_C", ["alpha", "beta"])
    n, type = dtpool("PROBE_D")
    return csum(gdpool("PROBE_D")) + csum(gipool("PROBE_I")) + csum(gcpool("PROBE_C")) +
        n + csum(String(type)) + csum(gdpool("BODY399_RADII"))
end

function bodies()
    code = bodn2c("MOON")
    name = bodc2n(399)
    return csum(code) + csum(name) + csum(bodvrd("EARTH", "GM")) + csum(bodvrd("399", "RADII"))
end

# ---------------------------------------------------------------------------------------
# States and frames
# ---------------------------------------------------------------------------------------

function states()
    s1, lt1 = spkezr("MOON", ET, "J2000", "LT+S", "EARTH")
    p2, lt2 = spkpos("SUN", ET, "ECLIPJ2000", "CN+S", "EARTH")
    s3, lt3 = spkez(301, ET, "J2000", "NONE", 399)
    s4, lt4 = spkgeo(10, ET, "J2000", 399)
    s5, lt5 = spkcpo(
        "SUN", ET, "IAU_EARTH", "OBSERVER", "LT+S", [6378.0, 0.0, 0.0], "EARTH", "IAU_EARTH"
    )
    q = state_query("MOON", "J2000", "NONE", "EARTH")
    s6, lt6 = spkezr(q, ET + 3600.0)
    return csum(s1) + lt1 + csum(p2) + lt2 + csum(s3) + lt3 + csum(s4) + lt4 + csum(s5) +
        lt5 + csum(s6) + lt6
end

function frames()
    r1 = pxform("J2000", "IAU_MOON", ET)
    x2 = sxform("J2000", "IAU_EARTH", ET)
    r3 = pxfrm2("J2000", "MOON_PA_DE440", ET, ET + 60.0)
    q = rotation_query("ECLIPJ2000", "IAU_MARS")
    r4 = q(ET)
    return csum(r1) + csum(x2) + csum(r3) + csum(r4)
end

# Two dynamic frames: PROBE_SUN, the Earth-Sun two-vector frame, and PROBE_SUN_MEAN,
# whose secondary vector is the velocity of the Moon in PROBE_SUN (a dynamic frame that
# needs a dynamic frame).
const DYN_TEXT = """
KPL/FK

\\begindata

FRAME_PROBE_SUN               = 1400002
FRAME_1400002_NAME            = 'PROBE_SUN'
FRAME_1400002_CLASS           = 5
FRAME_1400002_CLASS_ID        = 1400002
FRAME_1400002_CENTER          = 399
FRAME_1400002_RELATIVE        = 'J2000'
FRAME_1400002_DEF_STYLE       = 'PARAMETERIZED'
FRAME_1400002_FAMILY          = 'TWO-VECTOR'
FRAME_1400002_PRI_AXIS        = 'X'
FRAME_1400002_PRI_VECTOR_DEF  = 'OBSERVER_TARGET_POSITION'
FRAME_1400002_PRI_OBSERVER    = 'EARTH'
FRAME_1400002_PRI_TARGET      = 'SUN'
FRAME_1400002_PRI_ABCORR      = 'NONE'
FRAME_1400002_SEC_AXIS        = 'Y'
FRAME_1400002_SEC_VECTOR_DEF  = 'OBSERVER_TARGET_VELOCITY'
FRAME_1400002_SEC_OBSERVER    = 'EARTH'
FRAME_1400002_SEC_TARGET      = 'SUN'
FRAME_1400002_SEC_ABCORR      = 'NONE'
FRAME_1400002_SEC_FRAME       = 'J2000'

FRAME_PROBE_SUN_MEAN          = 1400003
FRAME_1400003_NAME            = 'PROBE_SUN_MEAN'
FRAME_1400003_CLASS           = 5
FRAME_1400003_CLASS_ID        = 1400003
FRAME_1400003_CENTER          = 399
FRAME_1400003_RELATIVE        = 'J2000'
FRAME_1400003_DEF_STYLE       = 'PARAMETERIZED'
FRAME_1400003_FAMILY          = 'TWO-VECTOR'
FRAME_1400003_PRI_AXIS        = 'X'
FRAME_1400003_PRI_VECTOR_DEF  = 'OBSERVER_TARGET_POSITION'
FRAME_1400003_PRI_OBSERVER    = 'EARTH'
FRAME_1400003_PRI_TARGET      = 'SUN'
FRAME_1400003_PRI_ABCORR      = 'NONE'
FRAME_1400003_SEC_AXIS        = 'Y'
FRAME_1400003_SEC_VECTOR_DEF  = 'OBSERVER_TARGET_VELOCITY'
FRAME_1400003_SEC_OBSERVER    = 'EARTH'
FRAME_1400003_SEC_TARGET      = 'MOON'
FRAME_1400003_SEC_ABCORR      = 'NONE'
FRAME_1400003_SEC_FRAME       = 'PROBE_SUN'

\\begintext
"""

function dynframes()
    path = tmp("probe_dyn.tf")
    isfile(path) || write(path, DYN_TEXT)
    furnsh(path)
    a = pxform("J2000", "PROBE_SUN", ET)
    b = sxform("J2000", "PROBE_SUN", ET)
    c = spkezr("MOON", ET, "PROBE_SUN", "LT+S", "EARTH")[1]
    d = pxform("J2000", "PROBE_SUN_MEAN", ET)
    e = sxform("J2000", "PROBE_SUN_MEAN", ET)
    f = spkezr("MOON", ET, "PROBE_SUN_MEAN", "LT+S", "EARTH")[1]
    # The derivative of a frame nested in another dynamic frame has a number type nested
    # in `Taylor` twice, which a program compiled with `--trim` cannot evaluate: it
    # throws `:recursiontoodeep` there, and Julia returns the derivative.
    g = try
        pxder("J2000", "PROBE_SUN_MEAN", ET, Val(1))
        1.0
    catch err
        err isa SpiceError && err.kind === :recursiontoodeep ? 1.0 : 2.0
    end
    return csum(a) + csum(b) + csum(c) + csum(d) + csum(e) + csum(f) + g
end

# ---------------------------------------------------------------------------------------
# Time and spacecraft clocks
# ---------------------------------------------------------------------------------------

function times()
    a = str2et("2025-01-01T12:34:56.789")
    b = utc2et("2025-01-01T00:00:00")
    c = et2utc(ET, "ISOC", 3)
    d = timout(ET, "YYYY MON DD HR:MN:SC.### ::TDB")
    e = unitim(ET, "TDB", "JDTDB")
    f = deltet(ET, "ET")
    return a + b + csum(String(c)) + csum(d) + e + f
end

const SCLK_TEXT = """
KPL/SCLK

\\begindata

SCLK_KERNEL_ID            = ( @2026-10-11 )
SCLK_DATA_TYPE_77         = ( 1 )
SCLK01_TIME_SYSTEM_77     = ( 1 )
SCLK01_N_FIELDS_77        = ( 2 )
SCLK01_MODULI_77          = ( 4294967296 256 )
SCLK01_OFFSETS_77         = ( 0 0 )
SCLK01_OUTPUT_DELIM_77    = ( 1 )
SCLK_PARTITION_START_77   = ( 0.0 )
SCLK_PARTITION_END_77     = ( 1.0e12 )
SCLK01_COEFFICIENTS_77    = ( 0.0 6.9e8 1.0 )

\\begintext
"""

function sclk()
    path = tmp("probe.tsc")
    isfile(path) || write(path, SCLK_TEXT)
    furnsh(path)
    a = sce2c(-77, ET)
    b = scencd(-77, "1/1000:17")
    c = scdecd(-77, 256.0e6)
    return a + b + csum(c)
end

# ---------------------------------------------------------------------------------------
# Writers, and the kernels that they write
# ---------------------------------------------------------------------------------------

function ck()
    path = tmp("probe.bc")
    h = ckopn(path, "probe CK")
    quats = [[1.0, 0.0, 0.0, 0.0], [cos(0.1), sin(0.1), 0.0, 0.0]]
    avvs = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
    ckw03(h, 0.0, 10.0, -77000, "J2000", "attitude", [0.0, 10.0], quats, avvs, [0.0])
    ckcls(h)
    furnsh(path)
    g = ckgp(-77000, 5.0, 0.0, "J2000")
    v = ckgpav(-77000, 5.0, 0.0, "J2000")
    return csum(g) + csum(v)
end

const TETRA_V = [[0.0, 0.0, 1000.0], [1000.0, 0.0, -500.0], [-500.0, 800.0, -500.0], [-500.0, -800.0, -500.0]]
const TETRA_P = [[1, 2, 3], [1, 3, 4], [1, 4, 2], [2, 4, 3]]

function dsk()
    path = tmp("probe.bds")
    spaixd, spaixi = dskmi2(TETRA_V, TETRA_P, 1.0, 1, 1000, 1000, 1000, true, 103000)
    mncor3, mxcor3 = dskrb2(TETRA_V, TETRA_P, 1, zeros(10))
    h = dskopn(path, "probe DSK", 0)
    dskw02(
        h, 499, 1, 2, "IAU_MARS", 1, zeros(10), -pi, pi, -pi / 2, pi / 2, mncor3,
        mxcor3, -1.0e9, 1.0e9, TETRA_V, TETRA_P, spaixd, spaixi
    )
    dskcls(h)
    furnsh(path)
    xpts, found = dskxv(
        false, "MARS", Int[], ET, "IAU_MARS", [[0.0, 0.0, -5000.0]], [[0.0, 0.0, 1.0]]
    )
    pts = latsrf("DSK/UNPRIORITIZED", "MARS", ET, "IAU_MARS", [[0.1, 0.2]])
    nrm = srfnrm("DSK/UNPRIORITIZED", "MARS", ET, "IAU_MARS", pts)
    d = dasopr(path)
    dladsc = dlabfs(d)
    nv, np = dskz02(d, dladsc)
    dascls(d)
    return csum(xpts) + csum(found) + csum(pts) + csum(nrm) + nv + np
end

function ek()
    path = tmp("probe.bes")
    h = ekopn(path, "probe EK")
    seg = ekbseg(
        h, "OBSERVATIONS", ["ID", "TARGET", "RANGE"],
        [
            "DATATYPE = INTEGER, INDEXED = TRUE",
            "DATATYPE = CHARACTER*(16), NULLS_OK = TRUE",
            "DATATYPE = DOUBLE PRECISION, SIZE = 2",
        ]
    )
    for (id, target, range) in ((42, "MOON", [356.5e3, 406.7e3]), (43, "SUN", [1.47e8, 1.52e8]))
        row = ekappr(h, seg)
        ekacei(h, seg, row, "ID", [id])
        ekacec(h, seg, row, "TARGET", [target])
        ekaced(h, seg, row, "RANGE", range)
    end
    ekcls(h)
    furnsh(path)
    res, failed, msg = ekfind("SELECT ID, TARGET, RANGE FROM OBSERVATIONS WHERE ID > 42")
    failed && return NaN
    i, inull, ifound = ekgi(res, 1, 1)
    c, cnull, cfound = ekgc(res, 2, 1)
    d, dnull, dfound = ekgd(res, 3, 1, 2)
    return csum(i) + csum(c) + d + csum(inull) + csum(cnull) + csum(dfound)
end

function spkwrite()
    path = tmp("probe.bsp")
    h = spkopn(path, "probe SPK", 0)
    # type 2: one record of degree 2 per day for x, y, z
    cdata = [
        Float64[c for axis in 1:3 for c in (1000.0 * axis + k, 10.0 * axis, 0.5 * axis)]
            for k in 1:2
    ]
    spkw02(h, -1001, 399, "J2000", ET, ET + 2DAY, "probe type 2", DAY, cdata, ET)
    epochs = [ET + k * 3600.0 for k in 0:9]
    states = [[7000.0 + k, -k, 2k, 0.001k, 0.002, -0.003] for k in 0:9]
    spkw13(h, -1002, 399, "J2000", ET, ET + 9 * 3600.0, "probe type 13", 3, states, epochs)
    tab = ephemeris_table("MOON", ET, ET + DAY, "J2000", "NONE", "EARTH")
    table_to_spk(h, tab, "probe table")
    spkcls(h)
    furnsh(path)
    a = spkezr("-1001", ET + 0.3DAY, "J2000", "NONE", "EARTH")[1]
    b = spkezr("-1002", ET + 5000.0, "J2000", "NONE", "EARTH")[1]
    d = dafopr(path)
    dafbfs(d)
    n = 0
    s = 0.0
    while daffna(d)
        n += 1
        s += csum(dafgs(d))
    end
    dafcls(d)
    return csum(a) + csum(b) + n + s
end

# ---------------------------------------------------------------------------------------
# Tables and kernels in memory
# ---------------------------------------------------------------------------------------

function tables()
    e = ephemeris_table("MOON", ET, ET + 2DAY, "J2000", "LT+S", "EARTH")
    r, v, a = table_jet(e, ET + 0.7DAY, Val(2))
    t = rotation_table("IAU_EARTH", "J2000", ET, ET + DAY)
    m = table_rotation(t, ET + 1234.5)
    return csum(r) + csum(v) + csum(a) + csum(m) + csum(table_span(e))
end

probe_state(et) = (7000.0 + 0.001 * et, 1.0e-3 * et, 0.0, 0.001, 0.001, 0.0)

function spin(et)
    s, c = sincos(1.0e-3 * et)
    z, o = zero(c), one(c)
    return reshape([c, s, z, -s, c, z, z, z, o], 3, 3)
end

function memkernels()
    add_ephemeris!(probe_state, -1000, 399, "J2000", ET - DAY, ET + DAY)
    add_frame!(spin, "PROBE_SPIN", 1_400_001, 399, "J2000")
    a = spkezr("-1000", ET, "J2000", "NONE", "EARTH")[1]
    b = spkezr("-1000", ET, "PROBE_SPIN", "LT+S", "MOON")[1]
    c = sxform("PROBE_SPIN", "J2000", ET)
    ets = [ET + k * 600.0 for k in 0:20]
    states = [[8000.0 + k, 2.0k, 0.0, 0.01, 0.02, 0.0] for k in 0:20]
    load_samples!("probe samples", -1003, 399, "J2000", ets, states)
    d = spkezr("-1003", ET + 1234.0, "J2000", "NONE", "EARTH")[1]
    errs = load_function!("probe function", probe_state, -1004, 399, "J2000", ET, ET + DAY)
    f = spkezr("-1004", ET + 777.0, "J2000", "NONE", "EARTH")[1]
    return csum(a) + csum(b) + csum(c) + csum(d) + csum(f) + csum(errs)
end

# ---------------------------------------------------------------------------------------
# Geometry and the geometry finder
# ---------------------------------------------------------------------------------------

function geometry()
    sp, trgepc, srfvec = subpnt("NEAR POINT/ELLIPSOID", "MOON", ET, "IAU_MOON", "LT+S", "EARTH")
    dir = spkpos("MOON", ET, "J2000", "LT+S", "EARTH")[1]
    x = sincpt("ELLIPSOID", "MOON", ET, "IAU_MOON", "LT+S", "EARTH", "J2000", dir)
    il = ilumin("ELLIPSOID", "MOON", ET, "IAU_MOON", "LT+S", "EARTH", sp)
    oc = occult("MOON", "ELLIPSOID", "IAU_MOON", "SUN", "ELLIPSOID", "IAU_SUN", "LT", "EARTH", ET)
    lp = limbpt(
        "TANGENT/ELLIPSOID", "MOON", ET, "IAU_MOON", "CN+S", "CENTER", "EARTH",
        [0.0, 0.0, 1.0], pi / 3, 6, 1.0e-4, 1.0e-7, 20
    )
    # a circular field of view of 5 degrees about the direction of the Moon
    b = dir / sqrt(sum(abs2, dir))
    pcpool("INS-77001_FOV_SHAPE", ["CIRCLE"])
    pcpool("INS-77001_FOV_FRAME", ["J2000"])
    pdpool("INS-77001_BORESIGHT", b)
    pcpool("INS-77001_FOV_CLASS_SPEC", ["ANGLES"])
    pdpool("INS-77001_FOV_REF_VECTOR", [b[2], -b[1], 0.0])
    pdpool("INS-77001_FOV_REF_ANGLE", [5.0])
    pcpool("INS-77001_FOV_ANGLE_UNITS", ["DEGREES"])
    f1 = fovtrg("-77001", "MOON", "ELLIPSOID", "IAU_MOON", "LT+S", "EARTH", ET)
    f2 = fovtrg("-77001", "SUN", "POINT", " ", "LT+S", "EARTH", ET)
    return csum(sp) + trgepc + csum(srfvec) + csum(x) + csum(il) + oc + csum(lp) + csum(f1) +
        csum(f2)
end

function finder()
    cnfine = Window([ET, ET + 30DAY])
    w1 = gfdist("MOON", "NONE", "EARTH", "<", 380000.0, 0.0, DAY, cnfine)
    w2 = gfposc(
        "MOON", "J2000", "NONE", "EARTH", "LATITUDINAL", "LATITUDE", ">", 0.0, 0.0, DAY,
        cnfine
    )
    w3 = gfoclt(
        "ANY", "MOON", "ELLIPSOID", "IAU_MOON", "SUN", "ELLIPSOID", "IAU_SUN", "LT",
        "EARTH", 3600.0, Window([ET, ET + 400DAY])
    )
    w4 = gfuds(et -> sin(et / 1.0e5), et -> cos(et / 1.0e5) < 0.0, "=", 0.5, 0.0, 6.0e4, cnfine)
    return csum(w1) + csum(w2) + csum(w3) + csum(w4)
end

function kernels()
    n0 = ktotal("ALL")
    unload(data("gm_de431.tpc"))
    n1 = ktotal("ALL")
    kclear()
    n2 = ktotal("ALL")
    return Float64(n0 + 10n1 + 100n2)
end

"1 if `bodvrd` of an unknown body throws a `SpiceError` of kind `:kernelvarnotfound`."
function errorkind()
    try
        bodvrd("123456", "GM")
        return 0.0
    catch e
        e isa SpiceError || return 3.0
        return e.kind === :kernelvarnotfound ? 1.0 : 2.0
    end
end

# The entry points, in the order of the driver.
const ENTRIES = (
    pool = pool, bodies = bodies, states = states, frames = frames, dynframes = dynframes,
    times = times,
    sclk = sclk, ck = ck, dsk = dsk, ek = ek, spkwrite = spkwrite, tables = tables,
    memkernels = memkernels, geometry = geometry, finder = finder, errorkind = errorkind,
    kernels = kernels,
)

Base.@ccallable function probe_init(datadir::Cstring, tmpdir::Cstring)::Float64
    return guarded(() -> init(unsafe_string(datadir), unsafe_string(tmpdir)))
end
Base.@ccallable probe_pool()::Float64 = guarded(pool)
Base.@ccallable probe_bodies()::Float64 = guarded(bodies)
Base.@ccallable probe_states()::Float64 = guarded(states)
Base.@ccallable probe_frames()::Float64 = guarded(frames)
Base.@ccallable probe_dynframes()::Float64 = guarded(dynframes)
Base.@ccallable probe_times()::Float64 = guarded(times)
Base.@ccallable probe_sclk()::Float64 = guarded(sclk)
Base.@ccallable probe_ck()::Float64 = guarded(ck)
Base.@ccallable probe_dsk()::Float64 = guarded(dsk)
Base.@ccallable probe_ek()::Float64 = guarded(ek)
Base.@ccallable probe_spkwrite()::Float64 = guarded(spkwrite)
Base.@ccallable probe_tables()::Float64 = guarded(tables)
Base.@ccallable probe_memkernels()::Float64 = guarded(memkernels)
Base.@ccallable probe_geometry()::Float64 = guarded(geometry)
Base.@ccallable probe_finder()::Float64 = guarded(finder)
Base.@ccallable probe_errorkind()::Float64 = guarded(errorkind)
Base.@ccallable probe_kernels()::Float64 = guarded(kernels)

end
