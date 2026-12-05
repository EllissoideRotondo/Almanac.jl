# Reference frame definitions: the built-in inertial frames of `chgirf.c`, the
# built-in non-inertial frames of `zzfdat.c`, and the frames that a frame kernel
# defines in the kernel pool (`framex.c`).

# --- Built-in inertial frames (CHGIRF) ---

"""
    INERTIAL_FRAME_DEFS

The inertial frames of CSPICE `chgirf.c` in ID order (1..21) as
(name, base frame, definition). The definition is a list of `angle axis` pairs with
the angle in arcseconds; the rotation from the base frame to the frame is
`[angle1]_axis1 * [angle2]_axis2 * ...`.
"""
const INERTIAL_FRAME_DEFS = (
    ("J2000", "J2000", "0.0  1"),
    ("B1950", "J2000", "1152.84248596724 3  -1002.26108439117  2  1153.04066200330  3"),
    ("FK4", "B1950", "0.525  3"),
    ("DE-118", "B1950", "0.53155  3"),
    ("DE-96", "B1950", "0.4107  3"),
    ("DE-102", "B1950", "0.1359  3"),
    ("DE-108", "B1950", "0.4775  3"),
    ("DE-111", "B1950", "0.5880  3"),
    ("DE-114", "B1950", "0.5529  3"),
    ("DE-122", "B1950", "0.5316  3"),
    ("DE-125", "B1950", "0.5754  3"),
    ("DE-130", "B1950", "0.5247  3"),
    ("GALACTIC", "FK4", "1177200.0  3  225360.0  1  1016100.0  3"),
    ("DE-200", "J2000", "0.0  3"),
    ("DE-202", "J2000", "0.0  3"),
    ("MARSIAU", "J2000", "324000.0D0 3 133610.4D0 2 -152348.4D0 3"),
    ("ECLIPJ2000", "J2000", "84381.448 1"),
    ("ECLIPB1950", "B1950", "84404.836 1"),
    ("DE-140", "J2000", "1152.71013777252 3  -1002.25042010533  2  1153.75719544491  3"),
    ("DE-142", "J2000", "1152.72061453864 3  -1002.25052830351  2  1153.74663857521  3"),
    ("DE-143", "J2000", "1153.03919093833, 3, -1002.24822382286, 2, 1153.42900222357, 3"),
)

const N_INERTIAL_FRAMES = length(INERTIAL_FRAME_DEFS)

"Return the 21 matrices that rotate vectors from J2000 to each built-in inertial frame, composed from the base-frame chain as the initialization of `irfrot` composes them."
function _build_inertial_rotations()
    dpr = 180.0 / acos(-1.0)
    arcsec = 2.7777777777777778e-4
    ident = Mat3{Float64}(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)
    trans = Mat3{Float64}[]
    for (i, (_, base, def)) in enumerate(INERTIAL_FRAME_DEFS)
        m = ident
        words = split(def, ' '; keepempty = false)
        # Loop invariant: `m` is the product of the rotations of pairs j/2 .. end.
        for j in length(words):-2:2
            axis = parse(Int, rstrip(words[j], ','))
            angle = _nparsd(words[j - 1])
            m = _m_rotmat(m, angle * arcsec / dpr, axis)
        end
        b = findfirst(k -> INERTIAL_FRAME_DEFS[k][1] == base, 1:i)
        push!(trans, _m_mxm(m, b == i ? ident : trans[b]))
    end
    return trans
end

const INERTIAL_ROTATIONS = _build_inertial_rotations()

"""
    inertial_rotation(id) -> Mat3{Float64}

Return the constant matrix that rotates vectors from J2000 (frame 1) to the built-in inertial frame `id`, equal to what CSPICE
`irfrot(1, id)` returns. Throws `SpiceError(:unknownframe)` for another ID.
"""
function inertial_rotation(id::Integer)::Mat3{Float64}
    1 <= id <= N_INERTIAL_FRAMES || throw(
        SpiceError(
            :unknownframe,
            "$id is not the ID of a built-in inertial frame"
        )
    )
    return @inbounds INERTIAL_ROTATIONS[id]
end

# --- Built-in non-inertial frames (ZZFDAT) ---

"""
    BUILTIN_NONINERTIAL_FRAMES

The built-in non-inertial frames of CSPICE N0067 `zzfdat.c`, in table order:
`FrameDef(id, name, class, class ID, center)`.
"""
const BUILTIN_NONINERTIAL_FRAMES = FrameDef[
    FrameDef(10001, "IAU_MERCURY_BARYCENTER", 2, 1, 1),
    FrameDef(10002, "IAU_VENUS_BARYCENTER", 2, 2, 2),
    FrameDef(10003, "IAU_EARTH_BARYCENTER", 2, 3, 3),
    FrameDef(10004, "IAU_MARS_BARYCENTER", 2, 4, 4),
    FrameDef(10005, "IAU_JUPITER_BARYCENTER", 2, 5, 5),
    FrameDef(10006, "IAU_SATURN_BARYCENTER", 2, 6, 6),
    FrameDef(10007, "IAU_URANUS_BARYCENTER", 2, 7, 7),
    FrameDef(10008, "IAU_NEPTUNE_BARYCENTER", 2, 8, 8),
    FrameDef(10009, "IAU_PLUTO_BARYCENTER", 2, 9, 9),
    FrameDef(10010, "IAU_SUN", 2, 10, 10),
    FrameDef(10011, "IAU_MERCURY", 2, 199, 199),
    FrameDef(10012, "IAU_VENUS", 2, 299, 299),
    FrameDef(10013, "IAU_EARTH", 2, 399, 399),
    FrameDef(10014, "IAU_MARS", 2, 499, 499),
    FrameDef(10015, "IAU_JUPITER", 2, 599, 599),
    FrameDef(10016, "IAU_SATURN", 2, 699, 699),
    FrameDef(10017, "IAU_URANUS", 2, 799, 799),
    FrameDef(10018, "IAU_NEPTUNE", 2, 899, 899),
    FrameDef(10019, "IAU_PLUTO", 2, 999, 999),
    FrameDef(10020, "IAU_MOON", 2, 301, 301),
    FrameDef(10021, "IAU_PHOBOS", 2, 401, 401),
    FrameDef(10022, "IAU_DEIMOS", 2, 402, 402),
    FrameDef(10023, "IAU_IO", 2, 501, 501),
    FrameDef(10024, "IAU_EUROPA", 2, 502, 502),
    FrameDef(10025, "IAU_GANYMEDE", 2, 503, 503),
    FrameDef(10026, "IAU_CALLISTO", 2, 504, 504),
    FrameDef(10027, "IAU_AMALTHEA", 2, 505, 505),
    FrameDef(10028, "IAU_HIMALIA", 2, 506, 506),
    FrameDef(10029, "IAU_ELARA", 2, 507, 507),
    FrameDef(10030, "IAU_PASIPHAE", 2, 508, 508),
    FrameDef(10031, "IAU_SINOPE", 2, 509, 509),
    FrameDef(10032, "IAU_LYSITHEA", 2, 510, 510),
    FrameDef(10033, "IAU_CARME", 2, 511, 511),
    FrameDef(10034, "IAU_ANANKE", 2, 512, 512),
    FrameDef(10035, "IAU_LEDA", 2, 513, 513),
    FrameDef(10036, "IAU_THEBE", 2, 514, 514),
    FrameDef(10037, "IAU_ADRASTEA", 2, 515, 515),
    FrameDef(10038, "IAU_METIS", 2, 516, 516),
    FrameDef(10039, "IAU_MIMAS", 2, 601, 601),
    FrameDef(10040, "IAU_ENCELADUS", 2, 602, 602),
    FrameDef(10041, "IAU_TETHYS", 2, 603, 603),
    FrameDef(10042, "IAU_DIONE", 2, 604, 604),
    FrameDef(10043, "IAU_RHEA", 2, 605, 605),
    FrameDef(10044, "IAU_TITAN", 2, 606, 606),
    FrameDef(10045, "IAU_HYPERION", 2, 607, 607),
    FrameDef(10046, "IAU_IAPETUS", 2, 608, 608),
    FrameDef(10047, "IAU_PHOEBE", 2, 609, 609),
    FrameDef(10048, "IAU_JANUS", 2, 610, 610),
    FrameDef(10049, "IAU_EPIMETHEUS", 2, 611, 611),
    FrameDef(10050, "IAU_HELENE", 2, 612, 612),
    FrameDef(10051, "IAU_TELESTO", 2, 613, 613),
    FrameDef(10052, "IAU_CALYPSO", 2, 614, 614),
    FrameDef(10053, "IAU_ATLAS", 2, 615, 615),
    FrameDef(10054, "IAU_PROMETHEUS", 2, 616, 616),
    FrameDef(10055, "IAU_PANDORA", 2, 617, 617),
    FrameDef(10056, "IAU_ARIEL", 2, 701, 701),
    FrameDef(10057, "IAU_UMBRIEL", 2, 702, 702),
    FrameDef(10058, "IAU_TITANIA", 2, 703, 703),
    FrameDef(10059, "IAU_OBERON", 2, 704, 704),
    FrameDef(10060, "IAU_MIRANDA", 2, 705, 705),
    FrameDef(10061, "IAU_CORDELIA", 2, 706, 706),
    FrameDef(10062, "IAU_OPHELIA", 2, 707, 707),
    FrameDef(10063, "IAU_BIANCA", 2, 708, 708),
    FrameDef(10064, "IAU_CRESSIDA", 2, 709, 709),
    FrameDef(10065, "IAU_DESDEMONA", 2, 710, 710),
    FrameDef(10066, "IAU_JULIET", 2, 711, 711),
    FrameDef(10067, "IAU_PORTIA", 2, 712, 712),
    FrameDef(10068, "IAU_ROSALIND", 2, 713, 713),
    FrameDef(10069, "IAU_BELINDA", 2, 714, 714),
    FrameDef(10070, "IAU_PUCK", 2, 715, 715),
    FrameDef(10071, "IAU_TRITON", 2, 801, 801),
    FrameDef(10072, "IAU_NEREID", 2, 802, 802),
    FrameDef(10073, "IAU_NAIAD", 2, 803, 803),
    FrameDef(10074, "IAU_THALASSA", 2, 804, 804),
    FrameDef(10075, "IAU_DESPINA", 2, 805, 805),
    FrameDef(10076, "IAU_GALATEA", 2, 806, 806),
    FrameDef(10077, "IAU_LARISSA", 2, 807, 807),
    FrameDef(10078, "IAU_PROTEUS", 2, 808, 808),
    FrameDef(10079, "IAU_CHARON", 2, 901, 901),
    FrameDef(13000, "ITRF93", 2, 3000, 399),
    FrameDef(10081, "EARTH_FIXED", 4, 10081, 399),
    FrameDef(10082, "IAU_PAN", 2, 618, 618),
    FrameDef(10083, "IAU_GASPRA", 2, 9511010, 9511010),
    FrameDef(10084, "IAU_IDA", 2, 2431010, 2431010),
    FrameDef(10085, "IAU_EROS", 2, 2000433, 2000433),
    FrameDef(10086, "IAU_CALLIRRHOE", 2, 517, 517),
    FrameDef(10087, "IAU_THEMISTO", 2, 518, 518),
    FrameDef(10088, "IAU_MEGACLITE", 2, 519, 519),
    FrameDef(10089, "IAU_TAYGETE", 2, 520, 520),
    FrameDef(10090, "IAU_CHALDENE", 2, 521, 521),
    FrameDef(10091, "IAU_HARPALYKE", 2, 522, 522),
    FrameDef(10092, "IAU_KALYKE", 2, 523, 523),
    FrameDef(10093, "IAU_IOCASTE", 2, 524, 524),
    FrameDef(10094, "IAU_ERINOME", 2, 525, 525),
    FrameDef(10095, "IAU_ISONOE", 2, 526, 526),
    FrameDef(10096, "IAU_PRAXIDIKE", 2, 527, 527),
    FrameDef(10097, "IAU_BORRELLY", 2, 1000005, 1000005),
    FrameDef(10098, "IAU_TEMPEL_1", 2, 1000093, 1000093),
    FrameDef(10099, "IAU_VESTA", 2, 2000004, 2000004),
    FrameDef(10100, "IAU_ITOKAWA", 2, 2025143, 2025143),
    FrameDef(10101, "IAU_CERES", 2, 2000001, 2000001),
    FrameDef(10102, "IAU_PALLAS", 2, 2000002, 2000002),
    FrameDef(10103, "IAU_LUTETIA", 2, 2000021, 2000021),
    FrameDef(10104, "IAU_DAVIDA", 2, 2000511, 2000511),
    FrameDef(10105, "IAU_STEINS", 2, 2002867, 2002867),
    FrameDef(10106, "IAU_BENNU", 2, 2101955, 2101955),
    FrameDef(10107, "IAU_52_EUROPA", 2, 2000052, 2000052),
    FrameDef(10108, "IAU_NIX", 2, 902, 902),
    FrameDef(10109, "IAU_HYDRA", 2, 903, 903),
    FrameDef(10110, "IAU_RYUGU", 2, 2162173, 2162173),
    FrameDef(10111, "IAU_ARROKOTH", 2, 2486958, 2486958),
    FrameDef(10112, "IAU_DIDYMOS_BARYCENTER", 2, 20065803, 20065803),
    FrameDef(10113, "IAU_DIDYMOS", 2, 920065803, 920065803),
    FrameDef(10114, "IAU_DIMORPHOS", 2, 120065803, 120065803),
    FrameDef(10115, "IAU_DONALDJOHANSON", 2, 20052246, 20052246),
    FrameDef(10116, "IAU_EURYBATES", 2, 920003548, 920003548),
    FrameDef(10117, "IAU_EURYBATES_BARYCENTER", 2, 20003548, 20003548),
    FrameDef(10118, "IAU_QUETA", 2, 120003548, 120003548),
    FrameDef(10119, "IAU_POLYMELE", 2, 20015094, 20015094),
    FrameDef(10120, "IAU_LEUCUS", 2, 20011351, 20011351),
    FrameDef(10121, "IAU_ORUS", 2, 20021900, 20021900),
    FrameDef(10122, "IAU_PATROCLUS_BARYCENTER", 2, 20000617, 20000617),
    FrameDef(10123, "IAU_PATROCLUS", 2, 920000617, 920000617),
    FrameDef(10124, "IAU_MENOETIUS", 2, 120000617, 120000617),
]

"Return the (ID => definition, normalized name => ID) dictionaries of all built-in frames, inertial first; a later table entry overrides an earlier one."
function _builtin_frame_dicts()
    frames = Dict{Int32, FrameDef}()
    name2id = Dict{String, Int32}()
    for (i, (name, _, _)) in enumerate(INERTIAL_FRAME_DEFS)
        frames[Int32(i)] = FrameDef(i, name, 1, i, 0)
        name2id[normalize_name(name)] = i
    end
    for f in BUILTIN_NONINERTIAL_FRAMES
        frames[f.id] = f
        name2id[normalize_name(f.name)] = f.id
    end
    return frames, name2id
end

const (BUILTIN_FRAMES, BUILTIN_FRAMENAME2ID) = let (frames, name2id) = _builtin_frame_dicts()
    frames, NameTable(name2id)
end

# --- Frames defined in the kernel pool ---

"""
    _frame_key(pool, k1, k2) -> Union{Nothing,Tuple{String,PoolValue}}

Return the name and value of the first of the variables `k1` (`FRAME_<id>_<item>`)
and `k2` (`FRAME_<name>_<item>`) that is in `pool`, as `zzdynbid_` and `zzdynvac_`
choose it: a name longer than 32 characters is not searched for. `nothing` if neither
is there.
"""
@inline function _frame_key(pool::AbstractDict, k1::String, k2::String)
    for key in (k1, k2)
        length(key) <= _TK_MAXNAME || continue
        v = get(pool, key, nothing)
        v === nothing || return key, v
    end
    return nothing
end

"""
    _dyn_lookup(pool, id, name, item, required) -> Union{Nothing,Tuple{String,PoolValue}}

Return the name and value of the frame definition variable `FRAME_<id>_<item>`, or of
`FRAME_<name>_<item>` if the first is absent, with the rules of `zzdynvac_`: a name
longer than 32 characters is not searched for. Throws
`SpiceError(:varnametoolong)` if both names are too long and
`SpiceError(:kernelvarnotfound)` if `required` and no variable exists; returns `nothing`
if not `required` and no variable exists.
"""
function _dyn_lookup(
        pool::AbstractDict, id::Integer, name::AbstractString,
        item::AbstractString, required::Bool
    )
    k1 = "FRAME_$(id)_$(item)"
    k2 = "FRAME_$(name)_$(item)"
    kv = _frame_key(pool, k1, k2)
    kv === nothing || return kv
    (length(k1) > _TK_MAXNAME && length(k2) > _TK_MAXNAME) && throw(
        SpiceError(
            :varnametoolong,
            "kernel variables $k1 and $k2 are longer than $_TK_MAXNAME characters"
        )
    )
    required || return nothing
    throw(
        SpiceError(
            :kernelvarnotfound, "at least one of the kernel variables $k1 or " *
                "$k2 is needed to define the frame $name, and neither is in the kernel pool"
        )
    )
end

@noinline _dyn_badtype(key, name, want) = throw(
    SpiceError(
        :badvariabletype,
        "the kernel variable $key of the definition of frame $name must be $want"
    )
)
@noinline _dyn_badsize(key, name, maxn, n) = throw(
    SpiceError(
        :badvariablesize,
        "the kernel variable $key of the definition of frame $name has $n values; at most " *
            "$maxn are allowed"
    )
)

"""
    _frame_bodyid(pool, name2code, id, name, item) -> Int32

Return the body ID of the required definition item `item` of frame `id`, which holds a
body name or a body ID, as `zzdynbid_`. Throws `SpiceError` with the kinds of
`_dyn_lookup`, `:badvariablesize` for more than one value and `:notranslation` for an
unknown body name.
"""
function _frame_bodyid(pool::AbstractDict, name2code, id, name, item)
    key, v = _dyn_lookup(pool, id, name, item, true)
    length(v) > 1 && _dyn_badsize(key, name, 1, length(v))
    v isa Vector{Float64} && return _gipool_first(v, key)::Int32
    code = _body_code_lookup(name2code, v[1])       # BODS2C, which has no CHKFSTR
    code === nothing && throw(
        SpiceError(
            :notranslation, "the body name '$(v[1])' of the " *
                "kernel variable $key could not be translated to an ID code"
        )
    )
    return Int32(code)
end

"""
    _frame_intitem(pool, id, name, item) -> Int32

Return the single integer of the required definition item `item` of frame `id`, as
`zzdynvai_` with room for one value. Throws `SpiceError` with the kinds of
`_dyn_lookup`, `:badvariabletype` for a string and `:badvariablesize` for more than one
value.
"""
function _frame_intitem(pool::AbstractDict, id, name, item)
    key, v = _dyn_lookup(pool, id, name, item, true)
    v isa Vector{Float64} || _dyn_badtype(key, name, "numeric")
    length(v) > 1 && _dyn_badsize(key, name, 1, length(v))
    return _gipool_first(v, key)::Int32
end

"""
    _frame_parse(pool, name2code, id, names) -> FrameDef

Return the definition of frame `id`, whose `FRAME_<id>_NAME` variable has the values
`names`, as `frinfo_` reads it from the pool: the center (`zzdynbid_`), then the class
and the class ID (`zzdynvai_`), each under `FRAME_<id>_<item>` or `FRAME_<name>_<item>`.
Throws `SpiceError` with the kind of `frinfo_`: `:invaliddimension` if `names` has more
than one value, then the kinds of `_frame_bodyid` and `_frame_intitem`.
"""
function _frame_parse(pool::AbstractDict, name2code, id::Int32, names::Vector{String})
    length(names) == 1 || throw(
        SpiceError(
            :invaliddimension, "the kernel variable FRAME_$(id)_NAME has " *
                "$(length(names)) values; a frame name variable must have one value"
        )
    )
    name = String(strip(names[1], ' '))
    key = isempty(name) ? " " : name         # `FRAME_ _<item>`, which no pool name matches
    center = _frame_bodyid(pool, name2code, id, key, "CENTER")
    class = _frame_intitem(pool, id, key, "CLASS")
    classid = _frame_intitem(pool, id, key, "CLASS_ID")
    return FrameDef(id, name, class, classid, center)
end

"""
Number of characters of a frame name that `namfrm_` puts after `FRAME_` in the 32 characters
of a pool variable name.
"""
const _FRAME_NAME_MAX = _TK_MAXNAME - 6

"""
The frame ID of the pool variable name `key` = `FRAME_<id>_NAME`, with `<id>` written as
`intstr_` writes it, or `nothing`.
"""
function _frame_name_var_id(key::AbstractString)
    (startswith(key, "FRAME_") && endswith(key, "_NAME") && ncodeunits(key) > 11) || return nothing
    s = chop(key; head = 6, tail = 5)      # by characters: a name need not be ASCII
    id = tryparse(Int32, s)
    return (id === nothing || string(id) != s) ? nothing : id
end

"""
    build_frames(pool, name2code) -> (frames, framename2id)

Read the frame definitions of a frame kernel from `pool`. `frames::Dict{Int32,FrameDef}`
has an entry for each `FRAME_<id>_NAME` string variable. Its class and class ID and its
center come from `_frame_parse`; a center may be a body name of `name2code`, which holds
the names of the pool, of the kernels and of `boddef`. A definition that `frinfo_`
refuses has `complete` false, and a query of the frame throws the error of
`frinfo_`. `framename2id::Dict{String,Int32}` maps `<name>` to the value of each
`FRAME_<name>` variable that `namfrm_` can read: one integer, and `<name>` of at most 26
characters, none a lower-case letter. The names of `FRAME_<id>_NAME` are not entered.
"""
function build_frames(pool::AbstractDict{String, PoolValue}, name2code::AbstractDict{String, Int32})
    frames = Dict{Int32, FrameDef}()
    framename2id = Dict{String, Int32}()
    for (key, val) in pool
        val isa Vector{String} || continue
        id = _frame_name_var_id(key)
        id === nothing && continue
        frames[id] = try
            _frame_parse(pool, name2code, id, val)
        catch err
            err isa SpiceError || rethrow()
            name = length(val) == 1 ? String(strip(val[1], ' ')) : ""     # `frmnam_`
            FrameDef(id, name, 0, 0, 0, false)
        end
    end
    for (key, val) in pool
        (startswith(key, "FRAME_") && 6 < ncodeunits(key) <= 6 + _FRAME_NAME_MAX) || continue
        name = SubString(key, 7)
        normalize_name(name) == name || continue
        # `gipool_(FRAME_<name>, 1, 8, ...)`, then the test of one value
        id = _gipool_first(val, key; room = 8, single = true, strict = false)
        (id === nothing || id == 0) && continue
        framename2id[String(name)] = id
    end
    return frames, framename2id
end

# --- Queries ---

"""
    frame_def(ks, id) -> FrameDef

Return the definition of frame `id`: a built-in frame first, then a pool-defined
frame (the order of `frinfo`, so a kernel cannot redefine a built-in frame), then the rule of `frinfo` that an ID in 13000..13999 is a class 2 Earth frame
with class ID `id - 10000`. Throws `SpiceError(:unknownframe)` otherwise. Reads
`ks.frames` only.
"""
function frame_def(ks::KernelSet, id::Integer)::FrameDef
    f = _frame_def_or_nothing(ks, id)
    f === nothing || return f
    throw(SpiceError(:unknownframe, "there is no definition of the frame with ID $id"))
end

"""
    frame_id(ks, name) -> Int32

Return the ID of the frame `name`, as `_frame_name_id` finds it. Throws
`SpiceError(:unknownframe)` for a name that it does not find. An integer argument is
returned as `Int32`.
"""
function frame_id(ks::KernelSet, name::AbstractString)::Int32
    id = _frame_name_id(ks.framename2id, name)
    id === nothing || return id
    throw(SpiceError(:unknownframe, "the frame name '$name' is not known"))
end
frame_id(::KernelSet, id::Integer) = _int32_arg(id)

"`s` cut to its first `n` characters, as a `SubString`."
@inline function _first_chars(s::SubString, n::Int)
    j = nextind(s, 0, n)
    return j < lastindex(s) ? SubString(s, 1, j) : s
end

"""
    _frame_name_id(names, name) -> Union{Int32,Nothing}

Return the ID of the frame `name` as `namfrm_` of a new CSPICE process finds it: `name`
without its leading blanks and in upper case, cut to 32 characters, among the built-in
frames, then cut to 26 characters as the `<name>` of a `FRAME_<name>` variable of
`names` (the table `framename2id` of `build_frames`), then as the name of a frame of
`add_frame!`. `nothing` if none matches. Allocates nothing for a `String` name.
"""
@inline function _frame_name_id(names::NameTable, name::AbstractString)
    s = lstrip(==(' '), name)
    id = name_lookup(BUILTIN_FRAMENAME2ID, _first_chars(s, _TK_MAXNAME))
    id === nothing || return id
    cut = _first_chars(s, _FRAME_NAME_MAX)
    id = name_lookup(names, cut)
    id === nothing || return id
    # A frame of `add_frame!` with a longer name.
    ncodeunits(cut) < ncodeunits(s) && return name_lookup(names, s)
    return nothing
end

"""
    frame_name(ks, id) -> Union{String,Nothing}
    frame_name(frames, id) -> Union{String,Nothing}

Return the name of the frame `id`, a built-in frame first, then a frame of `ks.frames`
(or of the dictionary `frames`), as `frmnam_`; `nothing` if the ID has no name.
"""
function frame_name(frames::AbstractDict, id::Integer)::Union{String, Nothing}
    f = _frame_lookup(frames, id)
    return f === nothing ? nothing : f.name
end
frame_name(ks::KernelSet, id::Integer) = frame_name(ks.frames, id)

"""
    _frame_def_or_nothing(ks, id) -> Union{FrameDef,Nothing}

`frame_def` with `nothing` for an unknown frame (`frinfo` with FOUND false), in the same
order. Throws the error of `frinfo_` for a definition that it refuses. Does not allocate.
"""
@inline function _frame_def_or_nothing(ks::KernelSet, id::Integer)
    f = _frame_lookup(ks.frames, id)
    if f !== nothing
        f.complete || _frame_refused(ks, f.id)
        return f
    end
    13000 <= id < 14000 && return FrameDef(Int32(id), "", 2, Int32(id) - Int32(10000), 399)
    return nothing
end

"`_frame_def_or_nothing` with `nothing`, not the error, for a definition that `frinfo_` refuses."
@inline function _frame_def_complete(ks::KernelSet, id::Integer)
    f = _frame_lookup(ks.frames, id)
    f === nothing || f.complete || return nothing
    return _frame_def_or_nothing(ks, id)
end

"""
Throw the error of `frinfo_` for the frame `id` of the pool, whose definition `build_frames`
found incomplete.
"""
@noinline function _frame_refused(ks::KernelSet, id::Int32)
    _frame_parse(ks.pool, ks.name2code, id, ks.pool["FRAME_$(id)_NAME"]::Vector{String})
    throw(SpiceError(:bug, "the definition of frame $id is complete in a snapshot that refused it"))
end

"The frame `id` of the built-in frames, then of `frames`; `nothing` for neither or an ID outside the 32-bit range."
@inline function _frame_lookup(frames::AbstractDict, id::Integer)
    _fits_int32(id) || return nothing
    i = Int32(id)
    f = get(BUILTIN_FRAMES, i, nothing)
    f === nothing || return f
    # The two returns, not `return get(...)`: Julia 1.10 allocates in `spkezr` otherwise.
    f = get(frames, i, nothing)
    f === nothing || return f
    return nothing
end
