# The public DSK calls: tolerances, access to the items of a type 2 segment, the
# ray-surface intercept, and the plate utilities.
#
# A segment is named in one of two ways. The file form takes a `DASHandle` and a
# `DLADescr`, as `(handle, dladsc)` of CSPICE. The loaded form takes a `DSKSegment`, which
# `dskxsi` returns in place of the triple (handle, DLA descriptor, DSK descriptor), with
# a `KernelSet`, a `SpiceContext`, or nothing (the default context).

# ---------------------------------------------------------------------------------------
# Tolerances
# ---------------------------------------------------------------------------------------

"The DSK tolerances of `ctx`, read once."
dsktolerances(ctx::SpiceContext) = @atomic ctx.dsktols

"""
    dskgtl([ctx,] keywrd) -> Float64

Return the DSK tolerance or margin with the keyword `keywrd`, as
`dskgtl_c`.

| `keywrd` | CSPICE name | Meaning                          | Value at start |
|:---------|:------------|:---------------------------------|:---------------|
| 1        | `XFRACT`    | plate expansion fraction         | 1e-10          |
| 2        | `SGREED`    | segment boundary margin          | 1e-8           |
| 3        | `SGPADM`    | segment pad margin               | 1e-10          |
| 4        | `PTMEMM`    | surface point membership margin  | 1e-7           |
| 5        | `ANGMRG`    | angular rounding margin (fixed)  | 1e-12          |
| 6        | `LONALI`    | longitude alias margin (fixed)   | 1e-12          |

The values belong to the context `ctx` (default: the default context), not to the
process.

Throws `SpiceError(:indexoutofrange)` if `keywrd` is not in `1:6`.

See also [`dskstl`](@ref).

# References

- [NAIF documentation of `dskgtl_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dskgtl_c.html)
"""
function dskgtl(ctx::SpiceContext, keywrd::Integer)
    (1 <= keywrd <= 6) || throw(
        SpiceError(
            :indexoutofrange,
            "dskgtl: the keyword $keywrd is not in the range 1:6"
        )
    )
    return getfield(dsktolerances(ctx), Int(keywrd))::Float64
end
dskgtl(keywrd::Integer) = dskgtl(default_context(), keywrd)

"""
    dskstl([ctx,] keywrd, dpval) -> Nothing

Set the DSK tolerance or margin with the keyword `keywrd` to `dpval`, as
`dskstl_c`. See
[`dskgtl`](@ref) for the keywords.

Only the keywords 1 to 4 can be set. As in CSPICE, the value is not checked. The change
holds for the context `ctx` (default: the default context). A query that runs on another
thread uses the old or the new set of values, never a mixture.

Throws `SpiceError(:indexoutofrange)` if `keywrd` is not in `1:6`, and `:immutablevalue`
if it is 5 or 6.

# References

- [NAIF documentation of `dskstl_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dskstl_c.html)
"""
function dskstl(ctx::SpiceContext, keywrd::Integer, dpval::Real)
    (1 <= keywrd <= 6) || throw(
        SpiceError(
            :indexoutofrange,
            "dskstl: the keyword $keywrd is not in the range 1:6"
        )
    )
    keywrd > 4 && throw(
        SpiceError(
            :immutablevalue,
            "dskstl: the parameter with the keyword $keywrd cannot be changed"
        )
    )
    lock(ctx.lock) do
        t = dsktolerances(ctx)
        v = Float64(dpval)
        @atomic ctx.dsktols = DSKTolerances(
            keywrd == 1 ? v : t.xfract,
            keywrd == 2 ? v : t.sgreed, keywrd == 3 ? v : t.sgpadm,
            keywrd == 4 ? v : t.ptmemm, t.angmrg, t.lonali
        )
    end
    return nothing
end
dskstl(keywrd::Integer, dpval::Real) = dskstl(default_context(), keywrd, dpval)

# ---------------------------------------------------------------------------------------
# Input conversion
# ---------------------------------------------------------------------------------------

@inline _dsk_vec3(v::Vec3{Float64}) = v
function _dsk_vec3(v)
    length(v) == 3 || throw(SpiceError(:badarg, "a vector of 3 elements is required, got $(length(v))"))
    return Vec3{Float64}(v[begin], v[begin + 1], v[begin + 2])
end

"Number of 3-vectors in `a`: the columns of a 3 x n matrix or the elements of a vector of 3-vectors."
function _dsk_count3(a::AbstractMatrix)
    size(a, 1) == 3 || throw(SpiceError(:badarg, "a 3 x n matrix is required, got $(size(a))"))
    return size(a, 2)
end
_dsk_count3(a::AbstractVector) = length(a)

@inline _dsk_get3(a::AbstractMatrix, i::Int) = Vec3{Float64}(a[1, i], a[2, i], a[3, i])
@inline _dsk_get3(a::AbstractVector, i::Int) = _dsk_vec3(a[begin + i - 1])
@inline _dsk_get3(a::AbstractVector{Vec3{Float64}}, i::Int) = a[begin + i - 1]

"The list of 3-vectors `a` as one flat `Vector{T}` of length 3n, in the order of the file."
function _dsk_flat(::Type{T}, a) where {T}
    n = _dsk_count3(a)
    out = Vector{T}(undef, 3n)
    for i in 1:n                         # invariant: out[1:3(i-1)] holds the elements 1 .. i-1
        if a isa AbstractMatrix
            out[3i - 2] = a[1, i]
            out[3i - 1] = a[2, i]
            out[3i] = a[3, i]
        else
            e = a[begin + i - 1]
            length(e) == 3 || throw(SpiceError(:badarg, "element $i does not have 3 components"))
            out[3i - 2] = e[begin]
            out[3i - 1] = e[begin + 1]
            out[3i] = e[begin + 2]
        end
    end
    return out
end

# ---------------------------------------------------------------------------------------
# Segments: the file form and the loaded form
# ---------------------------------------------------------------------------------------

function _dsk_open_segment(h::DASHandle, d::DLADescr, who::AbstractString)
    _das_check_open(h, who)
    return h.ints, h.dps, _dsk_segment(h.ints, h.dps, d, 0, h.path)
end

"""
    _dsk_file(ks, seg) -> DSKFile

The loaded file of `seg`. Throws `SpiceError(:nosuchhandle)` if `seg` is not a segment
of the set `ks` (for example when its file was unloaded).
"""
function _dsk_file(ks::KernelSet, seg::DSKSegment)
    if 1 <= seg.file <= length(ks.dskfiles)
        file = ks.dskfiles[seg.file]
        for s in file.segments           # invariant: no segment before `s` is `seg`
            s.dladsc == seg.dladsc && s.dskdsc == seg.dskdsc && return file
        end
    end
    throw(
        SpiceError(
            :nosuchhandle, "the DSK segment does not belong to a file of this " *
                "kernel set; its file was unloaded or the set is another one"
        )
    )
end

@inline function _dsk_need02(seg::DSKSegment, who::AbstractString)
    seg.dskdsc.dtype == 2 || throw(
        SpiceError(
            :typenotsupported,
            "$who: the DSK segment has the data type $(seg.dskdsc.dtype), not 2"
        )
    )
    return nothing
end

"""
    dskgd(handle, dladsc) -> DSKDescr
    dskgd(segment::DSKSegment) -> DSKDescr

Return the DSK descriptor of a segment, as
`dskgd_c`.

Throws `SpiceError(:invalidformat)` if the segment has fewer than 24 doubles.

See also [`DSKDescr`](@ref), [`dlabfs`](@ref).

# References

- [NAIF documentation of `dskgd_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dskgd_c.html)
"""
function dskgd(h::DASHandle, d::DLADescr)
    _das_check_open(h, "dskgd")
    return _dsk_descr(h.dps, d, h.path)
end
dskgd(seg::DSKSegment) = seg.dskdsc

"`dskb02` on a header: the items in the order of CSPICE."
_dsk_b02(hdr::DSK02Header) = (
    hdr.nv, hdr.np, hdr.nvxtot,
    [hdr.vtxbds[1] hdr.vtxbds[3] hdr.vtxbds[5]; hdr.vtxbds[2] hdr.vtxbds[4] hdr.vtxbds[6]],
    hdr.voxsiz, hdr.voxori, collect(hdr.vgrext), hdr.cgscal, hdr.vtxnpl, hdr.voxnpt, hdr.voxnpl,
)

"""
    dskb02(handle, dladsc) -> (nv, np, nvxtot, vtxbds, voxsiz, voxori, vgrext, cgscal,
                               vtxnpl, voxnpt, voxnpl)
    dskb02(segment::DSKSegment)

Return the bookkeeping items of a type 2 segment, as
`dskb02_c`.

- `nv`, `np`, `nvxtot`: the numbers of vertices, of plates and of voxels.
- `vtxbds`: the vertex bounds (km), a 2 x 3 matrix; row 1 holds the lower bounds and row 2
  the upper bounds of x, y, z.
- `voxsiz`, `voxori`, `vgrext`: the voxel edge length (km), the origin of the voxel grid
  (km) and the numbers of voxels along x, y, z.
- `cgscal`: the coarse voxel scale.
- `vtxnpl`, `voxnpt`, `voxnpl`: the sizes of the vertex-plate list, of the voxel-plate
  pointer array and of the voxel-plate list.

Throws `SpiceError(:typenotsupported)` if the segment does not have the data type 2.

See also [`dskz02`](@ref).

# References

- [NAIF documentation of `dskb02_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dskb02_c.html)
"""
function dskb02(h::DASHandle, d::DLADescr)
    _, _, seg = _dsk_open_segment(h, d, "dskb02")
    _dsk_need02(seg, "dskb02")
    return _dsk_b02(seg.hdr)
end
function dskb02(seg::DSKSegment)
    _dsk_need02(seg, "dskb02")
    return _dsk_b02(seg.hdr)
end

"""
    dskz02(handle, dladsc) -> (nv, np)
    dskz02(segment::DSKSegment) -> (nv, np)

Return the number of vertices and the number of plates of a type 2 segment, as
`dskz02_c`.

Throws `SpiceError(:typenotsupported)` if the segment does not have the data type 2.

# References

- [NAIF documentation of `dskz02_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dskz02_c.html)
"""
function dskz02(h::DASHandle, d::DLADescr)
    _, _, seg = _dsk_open_segment(h, d, "dskz02")
    _dsk_need02(seg, "dskz02")
    return seg.hdr.nv, seg.hdr.np
end
function dskz02(seg::DSKSegment)
    _dsk_need02(seg, "dskz02")
    return seg.hdr.nv, seg.hdr.np
end

"Checks of `start` and `room` that the fetch calls share; returns the element count to fetch."
function _dsk_fetch_count(
        who::AbstractString, what::AbstractString, start::Integer,
        room::Integer, size::Integer
    )
    room <= 0 && throw(SpiceError(:valueoutofrange, "$who: ROOM was $room; it must be positive"))
    (1 <= start <= size) || throw(
        SpiceError(
            :indexoutofrange,
            "$who: START was $start; the valid range of the $what is 1:$size"
        )
    )
    return min(Int(room), Int(size) - Int(start) + 1)
end

function _dsk_p02(ints::Vector{Int32}, seg::DSKSegment, start::Integer, room::Integer)
    _dsk_need02(seg, "dskp02")
    n = _dsk_fetch_count("dskp02", "plates", start, room, seg.hdr.np)
    return [SVector{3, Int}(_dsk_plate(ints, seg, start + i - 1)) for i in 1:n]
end

function _dsk_v02(dps::Vector{Float64}, seg::DSKSegment, start::Integer, room::Integer)
    _dsk_need02(seg, "dskv02")
    n = _dsk_fetch_count("dskv02", "vertices", start, room, seg.hdr.nv)
    return [_dsk_vertex(dps, seg, start + i - 1) for i in 1:n]
end

function _dsk_n02(ints::Vector{Int32}, dps::Vector{Float64}, seg::DSKSegment, plid::Integer)
    _dsk_need02(seg, "dskn02")
    i1, i2, i3 = _dsk_plate(ints, seg, plid)
    v1 = _dsk_vertex(dps, seg, i1)
    v2 = _dsk_vertex(dps, seg, i2)
    v3 = _dsk_vertex(dps, seg, i3)
    return _m_ucrss(v2 - v1, v3 - v1)
end

"""
    _dsk_i02(ints, seg, item, start, room) -> Vector{Int}

`dski02`: at most `room` integers of the item `item` (1:14) from element `start`.
"""
function _dsk_i02(
        ints::Vector{Int32}, seg::DSKSegment, item::Integer, start::Integer,
        room::Integer
    )
    room <= 0 && throw(SpiceError(:valueoutofrange, "dski02: ROOM was $room; it must be positive"))
    hdr = seg.hdr
    hdr.cgscal < 1 && throw(
        SpiceError(
            :valueoutofrange,
            "dski02: the coarse voxel grid scale is $(hdr.cgscal); it must be at least 1"
        )
    )
    scalar = item == 1 ? hdr.nv : item == 2 ? hdr.np : item == 3 ? hdr.nvxtot :
        item == 5 ? hdr.cgscal : item == 6 ? hdr.voxnpt : item == 7 ? hdr.voxnpl :
        item == 8 ? hdr.vtxnpl : -1
    ibase = seg.dladsc.ibase
    if item in (1, 2, 3, 5, 6, 7, 8)
        # As CSPICE: the value is returned for START = 1; the size is not defined for
        # another START, which is an error.
        start == 1 && return Int[scalar]
        throw(SpiceError(:indexoutofrange, "dski02: START was $start; the item $item has one element"))
    end
    size, off = if item == 4
        3, ibase + 3
    elseif item == 9
        3 * hdr.np, _dsk_off_plates(seg)
    elseif item == 10
        hdr.voxnpt, _dsk_off_voxptr(seg)
    elseif item == 11
        hdr.voxnpl, _dsk_off_voxlst(seg)
    elseif item == 12
        hdr.nv, _dsk_off_vtxptr(seg)
    elseif item == 13
        hdr.vtxnpl, _dsk_off_vtxlst(seg)
    elseif item == 14
        _dsk_ncgr(hdr), _dsk_off_cgrptr(seg)
    else
        throw(SpiceError(:notsupported, "dski02: the keyword $item is not recognized"))
    end
    n = _dsk_fetch_count("dski02", "item $item", start, room, size)
    return Int[ints[off + start + i - 1] for i in 1:n]
end

"""
    _dsk_d02(dps, seg, item, start, room) -> Vector{Float64}

`dskd02`: at most `room` doubles of the item `item` (15:19) from element `start`.
"""
function _dsk_d02(
        dps::Vector{Float64}, seg::DSKSegment, item::Integer, start::Integer,
        room::Integer
    )
    room <= 0 && throw(SpiceError(:valueoutofrange, "dskd02: ROOM was $room; it must be positive"))
    dbase = seg.dladsc.dbase
    size, off = if item == 19
        3 * seg.hdr.nv, dbase + 34
    elseif item == 15
        24, dbase
    elseif item == 16
        6, dbase + 24
    elseif item == 17
        3, dbase + 30
    elseif item == 18
        1, dbase + 33
    else
        throw(SpiceError(:notsupported, "dskd02: the keyword $item is not recognized"))
    end
    n = _dsk_fetch_count("dskd02", "item $item", start, room, size)
    return Float64[dps[off + start + i - 1] for i in 1:n]
end

"""
    dskp02(handle, dladsc, start, room) -> Vector{SVector{3,Int}}
    dskp02([ctx | ks,] segment::DSKSegment, start, room)

Return at most `room` plates of a type 2 segment, from plate `start` on, as
`dskp02_c`.

A plate is three vertex numbers. Plate numbers and vertex numbers start at 1, as in
CSPICE. The result has fewer than `room` plates if the segment has no more.

Throws `SpiceError(:valueoutofrange)` if `room <= 0`, `:indexoutofrange` if `start` is
not in `1:np`, and `:typenotsupported` if the segment does not have the data type 2.

See also [`dskv02`](@ref), [`dskz02`](@ref), and [`dskw02`](@ref) for an example.

# References

- [NAIF documentation of `dskp02_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dskp02_c.html)
"""
function dskp02(h::DASHandle, d::DLADescr, start::Integer, room::Integer)
    ints, _, seg = _dsk_open_segment(h, d, "dskp02")
    return _dsk_p02(ints, seg, start, room)
end
dskp02(ks::KernelSet, seg::DSKSegment, start::Integer, room::Integer) =
    _dsk_p02(_dsk_file(ks, seg).ints, seg, start, room)

"""
    dskv02(handle, dladsc, start, room) -> Vector{SVector{3,Float64}}
    dskv02([ctx | ks,] segment::DSKSegment, start, room)

Return at most `room` vertices of a type 2 segment (km, in the frame of the segment), from
vertex `start` on, as
`dskv02_c`. Vertex numbers start at 1, as in CSPICE.

Throws `SpiceError(:valueoutofrange)` if `room <= 0`, `:indexoutofrange` if `start` is
not in `1:nv`, and `:typenotsupported` if the segment does not have the data type 2.

# References

- [NAIF documentation of `dskv02_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dskv02_c.html)
"""
function dskv02(h::DASHandle, d::DLADescr, start::Integer, room::Integer)
    _, dps, seg = _dsk_open_segment(h, d, "dskv02")
    return _dsk_v02(dps, seg, start, room)
end
dskv02(ks::KernelSet, seg::DSKSegment, start::Integer, room::Integer) =
    _dsk_v02(_dsk_file(ks, seg).dps, seg, start, room)

"""
    dskn02(handle, dladsc, plid) -> SVector{3,Float64}
    dskn02([ctx | ks,] segment::DSKSegment, plid)

Return the outward unit normal of plate `plid` of a type 2 segment, as
`dskn02_c`.

It is the unit vector of `(v2 - v1) x (v3 - v1)` for the vertices `v1`, `v2`, `v3` of the
plate. It points outward because a DSK plate has its vertices in counterclockwise order
as seen from outside.

Throws `SpiceError(:indexoutofrange)` if `plid` is not in `1:np`, and `:typenotsupported`
if the segment does not have the data type 2.

# References

- [NAIF documentation of `dskn02_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dskn02_c.html)
"""
function dskn02(h::DASHandle, d::DLADescr, plid::Integer)
    ints, dps, seg = _dsk_open_segment(h, d, "dskn02")
    return _dsk_n02(ints, dps, seg, plid)
end
function dskn02(ks::KernelSet, seg::DSKSegment, plid::Integer)
    file = _dsk_file(ks, seg)
    return _dsk_n02(file.ints, file.dps, seg, plid)
end

"""
    dski02(handle, dladsc, item, start, room) -> Vector{Int}
    dski02([ctx | ks,] segment::DSKSegment, item, start, room)

Return at most `room` integers of the item `item` of a type 2 segment, from element
`start` on (1 is the first), as
`dski02_c`.

| `item` | Content                      | `item` | Content                  |
|:-------|:-----------------------------|:-------|:-------------------------|
| 1      | `NV`, vertex count           | 8      | `VTXNPL`, size of item 13 |
| 2      | `NP`, plate count            | 9      | plates                   |
| 3      | `NVXTOT`, voxel count        | 10     | voxel-plate pointers     |
| 4      | `VGREXT`, voxel grid extents | 11     | voxel-plate list         |
| 5      | `CGSCAL`, coarse voxel scale | 12     | vertex-plate pointers    |
| 6      | `VOXNPT`, size of item 10    | 13     | vertex-plate list        |
| 7      | `VOXNPL`, size of item 11    | 14     | coarse voxel grid        |

Throws `SpiceError(:valueoutofrange)` if `room <= 0`, `:notsupported` if `item` is not in
the table, and `:indexoutofrange` if `start` is not an element of the item.

See also [`dskd02`](@ref), [`dskb02`](@ref).

# References

- [NAIF documentation of `dski02_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dski02_c.html)
"""
function dski02(h::DASHandle, d::DLADescr, item::Integer, start::Integer, room::Integer)
    ints, _, seg = _dsk_open_segment(h, d, "dski02")
    return _dsk_i02(ints, seg, item, start, room)
end
dski02(ks::KernelSet, seg::DSKSegment, item::Integer, start::Integer, room::Integer) =
    _dsk_i02(_dsk_file(ks, seg).ints, seg, item, start, room)

"""
    dskd02(handle, dladsc, item, start, room) -> Vector{Float64}
    dskd02([ctx | ks,] segment::DSKSegment, item, start, room)

Return at most `room` doubles of the item `item` of a type 2 segment, from element `start`
on (1 is the first), as
`dskd02_c`.

| `item` | Content              | Doubles           |
|:-------|:---------------------|:------------------|
| 15     | DSK descriptor       | 24                |
| 16     | vertex bounds, km    | 6                 |
| 17     | voxel grid origin, km | 3                |
| 18     | voxel size, km       | 1                 |
| 19     | vertices, km         | 3 for each vertex |

Throws `SpiceError(:valueoutofrange)` if `room <= 0`, `:notsupported` if `item` is not in
`15:19`, and `:indexoutofrange` if `start` is not an element of the item.

See also [`dski02`](@ref).

# References

- [NAIF documentation of `dskd02_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dskd02_c.html)
"""
function dskd02(h::DASHandle, d::DLADescr, item::Integer, start::Integer, room::Integer)
    _, dps, seg = _dsk_open_segment(h, d, "dskd02")
    return _dsk_d02(dps, seg, item, start, room)
end
dskd02(ks::KernelSet, seg::DSKSegment, item::Integer, start::Integer, room::Integer) =
    _dsk_d02(_dsk_file(ks, seg).dps, seg, item, start, room)

for f in (:dskp02, :dskv02)
    @eval begin
        $f(ctx::SpiceContext, seg::DSKSegment, start::Integer, room::Integer) =
            $f(KernelSet(ctx), seg, start, room)
        $f(seg::DSKSegment, start::Integer, room::Integer) = $f(default_context(), seg, start, room)
    end
end
for f in (:dski02, :dskd02)
    @eval begin
        $f(ctx::SpiceContext, seg::DSKSegment, item::Integer, start::Integer, room::Integer) =
            $f(KernelSet(ctx), seg, item, start, room)
        $f(seg::DSKSegment, item::Integer, start::Integer, room::Integer) =
            $f(default_context(), seg, item, start, room)
    end
end
dskn02(ctx::SpiceContext, seg::DSKSegment, plid::Integer) = dskn02(KernelSet(ctx), seg, plid)
dskn02(seg::DSKSegment, plid::Integer) = dskn02(default_context(), seg, plid)

"""
    dskx02(handle, dladsc, vertex, raydir) -> Union{Nothing,Tuple{Int,SVector{3,Float64}}}
    dskx02([ctx | ks,] segment::DSKSegment, vertex, raydir)

Return `(plid, xpt)`, the plate number and the point where the ray from `vertex` along
`raydir` first meets the plates of one type 2 segment, as
`dskx02_c`, or `nothing` if
the ray meets no plate.

`vertex` (km) and `raydir` are in the frame of the segment, relative to the center of that
frame, and so is `xpt`. `nothing` replaces the `found` flag of CSPICE. The form with a
context uses the tolerances of the context ([`dskstl`](@ref)). The forms with a handle or
with a `KernelSet` use the column "Value at start" of [`dskgtl`](@ref).

A ray through an edge or a vertex meets several plates at one point. The plate number is
then that of `dskx02_c`: the nearest hit in the first voxel along the ray that has one,
and for equal distances the plate that comes first in the plate list of the voxel.
Rounding decides between the plates, so [`dskxsi`](@ref) can return another of them for
the same ray.

Throws `SpiceError(:rayiszerovector)` if `raydir` is zero, `:typenotsupported` if the
segment does not have the data type 2, and `:arraytoosmall` where `dskx02_c` runs out of
room, whether the ray meets a plate or not: if the ray crosses 50000 voxels or more of
the voxel grid of the segment, or if the plate lists of the voxels that `dskx02_c`
collects before it tests a plate have more than 256000 entries. These are the voxels of
the first half of the ray, then, without a hit there, those of the second half; a voxel
counts if its coarse voxel is not empty.

See also [`dskxsi`](@ref), and [`dskw02`](@ref) for an example.

# References

- [NAIF documentation of `dskx02_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dskx02_c.html)
"""
function dskx02(h::DASHandle, d::DLADescr, vertex, raydir)
    ints, dps, seg = _dsk_open_segment(h, d, "dskx02")
    _dsk_need02(seg, "dskx02")
    plid, xpt, found = _dsk_x02(
        ints, dps, seg, _DSK_DEFAULT_TOLS, _dsk_vec3(vertex),
        _dsk_vec3(raydir)
    )
    return found ? (plid, xpt) : nothing
end
function _dsk_x02_loaded(ks::KernelSet, tols::DSKTolerances, seg::DSKSegment, vertex, raydir)
    file = _dsk_file(ks, seg)
    _dsk_need02(seg, "dskx02")
    plid, xpt, found = _dsk_x02(
        file.ints, file.dps, seg, tols, _dsk_vec3(vertex),
        _dsk_vec3(raydir)
    )
    return found ? (plid, xpt) : nothing
end
dskx02(ks::KernelSet, seg::DSKSegment, vertex, raydir) =
    _dsk_x02_loaded(ks, _DSK_DEFAULT_TOLS, seg, vertex, raydir)
dskx02(ctx::SpiceContext, seg::DSKSegment, vertex, raydir) =
    _dsk_x02_loaded(KernelSet(ctx), dsktolerances(ctx), seg, vertex, raydir)
dskx02(seg::DSKSegment, vertex, raydir) = dskx02(default_context(), seg, vertex, raydir)

# ---------------------------------------------------------------------------------------
# Bodies and surfaces of a file
# ---------------------------------------------------------------------------------------

"The descriptors of all segments of the DSK file `path`, after the checks of `dskobj`."
function _dsk_file_descrs(path::AbstractString, who::AbstractString)
    arch, kind = getfat(path)
    arch == "XFR" && throw(
        SpiceError(
            :invalidformat,
            "$who: the file $path has the architecture $arch; it must be a binary DSK file"
        )
    )
    arch == "DAS" || throw(
        SpiceError(
            :invalidarchtype,
            "$who: the file $path has the architecture $arch; DAS is required"
        )
    )
    kind == "DSK" || throw(
        SpiceError(
            :invalidfiletype,
            "$who: the file $path has the type $kind; DSK is required"
        )
    )
    h = dasopr(path)
    try
        return DSKDescr[_dsk_descr(h.dps, d, h.path) for d in _dla_segments(h.ints, h.path)]
    finally
        dascls(h)
    end
end

"""
    dskobj(path) -> Vector{Int}

Return the ID codes of the bodies that have a segment in the DSK file `path`, sorted and
without repetition, as
`dskobj_c`.

The file is read from disk and need not be loaded.

Throws `SpiceError(:invalidformat)` if the file is a transfer file, `:invalidarchtype` if
it is not a DAS file, `:invalidfiletype` if it is not a DSK file, and the error kinds of
[`getfat`](@ref) and [`dasopr`](@ref).

See also [`dsksrf`](@ref), [`dskobj!`](@ref).

# References

- [NAIF documentation of `dskobj_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dskobj_c.html)
"""
dskobj(path::AbstractString) = sort!(unique!(Int[d.center for d in _dsk_file_descrs(path, "dskobj")]))

"""
    dskobj!(ids, path) -> ids

Insert the ID codes of the bodies that have a segment in the DSK file `path` into the
vector `ids`, as
`dskobj_c` does with a SPICE cell.

`ids` is used as a set: on return it is sorted and without duplicates. A call that
throws leaves `ids` unchanged. Throws the errors of [`dskobj`](@ref).

!!! warning "Difference from CSPICE"
    The vector comes first, as in SPICE.jl; CSPICE has the cell last.

# References

- [NAIF documentation of `dskobj_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dskobj_c.html)
"""
dskobj!(ids::AbstractVector{<:Integer}, path::AbstractString) = _add_ids!(ids, dskobj(path))

"""
    dsksrf(path, bodyid) -> Vector{Int}

Return the ID codes of the surfaces of the body `bodyid` that have a segment in the DSK
file `path`, sorted and without repetition, as
`dsksrf_c`.

The errors are those of [`dskobj`](@ref).

See also [`dsksrf!`](@ref).

# References

- [NAIF documentation of `dsksrf_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dsksrf_c.html)
"""
function dsksrf(path::AbstractString, bodyid::Integer)
    id = _int32_arg(bodyid)
    return sort!(unique!(Int[d.surfce for d in _dsk_file_descrs(path, "dsksrf") if d.center == id]))
end

"""
    dsksrf!(ids, path, bodyid) -> ids

Insert the ID codes of the surfaces of the body `bodyid` that have a segment in the DSK
file `path` into the vector `ids`, as
`dsksrf_c` does with a SPICE cell.

`ids` is used as a set, as in [`dskobj!`](@ref). Throws the errors of [`dskobj`](@ref).

!!! warning "Difference from CSPICE"
    The vector comes first, as in SPICE.jl; CSPICE has the cell last.

# References

- [NAIF documentation of `dsksrf_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dsksrf_c.html)
"""
dsksrf!(ids::AbstractVector{<:Integer}, path::AbstractString, bodyid::Integer) =
    _add_ids!(ids, dsksrf(path, bodyid))

# ---------------------------------------------------------------------------------------
# Ray-surface intercept on the loaded segments
# ---------------------------------------------------------------------------------------

@noinline _dsk_bad_frame(kind::Symbol, fixref, target, center) = throw(
    SpiceError(
        kind,
        kind === :invalidframe ?
            "the reference frame $fixref is not centered at the target body $target; the ID " *
            "code of the frame center is $center" :
            kind === :noframeinfo ? "attributes of the reference frame $fixref could not be determined" :
            "the reference frame $fixref is not recognized"
    )
)

"""
    _dsk_fixfid(ks, fixref, trgcde, target, nocode = :idcodenotfound, noinfo = :noframeinfo) -> Int32

The ID of the body-fixed frame `fixref` (a name or an ID) after the checks of `dskxsi`:
the frame is known (`SpiceError(nocode)` for a name without an ID, `SpiceError(noinfo)`
for an ID without a frame) and its center is the target (`:invalidframe`). The
geometry calls (`_geo_fixfid`) throw `:noframe` for both.
"""
@inline function _dsk_fixfid(
        ks::KernelSet, fixref, trgcde::Int32, target,
        nocode::Symbol = :idcodenotfound, noinfo::Symbol = :noframeinfo
    )
    fixfid = _frame_code(ks, fixref)
    fixfid == 0 && _dsk_bad_frame(nocode, fixref, target, 0)
    fd = _frame_def_or_nothing(ks, fixfid)
    fd === nothing && _dsk_bad_frame(noinfo, fixref, target, 0)
    fd.center == trgcde || _dsk_bad_frame(:invalidframe, fixref, target, fd.center)
    return fixfid
end

@noinline _dsk_bad_pri() = throw(
    SpiceError(
        :badpriorityspec, "the PRI flag was set to " *
            "true; prioritized searches are not supported, as in this version of CSPICE"
    )
)

"""
    dskxsi([ctx | ks,] pri, target, srflst, et, fixref, vertex, raydir)
        -> Union{Nothing,Tuple{SVector{3,Float64},DSKSegment,Int}}

Return `(xpt, segment, plid)` for the first point where the ray from `vertex` along
`raydir` meets the surface that the loaded DSK segments of `target` define, as
`dskxsi_c`, or `nothing` if there is no intercept.

# Arguments
- `pri`: must be `false`. All segments have the same priority and the nearest intercept
  wins.
- `target`: body name or body ID.
- `srflst`: surface IDs (a vector or a tuple); an empty list accepts every surface of the
  body.
- `et`: epoch, seconds past J2000 TDB. It selects the segments by coverage, and the frames
  are evaluated at it.
- `fixref`: name or ID of a body-fixed frame that is centered on the target.
- `vertex`, `raydir`: the ray in the frame `fixref`; `vertex` is in km, relative to the
  center of the target.

`xpt` is in the frame `fixref` (km). `segment` is a [`DSKSegment`](@ref) and `plid` is the
plate number, from 1. They replace the handle, the DLA descriptor, the DSK descriptor and
the first element of `ic` of CSPICE; `dc` of CSPICE has no content for the data type 2.
`nothing` replaces the `found` flag.

As in CSPICE, a ray that starts outside of the bounding sphere of the surface is searched
from the point where it enters that sphere. For a ray through an edge or a vertex of the
plates, `plid` can therefore differ from the plate that [`dskx02`](@ref) returns for the
same ray; `xpt` agrees to rounding.

!!! warning "Difference from CSPICE"
    `segment` and `plid` are those of the returned point. `dskxsi_c` of CSPICE N0067
    returns the plate of the last segment searched that had an intercept, which need not
    be the segment of the point.

The form with a context uses the tolerances of the context ([`dskstl`](@ref)). The form
with a `KernelSet` uses the column "Value at start" of [`dskgtl`](@ref). The call reads one snapshot of the
loaded kernels and writes nothing, so many threads can call it while another thread loads
kernels. With an integer `target`, an integer `fixref` and `SVector` arguments it does not
allocate.

Throws `SpiceError`:
- `:emptystring` if `target` or `fixref` is an empty string;
- `:badpriorityspec` if `pri` is `true`, as CSPICE;
- `:idcodenotfound` if the target or the frame is not known, `:noframeinfo` if the center
  of the frame is not known, `:invalidframe` if the frame is not centered on the target;
- `:noloadeddskfiles` if no DSK file is loaded, `:nodsksegments` if no DSK segment of
  the target is loaded, `:dskdatanotfound` if no loaded segment has a surface of `srflst`;
- `:zerovector` if `raydir` is zero, unless `vertex` is inside the bounding sphere of
  the surface and no segment with a surface of `srflst` covers `et`.

See also [`dskxv`](@ref), [`dskx02`](@ref), [`latsrf`](@ref), and [`dskw02`](@ref) for an
example.

# References

- [NAIF documentation of `dskxsi_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dskxsi_c.html)
"""
function dskxsi(
        ks::KernelSet, pri::Bool, target::NameOrID, srflst, et::Real, fixref::NameOrID,
        vertex, raydir
    )
    return _dsk_xsi(ks, _DSK_DEFAULT_TOLS, pri, target, srflst, et, fixref, vertex, raydir)
end
function dskxsi(
        ctx::SpiceContext, pri::Bool, target::NameOrID, srflst, et::Real,
        fixref::NameOrID, vertex, raydir
    )
    return _dsk_xsi(
        KernelSet(ctx), dsktolerances(ctx), pri, target, srflst, et, fixref,
        vertex, raydir
    )
end
dskxsi(pri::Bool, target::NameOrID, srflst, et::Real, fixref::NameOrID, vertex, raydir) =
    dskxsi(default_context(), pri, target, srflst, et, fixref, vertex, raydir)

@inline function _dsk_xsi(
        ks::KernelSet, tols::DSKTolerances, pri::Bool, target, srflst,
        et::Real, fixref, vertex, raydir
    )
    _int32_args(srflst, "surface ID")
    _chkfstr("dskxsi", "string `target`", target)       # CHKFSTR of dskxsi_c
    _chkfstr("dskxsi", "string `fixref`", fixref)
    pri && _dsk_bad_pri()
    trgcde = _body_id(ks, target, "target")
    fixfid = _dsk_fixfid(ks, fixref, trgcde, target)
    xpt, idx, plid, found = _dsk_bux(
        ks, tols, trgcde, srflst, Float64(et), fixfid,
        _dsk_vec3(vertex), _dsk_vec3(raydir)
    )
    found || return nothing
    return xpt, (@inbounds ks.dsk[trgcde][idx]), plid
end

"""
    dskxv!(xptarr, fndarr, [ctx | ks,] pri, target, srflst, et, fixref, vtxarr, dirarr)
        -> (xptarr, fndarr)

Compute the intercepts of a set of rays as [`dskxv`](@ref) does, and store them in
`xptarr` (a vector of `SVector{3,Float64}`) and `fndarr` (a vector of `Bool`).

With an integer `target`, an integer `fixref` and vectors of `SVector{3,Float64}` the call
does not allocate.

Throws `SpiceError(:badarg)` unless `dirarr`, `xptarr` and `fndarr` have one element for
each ray of `vtxarr`, and the error kinds of [`dskxv`](@ref).

# References

- [NAIF documentation of `dskxv_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dskxv_c.html)
"""
function dskxv!(
        xptarr::AbstractVector{Vec3{Float64}}, fndarr::AbstractVector{Bool},
        ks::KernelSet, pri::Bool, target::NameOrID, srflst, et::Real, fixref::NameOrID, vtxarr,
        dirarr
    )
    return _dsk_xv!(
        xptarr, fndarr, ks, _DSK_DEFAULT_TOLS, pri, target, srflst, et, fixref,
        vtxarr, dirarr
    )
end
function dskxv!(
        xptarr::AbstractVector{Vec3{Float64}}, fndarr::AbstractVector{Bool},
        ctx::SpiceContext, pri::Bool, target::NameOrID, srflst, et::Real, fixref::NameOrID,
        vtxarr, dirarr
    )
    return _dsk_xv!(
        xptarr, fndarr, KernelSet(ctx), dsktolerances(ctx), pri, target, srflst,
        et, fixref, vtxarr, dirarr
    )
end
dskxv!(
    xptarr::AbstractVector{Vec3{Float64}}, fndarr::AbstractVector{Bool}, pri::Bool,
    target::NameOrID, srflst, et::Real, fixref::NameOrID, vtxarr, dirarr
) =
    dskxv!(xptarr, fndarr, default_context(), pri, target, srflst, et, fixref, vtxarr, dirarr)

# The CHKFSTR of `dskxv_c`, which comes before every other check of `dskxv` and `dskxv!`.
@inline function _dskxv_chkfstr(target, fixref)
    _chkfstr("dskxv", "string `target`", target)
    _chkfstr("dskxv", "string `fixref`", fixref)
    return nothing
end

function _dsk_xv!(
        xptarr::AbstractVector{Vec3{Float64}}, fndarr::AbstractVector{Bool},
        ks::KernelSet, tols::DSKTolerances, pri::Bool, target, srflst, et::Real, fixref,
        vtxarr, dirarr
    )
    _int32_args(srflst, "surface ID")
    _dskxv_chkfstr(target, fixref)
    pri && _dsk_bad_pri()
    nrays = _dsk_count3(vtxarr)
    nrays < 1 && throw(SpiceError(:invalidcount, "dskxv: the number of rays must be positive"))
    (_dsk_count3(dirarr) == nrays && length(xptarr) == nrays && length(fndarr) == nrays) ||
        throw(SpiceError(:badarg, "dskxv: the ray arrays and the result arrays must have one element for each ray"))
    trgcde = _body_id(ks, target, "target")
    fixfid = _dsk_fixfid(ks, fixref, trgcde, target)
    t = Float64(et)
    segs = _dsk_body_segments(ks, trgcde)
    _, maxrad = _dsk_sph(ks, segs, trgcde, srflst)
    for i in 1:nrays                     # invariant: the results of the rays 1 .. i-1 are stored
        xpt, _, _, found = _dsk_bux_ray(
            ks, tols, segs, maxrad, trgcde, srflst, t, fixfid, _dsk_get3(vtxarr, i),
            _dsk_get3(dirarr, i)
        )
        xptarr[begin + i - 1] = xpt
        fndarr[begin + i - 1] = found
    end
    return xptarr, fndarr
end

"""
    dskxv([ctx | ks,] pri, target, srflst, et, fixref, vtxarr, dirarr) -> (xptarr, fndarr)

Return the intercepts of a set of rays with the surface that the loaded DSK segments of
`target` define, as
`dskxv_c`.

`vtxarr` and `dirarr` hold the vertices (km) and the directions of the n rays: 3 x n
matrices, or vectors of n 3-vectors. `xptarr[i]` is the intercept of ray `i` (an
`SVector{3,Float64}`, km; zero if there is none) and `fndarr[i]` tells whether it exists.
The other arguments are those of [`dskxsi`](@ref).

Throws `SpiceError(:invalidcount)` if there is no ray, and the error kinds of
[`dskxsi`](@ref).

See also [`dskxv!`](@ref).

# References

- [NAIF documentation of `dskxv_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dskxv_c.html)
"""
function dskxv(
        ks::Union{KernelSet, SpiceContext}, pri::Bool, target::NameOrID, srflst, et::Real,
        fixref::NameOrID, vtxarr, dirarr
    )
    _dskxv_chkfstr(target, fixref)
    n = _dsk_count3(vtxarr)
    return dskxv!(
        Vector{Vec3{Float64}}(undef, n), Vector{Bool}(undef, n), ks, pri, target,
        srflst, et, fixref, vtxarr, dirarr
    )
end
dskxv(pri::Bool, target::NameOrID, srflst, et::Real, fixref::NameOrID, vtxarr, dirarr) =
    dskxv(default_context(), pri, target, srflst, et, fixref, vtxarr, dirarr)

# ---------------------------------------------------------------------------------------
# Plate utilities
# ---------------------------------------------------------------------------------------

"""
    pltexp(iverts, delta) -> SVector{3,SVector{3,Float64}}

Return the vertices of the plate `iverts` after an expansion about its centroid by the
fraction `delta`, as
`pltexp_c`.

`iverts` holds the three vertices: three 3-vectors, or the columns of a 3 x 3 matrix. The
distance of each vertex from the centroid is multiplied by `1 + delta`, so the result is
in the same plane and has the same orientation.

Throws `SpiceError(:badarg)` unless `iverts` holds three vertices.

# References

- [NAIF documentation of `pltexp_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/pltexp_c.html)
"""
function pltexp(iverts, delta::Real)
    _dsk_count3(iverts) == 3 || throw(SpiceError(:badarg, "pltexp: three vertices are required"))
    a, b, c = _dsk_pltexp(
        _dsk_get3(iverts, 1), _dsk_get3(iverts, 2), _dsk_get3(iverts, 3),
        Float64(delta)
    )
    return SVector{3, Vec3{Float64}}(a, b, c)
end

"""
    pltnrm(v1, v2, v3) -> SVector{3,Float64}

Return the normal `(v2 - v1) x (v3 - v2)` of the plate with the vertices `v1`, `v2`,
`v3`, as
`pltnrm_c`.

The normal follows the right-hand rule: it points to the side from which the vertices
are in counterclockwise order. The result does not have unit length. It is zero for a
degenerate plate. Up to rounding it is equal to `(v2 - v1) x (v3 - v1)`, whose unit
vector [`dskn02`](@ref) returns.

# References

- [NAIF documentation of `pltnrm_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/pltnrm_c.html)
"""
pltnrm(v1, v2, v3) = _dsk_pltnrm(_dsk_vec3(v1), _dsk_vec3(v2), _dsk_vec3(v3))

"""
    pltnp(point, v1, v2, v3) -> (pnear, dist)

Return the point of the plate with the vertices `v1`, `v2`, `v3` that is nearest to
`point`, and its distance from `point`, as
`pltnp_c`. A degenerate plate (a line segment
or a point) is accepted.

# References

- [NAIF documentation of `pltnp_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/pltnp_c.html)
"""
pltnp(point, v1, v2, v3) = _dsk_pltnp(_dsk_vec3(point), _dsk_vec3(v1), _dsk_vec3(v2), _dsk_vec3(v3))

"Throws `SpiceError(:indexoutofrange)` unless every vertex number of `plates` is in `1:nv`."
function _dsk_check_plates(who::AbstractString, plates, np::Int, nv::Int)
    for i in 1:np                        # invariant: the plates 1 .. i-1 are valid
        p = plates isa AbstractMatrix ? (plates[1, i], plates[2, i], plates[3, i]) : plates[begin + i - 1]
        length(p) == 3 || throw(SpiceError(:badarg, "$who: plate $i does not have 3 vertex numbers"))
        for j in 1:3
            (1 <= p[j] <= nv) || throw(
                SpiceError(
                    :indexoutofrange, "$who: vertex number " *
                        "$(p[j]) of plate $i is not in the range 1:$nv"
                )
            )
        end
    end
    return nothing
end

@inline _dsk_plate3(plates::AbstractMatrix, i::Int) = (Int(plates[1, i]), Int(plates[2, i]), Int(plates[3, i]))
@inline function _dsk_plate3(plates::AbstractVector, i::Int)
    p = plates[begin + i - 1]
    return Int(p[begin]), Int(p[begin + 1]), Int(p[begin + 2])
end

"""
    pltar(vrtces, plates) -> Float64

Return the total area of a set of plates, as
`pltar_c`.

`vrtces` and `plates` are 3 x n matrices or vectors of 3-vectors. A plate is three vertex
numbers, which start at 1. An empty set of plates gives 0.

Throws `SpiceError(:toofewvertices)` if there is a plate and fewer than 3 vertices, and
`:indexoutofrange` if a vertex number is not in `1:nv`.

See also [`pltvol`](@ref).

# References

- [NAIF documentation of `pltar_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/pltar_c.html)
"""
function pltar(vrtces, plates)
    nv = _dsk_count3(vrtces)
    np = _dsk_count3(plates)
    np == 0 && return 0.0
    nv < 3 && throw(
        SpiceError(
            :toofewvertices,
            "pltar: at least 3 vertices are needed, but NV = $nv"
        )
    )
    _dsk_check_plates("pltar", plates, np, nv)
    area = 0.0
    for i in 1:np                        # invariant: area is the sum over the plates 1 .. i-1
        i1, i2, i3 = _dsk_plate3(plates, i)
        v1 = _dsk_get3(vrtces, i1)
        v2 = _dsk_get3(vrtces, i2)
        v3 = _dsk_get3(vrtces, i3)
        area += _m_norm(_m_cross(v2 - v1, v3 - v2)) * 0.5
    end
    return area
end

"""
    pltvol(vrtces, plates) -> Float64

Return the volume of the region that a set of plates encloses, as
`pltvol_c`.

`vrtces` and `plates` are 3 x n matrices or vectors of 3-vectors. A plate is three vertex
numbers, which start at 1. The plates must form a closed surface with outward normals;
the call does not check this.

Throws `SpiceError(:toofewvertices)` if there are fewer than 4 vertices, `:toofewplates`
if there are fewer than 4 plates, and `:indexoutofrange` if a vertex number is not in
`1:nv`.

# References

- [NAIF documentation of `pltvol_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/pltvol_c.html)
"""
function pltvol(vrtces, plates)
    nv = _dsk_count3(vrtces)
    np = _dsk_count3(plates)
    nv < 4 && throw(
        SpiceError(
            :toofewvertices,
            "pltvol: at least 4 vertices are needed, but NV = $nv"
        )
    )
    np < 4 && throw(SpiceError(:toofewplates, "pltvol: at least 4 plates are needed, but NP = $np"))
    _dsk_check_plates("pltvol", plates, np, nv)
    vol = 0.0
    for i in 1:np                        # invariant: vol is the sum over the plates 1 .. i-1
        i1, i2, i3 = _dsk_plate3(plates, i)
        a = _dsk_get3(vrtces, i1)
        b = _dsk_get3(vrtces, i2)
        c = _dsk_get3(vrtces, i3)
        det = a[1] * (b[2] * c[3] - c[2] * b[3]) - b[1] * (a[2] * c[3] - c[2] * a[3]) +
            c[1] * (a[2] * b[3] - b[2] * a[3])
        vol += det / 6.0
    end
    return vol
end
