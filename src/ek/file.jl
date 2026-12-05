# The EK file layer: pages, trees, segment and column descriptors. A paged DAS has pages of
# 1024 characters, 128 doubles or 256 integers, each ending in a forward pointer and a link
# count; integer page 1 holds the root of the B*-tree of segments. The functions read from a
# store (`chars`, `dps`, `ints`).

const _EK_ARCH = 8                # architecture code at integer address 1
const _EK_SDSCSZ = 24             # size of a segment descriptor
const _EK_CDSCSZ = 11             # size of a column descriptor
const _EK_TNAMSZ = 64             # characters of a table name or an alias (`TNAMSZ`)
const _EK_CNAMSZ = 32             # characters of a column name
const _EK_MXCLSG = 100            # largest number of columns of a segment
const _EK_CPSIZE = 1014           # data characters of a character page
const _EK_DPSIZE = 126            # data doubles of a double page
const _EK_IPSIZE = 254            # data integers of an integer page
const _EK_NULL = -2               # data pointer of a null entry
const _EK_UNINIT = -1             # data pointer of an entry that was never written
const _EK_NOBACK = -3             # data pointer without backup (shadowing; not written)

# Positions in a segment descriptor (`eksegdsc.inc`).
const _EK_EKTIDX = 1              # segment type
const _EK_SNOIDX = 2              # segment number
const _EK_IMDIDX = 3              # integer base of the segment metadata
const _EK_TNMIDX = 4              # character base of the table name
const _EK_NCIDX = 5               # number of columns
const _EK_NRIDX = 6               # number of rows
const _EK_RTIDX = 7               # root page of the record tree
const _EK_CPTIDX = 8              # root page of the character data page tree
const _EK_DPTIDX = 9              # root page of the double data page tree
const _EK_IPTIDX = 10             # root page of the integer data page tree
const _EK_MFLIDX = 11             # "modified" flag
const _EK_IFLIDX = 12             # "initialized" flag
const _EK_SHDIDX = 13             # shadowing flag
# 14 and 15: companion file handle and segment number, not used
const _EK_LCPIDX = 16             # last character, double, integer data page: 16, 17, 18
const _EK_LCWIDX = 19             # last word in use of those pages: 19, 20, 21
const _EK_NMLIDX = 22             # character base of the column names

# Positions in a column descriptor (`ekcoldsc.inc`).
const _EK_CLSIDX = 1
const _EK_TYPIDX = 2
const _EK_LENIDX = 3
const _EK_SIZIDX = 4
const _EK_NAMIDX = 5
const _EK_IXTIDX = 6
const _EK_IXPIDX = 7
const _EK_NFLIDX = 8
const _EK_ORDIDX = 9
const _EK_METIDX = 10

# Positions in a tree page (`ektree.inc`). The root node holds up to 82 keys, another
# node up to 62; a key of a node is the number of keys of the subtree of the node that
# are not greater than it, so a key is the offset of the node plus the stored value.
const _EK_TRTYPE = 1              # root: tree type (1)
const _EK_TRNNOD = 2              # root: number of nodes
const _EK_TRNKEY = 3              # root: number of keys of the tree
const _EK_TRDPTH = 4              # root: depth
const _EK_TRNKR = 5               # root: number of keys of the root node
const _EK_TRKEYR = 5              # root: base of the keys
const _EK_TRKIDR = 88             # root: base of the child pointers
const _EK_TRDATR = 172            # root: base of the data values
const _EK_TRNKC = 1               # child: number of keys
const _EK_TRKEYC = 1              # child: base of the keys
const _EK_TRKIDC = 64             # child: base of the child pointers
const _EK_TRDATC = 128            # child: base of the data values
const _EK_MXKEYR = 82
const _EK_MXKIDR = 83
const _EK_MXKEYC = 62
const _EK_MXKIDC = 63
const _EK_MNKEYC = 41             # smallest number of keys of a node that is not the root
const _EK_MNKIDC = 42
const _EK_MNKEYR = 1
const _EK_TRMXDP = 10             # largest depth of a tree

"""
    _ek_at(v, k)

Element `k` of the address space `v` of an EK file. Throws `SpiceError(:invalidformat)`
for an address outside `v`, which only a damaged file gives.
"""
@inline _ek_at(v::AbstractVector, k::Integer) =
    checkbounds(Bool, v, k) ? @inbounds(v[k]) : _ek_badaddr(k, length(v))
@noinline _ek_badaddr(k::Integer, n::Int) = throw(
    SpiceError(:invalidformat, "an EK file points to the address $k of an address space of $n words")
)

"The `n` words that follow the address `base` of the address space `v` of an EK file, as a view; throws as `_ek_at`."
@inline function _ek_words(v::AbstractVector, base::Int, n::Int)
    _ek_at(v, base + 1)
    _ek_at(v, base + n)
    return view(v, (base + 1):(base + n))
end

@inline _ek_cbase(p::Integer) = (Int(p) - 1) * 1024
@inline _ek_dbase(p::Integer) = (Int(p) - 1) * 128
@inline _ek_ibase(p::Integer) = (Int(p) - 1) * 256 + 256

"The base address of page `p` of type `t` (1 character, 2 double, 3 integer), as `zzekpgbs`: word `k` of the page is at `base + k`."
@inline _ek_base(t::Int, p::Integer) =
    t == 1 ? _ek_cbase(p) : t == 2 ? _ek_dbase(p) : _ek_ibase(p)

"The page of type `t` that holds the address `addr`, and its base, as `zzekpgpg`."
@inline function _ek_pgpg(t::Int, addr::Integer)
    a = Int(addr)
    p = t == 1 ? (a + 1023) ÷ 1024 : t == 2 ? (a + 127) ÷ 128 : (a - 1) ÷ 256
    return p, _ek_base(t, p)
end

"The integer that five base-128 characters at the character address `addr` encode (`prtdec`)."
@inline function _ek_gei(chars::AbstractVector{UInt8}, addr::Integer)
    n = 0
    for k in 0:4                         # invariant: n holds the digits before k
        n = 128 * n + Int(_ek_at(chars, addr + k))
    end
    return n
end

"""
    _ek_check(s, path, who) -> Nothing

The check of `zzekpgch`: the store `s` holds a paged EK of architecture 8 whose last
addresses lie inside its allocated pages. Throws `SpiceError(:wrongarchitecture)` or
`SpiceError(:invalidformat)`.
"""
function _ek_check(s, path::AbstractString, who::AbstractString)
    ints = s.ints
    (length(ints) >= 16 && ints[1] == _EK_ARCH) || throw(
        SpiceError(
            :wrongarchitecture,
            "$who: file $path has architecture $(isempty(ints) ? 0 : ints[1]), which is invalid " *
                "for paged access; the EK software version is $_EK_ARCH"
        )
    )
    topc = _ek_cbase(Int(ints[4]) + 1)
    topd = _ek_dbase(Int(ints[9]) + 1)
    topi = _ek_ibase(Int(ints[14]) + 1)
    length(s.chars) > topc && throw(
        SpiceError(
            :invalidformat,
            "$who: file $path has last char address $(length(s.chars)); `top' = $topc."
        )
    )
    length(s.dps) > topd && throw(
        SpiceError(
            :invalidformat,
            "$who: file $path has last d.p. address $(length(s.dps)); `top' = $topd."
        )
    )
    length(ints) > topi && throw(
        SpiceError(
            :invalidformat,
            "$who: file $path has last int. address $(length(ints)); `top' = $topi."
        )
    )
    return nothing
end

"Number of elements of the sorted integers `ints[first:first+n-1]` that are not greater than `key` (`lstlei`)."
@inline function _ek_lstlei(ints::AbstractVector{Int32}, first::Int, n::Int, key::Int)
    lo = 0
    hi = n
    while lo < hi  # invariant: elements 1..lo are <= key, elements hi+1..n are > key
        mid = (lo + hi + 1) >> 1
        if _ek_at(ints, first + mid - 1) <= key
            lo = mid
        else
            hi = mid - 1
        end
    end
    return lo
end

"Number of keys of the tree with the root page `tree` (`zzektrsz`)."
@inline _ek_trsz(ints::AbstractVector{Int32}, tree::Integer) = Int(_ek_at(ints, _ek_ibase(tree) + _EK_TRNKEY))

"""
    _ek_trlk(ints, tree, key) -> (value, node, noffst, idx, level)

Look up `key` in the tree with the root page `tree`, as `zzektrlk`: the data value, the
page of the node that holds the key, the key offset of that node, the position of the
key in the node, and the level of the node (1 for the root). Throws
`SpiceError(:indexoutofrange)` unless `1 <= key <= _ek_trsz(ints, tree)`, and
`SpiceError(:bug)` for a damaged tree.
"""
function _ek_trlk(ints::AbstractVector{Int32}, tree::Integer, key::Integer)
    base = _ek_ibase(tree)
    totkey = Int(_ek_at(ints, base + _EK_TRNKEY))
    depth = Int(_ek_at(ints, base + _EK_TRDPTH))
    k = Int(key)
    (1 <= k <= totkey) || throw(
        SpiceError(
            :indexoutofrange,
            "Key = $k; valid range = 1:$totkey. Tree = $tree"
        )
    )
    prev = _ek_lstlei(ints, base + _EK_TRKEYR + 1, Int(_ek_at(ints, base + _EK_TRNKR)), k)
    prvkey = prev > 0 ? Int(_ek_at(ints, base + _EK_TRKEYR + prev)) : 0
    prvkey == k && return Int(_ek_at(ints, base + _EK_TRDATR + prev)), Int(tree), 0, prev, 1
    child = Int(_ek_at(ints, base + _EK_TRKIDR + prev + 1))
    noffst = prvkey
    level = 1
    while child > 0
        # invariant: the key is in the subtree of `child`, whose keys start after `noffst`
        level += 1
        level > depth && throw(
            SpiceError(
                :bug,
                "Runaway node pointer chain.  Key = $k; valid range = 1:$totkey. Tree = $tree"
            )
        )
        base = _ek_ibase(child)
        newkey = k - noffst
        prev = _ek_lstlei(ints, base + _EK_TRKEYC + 1, Int(_ek_at(ints, base + _EK_TRNKC)), newkey)
        prvkey = prev > 0 ? Int(_ek_at(ints, base + _EK_TRKEYC + prev)) : 0
        prvkey == newkey && return Int(_ek_at(ints, base + _EK_TRDATC + prev)), child, noffst, prev, level
        child = Int(_ek_at(ints, base + _EK_TRKIDC + prev + 1))
        noffst += prvkey
    end
    throw(
        SpiceError(
            :bug, "Key $k; valid range = 1:$totkey. Tree = $tree.  Key was not " *
                "found.  This probably indicates a corrupted file or a bug in the EK code."
        )
    )
end

"Data value of `key` in the tree with the root page `tree` (`zzektrdp`)."
@inline _ek_trdp(ints::AbstractVector{Int32}, tree::Integer, key::Integer) =
    _ek_trlk(ints, tree, key)[1]

# The key count of the root of `tree`; a damaged file can state any count, and each key
# takes an integer of the file.
function _ek_tree_count(ints::AbstractVector{Int32}, tree::Integer)
    n = _ek_trsz(ints, tree)
    0 <= n <= length(ints) || throw(
        SpiceError(:bug, "the tree with root page $tree states $n keys; the file has $(length(ints)) integers")
    )
    return n
end

"""
    _ek_tree_values(ints, tree) -> Vector{Int32}

All data values of the tree with the root page `tree`, in key order. Throws
`SpiceError(:bug)` for a tree whose nodes do not hold the number of keys that the root
states, or whose root states more keys than the file has integers.
"""
function _ek_tree_values(ints::AbstractVector{Int32}, tree::Integer)
    n = _ek_tree_count(ints, tree)
    out = Vector{Int32}(undef, n)
    depth = Int(_ek_at(ints, _ek_ibase(tree) + _EK_TRDPTH))
    filled = _ek_tree_walk!(out, 0, ints, Int(tree), true, depth)
    filled == n || throw(
        SpiceError(
            :bug,
            "the tree with root page $tree holds $filled keys, but its root states $n"
        )
    )
    return out
end

"""
In-order walk of the node `node`: appends its values to `out` after position `pos` and
returns the new position. `below` is the number of tree levels from this node down (the
depth of the tree for the root); a node of the last level is a leaf, and its child
pointers are not read, because CSPICE can leave old values there.
"""
function _ek_tree_walk!(
        out::Vector{Int32}, pos::Int, ints::AbstractVector{Int32}, node::Int,
        isroot::Bool, below::Int
    )
    below > _EK_TRMXDP && throw(SpiceError(:bug, "the tree node chain is deeper than $_EK_TRMXDP"))
    base = _ek_ibase(node)
    nkeys = Int(_ek_at(ints, base + (isroot ? _EK_TRNKR : _EK_TRNKC)))
    kidbase = base + (isroot ? _EK_TRKIDR : _EK_TRKIDC)
    datbase = base + (isroot ? _EK_TRDATR : _EK_TRDATC)
    for i in 1:nkeys  # invariant: `pos` values are in `out`, in key order
        child = below > 1 ? Int(_ek_at(ints, kidbase + i)) : 0
        child > 0 && (pos = _ek_tree_walk!(out, pos, ints, child, false, below - 1))
        pos < length(out) || throw(SpiceError(:bug, "a tree holds more keys than its root states"))
        pos += 1
        out[pos] = _ek_at(ints, datbase + i)
    end
    child = below > 1 ? Int(_ek_at(ints, kidbase + nkeys + 1)) : 0
    child > 0 && (pos = _ek_tree_walk!(out, pos, ints, child, false, below - 1))
    return pos
end

@inline _ek_segtree(s) = Int(_ek_at(s.ints, _ek_ibase(1) + 1))

@inline _ek_nseg(s) = _ek_trsz(s.ints, _ek_segtree(s))

"""
    _ek_mloc(s, segno) -> (page, base)

Integer page and integer base address of the metadata of segment `segno` (`zzekmloc`).
Throws `SpiceError(:invalidindex)` for a segment number outside `1:nseg`.
"""
function _ek_mloc(s, segno::Integer)
    nseg = _ek_nseg(s)
    (1 <= segno <= nseg) || throw(
        SpiceError(
            :invalidindex,
            "Segment number = $segno; valid range is 1:$nseg."
        )
    )
    page = _ek_trdp(s.ints, _ek_segtree(s), segno)
    return page, _ek_ibase(page)
end

"The 24 integers of the descriptor of segment `segno`, as a view of `s.ints` (`zzeksdsc`)."
@inline function _ek_sdsc(s, segno::Integer)
    _, base = _ek_mloc(s, segno)
    return _ek_words(s.ints, base, _EK_SDSCSZ)
end

function _ek_rstr(chars::AbstractVector{UInt8}, first::Int, last::Int)
    _ek_at(chars, first)
    _ek_at(chars, last)
    # invariant: characters after `last` are blank
    while last >= first && _ek_at(chars, last) == UInt8(' ')
        last -= 1
    end
    return String(chars[first:last])
end

function _ek_column(s, mbase::Integer, i::Integer)
    b = Int(mbase) + _EK_SDSCSZ + (Int(i) - 1) * _EK_CDSCSZ
    ints = s.ints
    w(k) = _ek_at(ints, b + k)
    nambas = Int(w(_EK_NAMIDX))
    dtype = w(_EK_TYPIDX)
    1 <= dtype <= 4 ||
        throw(SpiceError(:invalidformat, "a column of an EK file has the data type code $dtype"))
    return _EKColumn(
        _ek_rstr(s.chars, nambas + 1, nambas + _EK_CNAMSZ), w(_EK_CLSIDX), dtype,
        w(_EK_LENIDX), w(_EK_SIZIDX), w(_EK_IXTIDX), w(_EK_IXPIDX), w(_EK_NFLIDX) == 1,
        w(_EK_ORDIDX), w(_EK_METIDX)
    )
end

"""
    _ek_find_column(s, segdsc, column) -> _EKColumn

The descriptor of the column `column` of the segment with the descriptor `segdsc`, as
`zzekcdsc` (the name is compared without regard to case and blanks). Throws
`SpiceError(:bug)` if the segment has no such column, which is what CSPICE signals.
"""
function _ek_find_column(s, segdsc::AbstractVector{Int32}, column::AbstractString)
    mbase = Int(segdsc[_EK_IMDIDX])
    for i in 1:Int(segdsc[_EK_NCIDX])    # invariant: columns before i do not have the name
        col = _ek_column(s, mbase, i)
        _eqstr(col.name, column) && return col
    end
    throw(
        SpiceError(
            :bug, "Descriptor for column $column was not found. " *
                "Segment base = $mbase."
        )
    )
end

"""
    _ek_segment(s, segno) -> _EKSegment

Decode segment `segno` of the store `s`: descriptor, table name, column descriptors and
the record pointers of all rows. Throws `SpiceError(:invalidindex)` for a bad segment
number, `:invalidtype` for a segment type other than 1 and 2, and `:invalidformat` for
a descriptor whose counts are not possible.
"""
function _ek_segment(s, segno::Integer)
    _, base = _ek_mloc(s, segno)
    segdsc = _ek_words(s.ints, base, _EK_SDSCSZ)
    ncols = Int(segdsc[_EK_NCIDX])
    nrows = Int(segdsc[_EK_NRIDX])
    stype = Int(segdsc[_EK_EKTIDX])
    (1 <= ncols <= _EK_MXCLSG && nrows >= 0) || throw(
        SpiceError(
            :invalidformat,
            "segment $segno has $ncols columns and $nrows rows"
        )
    )
    tnb = Int(segdsc[_EK_TNMIDX])
    table = _ek_rstr(s.chars, tnb + 1, tnb + _EK_TNAMSZ)
    columns = _EKColumn[_ek_column(s, base, i) for i in 1:ncols]
    recptrs = if stype == 1
        v = _ek_tree_values(s.ints, segdsc[_EK_RTIDX])
        length(v) == nrows || throw(
            SpiceError(
                :invalidformat, "segment $segno states " *
                    "$nrows rows, but its record tree has $(length(v)) keys"
            )
        )
        v
    elseif stype == 2
        collect(Int32(1):Int32(nrows))
    else
        throw(SpiceError(:invalidtype, "The segment type $stype is not supported."))
    end
    ixvals = Vector{Int32}[_ek_index_values(s, c, nrows) for c in columns]
    return _EKSegment(Int32(segno), table, Int32(nrows), columns, recptrs, ixvals)
end

"An empty vector of record pointers: no decoded index. Never modified."
const _EK_NOIX = Int32[]

"Record pointer at position `key` of the order vector at `ixptr` in adjacent integer pages (index type 2)."
@inline function _ek_ordvec_value(ints::AbstractVector{Int32}, ixptr::Integer, key::Int)
    q = (key - 1) ÷ _EK_IPSIZE
    return Int(_ek_at(ints, Int(ixptr) + q * 256 + (key - q * _EK_IPSIZE)))
end

"""
    _ek_index_values(s, col, nrows) -> Vector{Int32}

The record pointers of the index of `col` in index order, read once at load so that a
search reads them in constant time: the values of the tree (index type 1) or of the
order vector (type 2). Empty for a column without index, for another index type, and
for a tree that does not hold `nrows` keys or cannot be read; the search then reads the
file and signals the error of CSPICE there.
"""
function _ek_index_values(s, col::_EKColumn, nrows::Int)
    (col.ixtype == 1 || col.ixtype == 2) || return _EK_NOIX
    return try
        if col.ixtype == 1
            # the key count of the root is checked first: a damaged count must not size a
            # vector
            _ek_trsz(s.ints, col.ixptr) == nrows ? _ek_tree_values(s.ints, col.ixptr) : _EK_NOIX
        else
            Int32[_ek_ordvec_value(s.ints, col.ixptr, k) for k in 1:nrows]
        end
    catch err
        (err isa SpiceError || err isa BoundsError) || rethrow()
        _EK_NOIX
    end
end

"Record pointer of row `recno` of the segment with the descriptor `segdsc` (`zzekrplk`)."
function _ek_rplk(s, segdsc::AbstractVector{Int32}, recno::Integer)
    stype = segdsc[_EK_EKTIDX]
    stype == 1 && return _ek_trdp(s.ints, segdsc[_EK_RTIDX], recno)
    stype == 2 || throw(SpiceError(:invalidtype, "The segment type $stype is not supported."))
    return Int(recno)
end

# --- Loading: the EK part of a `KernelSet` ---

"""
    open_ek(path) -> EKFile

Open the EK file at `path` for `furnsh` and decode its segments, as the first part of
`eklef`. The file is a DAS file of either byte order that holds a paged EK of
architecture 8 with at least one segment. In the result the address spaces are
memory-mapped where the file allows it. Throws `SpiceError` with the kinds of `dasopr`,
`:wrongarchitecture`, `:invalidformat` and `:eknosegments`. The columns of the segments
are checked by `_ek_build_tables`.
"""
function open_ek(path::AbstractString)
    h = _das_load(path, "furnsh", false)
    segs = try
        _ek_check(h, path, "furnsh")
        nseg = _ek_tree_count(h.ints, _ek_segtree(h))
        nseg < 1 && throw(SpiceError(:eknosegments, "The EK file $path contains no segments."))
        _EKSegment[_ek_segment(h, i) for i in 1:nseg]
    catch
        _das_release!(h)                 # see `_unmap!`
        rethrow()
    end
    return EKFile(String(path), :EK, h.chars, h.dps, h.ints, segs)
end
