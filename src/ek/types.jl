# Types of the EK subsystem used by `types.jl`. An EK file is a DAS file with ID word
# `DAS/EK`; a segment holds rows of one table; an entry is a value, an array or null.

"Codes of the EK data types, as `ektype.inc`: character, double, integer, time."
const _EK_CHR = 1
const _EK_DP = 2
const _EK_INT = 3
const _EK_TIME = 4

"Names of the EK data types in code order; `EKColumnAttr.dtype` holds one of them."
const _EK_TYPE_SYMBOLS = (:CHR, :DP, :INT, :TIME)

@inline _ek_dtype_code(s::Symbol) =
    s === :CHR ? 1 : s === :DP ? 2 : s === :INT ? 3 : s === :TIME ? 4 : 0

"""
    EKColumnAttr

Attributes of one EK column, as the attribute descriptor of
`ekcii_c` and `ekssum_c`.
[`ekcii`](@ref) and [`ekssum`](@ref) return it.

- `cclass`: the column class of CSPICE, the code of the storage layout in the file:
  1, 2 and 3 for scalar integer, double precision or time, and character columns; 4,
  5 and 6 for array columns of these types; 7, 8 and 9 for scalar columns with
  `FIXED_COUNT = TRUE` (see [`ekbseg`](@ref));
- `dtype`: `:CHR`, `:DP`, `:INT` or `:TIME`;
- `strlen`: the string length of a character column, -1 for strings of variable
  length, and 0 for a column of another type;
- `size`: the number of values of an entry, -1 for entries of variable size;
- `indexd`: true if the column has an index;
- `nullok`: true if the column can hold null entries.

!!! warning "Difference from CSPICE"
    `strlen` is 0 for a column that is not of type `:CHR`. CSPICE gives 1.

# References

- [NAIF documentation of `ekcii_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/ekcii_c.html)
"""
struct EKColumnAttr
    cclass::Int
    dtype::Symbol
    strlen::Int
    size::Int
    indexd::Bool
    nullok::Bool
end

"""
    EKSegmentSummary

Summary of one EK segment, the result of [`ekssum`](@ref).

- `tabnam`: the name of the table of the segment;
- `nrows`, `ncols`: the numbers of rows and columns;
- `cnames`: the column names, in the order of the segment;
- `cdescrs`: the [`EKColumnAttr`](@ref) of each column, in the same order.

`cnames` and `cdescrs` have `ncols` elements.
"""
struct EKSegmentSummary
    tabnam::String
    nrows::Int
    ncols::Int
    cnames::Vector{String}
    cdescrs::Vector{EKColumnAttr}
end

"""
    _EKColumn

One decoded column descriptor of a segment (the 11 integers of `ekcoldsc.inc`) with the
column name: class, data type code, string length (-1 variable), entry size (-1
variable), index type (-1 no index, 1 the index tree of a class 1 to 6 column, 2 the
order vector of a class 7 to 9 column), index pointer, null flag, ordinal position in
the segment, and the pointer to the integer metadata of a class 7 to 9 column.
"""
struct _EKColumn
    name::String
    cclass::Int32
    dtype::Int32
    strlen::Int32
    size::Int32
    ixtype::Int32
    ixptr::Int32
    nullok::Bool
    ord::Int32
    metptr::Int32
end

"""
    _EKSegment

One segment of a loaded EK file. `recptrs[r]` is the record pointer of row `r` (for a
segment of type 2, the fixed layout of the fast writers, the row number itself). `ixvals[j]` holds the
record pointers of the index of column `columns[j]` in index order, or nothing (an
empty vector) if the column has no index or its index could not be decoded at load.
Never modified after it was built.
"""
struct _EKSegment
    segno::Int32
    table::String
    nrows::Int32
    columns::Vector{_EKColumn}
    recptrs::Vector{Int32}
    ixvals::Vector{Vector{Int32}}
end

"""
    EKFile

One loaded EK file: the three DAS address spaces (`chars[a]`, `dps[a]`, `ints[a]` are
the character, the double and the integer at DAS address `a`; memory-mapped where the
file allows it) and the decoded segments in file order. `kind` is always `:EK`.
Nothing in an `EKFile` is modified after `furnsh` has built it.
"""
struct EKFile
    path::String
    kind::Symbol
    chars::Vector{UInt8}
    dps::Vector{Float64}
    ints::Vector{Int32}
    segments::Vector{_EKSegment}
end

"""
    EKTable

One loaded EK table, an entry of the table catalog of a context, which
[`ekntab`](@ref), [`ektnam`](@ref), [`ekccnt`](@ref) and [`ekcii`](@ref) read.
"""
struct EKTable
    name::String
    cnames::Vector{String}
    attrs::Vector{EKColumnAttr}
    segs::Vector{NTuple{2, Int32}}
    cols::Vector{Vector{_EKColumn}}
end

_ek_attr(c::_EKColumn) = EKColumnAttr(
    Int(c.cclass), _EK_TYPE_SYMBOLS[c.dtype],
    c.dtype == _EK_CHR ? Int(c.strlen) : 0, Int(c.size), c.ixtype != -1, c.nullok
)

_ek_same_attributes(a::_EKColumn, b::_EKColumn) = a.cclass == b.cclass && a.dtype == b.dtype &&
    a.strlen == b.strlen && a.size == b.size && (a.ixtype != -1) == (b.ixtype != -1) &&
    a.nullok == b.nullok

"Whether `cols` has the columns `names` with the attributes of `ref`, in any order."
function _ek_same_columns(cols::Vector{_EKColumn}, names::Vector{String}, ref::Vector{_EKColumn})
    length(cols) == length(names) || return false
    for (i, name) in enumerate(names)   # invariant: the columns of names[1:i-1] match
        j = findfirst(c -> c.name == name, cols)
        (j !== nothing && _ek_same_attributes(cols[j], ref[i])) || return false
    end
    return true
end

"""
    _ek_build_tables(files, prev=[], prevfiles=[]) -> Vector{EKTable}

The table catalog of the loaded EK `files` (load order), as `eklef` and `ekuef` keep it:
a table of the catalog `prev` (built on the files `prevfiles`) that still has segments
keeps its place and its column order; the other tables follow in the order of their first segment, with the columns in
the order of that segment. The segments of a table are in load order. Throws
`SpiceError` as `eklef`, for the first segment in load order that has a fault (`eklef`
checks one segment completely before the next): `:ekcolnummismatch` if the segment has two columns of the same name;
and if it does not fit a table that an earlier segment defined, `:ekcolnummismatch`
(number of columns), `:ekmissingcolumn`, `:badattributes` (class, type, string length,
size, index or null attribute of a column differs).
"""
function _ek_build_tables(
        files::Vector{EKFile}, prev::Vector{EKTable} = EKTable[], prevfiles::Vector{EKFile} = EKFile[]
    )
    live = Set(seg.table for file in files for seg in file.segments)
    tables = EKTable[]
    refs = Vector{_EKColumn}[]          # columns of each table against which segments are checked
    for t in prev
        t.name in live || continue
        # A table defined by a file that was loaded again with other columns takes the
        # columns of its new first segment.
        f = isempty(t.segs) || isempty(prevfiles) ? nothing : prevfiles[t.segs[1][1]]
        seg = f === nothing || any(x -> x === f, files) || !any(x -> x.path == f.path, files) ? nothing :
            first(seg for file in files for seg in file.segments if seg.table == t.name)
        if seg !== nothing && !_ek_same_columns(seg.columns, t.cnames, t.cols[1])
            push!(
                tables, EKTable(
                    t.name, String[c.name for c in seg.columns], EKColumnAttr[_ek_attr(c) for c in seg.columns],
                    NTuple{2, Int32}[], Vector{_EKColumn}[]
                )
            )
            push!(refs, seg.columns)
            continue
        end
        push!(tables, EKTable(t.name, t.cnames, t.attrs, NTuple{2, Int32}[], Vector{_EKColumn}[]))
        push!(refs, t.cols[1])
    end
    for (fno, file) in enumerate(files), seg in file.segments
        allunique(c.name for c in seg.columns) || throw(
            SpiceError(
                :ekcolnummismatch,
                "The EK file $(file.path) could not be loaded; the segment $(seg.segno) " *
                    "contains duplicate column names in table $(seg.table)."
            )
        )
        k = findfirst(t -> t.name == seg.table, tables)
        if k === nothing
            push!(
                tables, EKTable(
                    seg.table, String[c.name for c in seg.columns],
                    EKColumnAttr[_ek_attr(c) for c in seg.columns],
                    NTuple{2, Int32}[(Int32(fno), seg.segno)], Vector{_EKColumn}[seg.columns]
                )
            )
            push!(refs, seg.columns)
            continue
        end
        t = tables[k]
        length(seg.columns) == length(t.cnames) || throw(
            SpiceError(
                :ekcolnummismatch,
                "The EK file $(file.path) could not be loaded; the number of columns " *
                    "($(length(seg.columns))) in segment $(seg.segno) does not match the number of " *
                    "columns ($(length(t.cnames))) in the parent table $(t.name)."
            )
        )
        cols = Vector{_EKColumn}(undef, length(t.cnames))
        for (i, name) in enumerate(t.cnames)   # invariant: cols[1:i-1] match the table
            j = findfirst(c -> c.name == name, seg.columns)
            j === nothing && throw(
                SpiceError(
                    :ekmissingcolumn, "The EK file $(file.path) " *
                        "could not be loaded; the column $name in already loaded table $(t.name) " *
                        "is not present in segment $(seg.segno) in the EK file."
                )
            )
            _ek_same_attributes(seg.columns[j], refs[k][i]) || throw(
                SpiceError(
                    :badattributes,
                    "EK file $(file.path) contains a column whose attributes conflict with a " *
                        "loaded column.  The offending column name is $name; the column is in " *
                        "segment $(seg.segno) of the file."
                )
            )
            cols[i] = seg.columns[j]
        end
        push!(t.segs, (Int32(fno), seg.segno))
        push!(t.cols, cols)
    end
    return tables
end
