# Public EK calls: direct access through an owned handle (`ekopr`, `eknseg`, ...) and calls
# on loaded EK data (`ekntab`, `ekfind`, ...); an `EKResult` replaces saved variables.

# --- Direct access through a handle ---

"""
    ekopr(path) -> DASHandle

Open the EK file `path` for read access and return its handle, as
`ekopr_c`.

The handle is a [`DASHandle`](@ref). The caller owns it; close it with
[`ekcls`](@ref). The handle serves the calls that read one file ([`eknseg`](@ref),
[`ekssum`](@ref), [`ekrcec`](@ref), [`ekrced`](@ref), [`ekrcei`](@ref)); the example of
[`ekopn`](@ref) ends with such a read. To run queries, load the file with
[`eklef`](@ref) instead.

Throws `SpiceError(:filenotfound)` if the file does not exist, the other kinds of
[`dasopr`](@ref) if it is not a DAS file, `SpiceError(:wrongarchitecture)` if the DAS
file is not an EK, and `SpiceError(:invalidformat)` if the EK is damaged.

See also [`ekopw`](@ref), [`ekopn`](@ref).

# References

- [NAIF documentation of `ekopr_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/ekopr_c.html)
"""
function ekopr(path::AbstractString)
    h = _das_load(path, "ekopr", false)
    try
        _ek_check(h, h.path, "ekopr")
    catch
        _das_release!(h)                 # see `_unmap!`
        rethrow()
    end
    return _open_register!(h, path, false, "ekopr")
end

"""
    ekcls(handle) -> Nothing

Close the EK file of `handle`, as
`ekcls_c`.

For a write handle all data are on disk when the call returns. Closing a closed handle
does nothing. A fast load that [`ekffld`](@ref) did not end leaves a segment that
cannot be read, without an error, as in CSPICE (see [`ekifld`](@ref)).

See also [`ekopr`](@ref), [`ekopw`](@ref), [`ekopn`](@ref).

# References

- [NAIF documentation of `ekcls_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/ekcls_c.html)
"""
ekcls(h::DASHandle) = dascls(h)

@inline function _ek_check_read(h::DASHandle, who::AbstractString)
    _das_check_open(h, who)
    _ek_check(h, h.path, who)
    return nothing
end

"""
    eknseg(handle) -> Int

Return the number of segments of the EK file of `handle`, as
`eknseg_c`.

Throws `SpiceError(:dasnosuchhandle)` if the handle is closed,
`SpiceError(:wrongarchitecture)` if the file is not an EK, and
`SpiceError(:invalidformat)` if the EK is damaged.

# References

- [NAIF documentation of `eknseg_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/eknseg_c.html)
"""
function eknseg(h::DASHandle)
    _ek_check_read(h, "eknseg")
    return _ek_nseg(h)
end

"""
    ekssum(handle, segno) -> EKSegmentSummary

Return the summary of segment `segno` of the EK file of `handle`, as
`ekssum_c`: the
table name, the number of rows, and the name and attributes of every column.

`segno` uses 1-based indexing.

Throws `SpiceError(:indexoutofrange)` unless `1 <= segno <= eknseg(handle)`, and the
errors of [`eknseg`](@ref) for the handle.

See also [`EKSegmentSummary`](@ref), [`EKColumnAttr`](@ref).

# References

- [NAIF documentation of `ekssum_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/ekssum_c.html)
"""
function ekssum(h::DASHandle, segno::Integer)
    _ek_check_read(h, "ekssum")
    nseg = _ek_nseg(h)
    (1 <= segno <= nseg) || throw(
        SpiceError(
            :indexoutofrange,
            "Segment index was $segno; valid range is 1:$nseg"
        )
    )
    _, base = _ek_mloc(h, segno)
    segdsc = _ek_words(h.ints, base, _EK_SDSCSZ)
    ncols = Int(segdsc[_EK_NCIDX])
    tnb = Int(segdsc[_EK_TNMIDX])
    cols = _EKColumn[_ek_column(h, base, i) for i in 1:ncols]
    return EKSegmentSummary(
        _ek_rstr(h.chars, tnb + 1, tnb + _EK_TNAMSZ),
        Int(segdsc[_EK_NRIDX]), ncols, String[c.name for c in cols],
        EKColumnAttr[_ek_attr(c) for c in cols]
    )
end

"""
    _ek_check_type(h, who, name, dtype, types, segno, recno = nothing) -> Nothing

Throw `SpiceError(:wrongdatatype)` unless the data type code `dtype` of the column
`name` is in `types`. The message names the row and the segment when `recno` is given.
"""
@inline function _ek_check_type(
        h::DASHandle, who::AbstractString, name::AbstractString, dtype::Integer,
        types::Tuple, segno::Integer, recno::Union{Nothing, Integer} = nothing
    )
    dtype in types || _ek_wrongtype(h, who, name, dtype, types, segno, recno)
    return nothing
end

@noinline function _ek_wrongtype(h, who, name, dtype, types, segno, recno)
    kind = types[1] == _EK_CHR ? "character" : types[1] == _EK_INT ? "integer" : "d.p. or TIME"
    at = recno === nothing ? "" : "  RECNO = $recno; SEGNO = $segno; EK = $(h.path)."
    throw(
        SpiceError(
            :wrongdatatype,
            "Column $name is of type $dtype; $(uppercase(who)) only works with $kind columns.$at"
        )
    )
end

"""
    _ek_locate(h, who, segno, recno, column, types) -> (col, recptr)

The common start of `ekrcec`, `ekrced` and `ekrcei`: the descriptor of `column` in
segment `segno` and the record pointer of row `recno`. Throws `SpiceError`:
`:invalidindex` for a bad segment number, `:bug` for an unknown column (as CSPICE),
`:wrongdatatype` unless the data type code of the column is in `types`,
`:indexoutofrange` for a row number outside `1:nrows`.
"""
function _ek_locate(
        h::DASHandle, who::AbstractString, segno::Integer, recno::Integer,
        column::AbstractString, types::Tuple
    )
    _chkfstr(who, "string `column`", column)       # CHKFSTR of ekrcec_c, ekrced_c, ekrcei_c
    _ek_check_read(h, who)
    segdsc = _ek_sdsc(h, segno)
    col = _ek_find_column(h, segdsc, column)
    _ek_check_type(h, who, col.name, col.dtype, types, segno, recno)
    nrows = Int(segdsc[_EK_NRIDX])
    (1 <= recno <= nrows) || throw(
        SpiceError(
            :indexoutofrange,
            "$who: record number = $recno; valid range = 1:$nrows. SEGNO = $segno; EK = $(h.path)"
        )
    )
    return col, _ek_rplk(h, segdsc, recno)
end

"""
    ekrcec(handle, segno, recno, column) -> (cvals::Vector{String}, isnull::Bool)

Return all strings of the entry of the character column `column` in row `recno` of
segment `segno`, without trailing blanks, as
`ekrcec_c`.

`segno` and `recno` use 1-based indexing. The column name is matched without regard to
case. The entry of a scalar column gives a vector of one string. A null entry gives an
empty vector and `isnull == true`; for a null entry CSPICE gives a count of 1, or the
size of a fixed-size array column, and values without meaning.

Throws `SpiceError` with the kind
- `:emptystring` if `column` is empty;
- `:invalidindex` if `segno` is not a segment of the file;
- `:bug` if the segment has no column `column`;
- `:wrongdatatype` if the column does not have character type;
- `:indexoutofrange` unless `1 <= recno <= nrows`;
- `:uninitialized` if the entry was never written.

A closed handle gives the errors of [`eknseg`](@ref).

See also [`ekrced`](@ref), [`ekrcei`](@ref), [`ekfind`](@ref).

# References

- [NAIF documentation of `ekrcec_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/ekrcec_c.html)
"""
function ekrcec(h::DASHandle, segno::Integer, recno::Integer, column::AbstractString)
    col, recptr = _ek_locate(h, "ekrcec", segno, recno, column, (_EK_CHR,))
    vals, isnull = _ek_entry_c(h, col, recptr)
    return String[String(rstrip(v, ' ')) for v in vals], isnull
end

"""
    ekrced(handle, segno, recno, column) -> (dvals::Vector{Float64}, isnull::Bool)

Return all values of the entry of the double precision or time column `column` in row
`recno` of segment `segno`, as
`ekrced_c`. A time is in seconds past J2000 TDB.

Indices and results are as for [`ekrcec`](@ref): `segno` and `recno` use 1-based
indexing, and a null entry gives an empty vector and `isnull == true`.

Throws the errors of [`ekrcec`](@ref), with `SpiceError(:wrongdatatype)` if the column
has character or integer type and `SpiceError(:uninitializedvalue)` if the entry was
never written.

# References

- [NAIF documentation of `ekrced_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/ekrced_c.html)
"""
function ekrced(h::DASHandle, segno::Integer, recno::Integer, column::AbstractString)
    col, recptr = _ek_locate(h, "ekrced", segno, recno, column, (_EK_DP, _EK_TIME))
    return _ek_entry_d(h, col, recptr)
end

"""
    ekrcei(handle, segno, recno, column) -> (ivals::Vector{Int}, isnull::Bool)

Return all values of the entry of the integer column `column` in row `recno` of
segment `segno`, as
`ekrcei_c`.

Indices and results are as for [`ekrcec`](@ref): `segno` and `recno` use 1-based
indexing, and a null entry gives an empty vector and `isnull == true`.

Throws the errors of [`ekrcec`](@ref), with `SpiceError(:wrongdatatype)` if the column
does not have integer type and `SpiceError(:uninitializedvalue)` if the entry was never
written.

# References

- [NAIF documentation of `ekrcei_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/ekrcei_c.html)
"""
function ekrcei(h::DASHandle, segno::Integer, recno::Integer, column::AbstractString)
    col, recptr = _ek_locate(h, "ekrcei", segno, recno, column, (_EK_INT,))
    return _ek_entry_i(h, col, recptr)
end

# --- The catalog of loaded tables ---

"""
    ekntab([ctx]) -> Int

Return the number of loaded EK tables, as
`ekntab_c`; 0 if no EK file is loaded.

Segments of the same table name, in one file or in several, count as one table.

See also [`ektnam`](@ref), [`eklef`](@ref).

# References

- [NAIF documentation of `ekntab_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/ekntab_c.html)
"""
ekntab(ks::KernelSet) = length(ks.ektables)
@_context_forms ekntab()

"""
    eklef([ctx,] path) -> String

Load the EK file at `path` for queries, as
`eklef_c`, and return the value to pass to
[`ekuef`](@ref).

The call has the effect of [`furnsh`](@ref) on a file that is an EK, except that a file
that is already loaded gets no second entry, as in CSPICE.

!!! warning "Difference from CSPICE"
    The result is the path itself, not an integer handle. It is not a
    [`DASHandle`](@ref): [`ekcls`](@ref), [`eknseg`](@ref) and the calls that read one
    file do not take it. A file that is already loaded is read again, so that rows
    written to it since the first load are seen; CSPICE cannot open a loaded EK for
    write.

All segments of a table must have columns with the same names and attributes.

Throws `SpiceError(:emptystring)` if `path` is empty, `SpiceError(:blankfilename)` if it
holds only blanks, `SpiceError(:filenotfound)` if the file does not exist, the kinds of
[`ekopr`](@ref) if it is not an EK, as `eklef_c` (`:filarchmismatch` for a DAF,
`:wrongarchitecture` for a DSK), and
`SpiceError(:ekcolnummismatch)`, `SpiceError(:ekmissingcolumn)` or
`SpiceError(:badattributes)` if a segment of the file does not have the columns of a
loaded table of the same name. After an error the context is unchanged.

See also [`ekfind`](@ref), [`ekntab`](@ref).

# References

- [NAIF documentation of `eklef_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/eklef_c.html)
"""
function eklef(ctx::SpiceContext, path::AbstractString)::String
    _chk_filename("eklef", path)
    p = String(path)
    h = _das_load(p, "eklef", false)     # the checks of `ekopr`, which `eklef_c` calls
    try
        _ek_check(h, h.path, "eklef")
    finally
        _das_release!(h)
    end
    _furnsh!(ctx, p, false)
    return p
end
@_default_context_form eklef(path::AbstractString)

"""
    ekuef([ctx,] path) -> Nothing

Unload the EK file that [`eklef`](@ref) loaded, as
`ekuef_c`. `path` is the value that
`eklef` returned.

!!! warning "Difference from CSPICE"
    `path` is a path. `ekuef_c` takes an integer handle.

The file is unloaded also when [`furnsh`](@ref) loaded it more than once, as in CSPICE.
A path that is not loaded changes nothing, as in CSPICE. An [`EKResult`](@ref) of an
earlier [`ekfind`](@ref) stays readable after the call.

# References

- [NAIF documentation of `ekuef_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/ekuef_c.html)
"""
function ekuef(ctx::SpiceContext, path::AbstractString)
    _chkfstr("ekuef", "file name", path)
    p = String(path)
    lock(ctx.lock) do      # every entry of an EK of the path: `ekuef_` closes the file
        old = KernelSet(ctx).loaded
        list = filter(e -> !(e.content isa EKFile && e.path == p), old)
        length(list) == length(old) || _pool_x_swap_unloaded!(ctx, list)
    end
    return nothing
end
@_default_context_form ekuef(path::AbstractString)

"""
    ektnam([ctx,] n) -> String

Return the name, in upper case, of loaded table number `n`, as
`ektnam_c`.

`n` uses 1-based indexing. The tables are in the order in which they were loaded.

Throws `SpiceError(:noloadedfiles)` if no EK file is loaded and
`SpiceError(:invalidindex)` unless `1 <= n <= ekntab(ctx)`.

# References

- [NAIF documentation of `ektnam_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/ektnam_c.html)
"""
function ektnam(ks::KernelSet, n::Integer)
    isempty(ks.ektables) && throw(SpiceError(:noloadedfiles, "No E-kernels are currently loaded."))
    (1 <= n <= length(ks.ektables)) || throw(
        SpiceError(
            :invalidindex,
            "The index $n does not correspond to a loaded table."
        )
    )
    return ks.ektables[Int(n)].name
end
@_context_forms ektnam(n::Integer)

function _ek_table(ks::KernelSet, table::AbstractString)
    name = _ucase(strip(table, ' '))
    k = findfirst(t -> t.name == name, ks.ektables)
    k === nothing && throw(SpiceError(:tablenotloaded, "The table $table is not currently loaded."))
    return ks.ektables[k]
end

"""
    ekccnt([ctx,] table) -> Int

Return the number of columns of the loaded table `table`, as
`ekccnt_c`.

The table name is matched without regard to case.

Throws `SpiceError(:tablenotloaded)` if the table is not loaded.

See also [`ekcii`](@ref).

# References

- [NAIF documentation of `ekccnt_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/ekccnt_c.html)
"""
function ekccnt(ks::KernelSet, table::AbstractString)
    _chkfstr("ekccnt", "string `table`", table)       # CHKFSTR of ekccnt_c
    return length(_ek_table(ks, table).cnames)
end
@_context_forms ekccnt(table::AbstractString)

"""
    ekcii([ctx,] table, cindex) -> (column::String, attdsc::EKColumnAttr)

Return the name and the attributes of column number `cindex` of the loaded table
`table`, as
`ekcii_c`.

`cindex` uses 1-based indexing. The columns are in the order of the first loaded
segment of the table. [`EKColumnAttr`](@ref) states one difference from
CSPICE, in `strlen`.

Throws `SpiceError(:tablenotloaded)` if the table is not loaded and
`SpiceError(:invalidindex)` unless `1 <= cindex <= ekccnt(ctx, table)`.

See also [`EKColumnAttr`](@ref), [`ekccnt`](@ref).

# References

- [NAIF documentation of `ekcii_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/ekcii_c.html)
"""
function ekcii(ks::KernelSet, table::AbstractString, cindex::Integer)
    t = _ek_table(ks, table)
    (1 <= cindex <= length(t.cnames)) || throw(
        SpiceError(
            :invalidindex, "Column indices for " *
                "table $(t.name) range from 1 to $(length(t.cnames)); requested index was $cindex."
        )
    )
    return t.cnames[Int(cindex)], t.attrs[Int(cindex)]
end
@_context_forms ekcii(table::AbstractString, cindex::Integer)

# --- Queries ---

"""
    ekpsel([ctx,] query) -> NamedTuple

Return the description of the SELECT clause of `query`, as `ekpsel_c`, in the named
tuple `(n, xbegs, xends, xtypes, xclass, tabs, cols)`.

- `n`: the number of SELECT items. The vectors have one element for each item.
- `xbegs`, `xends`: the 1-based positions of the first and last byte of the item in
  `query`. A qualified name runs from the qualifier to the column name.
- `xtypes`: the data type, `:CHR`, `:DP`, `:INT` or `:TIME`.
- `xclass`: the class of the item, always `:COL` (a column).
- `tabs`, `cols`: the table name (never the alias) and the column name, in upper case.

The query is checked against the loaded tables, as in [`ekfind`](@ref).

!!! warning "Difference from CSPICE"
    `ekpsel_c` returns an error flag and an error message for a query that is not
    valid. This call throws `SpiceError(:invalidquery)` with the message of CSPICE.

Throws `SpiceError(:emptystring)` for an empty `query`, as `ekpsel_c` does, and
`SpiceError(:invalidquery)` for a query that is not valid.

# References

- [NAIF documentation of `ekpsel_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/ekpsel_c.html)
"""
function ekpsel(ks::KernelSet, td::TimeDefaults, query::AbstractString)
    _chkfstr("ekpsel", "string `query`", query)       # CHKFSTR of ekpsel_c
    r = _ek_psel(ks.ektables, ks, td, query)
    r.failed && throw(SpiceError(:invalidquery, r.errmsg))
    return (; r.n, r.xbegs, r.xends, r.xtypes, r.xclass, r.tabs, r.cols)
end
ekpsel(ks::KernelSet, query::AbstractString) = ekpsel(ks, TimeDefaults(), query)
ekpsel(ctx::SpiceContext, query::AbstractString) =
    ekpsel(KernelSet(ctx), timedefaults(ctx), query)
@_default_context_form ekpsel(query::AbstractString)

"""
    ekfind([ctx,] query) -> EKResult

Find the rows of the loaded EK tables that satisfy `query`, as `ekfind_c`, and return
them in an [`EKResult`](@ref).

The query has the form `SELECT <column>, ... FROM <table> [<alias>], ... [WHERE
<constraints>] [ORDER BY <column> [ASC|DESC], ...]`. The language is the one of CSPICE;
the EK Required Reading of NAIF
(<https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/req/ek.html>) describes the
constraints.

The fetch calls take `result` as first argument.

A time value in a query is converted with the leap-second and clock kernels of the
context and with its time defaults ([`timdef`](@ref)); with a `KernelSet`, the time
defaults of a new context.

The call changes nothing, so many tasks can run queries at the same time.

!!! warning "Difference from CSPICE"
    `ekfind_c` returns an error flag and an error message for a query that is not
    valid. This call throws `SpiceError(:invalidquery)` with the message of CSPICE.

    Rows, SELECT columns and elements use 1-based indexing; CSPICE uses 0-based
    indexing. The rows differ from those of CSPICE N0067 where CSPICE has a defect, and
    this call returns the rows that satisfy the query:

    - CSPICE can return a row twice when two OR branches give it, and can merge two rows
      of two segments into one.
    - CSPICE loses the rows of the next segment when the search empties a segment.
    - CSPICE rounds a double compared with an indexed integer column: `ID < 17.4` loses
      `ID = 17`.
    - CSPICE reads `2.756` in a query as the double above the nearest one, so the value
      is not equal to a stored 2.756.
    - CSPICE changes an integer value outside the 32-bit range into the smallest 32-bit
      integer.
    - CSPICE stops the check of a query at the first IS NULL or IS NOT NULL, and
      accepts a type mismatch or a non-scalar column after it. This call refuses the
      query.
    - CSPICE signals an error for a constraint on an indexed column of a table that has
      a segment of no rows and, if that segment comes first, for a constraint on a
      column without an index.
    - CSPICE fails on ORDER BY or a join on a fixed-count string column longer than 32
      characters.

Throws `SpiceError` for an empty query, a query that is not valid, or one that is over
a size limit:
- `:emptystring` if `query` is the empty string, as in `ekfind_c`;
- `:invalidquery` if the query is not valid; the message is the one of CSPICE, with
  1-based byte positions in `query`;
- `:celltoosmall` if the WHERE clause expands to more than 1000 constraints (fewer if
  the query has other clauses);
- `:toomanyconjunctions` if it expands to more than 1000 OR branches;
- `:buffertoosmall` if it holds more than 100 time values;
- `:bug` if a qualified ORDER BY column comes directly before FROM, WHERE or SELECT
  (CSPICE encodes such a query wrongly and rejects it).

# Examples
```jldoctest
julia> path = joinpath(mktempdir(), "moons.bes");

julia> h = ekopn(path, "moons");

julia> seg = ekbseg(h, "MOONS", ["NAME", "PLANET", "RADIUS"],
           ["DATATYPE = CHARACTER*(16)", "DATATYPE = INTEGER",
            "DATATYPE = DOUBLE PRECISION, NULLS_OK = TRUE"]);

julia> for (name, planet, radius) in (("PHOBOS", 4, 11.1), ("DEIMOS", 4, nothing), ("IO", 5, 1821.6))
           row = ekappr(h, seg)
           ekacec(h, seg, row, "NAME", [name])
           ekacei(h, seg, row, "PLANET", [planet])
           if radius === nothing
               ekaced(h, seg, row, "RADIUS", Float64[], true)   # null entry
           else
               ekaced(h, seg, row, "RADIUS", [radius])
           end
       end

julia> ekcls(h)

julia> ctx = SpiceContext();

julia> eklef(ctx, path);

julia> result = ekfind(ctx, "SELECT NAME, RADIUS FROM MOONS WHERE PLANET = 4 ORDER BY NAME");

julia> result
EKResult(2 rows, columns MOONS.NAME, MOONS.RADIUS)

julia> ekgc(result, 1, 2)      # SELECT column 1, row 2: (value, null)
("PHOBOS", false)

julia> ekgd(result, 2, 1)      # the radius of DEIMOS is null
(0.0, true)

julia> ekcolumn(result, 2)
2-element Vector{Union{Missing, Float64}}:
   missing
 11.1

julia> try
           ekfind(ctx, "SELECT NAME FROM MOONS WHERE")
       catch err
           err.kind, err.msg
       end
(:invalidquery, "Empty WHERE clause.")
```

See also [`eklef`](@ref), [`ekpsel`](@ref), [`ekrcec`](@ref).

# References

- [NAIF documentation of `ekfind_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/ekfind_c.html)
"""
function ekfind(ks::KernelSet, td::TimeDefaults, query::AbstractString)
    _chkfstr("ekfind", "string `query`", query)       # CHKFSTR of ekfind_c
    q, failed, errmsg = _ek_encode_query(ks.ektables, ks, td, query)
    failed && throw(SpiceError(:invalidquery, errmsg))
    return _ek_search(ks, q)
end
ekfind(ks::KernelSet, query::AbstractString) = ekfind(ks, TimeDefaults(), query)
ekfind(ctx::SpiceContext, query::AbstractString) =
    ekfind(KernelSet(ctx), timedefaults(ctx), query)
@_default_context_form ekfind(query::AbstractString)

# The checks are in the order of CSPICE: the row, the element, the SELECT column.
@inline function _ek_result_entry(
        res::EKResult, selidx::Integer, row::Integer, elment::Integer = 1
    )
    (1 <= row <= res.nmrows) || throw(
        SpiceError(
            :invalidindex, "Row indices for query " *
                "result range from 1 to $(res.nmrows); requested row index was $row."
        )
    )
    elment >= 1 || throw(SpiceError(:invalidindex, "ELMENT must be positive but was $elment."))
    (1 <= selidx <= length(res.seltab)) || throw(
        SpiceError(
            :invalidindex,
            "The SELECT column index $selidx is out of the valid range 1:$(length(res.seltab))"
        )
    )
    t = res.seltab[Int(selidx)]
    qs = res.segs[res.rowseg[t, Int(row)]]
    return qs.file, qs.cols[res.selcol[Int(selidx)]], Int(res.rowptr[t, Int(row)])
end

"""
    eknelt(result, selidx, row) -> Int

Return the number of elements of the entry in row `row` and SELECT column `selidx` of
`result`, as
`eknelt_c`.

`selidx` and `row` use 1-based indexing. The result is 1 for a scalar column and the
entry size for an array column of fixed size, also when the entry is null. A null entry
of an array column of variable size has 1 element, as in CSPICE, although
[`ekrcec`](@ref) and its siblings return no element for it.

Throws `SpiceError(:invalidindex)` unless `1 <= row <= result.nmrows` and `selidx` is
the position of a SELECT column.

See also [`ekfind`](@ref), [`ekcolumn`](@ref).

# References

- [NAIF documentation of `eknelt_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/eknelt_c.html)
"""
function eknelt(res::EKResult, selidx::Integer, row::Integer)
    f, col, recptr = _ek_result_entry(res, selidx, row)
    return _ek_nelt(f, col, recptr)
end

@inline function _ek_fetch_check(col::_EKColumn, types)
    col.dtype in types || throw(
        SpiceError(
            :invalidtype,
            "Column $(col.name) has data type $(_EKQ_TYPSTR[col.dtype])."
        )
    )
    return nothing
end

"""
    ekgc(result, selidx, row, elment=1) -> Union{Tuple{String, Bool}, Nothing}

Return element `elment` of the character entry in row `row` and SELECT column `selidx`
of `result`, without trailing blanks, as
`ekgc_c`.

The result is `(cdata, null)`. `null` is true if the entry is null, and `cdata` is then
empty. The result is `nothing` if an array entry has fewer than `elment` elements. For
a scalar column `elment` is not used. `selidx`, `row` and `elment` use 1-based
indexing.

Throws `SpiceError(:invalidindex)` unless `1 <= row <= result.nmrows`, `elment >= 1`
and `selidx` is the position of a SELECT column (checked in this order, as in CSPICE),
`SpiceError(:invalidtype)` if the
column does not have character type, and `SpiceError(:uninitialized)` if the entry was
never written.

See [`ekfind`](@ref) for an example. See also [`ekgd`](@ref), [`ekgi`](@ref),
[`eknelt`](@ref), [`ekcolumn`](@ref).

# References

- [NAIF documentation of `ekgc_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/ekgc_c.html)
"""
function ekgc(res::EKResult, selidx::Integer, row::Integer, elment::Integer = 1)
    f, col, recptr = _ek_result_entry(res, selidx, row, elment)
    _ek_fetch_check(col, (_EK_CHR,))
    v, isnull, found = _ek_elt_c(f, col, recptr, elment)
    found || return nothing
    return String(rstrip(v, ' ')), isnull
end

"""
    ekgd(result, selidx, row, elment=1) -> Union{Tuple{Float64, Bool}, Nothing}

Return element `elment` of the double precision or time entry in row `row` and SELECT
column `selidx` of `result`, as
`ekgd_c`. A time is in seconds past J2000 TDB.

The result is `(ddata, null)`, and `ddata` is 0.0 for a null entry. Indices, `null`
and the `nothing` result are as for [`ekgc`](@ref).

Throws `SpiceError(:invalidindex)` for a bad index, as [`ekgc`](@ref),
`SpiceError(:invalidtype)` if the column has character or integer type, and
`SpiceError(:uninitializedvalue)` if the entry was never written.

# References

- [NAIF documentation of `ekgd_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/ekgd_c.html)
"""
function ekgd(res::EKResult, selidx::Integer, row::Integer, elment::Integer = 1)
    f, col, recptr = _ek_result_entry(res, selidx, row, elment)
    _ek_fetch_check(col, (_EK_DP, _EK_TIME))
    v, isnull, found = _ek_elt_d(f, col, recptr, elment)
    found || return nothing
    return v, isnull
end

"""
    ekgi(result, selidx, row, elment=1) -> Union{Tuple{Int, Bool}, Nothing}

Return element `elment` of the integer entry in row `row` and SELECT column `selidx` of
`result`, as
`ekgi_c`.

The result is `(idata, null)`, and `idata` is 0 for a null entry. Indices, `null` and
the `nothing` result are as for [`ekgc`](@ref).

Throws `SpiceError(:invalidindex)` for a bad index, as [`ekgc`](@ref),
`SpiceError(:invalidtype)` if the column does not have integer type, and
`SpiceError(:uninitializedvalue)` if the entry was never written.

# References

- [NAIF documentation of `ekgi_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/ekgi_c.html)
"""
function ekgi(res::EKResult, selidx::Integer, row::Integer, elment::Integer = 1)
    f, col, recptr = _ek_result_entry(res, selidx, row, elment)
    _ek_fetch_check(col, (_EK_INT,))
    v, isnull, found = _ek_elt_i(f, col, recptr, elment)
    found || return nothing
    return v, isnull
end

"""
    ekcolumn(result, selidx) -> Vector

Return all entries of the SELECT column `selidx` (1-based) of `result`, one item for
each row, in the order of the result.

An item is `missing` for a null entry, the value for a scalar column, and the vector
of the values for an array column. Strings are without trailing blanks; a time is in
seconds past J2000 TDB. The element type is the narrowest that holds the items, for
example `Vector{Union{Missing, Float64}}`. This call has no CSPICE counterpart. It
replaces the loop over [`eknelt`](@ref) and [`ekgc`](@ref), [`ekgd`](@ref) or
[`ekgi`](@ref).

Throws `SpiceError(:invalidindex)` unless `selidx` is the position of a SELECT column.
If an entry was never written, throws `SpiceError(:uninitialized)` for a character
column and `SpiceError(:uninitializedvalue)` for another column.

See [`ekfind`](@ref) for an example.
"""
function ekcolumn(res::EKResult, selidx::Integer)
    (1 <= selidx <= length(res.seltab)) || throw(
        SpiceError(
            :invalidindex,
            "The SELECT column index $selidx is out of the valid range 1:$(length(res.seltab))"
        )
    )
    out = Vector{Any}(undef, res.nmrows)
    for row in 1:res.nmrows              # invariant: out[1:row-1] is set
        f, col, recptr = _ek_result_entry(res, selidx, row)
        vals, isnull = col.dtype == _EK_CHR ? _ek_entry_c(f, col, recptr) :
            col.dtype == _EK_INT ? _ek_entry_i(f, col, recptr) :
            _ek_entry_d(f, col, recptr)
        col.dtype == _EK_CHR && (vals = String[String(rstrip(v, ' ')) for v in vals])
        out[row] = isnull ? missing : (col.cclass <= 3 || col.cclass >= 7) ? vals[1] : vals
    end
    return identity.(out)
end
