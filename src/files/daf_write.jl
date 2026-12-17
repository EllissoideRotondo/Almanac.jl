# Write access to DAF files as `dafah.f` and SPICELIB, so the bytes equal CSPICE's; native
# byte order, files never shrink, an array goes in before its summary.

# --- Record output ---

"""
    _daf_write_at!(h, bytes, offset) -> Nothing

Write `bytes` (bytes or doubles, as they are in memory) at the 0-based byte `offset` of
the file of `h` and flush. A gap between the end of the file and `offset` is filled with
zero bytes. Throws `SpiceError(:dafwritefail)` if the system reports an error.
"""
function _daf_write_at!(
        h::DAFHandle, bytes::Union{Vector{UInt8}, Vector{Float64}},
        offset::Integer
    )
    try
        size = _daf_size(h)
        if offset > size
            seek(h.io, size)
            write(h.io, zeros(UInt8, offset - size))
        end
        seek(h.io, offset)
        write(h.io, bytes)
        flush(h.io)
    catch e
        throw(
            SpiceError(
                :dafwritefail,
                "write to the DAF $(h.path) failed: $(_error_text(e))"
            )
        )
    end
    return nothing
end

"Write the 128 doubles `rec` as record `recno`, as `dafwdr`."
function _daf_write_drec!(h::DAFHandle, recno::Integer, rec::Vector{Float64})
    @assert length(rec) == _DAF_RECWORDS
    _daf_write_at!(h, rec, (Int(recno) - 1) * _DAF_RECLEN)
    return nothing
end

"""
    _daf_write_sumrec!(h, recno, rec) -> Nothing

Write the summary record `rec`, whose last summary `rec[3]` does not count yet, to record
`recno`; then add 1 to `rec[3]` and write that word alone, so that a reader of the file
never counts a summary that is not written.
"""
function _daf_write_sumrec!(h::DAFHandle, recno::Integer, rec::Vector{Float64})
    _daf_write_drec!(h, recno, rec)
    rec[3] += 1.0
    _daf_write_at!(h, Float64[rec[3]], (Int(recno) - 1) * _DAF_RECLEN + 16)
    return nothing
end

"Write the 1000 characters `rec` at the start of record `recno`, as `dafwcr`."
function _daf_write_crec!(h::DAFHandle, recno::Integer, rec::Vector{UInt8})
    @assert length(rec) == _DAF_CRECLEN
    _daf_write_at!(h, rec, (Int(recno) - 1) * _DAF_RECLEN)
    return nothing
end

"""
    _daf_write_data!(h, addr, data) -> Nothing

Write `data` at the DAF addresses `addr : addr + length(data) - 1`, as `dafwda`, and
fill the rest of the last record with zeros if the file ends inside it.
"""
function _daf_write_data!(h::DAFHandle, addr::Integer, data::Vector{Float64})
    isempty(data) && return nothing
    _daf_write_at!(h, data, 8 * (Int(addr) - 1))
    size = _daf_size(h)
    rest = mod(-size, _DAF_RECLEN)
    rest == 0 || _daf_write_at!(h, zeros(UInt8, rest), size)
    return nothing
end

"""
    _daf_write_filerecord!(h; fward, bward, free) -> Nothing

Update the three pointers of the file record and leave all other bytes of the record as
they are, as `dafwfr`.
"""
function _daf_write_filerecord!(
        h::DAFHandle; fward::Integer, bward::Integer, free::Integer
    )
    (1 <= free <= typemax(Int32)) || throw(
        SpiceError(
            :dafwritefail,
            "the free address $free of $(h.path) is outside the 32-bit range of a DAF"
        )
    )
    raw, _, _, _ = _daf_filerecord(h, "dafwfr")
    raw[77:88] = reinterpret(UInt8, Int32[fward, bward, free])
    _daf_write_at!(h, raw, 0)
    return nothing
end

"Return the code units of `s`, cut or padded with blanks to `n` bytes, as a Fortran assignment."
function _daf_padded(s::AbstractString, n::Int)
    out = fill(UInt8(' '), n)
    cu = codeunits(String(s))
    copyto!(out, 1, cu, 1, min(n, length(cu)))
    return out
end

# `lastnb`: the number of code units of `s` without trailing blanks.
function _daf_lastnb(s::AbstractString)
    cu = codeunits(String(s))
    n = length(cu)
    while n > 0 && cu[n] == UInt8(' ')
        n -= 1
    end
    return n
end

# --- Open for write ---

"""
    dafonw(path, ftype, nd, ni, ifname, resv) -> DAFHandle

Create the DAF file `path` and open it for writing, as
`dafonw` of SPICELIB.

- `ftype`: the file type, for example `"SPK"`. Four characters are stored.
- `nd`, `ni`: the numbers of doubles and of integers in an array summary.
- `ifname`: the internal file name. 60 characters are stored.
- `resv`: the number of reserved records, which hold the comments, 1000 characters in
  each.

The file is on disk when the call returns: the file record, `resv` comment records with an
empty comment area, one empty summary record and one name record, byte for byte as CSPICE
writes them. The byte order is the native one. An existing file is never replaced.

Throws `SpiceError`, in this order:
- `:blankfiletype` if `ftype` is blank, `:illegalcharacter` if it has a character that is
  not printable;
- `:dafinvalidparams` unless `0 <= nd <= 124`, `2 <= ni <= 250` and
  `nd + (ni + 1) ÷ 2 <= 125`;
- `:dafnoresv` if `resv < 0`, or if `resv` records put the first free address past the
  32-bit range (more than 16777212 records);
- `:blankfilename` if `path` is blank;
- `:fileopenfail` if the file exists or cannot be created.

See also [`spkopn`](@ref), [`ckopn`](@ref), [`dafbna`](@ref), [`dafcls`](@ref).

# References

- [NAIF documentation of `dafonw`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/FORTRAN/spicelib/dafonw.html)
"""
function dafonw(
        path::AbstractString, ftype::AbstractString, nd::Integer, ni::Integer,
        ifname::AbstractString, resv::Integer
    )
    ttype = _daf_new_checks("dafonw", ftype, nd, ni, resv)
    # `zzddhopn` checks the name after the checks of `dafonw`.
    _chk_blankname("dafonw", path)
    # Exclusive creation: the call fails if the path exists, so no file is ever truncated.
    io = try
        fd = Base.Filesystem.open(
            path, Base.Filesystem.JL_O_CREAT | Base.Filesystem.JL_O_EXCL |
                Base.Filesystem.JL_O_RDWR, 0o644
        )
        close(fd)
        open(path, "r+")
    catch e
        throw(
            SpiceError(
                :fileopenfail,
                "dafonw: attempt to create the new file $path failed: $(_error_text(e))"
            )
        )
    end
    h = _open_register!(
        _daf_handle(path, io, true, false, Int(nd), Int(ni)), path, true,
        "dafonw"; check = false
    )
    _daf_init!(h, ttype, nd, ni, ifname, resv)
    return h
end

"""
    _daf_check_ftype(who, ftype) -> String

The checks of `dafonw` and `dasonw` on the file type of a new file: return it without
its blanks, or throw `SpiceError(:blankfiletype)` or `:illegalcharacter`.
"""
function _daf_check_ftype(who::AbstractString, ftype::AbstractString)
    _isblank(ftype) && throw(SpiceError(:blankfiletype, "$who: the file type is blank"))
    ttype = String(strip(ftype, ' '))
    all(c -> 0x20 <= c <= 0x7e, codeunits(ttype)) || throw(
        SpiceError(
            :illegalcharacter,
            "$who: the file type contains nonprinting characters"
        )
    )
    return ttype
end

"""
    _daf_new_checks(who, ftype, nd, ni, resv) -> String

Make the checks of `dafonw` on its inputs other than the path, in the order of SPICELIB,
and return the file type without its blanks.
"""
function _daf_new_checks(
        who::AbstractString, ftype::AbstractString, nd::Integer, ni::Integer, resv::Integer
    )
    _int32_arg(resv, "number of reserved records")
    ttype = _daf_check_ftype(who, ftype)
    (0 <= nd <= 124) || throw(SpiceError(:dafinvalidparams, "$who: ND was $nd, should be in range [0,124]"))
    (2 <= ni <= 250) || throw(SpiceError(:dafinvalidparams, "$who: NI was $ni, should be in range [2,250]"))
    _daf_sumsize(nd, ni) <= 125 || throw(
        SpiceError(
            :dafinvalidparams,
            "$who: summary size was $(_daf_sumsize(nd, ni)), should not exceed 125"
        )
    )
    resv < 0 && throw(
        SpiceError(
            :dafnoresv,
            "$who: an attempt was made to reserve a negative number ($resv) of records"
        )
    )
    # The first free address, a 32-bit word of the file record, must fit; checked
    # before the file is created.
    _daf_rwa(Int(resv) + 4) <= typemax(Int32) || throw(
        SpiceError(:dafnoresv, "$who: $resv reserved records do not fit the address space of a DAF")
    )
    return ttype
end

"""
    _daf_init!(h, ttype, nd, ni, ifname, resv) -> Nothing

Write the records of a new DAF into the empty handle `h`, as `dafonw` of SPICELIB: the
file record, `resv` reserved records, the first summary record and the first name record.
"""
function _daf_init!(
        h::DAFHandle, ttype::AbstractString, nd::Integer, ni::Integer,
        ifname::AbstractString, resv::Integer
    )
    fward = Int(resv) + 2
    free = _daf_rwa(fward + 2)
    filerec = zeros(UInt8, _DAF_RECLEN)
    filerec[1:8] = _daf_padded("DAF/" * String(_daf_padded(ttype, 4)), 8)
    filerec[9:16] = reinterpret(UInt8, Int32[nd, ni])
    filerec[17:76] = _daf_padded(ifname, 60)
    filerec[77:88] = reinterpret(UInt8, Int32[fward, fward, free])
    filerec[89:96] = codeunits(_DAF_NATIVE_BFF)
    filerec[700:727] = _DAF_FTPSTR
    _daf_write_at!(h, filerec, 0)
    # SPICELIB shares one buffer for comment records and the first name record: that record
    # is blank only with no reserved record, else it has the last comment's nulls.
    crec = resv > 0 ? zeros(UInt8, _DAF_CRECLEN) : fill(UInt8(' '), _DAF_CRECLEN)
    for recno in 2:(resv + 1)  # invariant: comment records 2 .. recno-1 are written
        crec[1] = recno == 2 ? _DAF_EOC : 0x00
        _daf_write_crec!(h, recno, crec)
    end
    _daf_write_drec!(h, fward, zeros(Float64, _DAF_RECWORDS))
    _daf_write_crec!(h, fward + 1, crec)
    return nothing
end

"""
    dafops(ftype, nd, ni, ifname, resv) -> DAFHandle

Open a new DAF in memory for writing: [`dafonw`](@ref) without a file. This call has no
CSPICE counterpart.

The handle takes every read and write call of a DAF handle. Its bytes are those that
`dafonw` and the same write calls put in a file; [`save_kernel`](@ref) writes them to a
file and [`dafcls`](@ref) discards them. [`furnsh`](@ref) loads a handle of the type
`"SPK"`, `"CK"` or `"PCK"` (with `nd = 2` and `ni = 6`, `6`, `5`), as [`spkops`](@ref),
[`ckops`](@ref) and [`pckops`](@ref) make them.

Throws the errors of [`dafonw`](@ref) other than those on the path.

See also [`spkops`](@ref), [`ckops`](@ref), [`pckops`](@ref).
"""
function dafops(
        ftype::AbstractString, nd::Integer, ni::Integer, ifname::AbstractString, resv::Integer
    )
    ttype = _daf_new_checks("dafops", ftype, nd, ni, resv)
    h = _daf_handle("", IOBuffer(), true, false, Int(nd), Int(ni))
    _daf_init!(h, ttype, nd, ni, ifname, resv)
    return h
end

"""
    dafopw(path) -> DAFHandle

Open the existing DAF file `path` for writing, as
`dafopw_c`, to add arrays or comments.

The file must have the native byte order, and no other handle may have it open. A
context that loaded the file sees the arrays added later only after it loads the file
again.

Throws the `SpiceError` kinds of [`dafopr`](@ref), `:unsupportedbff` if the file has the
other byte order, `:fileopenconflict` if another handle has the file open, and
`:fileopenfail` if the file cannot be opened for update.

!!! warning "Difference from CSPICE"
    [`dafopr`](@ref) can still open the file for read, and a kernel that
    [`furnsh`](@ref) loaded does not count as open. CSPICE refuses both.

# References

- [NAIF documentation of `dafopw_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dafopw_c.html)
"""
function dafopw(path::AbstractString)
    nd, ni, swap = _daf_probe(path, "dafopw")
    swap && throw(
        SpiceError(
            :unsupportedbff,
            "dafopw: the file $path has a non-native binary file format; it can be read only"
        )
    )
    io = try
        open(path, "r+")
    catch e
        throw(SpiceError(:fileopenfail, "dafopw: cannot open $path for write: $(_error_text(e))"))
    end
    h = _daf_handle(path, io, true, false, nd, ni)
    try
        _open_register!(h, path, true, "dafopw")
    catch
        close(io)
        rethrow()
    end
    return h
end

# --- Add a new array ---

"""
    dafbna(handle, sum, name) -> Nothing

Begin a new array in the DAF file of `handle`, as
`dafbna` of SPICELIB.

`sum` is the packed summary ([`dafps`](@ref)); [`dafena`](@ref) sets its two address
components. `name` is the array name, cut or padded to `8 * (nd + (ni + 1) ÷ 2)`
characters (40 for an SPK or a CK file). Add the data with [`dafada`](@ref) and end the
array with `dafena`. An array that was begun before and not ended is abandoned, as in
CSPICE.

Throws `SpiceError(:dafinvalidparams)` if `sum` has fewer doubles than a summary of the
file.

# Examples
```jldoctest
julia> h = dafonw(joinpath(mktempdir(), "example.daf"), "TEST", 2, 6, "example", 0);

julia> dafbna(h, dafps([0.0, 1.0], [1, 2, 3, 4, 0, 0]), "first array")

julia> dafada(h, [10.0, 20.0, 30.0])

julia> dafena(h)

julia> dafbfs(h)

julia> daffna(h)
true

julia> dafus(dafgs(h), 2, 6)
([0.0, 1.0], [1, 2, 3, 4, 385, 387])

julia> dafcls(h)
```

# References

- [NAIF documentation of `dafbna`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/FORTRAN/spicelib/dafbna.html)
"""
function dafbna(h::DAFHandle, sum::AbstractVector{<:Real}, name::AbstractString)
    _daf_check_write(h, "dafbna")
    ss = _daf_sumsize(h.nd, h.ni)
    length(sum) >= ss || throw(
        SpiceError(
            :dafinvalidparams,
            "dafbna: the summary has $(length(sum)) doubles, the DAF needs $ss"
        )
    )
    _, _, _, free = _daf_filerecord(h, "dafbna")
    h.asum = Float64[Float64(sum[firstindex(sum) + j - 1]) for j in 1:ss]
    h.aname = _daf_padded(name, 8ss)
    h.abegin = free
    h.afree = free
    h.adding = true
    return nothing
end

"""
    dafada(handle, data) -> Nothing

Append the doubles `data` to the array that [`dafbna`](@ref) began on `handle`, as
`dafada` of SPICELIB. The data are written to the file at once.

Throws `SpiceError(:dafnewconflict)` if no array is begun on the handle, and
`:dafwritefail` if the array would pass the largest address of a DAF or the system reports
a write error.

# References

- [NAIF documentation of `dafada`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/FORTRAN/spicelib/dafada.html)
"""
function dafada(h::DAFHandle, data::AbstractVector{<:Real})
    _daf_check_write(h, "dafada")
    h.adding || throw(
        SpiceError(
            :dafnewconflict,
            "dafada: an attempt was made to add data to an array that has not yet been " *
                "begun, in file $(h.path)"
        )
    )
    n = length(data)
    n == 0 && return nothing
    h.afree + n - 1 <= typemax(Int32) - 2 * _DAF_RECWORDS || throw(
        SpiceError(
            :dafwritefail,
            "dafada: the array would pass the largest address of a DAF in $(h.path)"
        )
    )
    _daf_write_data!(h, h.afree, data isa Vector{Float64} ? data : _vec_of(Float64, data))
    h.afree += n
    return nothing
end

"""
    dafena(handle) -> Nothing

End the array that [`dafbna`](@ref) began on `handle`, as
`dafena` of SPICELIB.

The call writes the summary and the name of the array and the new free address of the
file. A search that is begun after the call finds the array. Before the call the file on
disk is a valid DAF without the array.

Throws `SpiceError(:dafnewconflict)` if no array is begun on the handle, and `:baddaf` if
the last summary record of the file is damaged.

# References

- [NAIF documentation of `dafena`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/FORTRAN/spicelib/dafena.html)
"""
function dafena(h::DAFHandle)
    _daf_check_write(h, "dafena")
    h.adding || throw(
        SpiceError(
            :dafnewconflict,
            "dafena: an attempt was made to end an array that has not yet been begun, " *
                "in file $(h.path)"
        )
    )
    nd, ni = h.nd, h.ni
    ss = _daf_sumsize(nd, ni)
    dc, ic = dafus(h.asum, nd, ni)
    ic[ni - 1] = h.abegin
    ic[ni] = h.afree - 1
    sum = dafps(dc, ic)
    _, fward, bward, _ = _daf_filerecord(h, "dafena")
    sumrec, found = _daf_drec(h, bward)
    found || throw(SpiceError(:baddaf, "dafena: summary record $bward is not in $(h.path)"))
    namrec, _ = _daf_crec(h, bward + 1)
    (_daf_word_ok(sumrec[3], 0, 125 ÷ ss - 1) && _daf_word_ok(sumrec[1], 0, typemax(Int32))) || throw(
        SpiceError(
            :baddaf,
            "dafena: summary record $bward of $(h.path) has the control words $(sumrec[1]), $(sumrec[2]) and $(sumrec[3])"
        )
    )
    narray = Int(sumrec[3])
    dloc = narray * ss + 4
    copyto!(sumrec, dloc, sum, 1, ss)
    namsiz = 8ss
    copyto!(namrec, narray * namsiz + 1, h.aname, 1, namsiz)
    narray += 1
    free = h.afree
    last = bward
    # As `dafena`, reordered so the file is a valid DAF after each write: the name before
    # the summary that shows the array, a new summary record before the forward link to it.
    if narray < 125 ÷ ss
        _daf_write_crec!(h, bward + 1, namrec)
        _daf_write_sumrec!(h, bward, sumrec)
    else
        # The summary record is full: a new summary record and name record follow the data.
        next = _daf_arw(h.afree - 1)[1] + 1
        newrec = zeros(Float64, _DAF_RECWORDS)
        newrec[2] = Float64(bward)
        _daf_write_drec!(h, next, newrec)
        _daf_write_crec!(h, next + 1, fill(UInt8(' '), _DAF_CRECLEN))
        sumrec[1] = Float64(next)
        _daf_write_crec!(h, bward + 1, namrec)
        _daf_write_sumrec!(h, bward, sumrec)
        last = next
        free = _daf_rwa(next + 2)
    end
    _daf_write_filerecord!(h; fward = fward, bward = last, free = free)
    h.adding = false
    if h.searching && h.sthis == bward   # keep a search on this handle consistent
        copyto!(h.sbuf, sumrec)
        h.snsum = narray
        h.snext = Int(sumrec[1])
    end
    return nothing
end

"Write the array `data` with the packed summary `descr` and the name `name` to `h`: `dafbna`, `dafada`, `dafena`."
function _daf_add_descr!(
        h::DAFHandle, descr::AbstractVector{<:Real}, name::AbstractString,
        data::AbstractVector{<:Real}
    )
    dafbna(h, descr, name)
    dafada(h, data)
    dafena(h)
    return nothing
end

"Write the array `data` with the summary of the doubles `dc` and the integers `ic` to `h`, as `_daf_add_descr!`."
_daf_add_array!(h::DAFHandle, dc, ic, name::AbstractString, data::Vector{Float64}) =
    _daf_add_descr!(h, dafps(dc, ic), name, data)

# --- Change summaries and names ---

"""
    dafws(handle, sum) -> Nothing

Replace the packed summary of the current array of the search on `handle` with `sum`, as
`dafws` of SPICELIB. The two address components are replaced too; [`dafrs`](@ref) keeps them. The
change is on disk when the call returns.

Throws `SpiceError(:nocurrentarray)` if the search has no current array,
`:dafillegwrite` if the file is open for read, and `:dafinvalidparams` if `sum` has fewer
doubles than a summary of the file. A call that throws does not change the file.

# References

- [NAIF documentation of `dafws`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/FORTRAN/spicelib/dafws.html)
"""
function dafws(h::DAFHandle, sum::AbstractVector{<:Real})
    _daf_check_current(h, "dafws")
    h.writable || throw(
        SpiceError(:dafillegwrite, "dafws: the DAF $(h.path) is open for read; its summaries cannot be written")
    )
    ss = _daf_sumsize(h.nd, h.ni)
    length(sum) >= ss || throw(
        SpiceError(
            :dafinvalidparams,
            "dafws: the summary has $(length(sum)) doubles, the DAF needs $ss"
        )
    )
    off = 3 + (h.scurr - 1) * ss
    for j in 1:ss
        h.sbuf[off + j] = Float64(sum[firstindex(sum) + j - 1])
    end
    _daf_write_drec!(h, h.sthis, copy(h.sbuf))
    return nothing
end

"""
    dafrs(handle, sum) -> Nothing

Replace the summary of the current array of the search on `handle` with `sum`, as
`dafrs_c`, but keep its two address components (the last two integers). The change is on
disk when the call returns.

Throws `SpiceError(:nocurrentarray)` if the search has no current array, and
`:dafinvalidparams` if `sum` has fewer doubles than a summary of the file. A call that
throws does not change the file.

# References

- [NAIF documentation of `dafrs_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dafrs_c.html)
"""
function dafrs(h::DAFHandle, sum::AbstractVector{<:Real})
    _daf_check_write(h, "dafrs")
    _daf_check_current(h, "dafrs")
    _, exic = dafus(dafgs(h), h.nd, h.ni)
    newdc, newic = dafus(sum, h.nd, h.ni)
    newic[h.ni - 1] = exic[h.ni - 1]
    newic[h.ni] = exic[h.ni]
    dafws(h, dafps(newdc, newic))
    return nothing
end

"""
    dafrn(handle, name) -> Nothing

Replace the name of the current array of the search on `handle` with `name`, as
`dafrn` of SPICELIB. `name` is cut or padded to the name size of the file. The change is on disk
when the call returns.

Throws `SpiceError(:nocurrentarray)` if the search has no current array. A call that
throws does not change the file.

# References

- [NAIF documentation of `dafrn`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/FORTRAN/spicelib/dafrn.html)
"""
function dafrn(h::DAFHandle, name::AbstractString)
    _daf_check_write(h, "dafrn")
    _daf_check_current(h, "dafrn")
    namsiz = 8 * _daf_sumsize(h.nd, h.ni)
    namrec, _ = _daf_crec(h, h.sthis + 1)
    copyto!(namrec, (h.scurr - 1) * namsiz + 1, _daf_padded(name, namsiz), 1, namsiz)
    _daf_write_crec!(h, h.sthis + 1, namrec)
    return nothing
end

# --- Reserved records and comments ---

"Add `delta` to the two address components of every summary of `h`, as the end of `dafarr` and `dafrrr`."
function _daf_shift_addresses!(h::DAFHandle, delta::Int)
    dafbfs(h)
    while daffna(h)  # invariant: every summary before the current one is shifted
        dc, ic = dafus(dafgs(h), h.nd, h.ni)
        ic[h.ni - 1] += delta
        ic[h.ni] += delta
        dafws(h, dafps(dc, ic))
    end
    return nothing
end

"""
    _rename_over(src, dst) -> Nothing

Rename the file `src` to `dst` in one system call, which replaces `dst` or fails and leaves
it as it was. Throws `Base.IOError` on failure. `mv(src, dst; force = true)` removes `dst`
first, and `Base.Filesystem.rename` of Julia 1.10 copies `src` over `dst` when the rename
fails, which would write into a file that a context maps.
"""
function _rename_over(src::AbstractString, dst::AbstractString)
    err = ccall(:jl_fs_rename, Int32, (Cstring, Cstring), src, dst)
    err < 0 && throw(
        Base.IOError(
            "rename($(repr(src)), $(repr(dst))): " *
                unsafe_string(ccall(:uv_strerror, Cstring, (Int32,), err)), err
        )
    )
    return nothing
end

"""
    _daf_moving(f, h, who) -> Nothing

Call `f()`, which moves the records of the write handle `h` in place. While a memory map
of the file of `h` exists (a context loaded the file) or another handle has it open (a
read handle of `dafopr`), first replace the file by a copy of itself, written beside
`h.file` with the same mode and, where the process may set it, the same owner, and reopen
`h` on the copy; the map and the other handle keep the earlier file. Otherwise, and for a
handle in memory, the records move in place, as in SPICELIB. No map of the file that `f`
changes is made while `f` runs (`_rewrite_claim!`).

Throws `SpiceError(:dafwritefail)` if the file cannot be replaced: the directory is not
writable, the file at `h.file` is no longer the file of `h`, or Windows refuses to
replace a mapped file. The file and `h` are then unchanged, and `f` is not called.
"""
function _daf_moving(f, h::DAFHandle, who::AbstractString)
    _daf_inmemory(h) && return (f(); nothing)
    id = _file_id(h.io)
    if !_rewrite_claim!(id, h; handles = true)
        id = _daf_replace!(h, who)       # claimed for `h` when the call returns
    end
    try
        f()
    finally
        _rewrite_release!(id)
    end
    return nothing
end

"Call `f` with the file of `h` claimed (`_rewrite_claim!`) if no map or other handle has it, else without a claim."
function _daf_claim_if_free(f, h::DAFHandle, ::AbstractString)
    _daf_inmemory(h) && return (f(); nothing)
    id = _file_id(h.io)
    claimed = _rewrite_claim!(id, h; handles = true)
    try
        f()
    finally
        claimed && _rewrite_release!(id)
    end
    return nothing
end

"""
    _daf_replace!(h, who) -> Tuple{UInt64, UInt64}

Replace the file of the write handle `h` by a copy of itself and reopen `h` on it (see
`_daf_moving`). Return the device and inode of the copy, which is claimed for `h`
(`_rewrite_claim!`) before it takes the place of the file; the caller releases it. On
failure, nothing stays claimed. `h` opens the copy before the rename, so a file whose mode
no longer allows writing (`chmod` after [`dafopw`](@ref)) is replaced as well. Windows
cannot rename a file that is open: there `h` opens the file again after the rename, and a
file whose mode does not allow writing fails before anything changes.
"""
function _daf_replace!(h::DAFHandle, who::AbstractString)
    tmp = string(h.file, ".", getpid(), ".", objectid(h), ".tmp")
    claimed = nothing
    nio = nothing
    failure = try
        st = stat(h.io)
        _file_id(h.file) == (UInt64(st.device), UInt64(st.inode)) ||
            throw(Base.IOError("$(h.file) is no longer the file of the handle", 0))
        mode = filemode(st) & 0o7777
        @static if Sys.iswindows()
            mode & 0o200 == 0 && throw(Base.IOError("$(h.file) is read-only", 0))
        end
        cp(h.file, tmp; force = true)
        chmod(tmp, mode | 0o200)         # the owner may write while `h` opens the copy
        @static if !Sys.iswindows()
            nio = open(tmp, "r+")        # the stream stays valid through the rename
        end
        chmod(tmp, mode)
        try
            chown(tmp, Int(st.uid), Int(st.gid))
        catch e
            e isa Base.IOError || rethrow()      # the process may not give the file away
        end
        claimed = _file_id(tmp)
        _rewrite_claim!(claimed, h; handles = false, force = true)
        @static if Sys.iswindows()
            close(h.io)                  # Windows cannot replace a file that is open
        end
        _rename_over(tmp, h.file)
        nothing
    catch e
        nio === nothing || close(nio)
        rm(tmp; force = true)
        claimed === nothing || _rewrite_release!(claimed)
        @static if Sys.iswindows()
            isopen(h.io) || try          # the file is unchanged and allows writing
                h.io = open(h.file, "r+")
            catch
            end
        end
        _io_failure(e) || rethrow()
        e
    end
    failure === nothing || _daf_replace_failure(h, who, failure)
    # The file is replaced. Nothing below may leave the copy claimed.
    try
        @static if Sys.iswindows()
            h.io = open(h.file, "r+")
        else
            close(h.io)
            h.io = nio::IOStream
        end
        _open_register!(h, h.file, true, who; check = false)    # the file has a new inode
    catch e
        _rewrite_release!(claimed)
        _io_failure(e) || rethrow()
        _daf_replace_failure(h, who, e)
    end
    return claimed::Tuple{UInt64, UInt64}
end

@noinline _daf_replace_failure(h::DAFHandle, who::AbstractString, @nospecialize(e)) = throw(
    SpiceError(
        :dafwritefail,
        "$who: cannot replace the DAF $(h.path), which a context or another handle " *
            "has open, before its records move: " * _error_text(e)
    )
)

"""
    _daf_add_reserved!(h, resv) -> Nothing

Add `resv` reserved records after the existing ones, as `dafarr`: the records from the
first summary record on move down by `resv` records, with their links, the pointers of
the file record and the addresses of the summaries. The new reserved records hold nulls;
where SPICELIB extends the file with an uninitialized buffer, this routine writes zeros.
"""
function _daf_add_reserved!(h::DAFHandle, resv::Int)
    resv < 1 && return nothing
    _daf_moving(() -> _daf_add_reserved_in_place!(h, resv), h, "dafarr")
    return nothing
end

"Add `resv` reserved records to the file of `h`: the part of `dafarr` that moves the records."
function _daf_add_reserved_in_place!(h::DAFHandle, resv::Int)
    _, fward, bward, free = _daf_filerecord(h, "dafarr")
    incr = resv * _DAF_RECWORDS
    lastrec = _daf_arw(free)[1]
    recs = _daf_chain(h, fward, bward, lastrec, "dafarr")      # before the first write
    zero = zeros(Float64, _DAF_RECWORDS)
    for i in 1:resv
        _daf_write_drec!(h, lastrec + i, zero)
    end
    endblk = lastrec
    for begblk in Iterators.reverse(recs)
        # invariant: every record after `endblk` is at its new place
        for recno in endblk:-1:(begblk + 2)
            drec, _ = _daf_drec(h, recno)
            _daf_write_drec!(h, recno + resv, drec)
        end
        crec, _ = _daf_crec(h, begblk + 1)
        _daf_write_crec!(h, begblk + 1 + resv, crec)
        drec, found = _daf_drec(h, begblk)
        found || throw(SpiceError(:baddaf, "dafarr: summary record $begblk is not in $(h.path)"))
        drec[1] > 0 && (drec[1] += resv)
        drec[2] > 0 && (drec[2] += resv)
        _daf_write_drec!(h, begblk + resv, drec)
        endblk = begblk - 1
    end
    fward += resv
    bward += resv
    free += incr
    _daf_write_filerecord!(h; fward = fward, bward = bward, free = free)
    _daf_shift_addresses!(h, incr)
    nulls = zeros(UInt8, _DAF_CRECLEN)
    for recno in (fward - resv):(fward - 1)
        _daf_write_crec!(h, recno, nulls)
    end
    return nothing
end

"""
    dafac(handle, lines) -> Nothing

Append the comment lines `lines` to the comment area of the DAF file, as
`dafac_c`.

A line can have any length; trailing blanks are not stored. If the reserved records do
not have room, records are added and the data of the file move. Every address that was
read from a summary before the call is then stale, and a search on the handle is at its
end: begin a new search. The comments are on disk when the call returns.

Throws `SpiceError`:
- `:invalidargument` if `lines` is empty;
- `:illegalcharacter` if a line has a character outside the printable ASCII codes 32 to
  126;
- `:dafnewconflict` if an array is begun and not ended on the handle;
- `:badcommentarea` if the comment area is damaged;
- `:dafwritefail` if the file of a loaded kernel, or of a file that another handle has
  open, cannot be replaced before the data move: its directory is not writable or
  Windows refuses to replace the file.

The records move in place, as in CSPICE, unless a context has the file loaded or a read
handle of [`dafopr`](@ref) has it open: the file is then replaced by a copy of itself,
with the same mode, before the data move, and the context and the read handle keep the
data that they read. A call that throws does not change the file.

# Examples
```jldoctest
julia> h = dafonw(joinpath(mktempdir(), "example.daf"), "TEST", 2, 6, "example", 0);

julia> dafac(h, ["first line", "second line   "])

julia> dafec(h)
2-element Vector{String}:
 "first line"
 "second line"

julia> dafcls(h)
```

See also [`dafec`](@ref), [`dafdc`](@ref).

# References

- [NAIF documentation of `dafac_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dafac_c.html)
"""
function dafac(h::DAFHandle, lines::AbstractVector{<:AbstractString})
    _daf_check_write(h, "dafac")
    n = length(lines)
    n <= 0 && throw(
        SpiceError(
            :invalidargument, "dafac: the number of comment lines " *
                "to be added to the binary DAF file $(h.path) was not positive: $n"
        )
    )
    h.adding && throw(
        SpiceError(
            :dafnewconflict,
            "dafac: an array is begun and not ended in $(h.path); call dafena first"
        )
    )
    texts = Vector{Vector{UInt8}}(undef, n)
    nchars = 0
    for (i, line) in enumerate(lines)
        s = String(line)
        cu = codeunits(s)[1:_daf_lastnb(s)]
        bad = findfirst(c -> c > 0x7e || c < 0x20, cu)
        bad === nothing || throw(
            SpiceError(
                :illegalcharacter, "dafac: a nonprinting " *
                    "character was encountered in the comment buffer. Value: $(Int(cu[bad]))"
            )
        )
        texts[i] = cu
        nchars += length(cu)
    end
    nchars += n + 1
    _, fward, _, _ = _daf_filerecord(h, "dafac")
    ncomc, ncomr, notused = _daf_comment_extent(h, fward, "dafac")
    space = (ncomr + notused) * _DAF_CRECLEN - ncomc
    newrec = nchars > space ? (nchars - space - 1) ÷ _DAF_CRECLEN + 1 : 0
    # One claim for the move and the comment records, so that no reader of the file sees
    # the comments before their end mark. Windows cannot replace a file that another handle
    # has open, so there records that do not move are written in place.
    write_comments = newrec == 0 && Sys.iswindows() ? _daf_claim_if_free : _daf_moving
    write_comments(h, "dafac") do
        newrec > 0 && _daf_add_reserved_in_place!(h, newrec)
        crec = fill(UInt8(' '), _DAF_CRECLEN)
        recno = 2
        curpos = 1
        if ncomc != 0
            rinuse = ncomc ÷ _DAF_CRECLEN + 1
            recno = rinuse + 1
            curpos = ncomc - (rinuse - 1) * _DAF_CRECLEN + 1
            crec, _ = _daf_crec(h, recno)
        end
        for text in texts
            # invariant: all earlier lines are in records 2 .. recno-1 and crec[1:curpos-1]
            for c in text
                if curpos > _DAF_CRECLEN
                    _daf_write_crec!(h, recno, crec)
                    recno += 1
                    curpos = 1
                    fill!(crec, UInt8(' '))
                end
                crec[curpos] = c
                curpos += 1
            end
            if curpos > _DAF_CRECLEN
                _daf_write_crec!(h, recno, crec)
                recno += 1
                curpos = 1
                fill!(crec, UInt8(' '))
            end
            crec[curpos] = _DAF_EOL
            curpos += 1
        end
        if curpos > _DAF_CRECLEN
            _daf_write_crec!(h, recno, crec)
            recno += 1
            curpos = 1
            fill!(crec, UInt8(' '))
        end
        crec[curpos] = _DAF_EOC
        _daf_write_crec!(h, recno, crec)
    end
    return nothing
end

"""
    dafdc(handle) -> Nothing

Delete the comment area of the DAF file, as
`dafdc_c`.

All reserved records are removed and the data of the file move up. Every address that was
read from a summary before the call is then stale, and a search on the handle is at its
end. The change is on disk when the call returns. The file does not get shorter on disk,
as in CSPICE.

Throws `SpiceError(:dafnewconflict)` if an array is begun and not ended on the handle,
and `:dafwritefail` if the file cannot be replaced before the data move, as for
[`dafac`](@ref). The records move in place, or in a copy of the file while a context has
it loaded or a read handle has it open, as for [`dafac`](@ref). A call that throws does
not change the file.

# References

- [NAIF documentation of `dafdc_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dafdc_c.html)
"""
function dafdc(h::DAFHandle)
    _daf_check_write(h, "dafdc")
    h.adding && throw(
        SpiceError(
            :dafnewconflict,
            "dafdc: an array is begun and not ended in $(h.path); call dafena first"
        )
    )
    _, fward, bward, free = _daf_filerecord(h, "dafdc")
    remove = fward - 2
    remove < 1 && return nothing
    _daf_moving(h, "dafdc") do
        _daf_delete_reserved!(h, fward, bward, free)
    end
    return nothing
end

"Remove the reserved records of `h`, whose file record holds `fward`, `bward` and `free`: the part of `dafdc` that moves the records."
function _daf_delete_reserved!(h::DAFHandle, fward::Integer, bward::Integer, free::Integer)
    remove = fward - 2
    decr = remove * _DAF_RECWORDS
    recs = _daf_chain(h, fward, bward, _daf_arw(free)[1], "dafdc")    # before the first write
    for (i, begblk) in enumerate(recs)
        # invariant: every record before `begblk` is at its new place
        drec, found = _daf_drec(h, begblk)
        found || throw(SpiceError(:baddaf, "dafdc: summary record $begblk is not in $(h.path)"))
        next = i < length(recs) ? recs[i + 1] : 0
        endblk = next > 0 ? next - 1 : _daf_arw(free)[1]
        drec[1] > 0 && (drec[1] -= remove)
        drec[2] > 0 && (drec[2] -= remove)
        _daf_write_drec!(h, begblk - remove, drec)
        crec, _ = _daf_crec(h, begblk + 1)
        _daf_write_crec!(h, begblk + 1 - remove, crec)
        for recno in (begblk + 2):endblk
            data, there = _daf_drec(h, recno)
            there && _daf_write_drec!(h, recno - remove, data)
        end
    end
    _daf_write_filerecord!(h; fward = fward - remove, bward = bward - remove, free = free - decr)
    _daf_shift_addresses!(h, -decr)
    return nothing
end
