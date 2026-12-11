# The DAS container under DSK files: 1024-byte records in character, double and integer
# address spaces, held as plain arrays (mapped on read); a handle is not thread safe.

const _DAS_RECLEN = 1024
const _DAS_NW = (1024, 128, 256)  # words in a record of type 1 (char), 2 (dp), 3 (int)
const _DAS_NEXT = (2, 3, 1)
const _DAS_PREV = (3, 1, 2)

"""
    DASHandle

An open DAS file. It replaces the integer handle of CSPICE.

[`dasopr`](@ref), [`dasopw`](@ref), [`dasonw`](@ref), [`dasops`](@ref), [`dlaopn`](@ref),
[`dskopn`](@ref), [`ekopr`](@ref), [`ekopw`](@ref), [`ekopn`](@ref) and [`ekops`](@ref)
return a handle. Close it with [`dascls`](@ref), [`dasllc`](@ref), [`dskcls`](@ref),
[`ekcls`](@ref) or `close`, which all do the same; `isopen(handle)` tells whether it is
open.

The handle holds the three address spaces of the file in memory: characters, doubles and
32-bit integers, each numbered from 1. A handle open for writing changes this memory only,
and the file on disk changes when `dascls` writes it in segregated form (all records of
one data type together). One handle is not safe for concurrent use: tasks that share a
handle must hold a lock around every call. A file that a handle has open cannot be opened
for write by another handle (`SpiceError(:fileopenconflict)`).

A call on a closed handle throws `SpiceError(:dasnosuchhandle)`, except the close calls,
which do nothing. A write call on a handle open for reading throws
`SpiceError(:dasinvalidaccess)`. A call that throws changes neither the data of the handle
nor the file.
"""
mutable struct DASHandle
    const path::String               # the path as given to the open call
    const file::String               # absolute path, links resolved; "" for scratch
    const writable::Bool
    isopen::Bool
    const idword::String
    ifname::String
    const nresvr::Int
    const nresvc::Int
    ncomr::Int
    ncomc::Int
    const resv::Vector{UInt8}        # the reserved records, kept as they are
    comments::Vector{UInt8}          # the comment records
    chars::Vector{UInt8}
    dps::Vector{Float64}
    ints::Vector{Int32}
    free::Int
    lastrc::NTuple{3, Int}
    lastwd::NTuple{3, Int}
    ekchecked::Bool                  # the EK writers checked the words; a DAS write clears it
end
DASHandle(path, file, writable, isopen, idword, ifname, nresvr, nresvc, ncomr, ncomc, resv, comments, chars, dps, ints, free, lastrc, lastwd) =
    DASHandle(path, file, writable, isopen, idword, ifname, nresvr, nresvc, ncomr, ncomc, resv, comments, chars, dps, ints, free, lastrc, lastwd, false)

function Base.show(io::IO, h::DASHandle)
    return print(
        io, "DASHandle(", repr(h.path), ", ", h.writable ? "write" : "read",
        h.isopen ? "" : ", closed", ")"
    )
end
Base.isopen(h::DASHandle) = h.isopen
Base.close(h::DASHandle) = dascls(h)

@inline function _das_check_open(h::DASHandle, who::AbstractString)
    h.isopen || throw(SpiceError(:dasnosuchhandle, "$who: the DAS file $(h.path) is closed"))
    return nothing
end

@inline function _das_check_write(h::DASHandle, who::AbstractString)
    _das_check_open(h, who)
    h.writable || throw(
        SpiceError(
            :dasinvalidaccess,
            "$who: the DAS file $(h.path) is not open for write"
        )
    )
    return nothing
end

"""
    _das_int(x, what) -> Int

The double `x` of a DAS file (a DSK or EK word `what` that holds an integer) rounded to
the nearest integer. Throws `SpiceError(:invalidformat)` if `x` is not a number in the
range of a 32-bit integer, which only a damaged file gives.
"""
@inline _das_int(x::Float64, what::String) =
    abs(x) < 2147483648.0 ? round(Int, x) : _das_badint(x, what)
@noinline _das_badint(x::Float64, what::String) =
    throw(SpiceError(:invalidformat, "the $what of a DAS file is $x, which is not an integer word"))

# --- Reading a file image ---

"""
    _das_probe(io, path, who) -> (raw_file_record, swap)

Check that the file `path`, open as `io`, is a DAS file that this machine can read, and
return its file record and whether its byte order is the other one. A file without the
binary file format string (bytes 85 to 92 zero) is taken as native.
"""
function _das_probe(io::IOStream, path::AbstractString, who::AbstractString)
    seekstart(io)
    raw = read(io, _DAS_RECLEN)
    length(raw) == _DAS_RECLEN || throw(
        SpiceError(
            :filereadfailed,
            "$who: $path is too short ($(length(raw)) bytes) to hold a DAS file record"
        )
    )
    _daf_check_arch(raw, path, who, "DAS")
    bff = String(raw[85:92])
    little = if bff == "LTL-IEEE"
        true
    elseif bff == "BIG-IEEE"
        false
    elseif bff in ("VAX-GFLT", "VAX-DFLT")
        throw(
            SpiceError(
                :unsupportedbff,
                "$who: the binary file format $bff of $path is not supported"
            )
        )
    elseif all(iszero, raw[85:92])
        _DAF_NATIVE_LITTLE
    else
        throw(
            SpiceError(
                :unknownbff,
                "$who: the binary file format $(repr(bff)) of $path is not known"
            )
        )
    end
    return raw, little != _DAF_NATIVE_LITTLE
end

"""
    _das_extent(io, raw, T, clusters, n, swap, copy) -> Vector{T}

Return the first `n` words of the DAS address space whose data records are the
`clusters` (first record, record count), in address order. The result is memory-mapped
from `io` if the clusters are adjacent, the byte order is native and `copy` is false;
else it is an owned array in native byte order.
"""
function _das_extent(
        io::IOStream, raw::Vector{UInt8}, ::Type{T},
        clusters::Vector{NTuple{2, Int}}, n::Int, swap::Bool, copy::Bool
    ) where {T}
    n == 0 && return T[]
    adjacent = true
    for k in 2:length(clusters)  # invariant: clusters 1 .. k-1 are one run of records
        adjacent &= clusters[k - 1][1] + clusters[k - 1][2] == clusters[k][1]
    end
    if adjacent && !swap && !copy
        return _das_mmap(io, Vector{T}, (n,), (clusters[1][1] - 1) * _DAS_RECLEN)
    end
    out = Vector{T}(undef, n)
    nbytes = n * sizeof(T)
    done = 0
    GC.@preserve out raw begin
        dst = Ptr{UInt8}(pointer(out))
        for (first, count) in clusters   # invariant: `done` bytes of `out` are filled
            take = min(count * _DAS_RECLEN, nbytes - done)
            take <= 0 && break
            unsafe_copyto!(dst + done, pointer(raw, (first - 1) * _DAS_RECLEN + 1), take)
            done += take
        end
    end
    if swap && sizeof(T) > 1
        map!(bswap, out, out)
    end
    return out
end

"""
    _das_load(path, who, writable) -> DASHandle

Read the DAS file `path` through one open stream and return an open handle that holds
its address spaces: owned copies if `writable`, else memory-mapped where the file allows
it. Throws `SpiceError(:filenotfound)` for a missing file, the errors of `_das_probe`,
`SpiceError(:dasfilereadfailed)` for a directory record past the end of the file, and
`SpiceError(:baddasdirectory)` for a directory that does not agree with the file.
"""
function _das_load(path::AbstractString, who::AbstractString, writable::Bool)
    _chk_filename(who, path)
    _isfile(path) || throw(SpiceError(:filenotfound, "$who: the file $path does not exist"))
    return _open_read(io -> _das_load(io, path, who, writable), path, who)
end

# `_das_load` of `path` open as `io`. A check that fails while the file size changes
# (`dascls` writes in place) is repeated up to `_DAF_OPEN_TRIES` times, as in `_open_daf`.
function _das_load(io::IOStream, path::AbstractString, who::AbstractString, writable::Bool)
    attempt = 1
    while true
        # invariant: `attempt - 1` loads failed a check, each during a change of the size
        nbytes = filesize(io)
        try
            return _das_load_once(io, path, who, writable)
        catch e
            (e isa SpiceError && attempt < _DAF_OPEN_TRIES && filesize(io) != nbytes) || rethrow()
            attempt += 1
        end
    end
    return
end

# `_mmap`; `:dasfilereadfailed` if the file is shorter, which `_das_load` retries when
# `dascls` changed the size meanwhile.
function _das_mmap(io::IOStream, ::Type{A}, dims::Tuple, offset::Integer = 0) where {A}
    return try
        _mmap(io, A, dims, offset)
    catch e
        e isa ArgumentError || rethrow()
        throw(
            SpiceError(
                :dasfilereadfailed,
                "file of $(filesize(io)) bytes is shorter than the " *
                    "$(offset + prod(dims) * sizeof(eltype(A))) bytes read"
            )
        )
    end
end

function _das_load_once(io::IOStream, path::AbstractString, who::AbstractString, writable::Bool)
    _, swap = _das_probe(io, path, who)
    bad(msg) = throw(SpiceError(:baddasdirectory, "$who: $msg in $path"))
    return let
        # The file record and size of the map: `_mmap_records` waits for a write in place.
        raw = try
            _mmap_records(io, _DAS_RECLEN)
        catch e
            e isa ArgumentError || rethrow()
            throw(SpiceError(:dasfilereadfailed, "$who: $path holds no whole record"))
        end
        nrecords = length(raw) ÷ _DAS_RECLEN
        try
            frec = raw[1:_DAS_RECLEN]
            idword = String(frec[1:8])
            ifname = String(rstrip(String(frec[9:68]), [' ', '\0']))
            nresvr = _daf_frint(frec, 68, swap)
            nresvc = _daf_frint(frec, 72, swap)
            ncomr = _daf_frint(frec, 76, swap)
            ncomc = _daf_frint(frec, 80, swap)
            (nresvr >= 0 && ncomr >= 0) ||
                bad("the file record gives $nresvr reserved and $ncomr comment records")
            nresvr + ncomr + 2 <= nrecords || throw(
                SpiceError(
                    :dasfilereadfailed,
                    "$who: the first directory record $(nresvr + ncomr + 2) of $path is past " *
                        "the end of the file ($nrecords records)"
                )
            )
            (0 <= ncomc <= ncomr * _DAS_RECLEN) ||
                bad("the comment area of $ncomr records cannot hold $ncomc characters")
            clusters = (NTuple{2, Int}[], NTuple{2, Int}[], NTuple{2, Int}[])
            lastla = [0, 0, 0]
            lastrc = [0, 0, 0]
            lastwd = [0, 0, 0]
            lastrec = 0                  # the last directory or data record in use
            rec = nresvr + ncomr + 2
            visited = 0
            claimed = 0                  # data records that the directories describe
            while rec > 0
                # invariant: `visited` directory records were read, none twice while
                # `visited <= nrecords`; `clusters` holds their data records in order
                visited += 1
                visited <= nrecords || bad("the chain of directory records has a cycle")
                rec <= nrecords || throw(
                    SpiceError(
                        :dasfilereadfailed,
                        "$who: directory record $rec of $path is past the end of the file"
                    )
                )
                base = (rec - 1) * _DAS_RECLEN
                word(k) = _daf_frint(raw, base + 4 * (k - 1), swap)
                lastrec = max(lastrec, rec)
                for t in 1:3
                    hi = word(2t + 2)
                    hi > 0 && (lastla[t] = hi)
                end
                typ = word(9)
                if 1 <= typ <= 3
                    prvtyp = _DAS_PREV[typ]
                    datarec = rec + 1
                    pos = 10
                    while pos <= 256 && word(pos) != 0
                        # invariant: descriptors 10 .. pos-1 are in `clusters`
                        count = word(pos)
                        curtyp = count > 0 ? _DAS_NEXT[prvtyp] : _DAS_PREV[prvtyp]
                        count = abs(count)
                        datarec + count - 1 <= nrecords ||
                            bad(
                            "directory record $rec describes records past the end " *
                                "of the file"
                        )
                        claimed += count
                        claimed <= nrecords || bad("the directory records describe more data records than the file holds")
                        push!(clusters[curtyp], (datarec, count))
                        lastrc[curtyp] = rec
                        lastwd[curtyp] = pos
                        datarec += count
                        lastrec = max(lastrec, datarec - 1)
                        prvtyp = curtyp
                        pos += 1
                    end
                elseif typ != 0
                    bad("directory record $rec has the data type $typ")
                end
                rec = word(2)
            end
            for t in 1:3
                room = sum(c -> c[2], clusters[t]; init = 0) * _DAS_NW[t]
                lastla[t] <= room || bad(
                    "the last address $(lastla[t]) of type $t is " *
                        "not inside the $room words of its data records"
                )
            end
            chars = _das_extent(io, raw, UInt8, clusters[1], lastla[1], swap, writable)
            dps = _das_extent(io, raw, Float64, clusters[2], lastla[2], swap, writable)
            ints = _das_extent(io, raw, Int32, clusters[3], lastla[3], swap, writable)
            resv = raw[(_DAS_RECLEN + 1):(_DAS_RECLEN * (1 + nresvr))]
            comments = raw[(_DAS_RECLEN * (1 + nresvr) + 1):(_DAS_RECLEN * (1 + nresvr + ncomr))]
            h = DASHandle(
                String(path), realpath(path), writable, true, idword, ifname, nresvr, nresvc,
                ncomr, ncomc, resv, comments, chars, dps, ints, lastrec + 1, _das_triple(lastrc),
                _das_triple(lastwd)
            )
            writable && _das_layout!(h)
            h
        finally
            _unmap!(raw)                 # `h` has copies or maps of its own; see `_unmap!`
        end
    end
end

_das_triple(v::Vector{Int}) = (v[1], v[2], v[3])

_das_nrecs(h::DASHandle) = (
    cld(length(h.chars), _DAS_NW[1]), cld(length(h.dps), _DAS_NW[2]),
    cld(length(h.ints), _DAS_NW[3]),
)

"""
    _das_layout!(h) -> h

Set `free`, `lastrc` and `lastwd` of the write handle `h` to the values of the
segregated file that `dascls` writes, as `dassdr` of CSPICE leaves them: one directory
record, in which the first type that has data is at word 10 and the next types follow.
"""
function _das_layout!(h::DASHandle)
    dirrec = h.nresvr + h.ncomr + 2
    lastrc = [0, 0, 0]
    lastwd = [0, 0, 0]
    pos = 10
    for (t, n) in enumerate((length(h.chars), length(h.dps), length(h.ints)))
        n > 0 || continue
        lastrc[t] = dirrec
        lastwd[t] = pos
        pos += 1
    end
    h.lastrc = _das_triple(lastrc)
    h.lastwd = _das_triple(lastwd)
    h.free = dirrec + sum(_das_nrecs(h)) + 1
    return h
end

# --- Writing a file image ---

"The 1024 bytes of the file record of `h`, as `zzdasnfr` of CSPICE writes them."
function _das_file_record(h::DASHandle)
    rec = zeros(UInt8, _DAS_RECLEN)
    fill!(view(rec, 1:68), UInt8(' '))
    idw = codeunits(h.idword)
    copyto!(rec, 1, idw, 1, min(8, length(idw)))
    ifn = codeunits(h.ifname)
    copyto!(rec, 9, ifn, 1, min(60, length(ifn)))
    ints = reinterpret(Int32, view(rec, 69:84))
    ints[1] = h.nresvr
    ints[2] = h.nresvc
    ints[3] = h.ncomr
    ints[4] = h.ncomc
    copyto!(rec, 85, codeunits(_DAF_NATIVE_BFF), 1, 8)
    copyto!(rec, 700, _DAF_FTPSTR, 1, length(_DAF_FTPSTR))
    return rec
end

"The directory record of the segregated file of `h`, as `dassdr` of CSPICE writes it."
function _das_directory_record(h::DASHandle)
    dir = zeros(Int32, 256)
    counts = _das_nrecs(h)
    last = (length(h.chars), length(h.dps), length(h.ints))
    pos = 9
    prvtyp = 0
    for t in 1:3                         # invariant: types before t are described
        last[t] > 0 || continue
        dir[2t + 1] = 1
        dir[2t + 2] = last[t]
        if pos == 9
            dir[9] = t
            dir[10] = counts[t]
            pos = 11
        else
            dir[pos] = t == _DAS_NEXT[prvtyp] ? counts[t] : -counts[t]
            pos += 1
        end
        prvtyp = t
    end
    return dir
end

function _das_write_padded(io::IO, data::Vector, fillbyte::UInt8)
    write(io, data)
    pad = mod(-sizeof(data), _DAS_RECLEN)
    pad > 0 && write(io, fill(fillbyte, pad))
    return nothing
end

"Write the segregated file of `h` to `io` from its start and cut the file there."
function _das_write_records(io::IOStream, h::DASHandle)
    write(io, _das_file_record(h))
    write(io, h.resv)
    write(io, h.comments)
    write(io, _das_directory_record(h))
    _das_write_padded(io, h.chars, UInt8(' '))
    _das_write_padded(io, h.dps, 0x00)
    _das_write_padded(io, h.ints, 0x00)
    truncate(io, position(io))
    return nothing
end

"""
    _das_write_image(h) -> Nothing

Write the segregated file of the write handle `h` to its file `h.file`: the file record,
the reserved and comment records, one directory record, and the character, double and
integer records. The file is written in place, as in SPICELIB. While a memory map of it
exists (a read handle or a context has it) or another handle has it open, a new file is
written beside it, with the same mode and, where the process may set it, the same owner,
and renamed over it in one step, so the map keeps the earlier file. No map of the file is
made while it is written in place (`_rewrite_claim!`). Throws
`SpiceError(:daswritefail)` if the file cannot be written or replaced.
"""
function _das_write_image(h::DASHandle)
    try
        id = ispath(h.file) ? _file_id(h.file) : nothing
        if id === nothing || _rewrite_claim!(id, h; handles = true)
            try
                open(io -> _das_write_records(io, h), h.file; read = true, write = true, create = true)
            finally
                id === nothing || _rewrite_release!(id)
            end
        else
            st = stat(h.file)
            tmp = string(h.file, ".", getpid(), ".", objectid(h), ".tmp")
            try
                open(io -> _das_write_records(io, h), tmp, "w")
                chmod(tmp, filemode(st) & 0o7777)
                try
                    chown(tmp, Int(st.uid), Int(st.gid))
                catch e
                    # the process may not give the file away
                    e isa Base.IOError || rethrow()
                end
                _rename_over(tmp, h.file)
            catch
                rm(tmp; force = true)
                rethrow()
            end
        end
    catch e
        _io_failure(e) || rethrow()
        throw(
            SpiceError(
                :daswritefail,
                "cannot write the DAS file $(h.path): $(_error_text(e))"
            )
        )
    end
    return nothing
end

# --- Open and close ---

"""
    dasopr(path) -> DASHandle

Open the DAS file `path` for reading and return its handle, as
`dasopr_c`.

The file can have either byte order, and it need not be segregated. Close the handle
with [`dascls`](@ref).

Throws `SpiceError`:
- `:emptystring` if `path` is empty, `:blankfilename` if it holds only blanks;
- `:filenotfound` if the file does not exist, `:fileopenfailed` if the process may not
  read it;
- `:filereadfailed` if the file is shorter than one record (1024 bytes);
- `:filarchmismatch` if the file is a DAF, `:unknownfilarc` if it is neither a DAF
  nor a DAS file (a text kernel, for example);
- `:ftpxfererror` if the file was damaged by a transfer in text mode;
- `:unknownbff` if the binary file format (the number format that the file record
  names) is not known, `:unsupportedbff` if it is `VAX-GFLT` or `VAX-DFLT`;
- `:dasfilereadfailed` if a directory record is past the end of the file;
- `:baddasdirectory` if the directory records do not agree with the file.

See also [`dasopw`](@ref), [`dlabfs`](@ref), [`dasrdd`](@ref).

# References

- [NAIF documentation of `dasopr_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dasopr_c.html)
"""
dasopr(path::AbstractString) = _open_register!(_das_load(path, "dasopr", false), path, false, "dasopr")

"""
    dasopw(path) -> DASHandle

Open the existing DAS file `path` for writing, as
`dasopw_c`.

The file is read into memory, and the file on disk does not change until
[`dascls`](@ref). No other handle may have the file open.

!!! warning "Difference from CSPICE"
    [`dasopr`](@ref) can still open the file for read, which CSPICE refuses
    (`RWCONFLICT`). That handle keeps the data as they were when it opened.

Throws the `SpiceError` kinds of [`dasopr`](@ref), `:unsupportedbff` if the file has the
other byte order, `:fileopenconflict` if another handle has the file open, and
`:fileopenfail` if the file is not writable.

# References

- [NAIF documentation of `dasopw_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dasopw_c.html)
"""
function dasopw(path::AbstractString)
    _chk_filename("dasopw", path)
    _isfile(path) || throw(SpiceError(:filenotfound, "dasopw: the file $path does not exist"))
    _open_read(io -> _das_probe(io, path, "dasopw")[2], path, "dasopw") && throw(
        SpiceError(
            :unsupportedbff,
            "dasopw: the file $path has a non-native binary file format; it can be read only"
        )
    )
    # The file is claimed before it is read, so that no other handle writes it meanwhile.
    claim = _open_register!(_OpenClaim(true), path, true, "dasopw")
    try
        h = _das_load(path, "dasopw", true)
        (uperm(path) & 0x02) != 0 || throw(
            SpiceError(
                :fileopenfail,
                "dasopw: the file $path cannot be opened for write"
            )
        )
        return _open_register!(h, path, true, "dasopw"; check = false)
    finally
        claim.isopen = false
        _open_unregister!(claim)
    end
end

"""
    dasonw(path, ftype, ifname, ncomr) -> DASHandle

Create the DAS file `path` and open it for writing, as
`dasonw_c`.

`ftype` is the file type (for example `"DSK"`; four characters are stored), `ifname` is
the internal file name and `ncomr` is the number of comment records, 1024 characters in
each.

The file is on disk when the call returns, with the file record, `ncomr` comment records
and an empty directory record. Data that are added afterwards are in memory until
[`dascls`](@ref) writes them. An existing file is never replaced.

Throws `SpiceError`:
- `:emptystring` if `path`, `ftype` or `ifname` is empty;
- `:blankfilename` if `path` is blank;
- `:fileopenfail` if `path` exists or the file cannot be created;
- `:blankfiletype` if `ftype` is blank, `:illegalcharacter` if it has a character that is
  not printable;
- `:invalidcount` if `ncomr < 0`.

See also [`dlaopn`](@ref), [`dskopn`](@ref), [`dasops`](@ref).

# References

- [NAIF documentation of `dasonw_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dasonw_c.html)
"""
function dasonw(
        path::AbstractString, ftype::AbstractString, ifname::AbstractString,
        ncomr::Integer
    )
    _int32_arg(ncomr, "number of comment records")
    _chkfstr("dasonw", "string `fname`", path)       # CHKFSTR of dasonw_c
    _chkfstr("dasonw", "string `ftype`", ftype)
    _chkfstr("dasonw", "string `ifname`", ifname)
    _chk_blankname("dasonw", path)
    ttype = _daf_check_ftype("dasonw", ftype)
    ncomr < 0 && throw(
        SpiceError(
            :invalidcount,
            "dasonw: the number of comment records allocated must be non-negative but was $ncomr"
        )
    )
    ispath(path) && throw(
        SpiceError(
            :fileopenfail,
            "dasonw: the file $path already exists; a new DAS file cannot replace it"
        )
    )
    idword = rpad("DAS/" * ttype[1:min(4, lastindex(ttype))], 8)
    h = DASHandle(
        String(path), _new_file_path(path), true, true, idword, String(rstrip(_cut_bytes(ifname, 60))), 0, 0, Int(ncomr),
        0, UInt8[], zeros(UInt8, Int(ncomr) * _DAS_RECLEN), UInt8[], Float64[], Int32[],
        0, (0, 0, 0), (0, 0, 0)
    )
    _das_layout!(h)
    try
        # Exclusive creation, as dafonw: a file made meanwhile by another caller is kept.
        fd = Base.Filesystem.open(
            path, Base.Filesystem.JL_O_CREAT | Base.Filesystem.JL_O_EXCL |
                Base.Filesystem.JL_O_WRONLY, 0o644
        )
        close(fd)
        open(path, "r+") do io
            write(io, _das_file_record(h))
            write(io, h.comments)
            write(io, zeros(Int32, 256))
        end
    catch e
        _io_failure(e) || rethrow()
        throw(
            SpiceError(
                :fileopenfail,
                "dasonw: cannot create $path: $(_error_text(e))"
            )
        )
    end
    return _open_register!(h, path, true, "dasonw"; check = false)
end

"""
    dasops() -> DASHandle

Open a scratch DAS file for writing, as `dasops_c`.

The data are in memory: no file exists at any time and [`dascls`](@ref) writes nothing.
The handle has the file name `""` and the file type `SCR`.

# Examples
```jldoctest
julia> h = dasops();

julia> dasadd(h, [1.0, 2.0, 3.0])

julia> dasadi(h, [7, 8])

julia> daslla(h)
(0, 3, 2)

julia> dasudd(h, 2, 2, [20.0])

julia> dasrdd(h, 1, 3)
3-element Vector{Float64}:
  1.0
 20.0
  3.0

julia> dascls(h)
```

# References

- [NAIF documentation of `dasops_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dasops_c.html)
"""
function dasops()
    h = DASHandle(
        "", "", true, true, rpad("DAS/SCR", 8), "", 0, 0, 0, 0, UInt8[], UInt8[], UInt8[],
        Float64[], Int32[], 0, (0, 0, 0), (0, 0, 0)
    )
    _das_layout!(h)
    return h
end

"""
    dascls(handle) -> Nothing

Close the DAS file of `handle`, as
`dascls_c`.

A handle open for writing writes the complete file in segregated form, in place. While
another handle has the file open for reading or a context has it loaded, the call writes
a new file beside it, with the same mode, and renames it over the file, so that the reader
keeps the data that it read. A scratch file ([`dasops`](@ref)) is not written. The call
does nothing on a closed handle.

Throws `SpiceError(:daswritefail)` if the file cannot be written; the handle then stays
open. Windows can refuse to replace a mapped file; the call then throws while another
handle has the file open for reading or a context has it loaded, and can be repeated
after that handle is closed or the kernel unloaded.

# References

- [NAIF documentation of `dascls_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dascls_c.html)
"""
function dascls(h::DASHandle)
    h.isopen || return nothing
    if h.writable && !isempty(h.path)       # a scratch file (`dasops`) has no path
        _das_layout!(h)
        _das_write_image(h)
    end
    h.isopen = false
    _open_unregister!(h)
    _das_release!(h)
    return nothing
end

"""
    _das_release!(h) -> h

Remove the memory maps of the address spaces of `h` and put empty arrays in their place.
No result of a call on `h` refers to these arrays, because the read calls copy.
"""
function _das_release!(h::DASHandle)
    _unmap!(h.chars)
    _unmap!(h.dps)
    _unmap!(h.ints)
    h.chars = UInt8[]
    h.dps = Float64[]
    h.ints = Int32[]
    return h
end

"""
    dasllc(handle) -> Nothing

Close the DAS file of `handle`, as `dasllc_c`.

The call is [`dascls`](@ref).

!!! warning "Difference from CSPICE"
    The file of a write handle is written in segregated form. `dasllc_c` does not
    segregate the file.

# References

- [NAIF documentation of `dasllc_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dasllc_c.html)
"""
dasllc(h::DASHandle) = dascls(h)

# --- File information ---

"""
    dashfn(handle) -> String

Return the name of the DAS file of `handle`, as
`dashfn_c`. A scratch file
([`dasops`](@ref)) has the name `""`.

# References

- [NAIF documentation of `dashfn_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dashfn_c.html)
"""
function dashfn(h::DASHandle)
    _das_check_open(h, "dashfn")
    return h.path
end

"""
    dasrfr(handle) -> (idword, ifname, nresvr, nresvc, ncomr, ncomc)

Return the contents of the file record, as
`dasrfr_c`: the ID word and the internal file
name (both without trailing blanks), the numbers of reserved records and of reserved
characters, and the numbers of comment records and of comment characters.

For a handle that is open for writing, the comment counts include the changes that are not
on disk yet.

# References

- [NAIF documentation of `dasrfr_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dasrfr_c.html)
"""
function dasrfr(h::DASHandle)
    _das_check_open(h, "dasrfr")
    return String(rstrip(h.idword)), h.ifname, h.nresvr, h.nresvc, h.ncomr, h.ncomc
end

"""
    daslla(handle) -> (lastc, lastd, lasti)

Return the last addresses in use of the character, the double and the integer address
space, as `daslla_c`. An address space without data gives 0.

# References

- [NAIF documentation of `daslla_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/daslla_c.html)
"""
function daslla(h::DASHandle)
    _das_check_open(h, "daslla")
    return length(h.chars), length(h.dps), length(h.ints)
end

"""
    dashfs(handle) -> (nresvr, nresvc, ncomr, ncomc, free, lastla, lastrc, lastwd)

Return the file summary, as `dashfs_c`.

- `nresvr`, `nresvc`: the numbers of reserved records and of reserved characters.
- `ncomr`, `ncomc`: the numbers of comment records and of comment characters.
- `free`: the first free record number.
- `lastla`, `lastrc`, `lastwd`: tuples of three values, for the character, the double
  and the integer data.
  - `lastla`: the last address in use.
  - `lastrc`: the number of the last directory record that describes the data type.
  - `lastwd`: the word of that record that describes the last run of records of the
    type.

For a handle that is open for writing, `free`, `lastrc` and `lastwd` describe the
segregated file that [`dascls`](@ref) will write.

# References

- [NAIF documentation of `dashfs_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dashfs_c.html)
"""
function dashfs(h::DASHandle)
    _das_check_open(h, "dashfs")
    h.writable && _das_layout!(h)
    return h.nresvr, h.nresvc, h.ncomr, h.ncomc, h.free, daslla(h), h.lastrc, h.lastwd
end

# --- Data: read, add, update ---

# Throw `SpiceError(:dasnosuchaddress)` unless `first:last` (not empty) lies in `1:n`.
@inline function _das_check_range(
        h::DASHandle, who::AbstractString, first::Integer,
        last::Integer, n::Int
    )
    (1 <= first && last <= n) || throw(
        SpiceError(
            :dasnosuchaddress,
            "$who: the address range $first:$last is not inside 1:$n in $(h.path)"
        )
    )
    return nothing
end

# The update routines of SPICELIB check both addresses before they look at the order,
# so an empty range outside the address space is an error there.
@inline function _das_check_update(
        h::DASHandle, who::AbstractString, first::Integer,
        last::Integer, n::Int
    )
    (1 <= first <= n && 1 <= last <= n) || throw(
        SpiceError(
            :invalidaddress,
            "$who: first was $first and last was $last; the valid range is 1:$n in $(h.path)"
        )
    )
    return nothing
end

"""
    dasrdd(handle, first, last) -> Vector{Float64}

Return the doubles at the DAS addresses `first:last`, as `dasrdd_c`. Addresses
start at 1. The result is empty if `first > last`.

Throws `SpiceError(:dasnosuchaddress)` if the range is not inside the address space.

See also [`dasrdi`](@ref), [`dasrdc`](@ref), [`daslla`](@ref).

# References

- [NAIF documentation of `dasrdd_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dasrdd_c.html)
"""
function dasrdd(h::DASHandle, first::Integer, last::Integer)
    _das_check_open(h, "dasrdd")
    first > last && return Float64[]
    _das_check_range(h, "dasrdd", first, last, length(h.dps))
    return h.dps[first:last]
end

"""
    dasrdi(handle, first, last) -> Vector{Int}

Return the integers at the DAS addresses `first:last`, as `dasrdi_c`. Addresses
start at 1. The result is empty if `first > last`.

Throws `SpiceError(:dasnosuchaddress)` if the range is not inside the address space.

# References

- [NAIF documentation of `dasrdi_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dasrdi_c.html)
"""
function dasrdi(h::DASHandle, first::Integer, last::Integer)
    _das_check_open(h, "dasrdi")
    first > last && return Int[]
    _das_check_range(h, "dasrdi", first, last, length(h.ints))
    return Int[h.ints[a] for a in first:last]
end

"""
    dasrdc(handle, first, last) -> String

Return the characters at the DAS addresses `first:last` as one string. `dasrdc_c` fills
substrings of an array of strings. Addresses start at 1. The result is empty if
`first > last`.

Throws `SpiceError(:dasnosuchaddress)` if the range is not inside the address space.

# References

- [NAIF documentation of `dasrdc_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dasrdc_c.html)
"""
function dasrdc(h::DASHandle, first::Integer, last::Integer)
    _das_check_open(h, "dasrdc")
    first > last && return ""
    _das_check_range(h, "dasrdc", first, last, length(h.chars))
    return String(h.chars[first:last])
end

"""
    dasadd(handle, data) -> Nothing

Append the doubles `data` to the double address space, as `dasadd_c`. The file
on disk changes when [`dascls`](@ref) runs.

See also [`dasadi`](@ref), [`dasadc`](@ref), [`dasudd`](@ref), and [`dasops`](@ref) for
an example.

# References

- [NAIF documentation of `dasadd_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dasadd_c.html)
"""
function dasadd(h::DASHandle, data::AbstractVector{<:Real})
    _das_check_write(h, "dasadd")
    h.ekchecked = false
    append!(h.dps, data)
    return nothing
end

function _das_check_int32(who::AbstractString, data)
    for v in data
        _fits_int32(v) || throw(
            SpiceError(
                :valueoutofrange,
                "$who: the value $v does not fit in the 32-bit integer of a DAS file"
            )
        )
    end
    return nothing
end

"""
    dasadi(handle, data) -> Nothing

Append the integers `data` to the integer address space, as `dasadi_c`. The file
on disk changes when [`dascls`](@ref) runs.

Throws `SpiceError(:valueoutofrange)` if a value does not fit in 32 bits.

# References

- [NAIF documentation of `dasadi_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dasadi_c.html)
"""
function dasadi(h::DASHandle, data::AbstractVector{<:Integer})
    _das_check_write(h, "dasadi")
    h.ekchecked = false
    _das_check_int32("dasadi", data)
    append!(h.ints, data)
    return nothing
end

"""
    dasadc(handle, data) -> Nothing

Append the code units of the string `data` to the character address space. `dasadc_c`
takes substrings of an array of strings. The file on disk changes when [`dascls`](@ref)
runs.

# References

- [NAIF documentation of `dasadc_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dasadc_c.html)
"""
function dasadc(h::DASHandle, data::AbstractString)
    _das_check_write(h, "dasadc")
    h.ekchecked = false
    append!(h.chars, codeunits(data))
    return nothing
end

"""
    dasudd(handle, first, last, data) -> Nothing

Replace the doubles at the DAS addresses `first:last` with the first `last - first + 1`
elements of `data`, as `dasudd_c`.

Throws `SpiceError(:invalidaddress)` unless `first` and `last` are both addresses of the
double address space, and `SpiceError(:badarg)` if `data` is too short. If they are
addresses and `first > last`, nothing changes.

# References

- [NAIF documentation of `dasudd_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dasudd_c.html)
"""
function dasudd(h::DASHandle, first::Integer, last::Integer, data::AbstractVector{<:Real})
    # an open handle first (`daslla` signals DASNOSUCHHANDLE), then the addresses, as
    # SPICELIB: an update of a file open for read with a bad address is `invalidaddress`
    _das_check_open(h, "dasudd")
    _das_check_update(h, "dasudd", first, last, length(h.dps))
    _das_check_write(h, "dasudd")
    h.ekchecked = false
    first > last && return nothing
    length(data) >= last - first + 1 || throw(SpiceError(:badarg, "dasudd: data is too short"))
    copyto!(h.dps, first, data, firstindex(data), last - first + 1)
    return nothing
end

"""
    dasudi(handle, first, last, data) -> Nothing

Replace the integers at the DAS addresses `first:last` with the first `last - first + 1`
elements of `data`, as `dasudi_c`.

Throws `SpiceError(:invalidaddress)` unless `first` and `last` are both addresses of the
integer address space, `SpiceError(:badarg)` if `data` is too short, and
`SpiceError(:valueoutofrange)` if a value does not fit in 32 bits. If they are addresses
and `first > last`, nothing changes.

# References

- [NAIF documentation of `dasudi_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dasudi_c.html)
"""
function dasudi(h::DASHandle, first::Integer, last::Integer, data::AbstractVector{<:Integer})
    # an open handle first (`daslla` signals DASNOSUCHHANDLE), then the addresses, as
    # SPICELIB: an update of a file open for read with a bad address is `invalidaddress`
    _das_check_open(h, "dasudi")
    _das_check_update(h, "dasudi", first, last, length(h.ints))
    _das_check_write(h, "dasudi")
    h.ekchecked = false
    first > last && return nothing
    length(data) >= last - first + 1 || throw(SpiceError(:badarg, "dasudi: data is too short"))
    _das_check_int32("dasudi", view(data, firstindex(data):(firstindex(data) + (last - first))))
    copyto!(h.ints, first, data, firstindex(data), last - first + 1)
    return nothing
end

"""
    dasudc(handle, first, last, data) -> Nothing

Replace the characters at the DAS addresses `first:last` with the first
`last - first + 1` code units of the string `data`, as
`dasudc_c`. `dasudc_c` takes
substrings of an array of strings.

Throws `SpiceError(:invalidaddress)` unless `first` and `last` are both addresses of the
character address space, and `SpiceError(:badarg)` if `data` is too short. If they are
addresses and `first > last`, nothing changes.

See also [`dasadc`](@ref), [`dasrdc`](@ref).

# References

- [NAIF documentation of `dasudc_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dasudc_c.html)
"""
function dasudc(h::DASHandle, first::Integer, last::Integer, data::AbstractString)
    # an open handle first (`daslla` signals DASNOSUCHHANDLE), then the addresses, as
    # SPICELIB: an update of a file open for read with a bad address is `invalidaddress`
    _das_check_open(h, "dasudc")
    _das_check_update(h, "dasudc", first, last, length(h.chars))
    _das_check_write(h, "dasudc")
    h.ekchecked = false
    first > last && return nothing
    units = codeunits(data)
    length(units) >= last - first + 1 || throw(SpiceError(:badarg, "dasudc: data is too short"))
    copyto!(h.chars, first, units, 1, last - first + 1)
    return nothing
end

# --- Comment area ---

"""
    dasac(handle, lines) -> Nothing

Append the comment lines `lines` to the comment area of the DAS file, as
`dasac_c`.

Trailing blanks of a line are not stored. Comment records are added if the area does not
have room. The file on disk changes when [`dascls`](@ref) runs.

Throws `SpiceError(:invalidargument)` if `lines` is empty, and `:illegalcharacter` if a
line has a character outside the printable ASCII codes 32 to 126.

See also [`dasec`](@ref), [`dasdc`](@ref).

# References

- [NAIF documentation of `dasac_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dasac_c.html)
"""
function dasac(h::DASHandle, lines::AbstractVector{<:AbstractString})
    _das_check_write(h, "dasac")
    n = length(lines)
    n <= 0 && throw(
        SpiceError(
            :invalidargument, "dasac: the number of comment lines " *
                "to be added to the binary DAS file $(h.path) was not positive: $n"
        )
    )
    texts = Vector{Vector{UInt8}}(undef, n)
    nchars = 0
    for (i, line) in enumerate(lines)
        text = Vector{UInt8}(codeunits(rstrip(line, ' ')))
        for (j, c) in enumerate(text)
            (0x20 <= c <= 0x7e) || throw(
                SpiceError(
                    :illegalcharacter, "dasac: a " *
                        "nonprinting character was encountered in the comment buffer. Value: " *
                        "$(Int(c)), line: $i, position: $j"
                )
            )
        end
        texts[i] = text
        nchars += length(text) + 1
    end
    space = h.ncomr * _DAS_RECLEN - h.ncomc
    if nchars > space
        newrec = (nchars - space - 1) ÷ _DAS_RECLEN + 1
        append!(h.comments, zeros(UInt8, newrec * _DAS_RECLEN))
        h.ncomr += newrec
    end
    pos = h.ncomc                        # characters of the area that are in use
    # A record that the text enters at its first character is blank before the text
    # goes in, as the record buffer of `dasac` is.
    blank_from(p) = fill!(view(h.comments, (p + 1):(p + _DAS_RECLEN)), UInt8(' '))
    pos == 0 && h.ncomr > 0 && blank_from(0)
    for text in texts                    # invariant: `pos` characters are in the area
        for c in text
            pos % _DAS_RECLEN == 0 && pos > 0 && blank_from(pos)
            h.comments[pos + 1] = c
            pos += 1
        end
        pos % _DAS_RECLEN == 0 && pos > 0 && blank_from(pos)
        h.comments[pos + 1] = 0x00
        pos += 1
    end
    h.ncomc = pos
    return nothing
end

"""
    dasec(handle) -> Vector{String}

Return all lines of the comment area of the DAS file, in order.

One call returns the whole comment area, where
`dasec_c` returns one buffer of lines on
each call. The result is empty if the file has no comments.

Throws `SpiceError(:baddascommentarea)` if the comment area is damaged.

# References

- [NAIF documentation of `dasec_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dasec_c.html)
"""
function dasec(h::DASHandle)
    _das_check_open(h, "dasec")
    lines = String[]
    h.ncomc == 0 && return lines
    h.comments[h.ncomc] == 0x00 || throw(
        SpiceError(
            :baddascommentarea,
            "dasec: the last comment line of $(h.path) is not terminated; the count of " *
                "comment characters is $(h.ncomc)"
        )
    )
    start = 1
    for k in 1:h.ncomc                   # invariant: lines hold the text before `start`
        h.comments[k] == 0x00 || continue
        push!(lines, String(h.comments[start:(k - 1)]))
        start = k + 1
    end
    return lines
end

"""
    dasdc(handle) -> Nothing

Delete the comment area of the DAS file, as
`dasdc_c`: the file then has no comment
record and no comment character. The file on disk changes when [`dascls`](@ref) runs.

# References

- [NAIF documentation of `dasdc_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dasdc_c.html)
"""
function dasdc(h::DASHandle)
    _das_check_write(h, "dasdc")
    h.comments = UInt8[]
    h.ncomr = 0
    h.ncomc = 0
    return nothing
end
