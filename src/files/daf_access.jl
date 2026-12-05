# Low-level access to DAF files: open for read, array search, summaries, names, data, the
# comment area and `getfat`. The `DAFHandle` belongs to the caller and is not safe for
# concurrent use. `furnsh` a written file only after it is closed; a loaded map does not see
# segments added later.

const _DAF_CRECLEN = 1000                 # characters of a comment record or name record
const _DAF_NATIVE_LITTLE = ENDIAN_BOM == 0x04030201
const _DAF_NATIVE_BFF = _DAF_NATIVE_LITTLE ? "LTL-IEEE" : "BIG-IEEE"
const _DAF_EOC = 0x04                     # end of the comment area
const _DAF_EOL = 0x00                     # end of a comment line

# The table of open files (`_OPEN_FILES`, in `daf.jl`) is shared by `DAFHandle` and
# `DASHandle`. As in the file table of CSPICE (`zzddhopn`), a file that a handle has
# open, for read or for write, cannot be opened for write again; unlike CSPICE, a file
# that is open for write can be opened for read.

# `isopen` of a handle of `_OPEN_FILES`, a `DAFHandle` or a `DASHandle`, both of which
# have the field `isopen`; the type is not known, so the call `isopen(h)` would be dynamic.
_handle_isopen(@nospecialize(h)) = getfield(h, :isopen)::Bool

"""
    _open_register!(h, path, writable, who; check=writable, settled=false) -> h

Enter the open handle `h` of the existing file `path` in the table of open files. With
`check`, throw `SpiceError(:fileopenconflict)` if another open handle has the same file
(the same device and inode, under any path); `h` is then not entered. With `settled`,
first wait while a writer moves the bytes of the file of `h.io` in place
(`_rewrite_claim!`), so that `h` reads the file only before or after such a move.
"""
function _open_register!(
        h, path::AbstractString, writable::Bool, who::AbstractString;
        check::Bool = writable, settled::Bool = false
    )
    @assert isopen(h)
    dev, ino = settled ? _file_id(h.io) : _file_id(path)
    lock(_OPEN_FILES_LOCK) do
        while settled && (dev, ino) in _REWRITING      # invariant: the lock is held
            wait(_REWRITE_DONE)
        end
        if check
            for (ref, odev, oino, ow) in _OPEN_FILES
                # invariant: no handle before `ref` has the file open
                other = ref.value
                (
                    other !== nothing && other !== h && odev == dev && oino == ino &&
                        _handle_isopen(other)
                ) &&
                    throw(
                    SpiceError(
                        :fileopenconflict, "$who: the file $path is open " *
                            "for $(ow ? "write" : "read") through another handle; close it first"
                    )
                )
            end
        end
        filter!(r -> r[1].value !== nothing && r[1].value !== h, _OPEN_FILES)
        push!(_OPEN_FILES, (WeakRef(h), dev, ino, writable))
    end
    return h
end

# A place in the table of open files, held for a handle while it is built (`dasopw`).
mutable struct _OpenClaim
    isopen::Bool
end
Base.isopen(c::_OpenClaim) = c.isopen

function _open_unregister!(h)
    lock(_OPEN_FILES_LOCK) do
        filter!(r -> r[1].value !== nothing && r[1].value !== h, _OPEN_FILES)
    end
    return nothing
end

"""
    _rewrite_claim!(id, h; handles, force=false) -> Bool

Enter the file `id` (device and inode) in `_REWRITING` and return `true` if no memory map
of it exists and, with `handles`, no open handle other than `h` has it; else return
`false` and change nothing. With `force`, enter the file without the checks. Until
`_rewrite_release!(id)`, `_mmap` of the file waits.
"""
function _rewrite_claim!(id::Tuple{UInt64, UInt64}, h; handles::Bool, force::Bool = false)
    return lock(_OPEN_FILES_LOCK) do
        @assert !(id in _REWRITING)
        if !force
            c = get(_MAPPED_FILES, id, nothing)
            (c !== nothing && c[] > 0) && return false
            if handles
                for (ref, odev, oino, _) in _OPEN_FILES
                    # invariant: no handle before `ref`, other than `h`, has the file open
                    other = ref.value
                    (
                        other !== nothing && other !== h && (odev, oino) == id &&
                            _handle_isopen(other)
                    ) && return false
                end
            end
        end
        push!(_REWRITING, id)
        return true
    end
end

"Remove the file `id` from `_REWRITING` and wake the calls of `_mmap` that wait for it."
function _rewrite_release!(id::Tuple{UInt64, UInt64})
    lock(_OPEN_FILES_LOCK) do
        delete!(_REWRITING, id)
        notify(_REWRITE_DONE)
    end
    return nothing
end

"""
    DAFHandle

An open DAF file. It replaces the integer handle of CSPICE.

[`dafopr`](@ref), [`dafopw`](@ref), [`dafonw`](@ref), [`spkopn`](@ref), [`spkopa`](@ref),
[`ckopn`](@ref) and [`pckopn`](@ref) return a handle of a file. [`dafops`](@ref),
[`spkops`](@ref), [`ckops`](@ref) and [`pckops`](@ref) return a handle that keeps the
bytes in memory, with no file; [`furnsh`](@ref) loads it. Close it with [`dafcls`](@ref),
[`spkcls`](@ref), [`ckcls`](@ref), [`pckcls`](@ref) or `close`; `isopen(handle)` tells
whether it is open.

The handle holds the state of the array search (`dafbfs`, `daffna`, `dafbbs`, `daffpa`)
and of the array that is being added (`dafbna`, `dafada`, `dafena`), which CSPICE keeps in
global tables. One handle is not safe for concurrent use: tasks that share a handle must
hold a lock around every call. A file that a handle has open cannot be opened for write by
another handle (`SpiceError(:fileopenconflict)`).

A call on a closed handle throws `SpiceError(:dafnosuchhandle)`, except the close calls,
which do nothing. A write call on a handle open for reading throws
`SpiceError(:dafinvalidaccess)`; [`dafws`](@ref) throws `SpiceError(:dafillegwrite)`, as
`dafws` of SPICELIB. A write call puts its bytes on disk before it returns,
except [`spk14b`](@ref) and [`spk14a`](@ref), whose data [`spk14e`](@ref) writes; a write
call that throws for an invalid input does not change the file.
"""
mutable struct DAFHandle
    const path::String               # the path as given to the open call
    const file::String               # absolute path, links resolved; "" in memory
    io::Union{IOStream, IOBuffer}    # an `IOBuffer` in memory (`dafops`); see `_daf_moving`
    const writable::Bool
    const swap::Bool                 # the file has the other byte order (read only)
    const nd::Int
    const ni::Int
    isopen::Bool
    # --- array search --------------------------------------------------------------
    searching::Bool                  # `dafbfs` or `dafbbs` was called
    sthis::Int                       # record number of the buffered summary record, or 0
    snext::Int
    sprev::Int
    snsum::Int                       # summaries in the buffered record
    scurr::Int                       # index of the current array in the buffered record
    const sbuf::Vector{Float64}      # the buffered summary record, native byte order
    # --- array that is being added ---------------------------------------------------
    adding::Bool
    abegin::Int                      # first address of the new array
    afree::Int                       # next free address while the array grows
    asum::Vector{Float64}
    aname::Vector{UInt8}
end

function Base.show(io::IO, h::DAFHandle)
    return print(
        io, "DAFHandle(", repr(h.path), ", ", h.writable ? "write" : "read",
        h.isopen ? "" : ", closed", ")"
    )
end
Base.isopen(h::DAFHandle) = h.isopen
Base.close(h::DAFHandle) = dafcls(h)

# A handle of `dafops` keeps its bytes in memory and has no file.
_daf_inmemory(h::DAFHandle) = h.io isa IOBuffer

"The number of bytes of the file of `h`, or of the buffer of an in-memory handle."
function _daf_size(h::DAFHandle)
    h.io isa IOStream && return Int(filesize(h.io))
    p = position(h.io)
    n = position(seekend(h.io))
    seek(h.io, p)
    return Int(n)
end

"A copy of the bytes of the in-memory handle `h`, as a file would hold them."
function _daf_bytes(h::DAFHandle)
    @assert _daf_inmemory(h)
    seekstart(h.io)
    return read(h.io)
end

_daf_sumsize(nd::Integer, ni::Integer) = Int(nd) + (Int(ni) + 1) ÷ 2

@inline function _daf_check_open(h::DAFHandle, who::AbstractString)
    h.isopen || throw(SpiceError(:dafnosuchhandle, "$who: the DAF $(h.path) is closed"))
    return nothing
end

@inline function _daf_check_write(h::DAFHandle, who::AbstractString)
    _daf_check_open(h, who)
    h.writable || throw(
        SpiceError(
            :dafinvalidaccess,
            "$who: the DAF $(h.path) is not open for write"
        )
    )
    return nothing
end

# --- Record input ---

"""
    _daf_read_at!(h, buf, offset) -> Int

Read up to `length(buf)` bytes of the file of `h` from the 0-based byte `offset` into
`buf` and return the number of bytes read.
"""
function _daf_read_at!(h::DAFHandle, buf::Vector{UInt8}, offset::Integer)
    offset >= _daf_size(h) && return 0
    seek(h.io, offset)
    return readbytes!(h.io, buf)
end

# A record number past the end of the file would overflow its byte offset.
_daf_rec_in_file(h::DAFHandle, recno::Integer) = 1 <= recno <= cld(_daf_size(h), _DAF_RECLEN)

"The 1024 bytes of record `recno` (zero-filled past the end of file) and the count of bytes read."
function _daf_raw_record(h::DAFHandle, recno::Integer)
    raw = zeros(UInt8, _DAF_RECLEN)
    _daf_rec_in_file(h, recno) || return raw, 0
    n = _daf_read_at!(h, raw, (Int(recno) - 1) * _DAF_RECLEN)
    return raw, n
end

"""
    _daf_drec(h, recno) -> (rec::Vector{Float64}, found::Bool)

Record `recno` as 128 doubles in native byte order (every double is converted if the
file has the other byte order; use `_daf_sumrec` for a summary record). `found` is
false, and `rec` is zero, if the record is not wholly in the file.
"""
function _daf_drec(h::DAFHandle, recno::Integer)
    raw, n = _daf_raw_record(h, recno)
    n == _DAF_RECLEN || return zeros(Float64, _DAF_RECWORDS), false
    rec = collect(reinterpret(Float64, raw))
    if h.swap
        map!(bswap, rec, rec)
    end
    return rec, true
end

"""
    _daf_sumrec(h, recno) -> (rec::Vector{Float64}, found::Bool)

Summary record `recno` in native byte order: the three control doubles and the `nd`
doubles of every summary are converted as doubles and the packed integers as 32-bit
integers, so that `dafus` unpacks the result on this machine.
"""
function _daf_sumrec(h::DAFHandle, recno::Integer)
    raw, n = _daf_raw_record(h, recno)
    n == _DAF_RECLEN || return zeros(Float64, _DAF_RECWORDS), false
    if h.swap
        ss = _daf_sumsize(h.nd, h.ni)
        for w in 0:(_DAF_RECWORDS - 1)       # invariant: words before w are converted
            base = 8w
            k = w < 3 ? 0 : (w - 3) % ss         # position of the word inside its summary
            if w < 3 || k < h.nd
                reverse!(raw, base + 1, base + 8)
            else
                reverse!(raw, base + 1, base + 4)
                reverse!(raw, base + 5, base + 8)
            end
        end
    end
    return collect(reinterpret(Float64, raw)), true
end

"The first 1000 bytes of character record `recno` (blank-filled past the end of file) and whether all were read."
function _daf_crec(h::DAFHandle, recno::Integer)
    rec = fill(UInt8(' '), _DAF_CRECLEN)
    _daf_rec_in_file(h, recno) || return rec, false
    n = _daf_read_at!(h, rec, (Int(recno) - 1) * _DAF_RECLEN)
    return rec, n == _DAF_CRECLEN
end

# The record and word (both 1-based) of a DAF address, as `dafarw`, and the inverse
# `dafrwa` for word 1.
_daf_arw(addr::Integer) = ((Int(addr) - 1) ÷ _DAF_RECWORDS + 1, (Int(addr) - 1) % _DAF_RECWORDS + 1)

_daf_rwa(recno::Integer) = (Int(recno) - 1) * _DAF_RECWORDS + 1

# --- File record and file architecture ---

# The 32-bit integer at 0-based byte offset `off` of the bytes `raw` of a DAF or DAS file,
# whose byte order is the other one if `swap`.
_daf_frint(raw::Vector{UInt8}, off::Int, swap::Bool) =
    Int(_daf_i32(raw, off, swap ? !_DAF_NATIVE_LITTLE : _DAF_NATIVE_LITTLE))

"""
    idw2at(idword) -> (arch, kind)

Return the architecture and type of a kernel from its ID word (the first eight
characters of the file), as
`idw2at` of SPICELIB: `("DAF", "SPK")` for `DAF/SPK`, `("DAF", "?")` for the
old `NAIF/DAF`, `("KPL", "LSK")` for `KPL/LSK`, and `("?", "?")` if the word is not
recognized.

# References

- [NAIF documentation of `idw2at`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/FORTRAN/spicelib/idw2at.html)
"""
function idw2at(idword::AbstractString)
    word = String(idword)
    slash = findfirst('/', word)
    (_isblank(word) || slash === nothing) && return "?", "?"
    part1 = String(rstrip(word[1:prevind(word, slash)]))
    rest = word[nextind(word, slash):end]
    part2 = String(rstrip(rest[1:min(lastindex(rest), 8)]))
    kind = _isblank(part2) ? "?" : part2
    if part1 in ("DAF", "DAS", "TXT", "KPL")
        return part1, kind
    elseif part1 == "ASC"
        return "TXT", kind
    elseif part1 == "NAIF"
        (part2 == "DAF" || part2 == "NIP") && return "DAF", "?"
        part2 == "DAS" && return "DAS", "PRE"
    end
    return "?", "?"
end

"""
    _daf_check_arch(raw, path, who, want) -> Nothing

The checks of the file record `raw` of `path` that `dafopr` and `dasopr` make before the
byte order: the architecture is `want` (`"DAF"` or `"DAS"`; the other gives
`SpiceError(:filarchmismatch)`, anything else `:unknownfilarc`), and an FTP validation
string that is present is intact (`:ftpxfererror`).
"""
function _daf_check_arch(
        raw::AbstractVector{UInt8}, path::AbstractString, who::AbstractString, want::String
    )
    other = want == "DAF" ? "DAS" : "DAF"
    arch, _ = idw2at(String(raw[1:8]))
    arch == other && throw(
        SpiceError(:filarchmismatch, "$who: the file $path is a $other file, not a $want file")
    )
    arch == want || throw(
        SpiceError(
            :unknownfilarc,
            "$who: the file $path is neither a DAF nor a DAS file"
        )
    )
    if raw[700:705] == _DAF_FTPSTR[1:6] && raw[700:727] != _DAF_FTPSTR
        throw(
            SpiceError(
                :ftpxfererror, "$who: the FTP validation string of $path is " *
                    "damaged; the file was most likely moved in text mode"
            )
        )
    end
    return nothing
end

"""
    _daf_probe(path, who) -> (nd, ni, swap)

Check that `path` is an existing DAF file that this machine can read, and return its
summary format and whether its byte order is the other one. Throws `SpiceError` with
kind `:emptystring`, `:blankfilename`, `:filenotfound`, `:filereadfailed`,
`:unknownfilarc`, `:filarchmismatch`, `:ftpxfererror`, `:unknownbff`, `:unsupportedbff` or
`:dafinvalidparams`.
"""
function _daf_probe(path::AbstractString, who::AbstractString)
    _chk_filename(who, path)
    _isfile(path) || throw(SpiceError(:filenotfound, "$who: the file $path does not exist"))
    raw, little = _open_read(path, who) do io
        rec = read(io, _DAF_RECLEN)
        length(rec) == _DAF_RECLEN || throw(
            SpiceError(
                :filereadfailed,
                "$who: $path is too short ($(length(rec)) bytes) to hold a DAF file record"
            )
        )
        _daf_check_arch(rec, path, who, "DAF")
        rec, _daf_little(io, rec, path, who)
    end
    swap = little != _DAF_NATIVE_LITTLE
    nd = Int(_daf_i32(raw, 8, little))
    ni = Int(_daf_i32(raw, 12, little))
    (0 <= nd <= 124 && 2 <= ni <= 250 && _daf_sumsize(nd, ni) <= 125) || throw(
        SpiceError(
            :dafinvalidparams, "$who: ND = $nd, NI = $ni of $path are not a DAF summary format"
        )
    )
    return nd, ni, swap
end

function _daf_handle(
        path::AbstractString, io::Union{IOStream, IOBuffer}, writable::Bool, swap::Bool,
        nd::Int, ni::Int
    )
    file = io isa IOBuffer ? "" : realpath(path)
    return DAFHandle(
        String(path), file, io, writable, swap, nd, ni, true,
        false, 0, 0, 0, 0, 0, zeros(Float64, _DAF_RECWORDS),
        false, 0, 0, Float64[], UInt8[]
    )
end

"""
    dafopr(path) -> DAFHandle

Open the DAF file `path` for reading and return its handle, as
`dafopr_c`.

The file can have either byte order. No array search is begun. Close the handle with
[`dafcls`](@ref).

!!! warning "Difference from CSPICE"
    A file that is open for write can be opened for read. CSPICE refuses it
    (`RWCONFLICT`).

Throws `SpiceError`:
- `:emptystring` if `path` is empty, `:blankfilename` if it holds only blanks;
- `:filenotfound` if the file does not exist;
- `:filereadfailed` if the file is shorter than one record (1024 bytes);
- `:filarchmismatch` if the file is a DAS file, `:unknownfilarc` if it is neither
  a DAF nor a DAS file (a text kernel, for example);
- `:ftpxfererror` if the file was damaged by a transfer in text mode;
- `:unknownbff` if the binary file format (the number format that the file record
  names) is not known, `:unsupportedbff` if it is `VAX-GFLT` or `VAX-DFLT`;
- `:dafinvalidparams` if the summary format in the file record is not valid;
- `:fileopenfailed` if the process may not read the file.

# Examples
Write an SPK file with one segment, then search it as a DAF:
```jldoctest
julia> path = joinpath(mktempdir(), "example.bsp");

julia> h = spkopn(path, "example SPK");

julia> cdata = [[1.0, 0.5, 2.0, 0.0, 3.0, 0.0]];

julia> spkw02(h, 499, 4, "J2000", 0.0, 100.0, "mars", 100.0, cdata, 0.0)

julia> spkcls(h)

julia> h = dafopr(path);

julia> dafbfs(h)

julia> daffna(h)
true

julia> dc, ic = dafus(dafgs(h), 2, 6)   # see dafgs for the meaning of the components
([0.0, 100.0], [499, 4, 1, 2, 385, 396])

julia> dafgn(h)
"mars"

julia> dafgda(h, ic[5], ic[5] + 1)      # midpoint and radius of the first record, s
2-element Vector{Float64}:
 50.0
 50.0

julia> daffna(h)
false

julia> dafcls(h)
```

See also [`dafopw`](@ref), [`dafbfs`](@ref), [`dafgda`](@ref), [`dafec`](@ref),
[`getfat`](@ref).

# References

- [NAIF documentation of `dafopr_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dafopr_c.html)
"""
function dafopr(path::AbstractString)
    nd, ni, swap = _daf_probe(path, "dafopr")
    io = _open_read(path, "dafopr")
    return _open_register!(_daf_handle(path, io, false, swap, nd, ni), path, false, "dafopr"; settled = true)
end

"""
    dafcls(handle) -> Nothing

Close the DAF file of `handle`, as
`dafcls_c`.

The close writes no data (see [`DAFHandle`](@ref)): an array that `dafbna` began and
`dafena` did not end has no summary in the file, so a search does not find it. The call
does nothing on a closed handle. For a handle in memory (from [`dafops`](@ref)) the close
discards the bytes.

# References

- [NAIF documentation of `dafcls_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dafcls_c.html)
"""
function dafcls(h::DAFHandle)
    h.isopen || return nothing
    h.isopen = false
    h.searching = false
    h.adding = false
    if _daf_inmemory(h)
        truncate(h.io, 0)                # the bytes of a handle in memory are discarded
    else
        _open_unregister!(h)
    end
    close(h.io)
    return nothing
end

"""
    dafhsf(handle) -> (nd, ni)

Return the summary format of the DAF file, as `dafhsf_c`: the number of double
precision components `nd` and of integer components `ni` of an array summary.

# References

- [NAIF documentation of `dafhsf_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dafhsf_c.html)
"""
function dafhsf(h::DAFHandle)
    _daf_check_open(h, "dafhsf")
    return h.nd, h.ni
end

"Raw file record of `h` and its fields `(fward, bward, free)`; throws `SpiceError(:daffrnotfound)`."
function _daf_filerecord(h::DAFHandle, who::AbstractString)
    raw, n = _daf_raw_record(h, 1)
    n == _DAF_RECLEN || throw(
        SpiceError(
            :daffrnotfound,
            "$who: the file record of $(h.path) cannot be read"
        )
    )
    return raw, _daf_frint(raw, 76, h.swap), _daf_frint(raw, 80, h.swap), _daf_frint(raw, 84, h.swap)
end

"""
    dafrfr(handle) -> (nd, ni, ifname, fward, bward, free)

Return the contents of the file record, as
`dafrfr_c`: the summary format `nd`, `ni`, the
internal file name without trailing blanks, the record numbers of the first and of the
last summary record, and the first free address, at which the next array begins.

Throws `SpiceError(:daffrnotfound)` if the file record cannot be read.

# References

- [NAIF documentation of `dafrfr_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dafrfr_c.html)
"""
function dafrfr(h::DAFHandle)
    _daf_check_open(h, "dafrfr")
    raw, fward, bward, free = _daf_filerecord(h, "dafrfr")
    ifname = String(rstrip(String(raw[17:76]), [' ', '\0']))
    return h.nd, h.ni, ifname, fward, bward, free
end

"""
    getfat(path) -> (arch, kind)

Return the file architecture and the kernel type of the file `path`, as
`getfat_c`.

Results are, for example, `("DAF", "SPK")`, `("DAF", "CK")`, `("DAF", "PCK")`,
`("DAS", "DSK")` and `("KPL", "LSK")`. The result is `("?", "?")` for a file that is not
recognized. A text kernel is recognized only when its first line starts with
`KPL/<type>`, such as `KPL/LSK`, which names its type.

An *old DAF file* is a DAF file whose ID word, the first eight characters, is
`NAIF/DAF`: it does not name the type. For such a file, the type is read from the file
as CSPICE reads it: an SPK or a CK from the sizes of its summaries and its first
segment, else `"?"`.

Throws `SpiceError`:
- `:emptystring` if `path` is empty, `:blankfilename` if it holds only blanks;
- `:filenotfound` if the file does not exist;
- `:fileopenfailed` if the process may not read the file;
- `:filereadfailed` if the file has fewer than 12 bytes and no complete line;
- for an old DAF file, the errors of [`dafopr`](@ref), and `:dafnegaddr` if an address
  of the first summary is not positive.

# References

- [NAIF documentation of `getfat_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/getfat_c.html)
"""
function getfat(path::AbstractString)
    _chk_filename("getfat", path)
    _isfile(path) || throw(SpiceError(:filenotfound, "getfat: the kernel file $path does not exist"))
    head = _open_read(io -> read(io, 12), path, "getfat")
    # A file of fewer than 12 bytes that has no complete line cannot be read by CSPICE.
    (length(head) < 12 && !(UInt8('\n') in head)) && throw(
        SpiceError(
            :filereadfailed,
            "getfat: attempt to read the first 12 bytes of the file $path failed"
        )
    )
    # Of a short file, CSPICE reads the first line only.
    if length(head) < 12
        nl = findfirst(==(UInt8('\n')), head)
        nl === nothing || (head = head[1:(nl - 1)])
    end
    for i in eachindex(head)
        (head[i] < 0x20 || head[i] > 0x7e) && (head[i] = UInt8(' '))
    end
    words = split(_ucase(String(head)))
    isempty(words) && return "?", "?"
    idword = String(words[1])
    idword == "DAFETF" && return "XFR", "DAF"
    idword == "DASETF" && return "XFR", "DAS"
    startswith(idword, "'NAIF/DAF'") && return "DEC", "DAF"
    idword == "NAIF/DAS" && return "DAS", "PRE"
    arch, kind = idw2at(idword[1:min(lastindex(idword), 8)])
    if arch == "DAF" && kind == "?"
        h = dafopr(path)
        try
            kind = _daf_ckspk(h)
        finally
            dafcls(h)
        end
    end
    return arch, kind
end

"Return `\"SPK\"`, `\"CK\"` or `\"?\"` for an old DAF without a type in its ID word, as `zzckspk`."
function _daf_ckspk(h::DAFHandle)
    (h.nd == 2 && h.ni == 6) || return "?"
    dafbfs(h)
    daffna(h) || return "?"
    _, ic = dafus(dafgs(h), 2, 6)
    # dafgda of CSPICE reads a record that the file does not hold in full as zeros.
    nwords = _daf_size(h) ÷ 8
    word(a) = (_daf_check_range("dafgda", a, a); _daf_record_held(a, nwords) ? dafgda(h, a, a)[1] : 0.0)
    return String(_daf_ckspk(word, ic))
end

# --- Summaries ---

"""
    dafps(dc, ic) -> Vector{Float64}

Pack the double precision components `dc` and the integer components `ic` of an array
summary into `length(dc) + (length(ic) + 1) ÷ 2` doubles, as
`dafps_c`.

The integers are stored as 32-bit values, two in the space of one double, in native byte
order. [`dafus`](@ref) is the inverse.

Throws `SpiceError(:dafinvalidparams)` if an integer does not fit in 32 bits.

# Examples
```jldoctest
julia> packed = dafps([0.0, 100.0], [499, 4, 1, 2, 385, 396]);

julia> length(packed)
5

julia> dafus(packed, 2, 6)
([0.0, 100.0], [499, 4, 1, 2, 385, 396])
```

# References

- [NAIF documentation of `dafps_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dafps_c.html)
"""
function dafps(dc::AbstractVector{<:Real}, ic::AbstractVector{<:Integer})
    nd = length(dc)
    ni = length(ic)
    all(_fits_int32, ic) || throw(
        SpiceError(
            :dafinvalidparams,
            "dafps: an integer component does not fit in 32 bits: [$(join(ic, ", "))]"
        )
    )
    sum = zeros(Float64, _daf_sumsize(nd, ni))
    for (j, x) in enumerate(dc)
        sum[j] = Float64(x)
    end
    ints = reinterpret(Int32, sum)
    for (j, x) in enumerate(ic)          # invariant: integers 1 .. j-1 are packed
        ints[2nd + j] = Int32(x)
    end
    return sum
end

"""
    dafus(sum, nd, ni) -> (dc::Vector{Float64}, ic::Vector{Int})

Unpack the array summary `sum` into its `nd` double precision components and its `ni`
integer components, as
`dafus_c`.

Throws `SpiceError(:dafinvalidparams)` unless `0 <= nd <= 125` and `0 <= ni <= 250`
(the limits of a DAF summary) and `sum` has at least `nd + (ni + 1) ÷ 2` doubles.

See also [`dafps`](@ref), [`dafgs`](@ref).

# References

- [NAIF documentation of `dafus_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dafus_c.html)
"""
function dafus(sum::AbstractVector{<:Real}, nd::Integer, ni::Integer)
    (0 <= nd <= 125 && 0 <= ni <= 250 && length(sum) >= _daf_sumsize(nd, ni)) || throw(
        SpiceError(
            :dafinvalidparams, "dafus: a summary of $(length(sum)) doubles does not hold " *
                "ND = $nd, NI = $ni"
        )
    )
    s = _vec_of(Float64, sum)
    dc = s[1:nd]
    ints = reinterpret(Int32, s)
    ic = Int[ints[2nd + j] for j in 1:ni]
    return dc, ic
end

# --- Array search ---

"Whether the control word `x` of a DAF is a whole number in `lo:hi`."
_daf_word_ok(x::Float64, lo::Integer, hi::Integer) = isfinite(x) && x == trunc(x) && lo <= x <= hi

"""
    _daf_chain(h, fward, bward, lastrec, who) -> Vector{Int}

The summary records of `h` from `fward`, in the order of the chain. Throws
`SpiceError(:baddaf)` unless every record is in `2:lastrec-1` after the one before it,
its backward link is the record before it, and the last one is `bward`.
"""
function _daf_chain(h::DAFHandle, fward::Integer, bward::Integer, lastrec::Integer, who::AbstractString)
    recs = Int[]
    bad(msg) = throw(SpiceError(:baddaf, "$who: $msg in $(h.path)"))
    prev, rec = 0, Int(fward)
    while rec != 0          # invariant: `recs` are increasing records with valid links
        (prev < rec && 2 <= rec < lastrec) || bad("the summary record $rec is out of order")
        drec, found = _daf_drec(h, rec)
        found || bad("the summary record $rec is missing")
        (drec[2] == prev && _daf_word_ok(drec[1], 0, lastrec)) ||
            bad("the summary record $rec has the links $(drec[1]) and $(drec[2])")
        push!(recs, rec)
        prev, rec = rec, Int(drec[1])
    end
    (!isempty(recs) && recs[end] == bward) || bad("the last summary record is not $bward")
    return recs
end

"Load summary record `recno` into the search buffer of `h`; throws `SpiceError(:recordnotfound)`."
function _daf_load_sumrec!(h::DAFHandle, recno::Int, who::AbstractString)
    rec, found = _daf_sumrec(h, recno)
    found || throw(
        SpiceError(
            :recordnotfound,
            "$who: summary record $recno is not in the file $(h.path)"
        )
    )
    copyto!(h.sbuf, rec)
    maxsum = 125 ÷ _daf_sumsize(h.nd, h.ni)
    nrec = _daf_size(h) ÷ _DAF_RECLEN
    (_daf_word_ok(rec[1], 0, nrec) && _daf_word_ok(rec[2], 0, nrec) && _daf_word_ok(rec[3], 0, maxsum)) || throw(
        SpiceError(
            :baddaf,
            "$who: summary record $recno of $(h.path) has the control words [$(join(view(rec, 1:3), ", "))]"
        )
    )
    h.sthis = recno
    h.snext = Int(rec[1])
    h.sprev = Int(rec[2])
    h.snsum = Int(rec[3])
    return nothing
end

"""
    dafbfs(handle) -> Nothing

Begin a forward search for the arrays of the DAF file, as
`dafbfs_c`.

No array is current after the call; the first [`daffna`](@ref) moves to the first array.

See also [`dafbbs`](@ref), and [`dafopr`](@ref) for an example.

# References

- [NAIF documentation of `dafbfs_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dafbfs_c.html)
"""
function dafbfs(h::DAFHandle)
    _daf_check_open(h, "dafbfs")
    _, fward, _, _ = _daf_filerecord(h, "dafbfs")
    h.searching = true
    h.sthis = 0
    h.snext = fward
    h.sprev = 0
    h.snsum = 0
    h.scurr = 0
    return nothing
end

"""
    dafbbs(handle) -> Nothing

Begin a backward search for the arrays of the DAF file, as
`dafbbs_c`.

No array is current after the call; the first [`daffpa`](@ref) moves to the last array.

See also [`dafbfs`](@ref).

# References

- [NAIF documentation of `dafbbs_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dafbbs_c.html)
"""
function dafbbs(h::DAFHandle)
    _daf_check_open(h, "dafbbs")
    _, _, bward, _ = _daf_filerecord(h, "dafbbs")
    h.searching = true
    h.sthis = 0
    h.snext = 0
    h.sprev = bward
    h.snsum = 0
    h.scurr = 1
    return nothing
end

function _daf_check_search(h::DAFHandle, who::AbstractString)
    _daf_check_open(h, who)
    h.searching || throw(
        SpiceError(
            :dafnosearch,
            "$who: no search was begun on the DAF $(h.path); call dafbfs or dafbbs first"
        )
    )
    return nothing
end

"""
    daffna(handle) -> Bool

Move to the next array of the search on `handle`, as
`daffna_c`. Return `true` if there
is one and `false` if the search is past the last array.

Throws `SpiceError(:dafnosearch)` if neither `dafbfs` nor `dafbbs` was called on the
handle, and `:recordnotfound` or `:baddaf` if the chain of summary records is damaged.

See also [`daffpa`](@ref), [`dafgs`](@ref), [`dafgn`](@ref).

# References

- [NAIF documentation of `daffna_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/daffna_c.html)
"""
function daffna(h::DAFHandle)
    _daf_check_search(h, "daffna")
    h.scurr += 1
    steps = 0
    while h.scurr > h.snsum && h.snext != 0
        # invariant: every summary record before `snext` in the chain is exhausted
        steps += 1
        steps <= 1 + _daf_size(h) ÷ _DAF_RECLEN || throw(
            SpiceError(
                :baddaf,
                "daffna: the chain of summary records has a cycle in $(h.path)"
            )
        )
        _daf_load_sumrec!(h, h.snext, "daffna")
        h.scurr = 1
    end
    if h.scurr > h.snsum
        h.scurr = h.snsum + 1
        return false
    end
    return true
end

"""
    daffpa(handle) -> Bool

Move to the previous array of the search on `handle`, as
`daffpa_c`. Return `true` if
there is one and `false` if the search is before the first array.

Throws `SpiceError(:dafnosearch)` if neither `dafbfs` nor `dafbbs` was called on the
handle, and `:recordnotfound` or `:baddaf` if the chain of summary records is damaged.

See also [`daffna`](@ref).

# References

- [NAIF documentation of `daffpa_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/daffpa_c.html)
"""
function daffpa(h::DAFHandle)
    _daf_check_search(h, "daffpa")
    h.scurr -= 1
    steps = 0
    while h.scurr <= 0 && h.sprev != 0
        # invariant: every summary record after `sprev` in the chain is exhausted
        steps += 1
        steps <= 1 + _daf_size(h) ÷ _DAF_RECLEN || throw(
            SpiceError(
                :baddaf,
                "daffpa: the chain of summary records has a cycle in $(h.path)"
            )
        )
        _daf_load_sumrec!(h, h.sprev, "daffpa")
        h.scurr = h.snsum
    end
    if h.scurr <= 0
        h.scurr = 0
        return false
    end
    return true
end

function _daf_check_current(h::DAFHandle, who::AbstractString)
    _daf_check_search(h, who)
    (h.sthis != 0 && 1 <= h.scurr <= h.snsum) || throw(
        SpiceError(
            :nocurrentarray,
            "$who: no array is current in the search on $(h.path)"
        )
    )
    return nothing
end

"""
    dafgs(handle) -> Vector{Float64}

Return the packed summary of the current array of the search on `handle`, as
`dafgs_c`.

The result has `nd + (ni + 1) ÷ 2` doubles; unpack it with [`dafus`](@ref). An SPK file
and a CK file have `nd = 2` and `ni = 6`:

| File | `dc`                                        | `ic`                                                   |
|:-----|:--------------------------------------------|:-------------------------------------------------------|
| SPK  | first and last epoch, seconds past J2000 TDB | body, center, frame ID, data type, first and last address |
| CK   | first and last time, encoded SCLK ticks      | instrument, frame ID, data type, angular velocity flag, first and last address |

The addresses are those of the data of the array, for [`dafgda`](@ref).

Throws `SpiceError(:dafnosearch)` if no search was begun, and `:nocurrentarray` unless the
last `daffna` or `daffpa` returned `true`.

See also [`dafgn`](@ref), and [`dafopr`](@ref) for an example.

# References

- [NAIF documentation of `dafgs_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dafgs_c.html)
"""
function dafgs(h::DAFHandle)
    _daf_check_current(h, "dafgs")
    ss = _daf_sumsize(h.nd, h.ni)
    off = 3 + (h.scurr - 1) * ss
    return h.sbuf[(off + 1):(off + ss)]
end

"""
    dafgn(handle) -> String

Return the name of the current array of the search on `handle`, without trailing blanks,
as `dafgn_c`.

Throws `SpiceError(:dafnosearch)` if no search was begun, and `:nocurrentarray` unless the
last `daffna` or `daffpa` returned `true`.

# References

- [NAIF documentation of `dafgn_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dafgn_c.html)
"""
function dafgn(h::DAFHandle)
    _daf_check_current(h, "dafgn")
    namsiz = 8 * _daf_sumsize(h.nd, h.ni)
    names, _ = _daf_crec(h, h.sthis + 1)
    off = (h.scurr - 1) * namsiz
    return String(rstrip(String(names[(off + 1):(off + namsiz)]), [' ', '\0']))
end

# --- Data ---

"""
    dafgda(handle, first, last) -> Vector{Float64}

Return the doubles at the DAF addresses `first:last`, as
`dafgda_c`. Addresses start at 1,
as in CSPICE.

Throws `SpiceError(:dafnegaddr)` if `first < 1`, `:dafbeggtend` if `first > last`,
`:badarg` if `last` is outside the 32-bit range, and `:filereadfailed` if the range is
not inside the file.

!!! warning "Difference from CSPICE"
    - A range that is not inside the file throws. CSPICE returns zeros without an error.
    - If the file ends inside its last record, the doubles of that record that the file
      holds are returned. CSPICE returns zeros for the whole record.

# References

- [NAIF documentation of `dafgda_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dafgda_c.html)
"""
function dafgda(h::DAFHandle, first::Integer, last::Integer)
    _daf_check_open(h, "dafgda")
    _daf_check_range("dafgda", first, last)
    _int32_arg(last, "address")
    8 * Int(last) <= _daf_size(h) || throw(
        SpiceError(
            :filereadfailed,
            "dafgda: the addresses $first:$last are not inside the file $(h.path)"
        )
    )
    data = Vector{Float64}(undef, Int(last) - Int(first) + 1)
    seek(h.io, 8 * (Int(first) - 1))
    read!(h.io, data)
    if h.swap
        map!(bswap, data, data)
    end
    return data
end

"""
    dafgsr(handle, recno, first, last) -> Union{Vector{Float64},Nothing}

Return the doubles `first:last` of summary record `recno`, as
`dafgsr_c`, or `nothing`
if the record is not in the file.

A record has 128 doubles, numbered from 1. `nothing` replaces the `found` flag of CSPICE.

Throws `SpiceError(:dafinvalidparams)` unless `1 <= first <= last <= 128`.

!!! warning "Difference from CSPICE"
    CSPICE does not check `first` and `last`. It returns the words
    `max(1, first):min(128, last)`, and none when that range is empty.

# References

- [NAIF documentation of `dafgsr_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dafgsr_c.html)
"""
function dafgsr(h::DAFHandle, recno::Integer, first::Integer, last::Integer)
    _daf_check_open(h, "dafgsr")
    (1 <= first <= last <= _DAF_RECWORDS) || throw(
        SpiceError(
            :dafinvalidparams,
            "dafgsr: the words $first:$last are not in 1:$(_DAF_RECWORDS)"
        )
    )
    rec, found = _daf_sumrec(h, recno)
    found || return nothing
    return rec[first:last]
end

# --- Comment area ---

"""
    _daf_comment_extent(h, fward, who) -> (ncomc, ncomr, notused)

Return the number of comment characters before the end-of-comments mark, the reserved
record that holds the mark (counted from 1 at record 2; 0 for an empty area) and the
number of all-null reserved records after it. Throws `SpiceError(:badcommentarea)` if the
mark is missing from a comment area that is not empty.
"""
function _daf_comment_extent(h::DAFHandle, fward::Int, who::AbstractString)
    ncomr = fward - 2
    notused = 0
    while ncomr > 0  # invariant: reserved records after ncomr are all null
        rec, _ = _daf_crec(h, ncomr + 1)
        eocpos = findfirst(==(_DAF_EOC), rec)
        eocpos !== nothing && return (ncomr - 1) * _DAF_CRECLEN + eocpos - 1, ncomr, notused
        all(==(_DAF_EOL), rec) || throw(
            SpiceError(
                :badcommentarea,
                "$who: the comment area of $(h.path) may be damaged; the end of the " *
                    "comments could not be found"
            )
        )
        ncomr -= 1
        notused += 1
    end
    return 0, 0, notused
end

"""
    dafec(handle) -> Vector{String}

Return all lines of the comment area of the DAF file, in order.

One call returns the whole comment area, where
`dafec_c` returns one buffer of lines on
each call. The result is empty if the file has no comments.

Throws `SpiceError(:badcommentarea)` if the comment area is damaged.

See also [`dafac`](@ref), [`dafdc`](@ref).

# References

- [NAIF documentation of `dafec_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dafec_c.html)
"""
function dafec(h::DAFHandle)
    _daf_check_open(h, "dafec")
    _, fward, _, _ = _daf_filerecord(h, "dafec")
    ncomc, _, _ = _daf_comment_extent(h, fward, "dafec")
    lines = String[]
    ncomc == 0 && return lines
    chars = UInt8[]
    recno = 2
    while length(chars) < ncomc          # invariant: chars holds records 2 .. recno-1
        rec, _ = _daf_crec(h, recno)
        append!(chars, rec)
        recno += 1
    end
    resize!(chars, ncomc)
    chars[end] == _DAF_EOL || throw(
        SpiceError(
            :badcommentarea,
            "dafec: the last comment line of $(h.path) is not terminated"
        )
    )
    start = 1
    for k in 1:ncomc  # invariant: lines holds the lines that end before k
        if chars[k] == _DAF_EOL
            push!(lines, String(rstrip(String(chars[start:(k - 1)]))))
            start = k + 1
        end
    end
    return lines
end
