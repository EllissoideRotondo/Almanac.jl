# Reader of the DAF container (binary SPK, PCK, CK): 1024-byte records, the file record
# first, summary records in a doubly linked list from FWARD; data addressed from 1.

const _DAF_RECLEN = 1024
const _DAF_RECWORDS = 128
# Characters that a text-mode transfer would damage; a valid file holds them unchanged.
const _DAF_FTPSTR = UInt8[
    codeunits("FTPSTR:\r:\n:\r\n:\r")..., 0x00, UInt8(':'), 0x81,
    UInt8(':'), 0x10, 0xce, codeunits(":ENDFTP")...,
]

"""
    _unmap!(a::Array) -> Nothing

Remove the memory map of `a` now if `_mmap` made it; do nothing for another array.
`a` must not be read afterwards. Windows cannot delete or replace a file while a map of it
exists, so a map that is needed only for a while is removed with this call.
"""
function _unmap!(a::Array)
    # `_mmap` puts the finalizer on the `Memory` of the array from Julia 1.11 on.
    @static if isdefined(Base, :Memory)
        finalize(a.ref.mem)
    else
        finalize(a)
    end
    return nothing
end

# Open and mapped files, the only global state: weak references by device and inode, live
# map counts. A writer that moves bytes in place claims the file (`_rewrite_claim!`).
const _OPEN_FILES = Tuple{WeakRef, UInt64, UInt64, Bool}[]
const _MAPPED_FILES = Dict{Tuple{UInt64, UInt64}, Threads.Atomic{Int}}()
const _OPEN_FILES_LOCK = ReentrantLock()
const _REWRITING = Set{Tuple{UInt64, UInt64}}()
const _REWRITE_DONE = Threads.Condition(_OPEN_FILES_LOCK)

"The device and inode of the file `x` (a path, which is followed if it is a link, or an open stream)."
function _file_id(x::Union{AbstractString, IOStream})
    st = stat(x)
    return UInt64(st.device), UInt64(st.inode)
end

"The absolute path, with links resolved in its directory, of the file `path` that does not exist yet."
function _new_file_path(path::AbstractString)
    dir = dirname(abspath(path))
    return joinpath(isdir(dir) ? realpath(dir) : dir, basename(path))
end

"""
    _mmap(io, A, dims, offset=0) -> A

A memory map of `dims` elements of the file of `io` from byte `offset`, as
`Mmap.mmap(io, A, dims, offset)` maps it, counted in `_MAPPED_FILES` until its finalizer
runs. Waits while a writer moves the bytes of the file in place (`_rewrite_claim!`).
Throws an `ArgumentError` if the file is shorter than the map. The finalizer leaves the
map in place once Julia exits (`_EXITING`), because tasks on other threads may still
read it while the finalizers run.
"""
function _mmap(io::IOStream, ::Type{A}, dims::Tuple, offset::Integer = 0) where {A <: Array}
    T = eltype(A)
    len = prod(dims) * sizeof(T)
    len == 0 && return A(undef, dims)
    @assert isbitstype(T) && len > 0 && offset >= 0
    region, count, _ = _map_counted(io, Int64(offset), len, false)
    return _wrap_map(io, A, dims, offset, region, count)
end

"""
    _mmap_records(io, reclen) -> Vector{UInt8}

A map, as `_mmap` makes it, of the whole records of `reclen` bytes of the file of `io`,
with the size of the file taken after a write in place ends. Throws an `ArgumentError`
if the file holds no whole record.
"""
function _mmap_records(io::IOStream, reclen::Int)
    region, count, len = _map_counted(io, Int64(0), reclen, true)
    return _wrap_map(io, Vector{UInt8}, (len,), 0, region, count)
end

# The region of `len` bytes from `offset` (with `records`, of the whole records of `len`
# bytes), mapped and counted under the lock once no write in place runs.
function _map_counted(io::IOStream, offset::Int64, len::Int, records::Bool)
    id = _file_id(io)
    lock(_OPEN_FILES_LOCK)
    return try
        while id in _REWRITING           # invariant: the lock is held
            wait(_REWRITE_DONE)
        end
        records && (len = Int(filesize(io) ÷ len * len))
        0 < offset + len <= filesize(io) || throw(
            ArgumentError("the file of $(filesize(io)) bytes is shorter than a map of $(offset + max(len, 1))")
        )
        r = _map_region(io, offset, len)
        filter!(p -> p.second[] > 0, _MAPPED_FILES)  # files without a map
        c = get!(() -> Threads.Atomic{Int}(0), _MAPPED_FILES, id)
        Threads.atomic_add!(c, 1)
        (r, c, len)
    finally
        unlock(_OPEN_FILES_LOCK)
    end
end

function _wrap_map(io::IOStream, ::Type{A}, dims::Tuple, offset::Integer, region, count) where {A}
    T = eltype(A)
    a = unsafe_wrap(A, Ptr{T}(region[1] + (offset - _map_page(offset))), dims)
    owner = @static isdefined(Base, :Memory) ? a.ref.mem : a
    finalizer(_MapRelease(region, count, _pin_file(io)), owner)
    return a
end

# The finalizer of a map of `_mmap`: no closure, so that nothing is boxed (`--trim=safe`).
struct _MapRelease{R, P}
    region::R
    count::Threads.Atomic{Int}
    pin::P
end
function (f::_MapRelease)(_)
    try
        _EXITING[] || _unmap_region(f.region...)
    finally
        Threads.atomic_sub!(f.count, 1)
        _unpin_file(f.pin)
    end
    return nothing
end

"Set by an `atexit` hook: the maps then stay until the process ends."
const _EXITING = Threads.Atomic{Bool}(false)

# The start of the page (Windows: allocation granule) that holds byte `offset`, as in Mmap.
function _map_page(offset::Integer)
    g = Int64(@static Sys.iswindows() ? ccall(:jl_getallocationgranularity, Clong, ()) : ccall(:jl_getpagesize, Clong, ()))
    return div(Int64(offset), g) * g
end

@static if Sys.iswindows()
    # The view of `len` bytes from `offset` (`mmap` of Mmap), the mapping handle with it.
    function _map_region(io::IOStream, offset::Int64, len::Int)
        page = _map_page(offset)
        mlen = offset - page + len
        size = UInt64(offset + len)
        ro = !iswritable(io)
        x = fd(io)
        h = ccall(:_get_osfhandle, Ptr{Cvoid}, (Cint,), x isa Integer ? Cint(x) : reinterpret(Cint, x))
        Base.windowserror(:mmap, h == reinterpret(Ptr{Cvoid}, -1))
        handle = ccall(
            :CreateFileMappingW, stdcall, Ptr{Cvoid},
            (Ptr{Cvoid}, Ptr{Cvoid}, Culong, Culong, Culong, Ptr{Cwchar_t}),
            h, C_NULL, ro ? 0x02 : 0x04, size >> 32, size & typemax(UInt32), C_NULL
        )  # PAGE_READONLY or PAGE_READWRITE
        Base.windowserror(:mmap, handle == C_NULL)
        ptr = ccall(
            :MapViewOfFile, stdcall, Ptr{Cvoid}, (Ptr{Cvoid}, Culong, Culong, Culong, Csize_t),
            handle, ro ? 0x04 : 0x02, UInt64(page) >> 32, UInt64(page) & typemax(UInt32), mlen
        )  # FILE_MAP_READ or FILE_MAP_WRITE
        Base.windowserror(:mmap, ptr == C_NULL)
        return UInt(ptr), mlen, handle
    end
    function _unmap_region(base::UInt, ::Int, handle::Ptr{Cvoid})
        ok = ccall(:UnmapViewOfFile, stdcall, Cint, (Ptr{Cvoid},), Ptr{Cvoid}(base)) != 0
        ok |= ccall(:CloseHandle, stdcall, Cint, (Ptr{Cvoid},), handle) != 0     # as Mmap
        Base.windowserror(:UnmapViewOfFile, !ok)
        return nothing
    end
else
    # The map of `len` bytes from `offset`, shared, writable if `io` is (`mmap` of Mmap).
    function _map_region(io::IOStream, offset::Int64, len::Int)
        page = _map_page(offset)
        mlen = offset - page + len
        prot = iswritable(io) ? Cint(3) : Cint(1)          # PROT_READ | PROT_WRITE, PROT_READ
        ptr = ccall(
            :jl_mmap, Ptr{Cvoid}, (Ptr{Cvoid}, Csize_t, Cint, Cint, RawFD, Int64),
            C_NULL, mlen, prot, Cint(1), RawFD(fd(io)), page
        )  # MAP_SHARED
        systemerror("memory mapping failed", reinterpret(Int, ptr) == -1)
        return UInt(ptr), mlen, nothing
    end
    function _unmap_region(base::UInt, mlen::Int, ::Nothing)
        systemerror("munmap", ccall(:munmap, Cint, (Ptr{Cvoid}, Int), Ptr{Cvoid}(base), mlen) != 0)
        return nothing
    end
end

@static if Sys.iswindows()
    # A second handle of the file of `io`, with read access to its attributes only, that
    # allows reading, writing and deletion by others; `nothing` if Windows refuses it.
    function _pin_file(io::IOStream)
        x = fd(io)
        crt = x isa Integer ? Cint(x) : reinterpret(Cint, x)
        h = ccall(:_get_osfhandle, Ptr{Cvoid}, (Cint,), crt)
        pin = ccall(
            (:ReOpenFile, "kernel32"), stdcall, Ptr{Cvoid}, (Ptr{Cvoid}, UInt32, UInt32, UInt32),
            h, 0x00000080, 0x00000007, 0x00000000
        )  # FILE_READ_ATTRIBUTES; share read, write and delete
        return pin == reinterpret(Ptr{Cvoid}, -1) ? nothing : pin
    end
    _unpin_file(pin::Ptr{Cvoid}) = (ccall((:CloseHandle, "kernel32"), stdcall, Cint, (Ptr{Cvoid},), pin); nothing)
else
    _pin_file(::IOStream) = nothing
end
_unpin_file(::Nothing) = nothing

# The 32-bit integer and the double at 0-based byte offset `off` of `raw`, little-endian
# if `little`, else big-endian.
@inline function _daf_i32(raw::AbstractVector{UInt8}, off::Int, little::Bool)
    v = UInt32(raw[off + 1]) | (UInt32(raw[off + 2]) << 8) | (UInt32(raw[off + 3]) << 16) |
        (UInt32(raw[off + 4]) << 24)
    return reinterpret(Int32, little ? v : bswap(v))
end

@inline function _daf_f64(raw::AbstractVector{UInt8}, off::Int, little::Bool)
    v = UInt64(0)
    for i in 1:8  # invariant: v holds bytes off+1 .. off+i-1, little-endian
        v |= UInt64(raw[off + i]) << (8 * (i - 1))
    end
    return reinterpret(Float64, little ? v : bswap(v))
end

"""
    _daf_name(raw, rec, i, ss) -> String

Return the name of summary `i` of the summary record `rec`, as `dafgn` reads it, without
trailing blanks and nulls. A name record that is not in `raw` gives `""`.
"""
function _daf_name(raw::AbstractVector{UInt8}, rec::Int, i::Int, ss::Int)
    namsiz = 8 * ss
    # 0-based; record `rec + 1` starts at `rec * 1024`
    off = rec * _DAF_RECLEN + (i - 1) * namsiz
    off + namsiz <= length(raw) || return ""
    return String(rstrip(String(raw[(off + 1):(off + namsiz)]), [' ', '\0']))
end

"""
    _daf_little(io, rec1, path, who) -> Bool

Byte order of the DAF open on `io` whose file record is `rec1`: `true` for `LTL-IEEE`,
`false` for `BIG-IEEE`. A file from before toolkit N0050 has zeros in place of the
binary file format; then, as `zzddhppf` of CSPICE, the bytes of NI give the order, and
for little endian the count of summaries in the first summary record separates IEEE
from VAX. Moves the position of `io`.

Throws `SpiceError` with kind `:unsupportedbff` for a VAX format, `:filereadfailed` if
the first summary record cannot be read, and `:unknownbff` for any other format or for
a file without the format string and without summaries.
"""
function _daf_little(
        io::IO, rec1::AbstractVector{UInt8}, path::AbstractString,
        who::AbstractString
    )
    @assert length(rec1) >= _DAF_RECLEN
    bff = String(rec1[89:96])
    bff == "LTL-IEEE" && return true
    bff == "BIG-IEEE" && return false
    bff in ("VAX-GFLT", "VAX-DFLT") && throw(
        SpiceError(
            :unsupportedbff,
            "$who: the binary file format $bff of $path is not supported"
        )
    )
    unknown(why) = SpiceError(:unknownbff, "$who: the binary file format of $path $why")
    all(iszero, view(rec1, 89:96)) || throw(unknown("($(repr(rstrip(bff)))) is not known"))
    # NI is in 2:250, so one of its four bytes is nonzero and the others are zero.
    ni = view(rec1, 13:16)
    iszero(ni[1]) && iszero(ni[2]) && iszero(ni[3]) && !iszero(ni[4]) && return false
    (!iszero(ni[1]) && iszero(ni[2]) && iszero(ni[3]) && iszero(ni[4])) ||
        throw(unknown("cannot be determined from NI"))
    # NSUM, the third double of the first summary record, is in 1:125: as a little-endian
    # IEEE double its first four bytes are zero.
    fward = Int(_daf_i32(rec1, 76, true))
    ctl = Vector{UInt8}(undef, 24)
    (fward >= 2 && (seek(io, (fward - 1) * _DAF_RECLEN); readbytes!(io, ctl, 24) == 24)) ||
        throw(
        SpiceError(
            :filereadfailed,
            "$who: the first summary record $fward of $path cannot be read"
        )
    )
    all(iszero, view(ctl, 17:24)) && throw(
        unknown(
            "cannot be determined, because the " *
                "file contains no data"
        )
    )
    all(iszero, view(ctl, 17:20)) && return true
    throw(SpiceError(:unsupportedbff, "$who: $path appears to be a VAX file, which is not supported"))
end

"Return `x` as an `Int` if it is a whole number in `lo:hi`; else throw `SpiceError(:baddaf)`."
function _daf_int(x::Float64, lo::Int, hi::Int, what::AbstractString, path::AbstractString)
    (isfinite(x) && x == trunc(x) && lo <= x <= hi) ||
        throw(SpiceError(:baddaf, "$what = $x is not a whole number in $lo:$hi in $path"))
    return Int(x)
end

"""
    _daf_directory(data, path, dtype, baddr, eaddr) -> (init, intlen, rsize, nrec)

Return the last four doubles of the fixed-interval Chebyshev segment `data[baddr:eaddr]`.
Throw `SpiceError(:baddaf)` unless RSIZE and N are positive whole numbers that agree with
the segment length and the data type.
"""
function _daf_directory(
        data::Vector{Float64}, path::AbstractString, dtype::Int32, baddr::Int, eaddr::Int
    )
    _daf_directory_length(path, dtype, baddr, eaddr)
    return _daf_directory_values(
        data[eaddr - 3], data[eaddr - 2], data[eaddr - 1], data[eaddr], path, dtype,
        baddr, eaddr
    )
end

"Throws `SpiceError(:baddaf)` unless the segment `baddr:eaddr` of type `dtype` is longer than its directory."
function _daf_directory_length(path::AbstractString, dtype::Integer, baddr::Int, eaddr::Int)
    len = eaddr - baddr + 1
    # SPK type 20 ends with DSCALE, TSCALE, INITJD, INITFR, INTLEN, RSIZE, N, and binary
    # PCK type 20 the same way, with ASCALE (radians) in the place of DSCALE.
    len > (dtype == 20 ? 7 : 4) || throw(
        SpiceError(
            :baddaf,
            "segment of type $dtype at $baddr:$eaddr is too short ($len doubles) in $path"
        )
    )
    return nothing
end

"""
    _daf_directory_values(init, intlen, rs, nr, path, dtype, baddr, eaddr) -> (init, intlen, rsize, nrec)

The checks of `_daf_directory` on the last four doubles of the segment `baddr:eaddr`,
given as values. Requires that `_daf_directory_length` has accepted the segment.
"""
function _daf_directory_values(
        init::Float64, intlen::Float64, rs::Float64, nr::Float64, path::AbstractString,
        dtype::Integer, baddr::Int, eaddr::Int
    )
    len = eaddr - baddr + 1
    trailer = dtype == 20 ? 7 : 4
    (isfinite(init) && isfinite(intlen) && intlen > 0) || throw(
        SpiceError(
            :baddaf,
            "segment at $baddr:$eaddr has INIT = $init, INTLEN = $intlen in $path"
        )
    )
    rsize = _daf_int(rs, 1, Int(typemax(Int32)), "RSIZE", path)
    nrec = _daf_int(nr, 1, Int(typemax(Int32)), "N", path)
    Int128(rsize) * nrec + trailer == len || throw(
        SpiceError(
            :baddaf,
            "segment at $baddr:$eaddr: RSIZE = $rsize and N = $nrec do not agree with " *
                "the length $len in $path"
        )
    )
    if dtype == 2 || dtype == 3
        per = dtype == 2 ? 3 : 6      # coefficient sets in one record
        (rsize > 2 && (rsize - 2) % per == 0) || throw(
            SpiceError(
                :baddaf,
                "segment at $baddr:$eaddr: RSIZE = $rsize is not 2 + $per*NCOEF in $path"
            )
        )
    end
    return init, intlen, Int32(rsize), Int32(nrec)
end

"""
    _daf_sizeok(size, psize, dsize, offset) -> (ok::Bool, n::Int)

Solve `size = psize*n + (n - offset) ÷ dsize` for `n`, as `zzsizeok_`: the number of
packets of `psize` doubles, with one directory value per `dsize` packets, that fill `size`
doubles. `ok` is false if there is no such `n`.
"""
function _daf_sizeok(size::Int, psize::Int, dsize::Int, offset::Int)
    (size > 0 && dsize > 0 && psize > 0) || return false, 0
    q, a = divrem(size, psize * dsize + 1)
    offset * psize > a && return false, 0
    a % psize == 0 || return false, 0
    return true, dsize * q + a ÷ psize
end

"Throws `SpiceError(:dafnegaddr)` if `first < 1` and `:dafbeggtend` if `first > last`."
function _daf_check_range(who::AbstractString, first::Integer, last::Integer)
    first <= 0 && throw(SpiceError(:dafnegaddr, "$who: negative value for the first address: $first"))
    first > last && throw(
        SpiceError(
            :dafbeggtend,
            "$who: beginning address ($first) greater than ending address ($last)"
        )
    )
    return nothing
end

"""
    _daf_ckspk(data, ic, nwords) -> Symbol

Return `:SPK` or `:CK` for an old `NAIF/DAF` file with ND = 2 and NI = 6, from the
integer part `ic` of its first summary, as `zzckspk_` decides it. A word is read as
`dafgda_` reads it: a word of a record that the file does not hold in full is 0.
Throws `SpiceError(:dafnegaddr)` if an address that the test reads is not positive.
"""
function _daf_ckspk(data::Vector{Float64}, ic::NTuple{6, Int32}, nwords::Int)
    function word(a)
        _daf_check_range("dafgda", a, a)
        return _daf_record_held(a, nwords) ? data[a] : 0.0
    end
    return _daf_ckspk(word, ic)
end

"Return whether a file of `nwords` doubles holds the whole record of the DAF address `a`."
_daf_record_held(a::Integer, nwords::Integer) = cld(a, _DAF_RECWORDS) * _DAF_RECWORDS <= nwords

"""
    _daf_ckspk(word, ic) -> Symbol

The tests of `zzckspk_` on the integer part `ic` of the first summary, with `word(a)`
the double at DAF address `a`.
"""
function _daf_ckspk(word::F, ic) where {F}
    angvel, dtype = ic[4], ic[3]
    angvel == 0 && return :CK
    angvel > 1 && return :SPK
    ic[2] == 0 && return :SPK
    first, last = Int(ic[5]), Int(ic[6])
    size = last - first + 1
    spkok, nspk = _daf_sizeok(size - 1, 72, 100, 0)
    spkok || return :CK
    word(last) == nspk || return :CK
    dtype == 2 || return :SPK
    ck2ok, nck2 = _daf_sizeok(size, 10, 100, 1)
    ck2ok || return :SPK
    if nck2 < 201
        frsttm = word(last - nspk)                        # read first, as zzckspk_
        return word(first + (nspk - 1) * 71) > frsttm ? :SPK : :CK
    end
    from = last - (nck2 - 1) ÷ 100
    return word(from) > word(from + 1) ? :CK : :SPK
end

"""
    open_daf(path::AbstractString) -> DAF

Open the binary SPK, binary PCK or CK kernel at `path` and return its data array and
its segment descriptors in file order.

`data` is memory-mapped for a file of native byte order and a byte-swapped copy
otherwise. Every segment has finite epochs and `1 <= baddr <= eaddr <= length(data)`, and
a fixed-interval Chebyshev segment has its directory values checked (`_daf_directory`).
The ID words `DAF/SPK`, `DAF/PCK`, `DAF/CK` and the old `NAIF/DAF` and `NAIF/NIP` are
accepted.
`names` holds the array names in file order.

Throws `SpiceError(:filenotfound)` for a missing file, `SpiceError(:fileopenfailed)` for
a file that the process may not read, `SpiceError(:baddaf)` for a file
that fails a check, and the kinds of `_daf_little` for an unknown byte order.
"""
function open_daf(path::AbstractString)
    _isfile(path) || throw(SpiceError(:filenotfound, "no such file: $path"))
    return _open_read(io -> _open_daf(io, path), path, "dafopr")
end

# Maps of a file whose size changes while it is read; the last one drops the segments
# whose data lie past it.
const _DAF_OPEN_TRIES = 4

"""
    _open_daf(io, path, nbytes=filesize(io); tries=_DAF_OPEN_TRIES) -> DAF

Return the `DAF` of the file open as `io`, mapped with its first `nbytes` bytes. When a
check fails and the size of the file is no longer `nbytes`, maps the file again with its
present size, at most `tries` maps in all. If the file has grown since the last map, the
first segment whose data or summary record lie past that map ends the list of segments,
and is dropped with the later ones. A writer puts the data of a segment before its
summary, so these are the segments added after the map.
"""
function _open_daf(
        io::IOStream, path::AbstractString, nbytes::Integer = filesize(io);
        tries::Int = _DAF_OPEN_TRIES
    )
    @assert tries >= 1
    attempt = 1
    while true
        # invariant: `attempt - 1` maps failed a check, each before a change of the size
        n = Int(nbytes)
        grown = attempt == tries ? (() -> filesize(io) > n) : (() -> false)
        try
            return _open_daf_once(io, path, n, grown)
        catch e
            (e isa SpiceError && e.kind === :baddaf) || rethrow()
            now = filesize(io)
            (now != nbytes && attempt < tries) || rethrow()
            nbytes = now
            attempt += 1
        end
    end
    return
end

function _open_daf_once(io::IOStream, path::AbstractString, nbytes::Int, grown)
    nbytes >= 2 * _DAF_RECLEN || throw(
        SpiceError(
            :baddaf,
            "file of $nbytes bytes is too short to be a DAF: $path"
        )
    )
    nwords = nbytes ÷ 8
    raw = _daf_mmap(io, Vector{UInt8}, 8 * nwords, path)
    native = () -> _daf_mmap(io, Vector{Float64}, nwords, path)
    return _daf_parse(io, raw, path, native; grown)
end

# `_mmap` of the first `n` elements of the file of `io`; `:baddaf` if the file is shorter.
function _daf_mmap(io::IOStream, ::Type{A}, n::Int, path::AbstractString) where {A}
    return try
        _mmap(io, A, (n,))
    catch e
        e isa ArgumentError || rethrow()
        throw(
            SpiceError(
                :baddaf,
                "file of $(filesize(io)) bytes is shorter than the $(n * sizeof(eltype(A))) " *
                    "bytes read: $path"
            )
        )
    end
end

"""
    _daf_parse(io, raw, path, native; grown = () -> false) -> DAF

Return the `DAF` of the bytes `raw`, with the checks of [`open_daf`](@ref). `io` reads
the same bytes, and `native()` returns the words of `raw` as a `Vector{Float64}` when they
have the native byte order. `raw` is unmapped on return; the result does not refer to it.
If `grown()` is true, a link to a summary record past the end of `raw`, or the first
segment whose data lie past it, ends the list of segments: that segment and the later
ones are dropped. Otherwise such an address is refused.
"""
function _daf_parse(
        io::IO, raw::Vector{UInt8}, path::AbstractString, native; grown = () -> false
    )
    nwords = length(raw) ÷ 8
    nrecords = length(raw) ÷ _DAF_RECLEN
    nrecords >= 2 || throw(
        SpiceError(
            :baddaf,
            "file of $(length(raw)) bytes is too short to be a DAF: $path"
        )
    )
    return let
        data = Float64[]
        done = false
        try
            # --- file record ---------------------------------------------------------
            idword = String(rstrip(String(raw[1:8])))
            # `idw2at_` takes NAIF/NIP as NAIF/DAF
            idword == "NAIF/NIP" && (idword = "NAIF/DAF")
            idword in ("DAF/SPK", "DAF/PCK", "DAF/CK", "NAIF/DAF") || throw(
                SpiceError(
                    :baddaf, "ID word $(repr(idword)) is not DAF/SPK, DAF/PCK, DAF/CK, " *
                        "NAIF/DAF or NAIF/NIP in $path"
                )
            )
            little = _daf_little(io, raw, path, "furnsh")
            swap = little != (ENDIAN_BOM == 0x04030201)
            if raw[700:705] == _DAF_FTPSTR[1:6]      # the string is absent in old files
                raw[700:727] == _DAF_FTPSTR || throw(
                    SpiceError(
                        :baddaf,
                        "FTP validation string is damaged (text-mode transfer?) in $path"
                    )
                )
            end
            nd = Int(_daf_i32(raw, 8, little))
            ni = Int(_daf_i32(raw, 12, little))
            fward = Int(_daf_i32(raw, 76, little))
            kind = idword == "DAF/SPK" ? :SPK : idword == "DAF/PCK" ? :PCK :
                idword == "DAF/CK" ? :CK : ni == 6 ? :SPK : ni == 5 ? :PCK : :UNKNOWN
            want_ni = kind === :PCK ? 5 : 6
            (kind !== :UNKNOWN && nd == 2 && ni == want_ni) || throw(
                SpiceError(
                    :baddaf,
                    "ND = $nd, NI = $ni do not fit ID word $(repr(idword)) in $path"
                )
            )
            1 < fward <= nrecords || throw(
                SpiceError(
                    :baddaf, "first summary record " *
                        "$fward is outside the file ($nrecords records): $path"
                )
            )

            # --- data array -----------------------------------------------------------
            data = if swap
                d = Vector{Float64}(undef, nwords)
                for a in 1:nwords                    # invariant: d[1:a-1] is converted
                    d[a] = _daf_f64(raw, 8 * (a - 1), little)
                end
                d
            else
                native()
            end

            # --- summary records ------------------------------------------------------
            ss = nd + (ni + 1) ÷ 2                   # doubles in one summary
            maxsum = (_DAF_RECWORDS - 3) ÷ ss
            segments = Segment[]
            cksegments = CKSegment[]
            layouts = Dict{NTuple{3, Int}, NTuple{6, Int32}}()    # by data type and addresses
            names = String[]
            rec = fward
            visited = 0
            cut = false                              # data past the map end the chain
            while rec != 0 && !cut
                # invariant: `visited` summary records were read, and none twice while
                # `visited <= nrecords`
                visited += 1
                visited <= nrecords || throw(
                    SpiceError(
                        :baddaf,
                        "the chain of summary records has a cycle in $path"
                    )
                )
                base = (rec - 1) * _DAF_RECLEN       # 0-based byte offset of the record
                link = data[(rec - 1) * _DAF_RECWORDS + 1]
                # A summary record past the map ends the chain if `grown()`.
                next = isinteger(link) && link > nrecords && grown() ? 0 :
                    _daf_int(link, 0, nrecords, "next summary record", path)
                nsum = _daf_int(
                    data[(rec - 1) * _DAF_RECWORDS + 3], 0, maxsum,
                    "summary count of record $rec", path
                )
                for i in 1:nsum
                    off = base + 8 * (3 + (i - 1) * ss)
                    # Infinite bounds load, as in CSPICE; a NaN bound covers no epoch.
                    t0 = _daf_f64(raw, off, little)
                    t1 = _daf_f64(raw, off + 8, little)
                    ic = ntuple(j -> _daf_i32(raw, off + 16 + 4 * (j - 1), little), 6)
                    push!(names, _daf_name(raw, rec, i, ss))
                    if idword == "NAIF/DAF" && ni == 6 && length(names) == 1
                        kind = _daf_ckspk(data, ic, nwords)
                    end
                    if kind === :CK
                        b, e = Int(ic[5]), Int(ic[6])
                        (cut = 1 <= b <= e && e > nwords && grown()) && (pop!(names); break)
                        (1 <= b <= e <= nwords) || throw(
                            SpiceError(
                                :baddaf,
                                "CK segment $(length(cksegments) + 1) has addresses $b:$e " *
                                    "outside the file ($nwords doubles): $path"
                            )
                        )
                        push!(
                            cksegments, CKSegment(
                                ic[1], ic[2], ic[3], ic[4] == 1, t0, t1,
                                Int32(0), b, e
                            )
                        )
                        continue
                    end
                    target, center, frame, dtype, b, e = if kind === :SPK
                        ic[1], ic[2], ic[3], ic[4], Int(ic[5]), Int(ic[6])
                    else
                        ic[1], Int32(0), ic[2], ic[3], Int(ic[4]), Int(ic[5])
                    end
                    # A segment without data (DAFBNA then DAFENA, no DAFADA: end address =
                    # begin address - 1) loads, as in CSPICE; an evaluation of it throws.
                    empty = b == e + 1 && b >= 1
                    (cut = 1 <= b <= e && e > nwords && grown()) && (pop!(names); break)
                    (empty || 1 <= b <= e <= nwords) || throw(
                        SpiceError(
                            :baddaf,
                            "segment $(length(segments) + 1) has addresses $b:$e outside " *
                                "the file ($nwords doubles): $path"
                        )
                    )
                    chebyshev = kind === :SPK ? (dtype == 2 || dtype == 3 || dtype == 20) :
                        (dtype == 2 || dtype == 20)
                    init, intlen, rsize, nrec = (chebyshev && !empty) ?
                        _daf_directory(data, path, dtype, b, e) :
                        (0.0, 0.0, Int32(0), Int32(0))
                    seg = Segment(
                        target, center, frame, dtype, t0, t1, Int32(0),
                        b, e, init, intlen, rsize, nrec
                    )
                    push!(segments, _segment_layout(data, kind, seg, layouts))
                end
                rec = next
            end
            done = true
            DAF(String(path), kind, data, segments, cksegments, names)
        finally
            # The result does not refer to `raw`. Unmap it now, and `data` after an error:
            # Windows cannot delete or replace a file while a map of it exists.
            _unmap!(raw)
            done || _unmap!(data)
        end
    end
end
