# Reader of the DAF container (binary SPK, binary PCK and CK kernels).
#
# A DAF file is a sequence of 1024-byte records. Record 1 is the file record. Summary
# records form a doubly linked list that starts at record FWARD; each holds three
# control doubles (next, previous, count) and then the packed segment summaries. The
# data of a segment are doubles addressed from 1 at the start of the file.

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
    # `Mmap.mmap` puts the finalizer on the `Memory` of the array from Julia 1.11 on.
    @static if isdefined(Base, :Memory)
        finalize(a.ref.mem)
    else
        finalize(a)
    end
    return nothing
end

# The table of open files and of mapped files, the only global state of the package.
# `_OPEN_FILES` holds, for each handle that a public open call returned, the device and
# inode of its file and its access. The handles are weak references, so a handle that is
# no longer referenced leaves the table at the next registration after the garbage
# collector frees it. (A `WeakKeyDict` registers a finalizer of a type that
# `juliac --trim` cannot compile.) `_MAPPED_FILES` counts the live
# memory maps of each file (device, inode): `_mmap` adds one, and the finalizer of the
# map, which `_unmap!` or the garbage collector runs, takes it away. The finalizer
# changes an atomic counter and closes a handle; it takes no lock.
#
# A device and inode name one file only while the file exists. On Linux and macOS a map
# keeps the inode of a deleted file allocated. NTFS frees the index of a deleted file
# when its last handle closes, even while a map of it exists, and gives the index to the
# next new file; a rename over a mapped file deletes it in this way. On Windows `_mmap`
# therefore keeps a handle of the file, which allows deletion, until the map goes.
#
# A writer that moves the bytes of a file in place first claims the file
# (`_rewrite_claim!`): under the lock, it checks that no map exists and enters the file
# in `_REWRITING`. `_mmap` makes the map under the same lock and waits while the file is
# in `_REWRITING`, so no map is made between the check and the end of the writes. The
# lock is not held during the writes.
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

`Mmap.mmap(io, A, dims, offset)`, with the map counted in `_MAPPED_FILES` until its
finalizer runs. Waits while a writer moves the bytes of the file in place
(`_rewrite_claim!`).
"""
function _mmap(io::IOStream, ::Type{A}, dims::Tuple, offset::Integer = 0) where {A <: Array}
    id = _file_id(io)
    lock(_OPEN_FILES_LOCK)
    a, count = try
        while id in _REWRITING           # invariant: the lock is held
            wait(_REWRITE_DONE)
        end
        m = Mmap.mmap(io, A, dims, offset)::A
        if isempty(m)                    # `Mmap.mmap` maps nothing
            (m, nothing)
        else
            filter!(p -> p.second[] > 0, _MAPPED_FILES)  # files without a map
            c = get!(() -> Threads.Atomic{Int}(0), _MAPPED_FILES, id)
            Threads.atomic_add!(c, 1)
            (m, c)
        end
    finally
        unlock(_OPEN_FILES_LOCK)
    end
    count === nothing && return a
    pin = _pin_file(io)
    # `Mmap.mmap` puts its finalizer on the `Memory` of the array from Julia 1.11 on.
    owner = @static isdefined(Base, :Memory) ? a.ref.mem : a
    finalizer(owner) do _
        Threads.atomic_sub!(count, 1)
        _unpin_file(pin)
        return nothing
    end
    return a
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
        )                                # FILE_READ_ATTRIBUTES; share read, write and delete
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
    for i in 1:8                      # invariant: v holds bytes off+1 .. off+i-1, little-endian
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
    off = rec * _DAF_RECLEN + (i - 1) * namsiz      # 0-based; record `rec + 1` starts at `rec * 1024`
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

"""
    _daf_ckspk(data, ic, nwords) -> Symbol

Return `:SPK` or `:CK` for an old `NAIF/DAF` file with ND = 2 and NI = 6, from the
integer part `ic` of its first summary, as `zzckspk_` decides it.
"""
function _daf_ckspk(data::Vector{Float64}, ic::NTuple{6, Int32}, nwords::Int)
    # The segment bounds matter only after the first three tests.
    early = ic[4] == 0 || ic[4] > 1 || ic[2] == 0
    early || (1 <= Int(ic[5]) <= Int(ic[6]) <= nwords) || return :SPK
    return _daf_ckspk(a -> data[a], ic)
end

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
        return word(first + (nspk - 1) * 71) > word(last - nspk) ? :SPK : :CK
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
The ID words `DAF/SPK`, `DAF/PCK`, `DAF/CK` and the old `NAIF/DAF` are accepted.
`names` holds the array names in file order.

Throws `SpiceError(:filenotfound)` for a missing file, `SpiceError(:baddaf)` for a file
that fails a check, and the kinds of `_daf_little` for an unknown byte order.
"""
function open_daf(path::AbstractString)
    _isfile(path) || throw(SpiceError(:filenotfound, "no such file: $path"))
    nbytes = filesize(path)
    nbytes >= 2 * _DAF_RECLEN || throw(
        SpiceError(
            :baddaf,
            "file of $nbytes bytes is too short to be a DAF: $path"
        )
    )
    nwords = Int(nbytes ÷ 8)
    return open(path, "r") do io
        raw = _mmap(io, Vector{UInt8}, (8 * nwords,))
        _daf_parse(io, raw, path, () -> _mmap(io, Vector{Float64}, (nwords,), 0))
    end
end

"""
    _daf_parse(io, raw, path, native) -> DAF

Return the `DAF` of the bytes `raw`, with the checks of [`open_daf`](@ref). `io` reads
the same bytes, and `native()` returns the words of `raw` as a `Vector{Float64}` when they
have the native byte order. `raw` is unmapped on return; the result does not refer to it.
"""
function _daf_parse(io::IO, raw::Vector{UInt8}, path::AbstractString, native)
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
            idword = rstrip(String(raw[1:8]))
            idword in ("DAF/SPK", "DAF/PCK", "DAF/CK", "NAIF/DAF") || throw(
                SpiceError(
                    :baddaf, "ID word $(repr(idword)) is not DAF/SPK, DAF/PCK, DAF/CK or " *
                        "NAIF/DAF in $path"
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
            names = String[]
            rec = fward
            visited = 0
            while rec != 0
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
                next = _daf_int(
                    data[(rec - 1) * _DAF_RECWORDS + 1], 0, nrecords,
                    "next summary record", path
                )
                nsum = _daf_int(
                    data[(rec - 1) * _DAF_RECWORDS + 3], 0, maxsum,
                    "summary count of record $rec", path
                )
                for i in 1:nsum
                    off = base + 8 * (3 + (i - 1) * ss)
                    t0 = _daf_f64(raw, off, little)
                    t1 = _daf_f64(raw, off + 8, little)
                    (isfinite(t0) && isfinite(t1)) || throw(
                        SpiceError(
                            :baddaf,
                            "segment $(length(segments) + 1) has non-finite epochs in $path"
                        )
                    )
                    ic = ntuple(j -> _daf_i32(raw, off + 16 + 4 * (j - 1), little), 6)
                    push!(names, _daf_name(raw, rec, i, ss))
                    if idword == "NAIF/DAF" && ni == 6 && visited == 1 && i == 1
                        kind = _daf_ckspk(data, ic, nwords)
                    end
                    if kind === :CK
                        b, e = Int(ic[5]), Int(ic[6])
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
                    # A segment without data (DAFBNA then DAFENA with no DAFADA: the
                    # end address is the begin address minus one) loads, as in CSPICE;
                    # an evaluation of it throws.
                    empty = b == e + 1 && b >= 1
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
                    push!(segments, _segment_layout(data, kind, seg))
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
