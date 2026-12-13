# Kernel management: the load list, the immutable `KernelSet` snapshot that is built
# from it, and the `SpiceContext` that holds the current snapshot.

empty_kernelset() = build_kernelset(Loaded[])

"""
    _build_segments(loaded) -> (daf, spk, pck, ck, dskfiles, dsk, ekfiles)

The data and segment tables of the load list `loaded`, in the search order of CSPICE.
"""
function _build_segments(loaded::Vector{Loaded})
    daf = Vector{Float64}[]
    spk = Dict{Int32, Vector{Segment}}()
    pck = Dict{Int32, Vector{Segment}}()
    ck = Dict{Int32, Vector{CKSegment}}()
    dskfiles = DSKFile[]
    ekfiles = EKFile[]
    filenumber = zeros(Int, length(loaded))
    for (i, entry) in enumerate(loaded)
        content = entry.content
        if content isa DAF
            push!(daf, content.data)
            filenumber[i] = length(daf)
        elseif content isa DSKFile
            push!(dskfiles, content)
        elseif content isa EKFile
            # A file loaded again counts once, with its latest content.
            j = findfirst(f -> f.path == content.path, ekfiles)
            j === nothing ? push!(ekfiles, content) : (ekfiles[j] = content)
        end
    end
    for i in length(loaded):-1:1
        content = loaded[i].content
        if content isa EphemerisProvider
            seg = Segment(
                content.body, content.center, content.frame, PROVIDER_DTYPE,
                content.t0, content.t1, Int32(0), i, 0, 0.0, 0.0, Int32(0), Int32(0)
            )
            push!(get!(() -> Segment[], spk, seg.target), seg)
            continue
        end
        content isa DAF || continue
        if content.kind === :CK
            for j in length(content.cksegments):-1:1
                seg = withfile(content.cksegments[j], filenumber[i])
                push!(get!(() -> CKSegment[], ck, seg.inst), seg)
            end
            continue
        end
        table = content.kind === :PCK ? pck : spk
        for j in length(content.segments):-1:1
            seg = withfile(content.segments[j], filenumber[i])
            push!(get!(() -> Segment[], table, seg.target), seg)
        end
    end
    return daf, _segment_lists(spk), _segment_lists(pck), _segment_lists(ck), dskfiles,
        _dsk_segment_table(dskfiles), ekfiles
end

"""
    build_kernelset(loaded, edited=nothing, bodydefs=[], defs=TimeDefaults(), ektables=[];
                    prev=nothing) -> KernelSet

Build the snapshot of the load list `loaded` (load order) from the contents of its
entries, without reading a file. `edited` is a pool that takes the place of the pool of
the text kernels (`nothing` for none): one with direct edits, or the reload of `unload`.
`bodydefs` are the name and code pairs of `boddef`, and `defs` the time defaults with
which the times of switch frames are read. `ektables` is the EK table catalog of the
snapshot that this one replaces, whose order the tables that stay keep, and `ekprev`
its EK files, whose order the files that stay keep. With `prev` a
snapshot of the same load list (`prev.loaded === loaded`), its data and segment tables
are reused.
"""
function build_kernelset(
        loaded::Vector{Loaded},
        edited::Union{Nothing, Dict{String, PoolValue}} = nothing,
        bodydefs::Vector{Tuple{String, Int32}} = Tuple{String, Int32}[],
        defs::TimeDefaults = TimeDefaults(),
        ektables::Vector{EKTable} = EKTable[]; prev::Union{Nothing, KernelSet} = nothing,
        ekprev::Vector{EKFile} = EKFile[]
    )
    # A change that keeps the load list (a pool edit, `boddef`, `timdef`) reuses the
    # segment tables of the snapshot `prev`.
    daf, spk, pck, ck, dskfiles, dsk, ekfiles = prev !== nothing && prev.loaded === loaded ?
        (prev.daf, prev.spk, prev.pck, prev.ck, prev.dskfiles, prev.dsk, prev.ekfiles) :
        _build_segments(loaded)
    # An EK keeps its place among the files of `ekprev` while its path stays loaded, as
    # `ekuef_` is called only for the last entry of a path; new files follow.
    if !isempty(ekprev) && length(ekfiles) > 1
        rank = Dict(f.path => i for (i, f) in enumerate(ekprev))
        ekfiles = ekfiles[sortperm([get(rank, f.path, typemax(Int)) for f in ekfiles]; alg = MergeSort)]
    end
    pool = edited === nothing ? _text_pool(loaded, false) : edited
    npool = _pool_x_namepool(pool, edited !== nothing)
    name2code, code2name = build_names(npool)
    # The names of loaded kernels, below those of the pool and above those of `boddef`;
    # the pairs are in load order, so that a later kernel wins.
    kbodies = Tuple{String, Int32}[]
    for entry in loaded
        c = entry.content
        (c isa DAF || c isa EphemerisProvider) && append!(kbodies, c.bodies)
    end
    _pool_x_bodydefs!(name2code, code2name, kbodies)
    _pool_x_defaults!(name2code, code2name, bodydefs)
    frames, framename2id = build_frames(npool, name2code)
    for (i, entry) in enumerate(loaded)     # frames of add_frame!, later ones first
        p = entry.content
        p isa FrameProvider || continue
        frames[p.id] = FrameDef(p.id, p.name, FRAME_PROVIDER_CLASS, Int32(i), p.center)
        framename2id[normalize_name(p.name)] = p.id
    end
    frametable = NameTable(framename2id)
    tk = build_tk(pool, frames, frametable)
    bodyrot = build_bodyrot(pool)
    lsk = build_lsk(pool)
    return _dyn_levels(
        KernelSet(
            copy(loaded), daf, spk, pck, pool, NameTable(name2code), code2name, frames,
            frametable, tk, bodyrot, lsk, ck, build_sclk(pool), build_ckmeta(pool),
            Dict{Int32, DynFrame}(), Dict{Int32, SwitchFrame}(), nothing, false,
            Tuple{String, Int32}[], dskfiles, dsk, ekfiles,
            _ek_build_tables(ekfiles, ektables, ekprev)
        ),
        edited !== nothing, bodydefs, defs
    )
end

"""
    _text_pool(loaded, reload) -> Dict{String, PoolValue}

Return the pool of the text kernels of `loaded`, applied in load order. The meta-kernel
variables are deleted as `keeper.c` deletes them: `furnsh` after the files of a
meta-kernel (`reload` false), the reload of `unload` right after each meta-kernel, so
that a vector that a file of it leaves open stays (`reload` true).
"""
function _text_pool(loaded::Vector{Loaded}, reload::Bool)
    pool = Dict{String, PoolValue}()
    for entry in loaded
        content = entry.content
        content isa TextKernel || continue
        apply_assignments!(pool, content)
        if is_metakernel(content) || (!reload && !isempty(entry.source))
            for name in METAKERNEL_VARIABLES
                delete!(pool, name)
            end
        end
    end
    return pool
end

_segment_lists(t::Dict{Int32, Vector{S}}) where {S} =
    Dict{Int32, SegmentList{S}}(k => SegmentList(v) for (k, v) in t)

SpiceContext() = SpiceContext(empty_kernelset(), ReentrantLock())

const DEFAULT_CONTEXT = SpiceContext()

"""
    default_context() -> SpiceContext

Return the process-wide context that every call without a `ctx` argument uses.

The result is always the same object.

# Examples
```jldoctest
julia> default_context() === default_context()
true
```

See also [`SpiceContext`](@ref).
"""
default_context() = DEFAULT_CONTEXT

KernelSet(ctx::SpiceContext = default_context()) = @atomic ctx.ks

# One line with the counts of a snapshot: the default `show` prints every field, which
# for a few kernels is hundreds of megabytes of text.
function _show_counts(io::IO, ks::KernelSet)
    nseg(t) = sum(length, values(t); init = 0)
    return print(
        io, length(ks.loaded), " kernels, ", nseg(ks.spk), " SPK, ", nseg(ks.pck),
        " PCK and ", nseg(ks.ck), " CK segments, ", length(ks.pool), " pool variables"
    )
end

Base.show(io::IO, ks::KernelSet) = (print(io, "KernelSet("); _show_counts(io, ks); print(io, ")"))
Base.show(io::IO, ctx::SpiceContext) = (print(io, "SpiceContext("); _show_counts(io, KernelSet(ctx)); print(io, ")"))
# A context or a snapshot is one value in a broadcast: `str2et.(ctx, strings)`.
Base.broadcastable(x::Union{KernelSet, SpiceContext}) = Ref(x)

"""
    read_kernel(path, yearbound=1969, check=false) -> Union{DAF,DSKFile,EKFile,TextKernel}

Open the binary kernel or parse the text kernel at `path`. `yearbound` and `check` are
the settings of `tsetyr` and `tparch` for the `@` dates of a text kernel. Throws
`SpiceError(:nosuchfile)` if the file does not exist.
"""
function read_kernel(path::AbstractString, yearbound::Int = 1969, check::Bool = false)
    _isfile(path) || throw(SpiceError(:nosuchfile, "kernel file not found: $path"))
    arch = kernel_arch(path)
    arch === :DSK && return open_dsk(path)
    arch === :EK && return open_ek(path)
    return (arch === :SPK || arch === :PCK || arch === :CK) ? open_daf(path) :
        parse_text_kernel(path, yearbound, check)
end

"""
    load_entries(path, yearbound=1969, check=false, base=Dict()) -> Vector{Loaded}

Read the kernel at `path` and return its load-list entries: one entry for the kernel
and, for a meta-kernel, one entry for each listed file (in order, `source == path`).
The meta-kernel variables of the pool `base` count as assigned before the kernel.
"""
function load_entries(
        path::AbstractString, yearbound::Int = 1969, check::Bool = false,
        base::AbstractDict{String, PoolValue} = Dict{String, PoolValue}()
    )
    p = String(path)
    content = read_kernel(p, yearbound, check)
    entries = Loaded[Loaded(p, "", content)]
    if content isa TextKernel && is_metakernel(content)
        try
            _metakernel_entries!(entries, content, base, yearbound, check)
        catch
            _release_entries!(entries)
            rethrow()
        end
    end
    return entries
end

"""
    _metakernel_entries!(entries, tk, base, yearbound, check) -> entries

Read the files of the meta-kernel `tk` and push their entries to `entries`, as the loop
of `furnsh` in `keeper.c`: the next name is read from `KERNELS_TO_LOAD` as it stands
after the files before it, from the element after the last one read, and its path
symbols are replaced with the values of that time. A file that leaves one of these
variables open at its end changes them, since it notifies no watcher.
"""
function _metakernel_entries!(
        entries::Vector{Loaded}, tk::TextKernel, base::AbstractDict{String, PoolValue},
        yearbound::Int, check::Bool
    )
    pool = Dict{String, PoolValue}()
    for name in METAKERNEL_VARIABLES
        haskey(base, name) && (pool[name] = base[name])
    end
    _metakernel_pool!(pool, tk)
    npaths = _metakernel_npaths(tk, pool)
    last = nothing
    next = _sepool(pool, "KERNELS_TO_LOAD", 1)
    while next !== nothing      # invariant: `entries` holds tk and the files read
        name, lidx = next
        length(entries) >= _MAX_METAKERNEL_FILES && throw(
            SpiceError(
                :nomoreroom,
                "meta-kernel $(tk.path) and its files are more than $_MAX_METAKERNEL_FILES files"
            )
        )
        file, last = _metakernel_substitute(name, pool, npaths, last)
        _chk_blankname("furnsh", file)                     # getfat in zzldker
        sub = read_kernel(file, yearbound, check)
        push!(entries, Loaded(file, tk.path, sub))
        if sub isa TextKernel
            is_metakernel(sub) && throw(
                SpiceError(
                    :recursiveloading,
                    "meta-kernel $(tk.path) lists the meta-kernel $file; CSPICE does not allow this"
                )
            )
            _metakernel_pool!(pool, sub)
        end
        next = _sepool(pool, "KERNELS_TO_LOAD", lidx + 1)
    end
    return entries
end

"""
    _release_entries!(entries) -> Nothing

Remove the memory maps of the binary kernels of `entries`, which a failed load read and
no snapshot holds. The arrays must not be read afterwards.
"""
function _release_entries!(entries::Vector{Loaded})
    foreach(e -> _release_content!(e.content), entries)
    return nothing
end
_release_content!(c::DAF) = _unmap!(c.data)
_release_content!(c::DSKFile) = (_unmap!(c.ints); _unmap!(c.dps); nothing)
_release_content!(c::EKFile) = (_unmap!(c.chars); _unmap!(c.dps); _unmap!(c.ints); nothing)
_release_content!(::Any) = nothing

"""
    furnsh([ctx,] path) -> Nothing

Load the kernel file at `path` into `ctx`, as
`furnsh_c`.

The type is read from the file: SPK, binary PCK, CK, DSK, EK, text kernel or
meta-kernel. A file whose name ends in `.json` is a
[text kernel in JSON](@ref "Text kernels in JSON"). A meta-kernel loads the files of its
`KERNELS_TO_LOAD` list in order, with `PATH_SYMBOLS` and `PATH_VALUES` applied as in
CSPICE.

- A later kernel has priority over an earlier one, as in CSPICE.
- A path that is already loaded gets a second entry, as in CSPICE.
- Direct edits of the kernel pool ([`pdpool`](@ref), [`lmpool`](@ref), ...) stay; the
  assignments of a text kernel are applied on top of them.
- An SPK, PCK or CK file in the non-native byte order is read; it is converted in memory.
- A line of a text kernel is cut at 132 characters, as in CSPICE. A vector left open at
  the end of the file, for example by a closing parenthesis past the cut, keeps its
  values but makes no meta-kernel: write one file name per line in `KERNELS_TO_LOAD`.
  In a file of a meta-kernel, such a vector of `KERNELS_TO_LOAD`, `PATH_SYMBOLS` or
  `PATH_VALUES` changes the files that the meta-kernel loads after it, as in CSPICE.

!!! warning "Difference from CSPICE"
    A file that is open for write can be loaded. CSPICE refuses it with
    `SPICE(RWCONFLICT)`. `ctx` sees only the segments written before the load: the
    first segment whose data lie past the end of the file at the load is left out, with
    the segments after it.

    A load that fails leaves `ctx` unchanged. When a file of a meta-kernel fails,
    CSPICE keeps the meta-kernel, the files loaded before that one, and the meta-kernel
    variables `KERNELS_TO_LOAD`, `PATH_SYMBOLS` and `PATH_VALUES` in the pool.

    A vector left open at the end with no value, as in `A = (`, also differs; see
    [`ldpool`](@ref).

Throws `SpiceError`:
- `:emptystring` if `path` is empty, `:blankfilename` if it, or a file name that a
  meta-kernel lists, holds only blanks;
- `:nosuchfile` if the file, or a file that a meta-kernel lists, does not exist;
- `:recursiveloading` if a meta-kernel lists a meta-kernel;
- `:filereadfailed` for a file of fewer than 12 bytes and no complete line;
- `:transferfile` for a transfer format file (a binary kernel converted to text, to
  move it to another computer);
- `:unknownkerneltype` for a DAF or DAS file of another type;
- `:baddaf` for a damaged binary file. Unlike CSPICE, this includes a segment whose
  addresses are reversed or outside the file: CSPICE loads the file and reads the
  addresses only at a query. This holds also for an old DAF file (see
  [`getfat`](@ref)), whose type is decided first as in CSPICE;
- `:dafnegaddr` for an old DAF file whose first summary has an address below 1, as in
  CSPICE;
- the kinds that [`ldpool`](@ref) lists, for a malformed assignment in a text kernel;
- `:badarg` if `path`, or a file that a meta-kernel lists, is the name of a loaded kernel
  in memory or provider (see [`load_samples!`](@ref), [`add_ephemeris!`](@ref));
- `:pathmismatch` for a meta-kernel whose numbers of `PATH_SYMBOLS` and `PATH_VALUES`
  differ;
- `:nomoreroom` for a meta-kernel that would load more than 5300 files with itself.
  Unlike CSPICE, which loads at most 5300 files in all, this is the only limit.

# Examples
```julia
furnsh("naif0012.tls")
furnsh("de440s.bsp")
et = str2et("2025-03-01T12:00:00")
state, lt = spkezr("MOON", et, "J2000", "LT+S", "EARTH")

ctx = SpiceContext()        # a second, independent kernel set
furnsh(ctx, "mission.tm")
```

See also [`unload`](@ref), [`kclear`](@ref), [`ktotal`](@ref), [`kdata`](@ref).

# References

- [NAIF documentation of `furnsh_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/furnsh_c.html)
"""
function furnsh(ctx::SpiceContext, path::AbstractString)
    _chk_filename("furnsh", path)
    _furnsh!(ctx, path, true)
    return nothing
end

"""
    _furnsh!(ctx, path, add) -> Nothing

`furnsh` without the name check. An EK that is loaded again gives its new content to the
entries of its path that are already loaded, so that an `unload` does not bring the old
content back. With `add` false, a path that is loaded as an EK gets no new entry
(`eklef`).
"""
function _furnsh!(ctx::SpiceContext, path::AbstractString, add::Bool)
    lock(ctx.lock) do
        defs = @atomic ctx.timedefs
        old = KernelSet(ctx)
        entries = load_entries(path, defs.yearbound, defs.check, old.pool)
        # A file must not take the name of a kernel in memory: the name is the key of
        # `spkpvn`.
        i = findfirst(e -> any(o -> o.memory && o.path == e.path, old.loaded), entries)
        if i !== nothing
            _release_entries!(entries)
            throw(
                SpiceError(
                    :badarg, "furnsh: a kernel in memory named $(repr(entries[i].path)) is loaded; unload it first"
                )
            )
        end
        list = copy(old.loaded)
        again = false
        for e in entries, j in eachindex(old.loaded)
            c, o = e.content, list[j]
            if c isa EKFile && o.content isa EKFile && o.content.path == c.path
                list[j] = Loaded(o.path, o.source, c, o.memory)
                again = true
            end
        end
        (add || !again) && append!(list, entries)
        try
            _pool_x_swap_loaded!(ctx, list, entries)
        catch
            # e.g. an EK whose tables do not match; only while no snapshot holds them
            KernelSet(ctx) === old && _release_entries!(entries)
            rethrow()
        end
    end
    return nothing
end

"""
    unload([ctx,] path) -> Nothing

Remove the kernel that was loaded from `path` out of `ctx`, as
`unload_c`.

`path` is compared as a string with the `file` of [`kdata`](@ref): the path given to
[`furnsh`](@ref), or for a file of a meta-kernel its `KERNELS_TO_LOAD` entry after the
`PATH_SYMBOLS` substitution. Such a file can be unloaded alone; the meta-kernel stays
loaded. If the path was loaded more than once, the last entry is removed, as in CSPICE;
[`kinfo`](@ref) reports the first. A meta-kernel takes the files that it loaded with
it. A path that is not loaded changes nothing, as in CSPICE.

If a text kernel is removed, the kernel pool is built again from the text kernels
that stay, so direct edits of the pool ([`pdpool`](@ref), ...) are lost, as in CSPICE.
The kernels that stay are not read from disk again.

A binary kernel stays memory-mapped until the garbage collector frees every snapshot
that holds it. On Windows the file cannot be deleted or replaced while it is mapped;
`GC.gc()` removes the map when no task refers to such a snapshot.

Throws `SpiceError(:emptystring)` if `path` is empty.

See also [`kclear`](@ref).

# References

- [NAIF documentation of `unload_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/unload_c.html)
"""
function unload(ctx::SpiceContext, path::AbstractString)
    _chkfstr("unload", "file name", path)
    p = String(path)
    lock(ctx.lock) do
        old = KernelSet(ctx).loaded
        i = findlast(e -> e.path == p, old)
        i === nothing && return
        list = Loaded[]
        for (j, e) in enumerate(old)
            j == i && continue
            j > i && e.source == p && old[i].source == "" && continue
            push!(list, e)
        end
        _pool_x_swap_unloaded!(ctx, list)
    end
    return nothing
end

# The name is the key of `spksfs` and `spkpvn`, so a kernel built in memory takes a new one.
function _check_new_name(ks::KernelSet, who::AbstractString, name::AbstractString)
    any(e -> e.path == name, ks.loaded) && throw(
        SpiceError(:badarg, "$who: a kernel named $(repr(name)) is loaded; unload it or choose another name")
    )
    return nothing
end

"""
    kclear([ctx]) -> Nothing

Unload every kernel of `ctx` and empty its kernel pool, as
`kclear_c`.

Direct edits of the pool are removed, and [`cvpool`](@ref) returns `true` for every agent
that has a watch. The names of [`boddef`](@ref) stay, as in CSPICE. The time defaults of
[`timdef`](@ref) are not reset. A binary kernel stays memory-mapped until the garbage
collector frees the snapshots that hold it, as after [`unload`](@ref).

# Examples
```jldoctest
julia> ctx = SpiceContext();

julia> pdpool(ctx, "A", [1.0]);

julia> kclear(ctx)

julia> expool(ctx, "A")
false
```

See also [`unload`](@ref).

# References

- [NAIF documentation of `kclear_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/kclear_c.html)
"""
function kclear(ctx::SpiceContext)
    lock(ctx.lock) do
        _pool_x_swap_cleared!(ctx)
    end
    return nothing
end

@_default_context_form furnsh(path::AbstractString)
@_default_context_form unload(path::AbstractString)
@_default_context_form kclear()
