# Kernel-pool write calls (`pdpool`, `pcpool`, `pipool`, `dvpool`, `lmpool`, `ldpool`,
# `clpool`), the reads `pool_api.jl` lacks, `boddef` and watchers; an edit swaps a snapshot.

# The sizes of `szpool`: the parameters of `pool.c`.
const _POOL_X_SIZES = (
    "MAXVAR" => 26003, "MAXVAL" => 400000, "MAXLIN" => 15000,
    "MAXCHR" => 80, "MXNOTE" => 130015, "MAXLEN" => 32, "MAXAGT" => 1000,
)

# --- Snapshot swaps (called under the lock of the context) ---

# Error kinds of `build_names`
const _NAMES_POOL_KINDS = (:missingkpv, :baddimensions, :blanknameassigned)

"""
    _pool_x_namepool(pool, edited::Bool) -> AbstractDict

Return the pool from which the body names and the frames are built: `pool` itself, or,
for a pool with direct edits whose pair `NAIF_BODY_NAME`, `NAIF_BODY_CODE` is not
consistent, a copy without the two variables. Two calls (`pcpool`, then `pipool`) set
the pair, so the state between the calls must give a valid snapshot.
"""
function _pool_x_namepool(pool::Dict{String, PoolValue}, edited::Bool)
    edited || return pool
    try
        build_names(pool)
        return pool
    catch e
        (e isa SpiceError && e.kind in _NAMES_POOL_KINDS) || rethrow()
        reduced = copy(pool)
        delete!(reduced, "NAIF_BODY_NAME")
        delete!(reduced, "NAIF_BODY_CODE")
        return reduced
    end
end

"""
    _pool_x_bodydefs!(name2code, code2name, bodydefs) -> Nothing

Add the name and code pairs of the loaded kernels to the name tables of the kernel pool. A
later pair for the same name replaces an earlier one; a name or a code that the kernel pool
defines keeps the definition of the pool. The key is `_body_norm` of the
name, and the name that `bodc2n` returns is the first 36 characters of the name as given.
"""
function _pool_x_bodydefs!(
        name2code::Dict{String, Int32}, code2name::Dict{Int32, String},
        bodydefs::Vector{Tuple{String, Int32}}
    )
    isempty(bodydefs) && return nothing
    final = Dict{String, Int32}()
    for (name, code) in bodydefs
        final[_body_norm(name)] = code
    end
    names = Dict{Int32, String}()
    for (name, code) in bodydefs  # invariant: `names` holds the latest valid name per code
        final[_body_norm(name)] == code && (names[code] = name)
    end
    # A name of `boddef` that the pool defines too is the pool's: its code keeps no name
    # from `boddef` (the pool masks it, as in `zzbodc2n` of CSPICE).
    for (code, name) in names
        (haskey(code2name, code) || haskey(name2code, _body_norm(name))) && continue
        code2name[code] = String(rstrip(_cut_bytes(name, _BODY_MAXL), ' '))
    end
    for (nn, code) in final
        haskey(name2code, nn) || (name2code[nn] = code)
    end
    return nothing
end

"""
    _pool_x_defaults!(name2code, code2name, bodydefs) -> Nothing

Apply the pairs of `boddef` to the built-in table as `zzboddef` does, and add the result to
the name tables of the kernel pool and of the kernels. A name already in the built-in list
is removed and appended with its new code, or only renamed if its entry names the same
code. A code that a pair changes gets the name of the last entry of the list with that code
(`zzbodini`), unless the pool or a kernel names the code or uses that name (`zzbodc2n`);
`""` in `code2name` marks a code that then has no name.
"""
function _pool_x_defaults!(
        name2code::Dict{String, Int32}, code2name::Dict{Int32, String},
        bodydefs::Vector{Tuple{String, Int32}}
    )
    isempty(bodydefs) && return nothing
    mask = copy(name2code)          # the names of the pool and of the kernels
    codes = Int32[c for (c, _) in BUILTIN_BODIES]
    names = String[n for (_, n) in BUILTIN_BODIES]
    norms = map(_body_norm, names)
    # The list keeps removed entries, marked in `live`; `bynorm` and `bycode` hold the
    # indices of each name and code in order, and `_last_live` skips the removed ones.
    live = trues(length(codes))
    bynorm, bycode = Dict{String, Vector{Int}}(), Dict{Int32, Vector{Int}}()
    for i in eachindex(codes)
        push!(get!(Vector{Int}, bynorm, norms[i]), i)
        push!(get!(Vector{Int}, bycode, codes[i]), i)
    end
    changed = Set{Int32}()
    for (name, code) in bodydefs    # invariant: the live list is that of `zzboddef` after each pair
        nn = _body_norm(name)
        push!(changed, code)
        i = _last_live(bynorm, nn, live)
        if i !== nothing
            push!(changed, codes[i])
            if codes[i] == code && _last_live(bycode, code, live) == i
                names[i] = name
                continue
            end
            live[i] = false
        end
        push!(codes, code)
        push!(names, name)
        push!(norms, nn)
        push!(live, true)
        push!(get!(Vector{Int}, bynorm, nn), length(codes))
        push!(get!(Vector{Int}, bycode, code), length(codes))
    end
    for (name, _) in bodydefs
        nn = _body_norm(name)
        haskey(mask, nn) || (name2code[nn] = codes[_last_live(bynorm, nn, live)])
    end
    for c in changed
        haskey(code2name, c) && continue
        i = _last_live(bycode, c, live)
        code2name[c] = (i === nothing || haskey(mask, norms[i])) ? "" :
            String(rstrip(_cut_bytes(names[i], _BODY_MAXL), ' '))
    end
    return nothing
end

"The last index of `key` in `index` whose entry is live, or `nothing`; drops removed ones from the end."
function _last_live(index::Dict{K, Vector{Int}}, key::K, live::BitVector) where {K}
    v = get(index, key, nothing)
    v === nothing && return nothing
    while !isempty(v) && !live[last(v)]     # invariant: the entries popped are removed ones
        pop!(v)
    end
    return isempty(v) ? nothing : last(v)
end

"""
    _pool_x_notify!(ctx, names, old, new) -> Nothing

Mark an update pending for every agent that watches one of the variables `names` (or
`:all`), and increase the pool version of `ctx` by one if the pool `new` differs from the
pool `old`. Call it under the lock of `ctx`.
"""
function _pool_x_notify!(
        ctx::SpiceContext, names, old::Dict{String, PoolValue}, new::Dict{String, PoolValue}
    )
    w = ctx.watch
    for (agent, watched) in w.agents
        if names === :all ? !isempty(watched) : any(in(names), watched)
            push!(w.notify, agent)
        end
    end
    _pool_same(old, new) || @atomic w.version += 1
    return nothing
end

"Return whether the pools `a` and `b` hold the same variables with equal values."
function _pool_same(a::Dict{String, PoolValue}, b::Dict{String, PoolValue})
    a === b && return true
    length(a) == length(b) || return false
    for (k, v) in a     # invariant: the variables seen so far are in `b`, with equal values
        u = get(b, k, nothing)
        (u === v || (u !== nothing && typeof(u) === typeof(v) && isequal(u, v))) || return false
    end
    return true
end

"""
    _pool_x_assigned(entries, pool) -> Vector{String}

Return the names whose watchers the load of `entries` over the pool `pool` notifies: the
names that their text kernels assign and, after a meta-kernel, the meta-kernel variables
that `furnsh` deletes (`dvpool` notifies the watchers of a variable that exists).
"""
function _pool_x_assigned(entries::Vector{Loaded}, pool::Dict{String, PoolValue})
    names = String[]
    meta = false
    for e in entries
        c = e.content
        c isa TextKernel || continue
        meta |= is_metakernel(c)
        for a in notified_assignments(c)
            push!(names, a.name)
        end
    end
    meta || return names
    for name in METAKERNEL_VARIABLES
        exists = haskey(pool, name) || any(entries) do e
            c = e.content
            c isa TextKernel && any(a -> a.name == name, c.assignments)
        end
        exists && push!(names, name)
    end
    return names
end

"""
    _pool_x_swap_loaded!(ctx, list, entries) -> Nothing

Swap in the snapshot of the new load list `list`, whose new entries are `entries`, and
notify the watchers of the assigned variables. If the old pool has direct edits, the
assignments of the new text kernels are applied to it. Call it under the lock of `ctx`.
"""
function _pool_x_swap_loaded!(ctx::SpiceContext, list::Vector{Loaded}, entries::Vector{Loaded})
    old = KernelSet(ctx)
    pool = nothing
    if old.pooledited
        pool = copy(old.pool)
        for e in entries
            c = e.content
            c isa TextKernel && apply_assignments!(pool, c)
        end
        # `furnsh` deletes the meta-kernel variables only when the kernel assigned one.
        if any(e -> e.content isa TextKernel && is_metakernel(e.content), entries)
            for name in METAKERNEL_VARIABLES
                delete!(pool, name)
            end
        end
        # Only a pair of direct edits may be incomplete between two calls: a kernel that
        # assigns the body names is checked at the load, as in CSPICE.
        any(
            e -> e.content isa TextKernel && any(
                a -> a.name in (
                    "NAIF_BODY_NAME",
                    "NAIF_BODY_CODE",
                ), e.content.assignments
            ), entries
        ) && build_names(pool)
    end
    ks = build_kernelset(list, pool, old.bodydefs, @atomic(ctx.timedefs), old.ektables; ekprev = old.ekfiles)
    @atomic ctx.ks = ks
    _pool_x_notify!(ctx, _pool_x_assigned(entries, old.pool), old.pool, ks.pool)
    return nothing
end

"""
    _pool_x_swap_unloaded!(ctx, list) -> Nothing

Swap in the snapshot of the new load list `list`. If a text kernel was removed, the pool
is built again from the text kernels of `list` as `unload_c` reloads them, and every
watcher is notified; otherwise the old pool is kept. Call it under the lock of `ctx`.
"""
function _pool_x_swap_unloaded!(ctx::SpiceContext, list::Vector{Loaded})
    old = KernelSet(ctx)
    ntext(l) = count(e -> e.content isa TextKernel, l)
    textgone = ntext(list) != ntext(old.loaded)
    pool = (old.pooledited && !textgone) ? old.pool : nothing
    if textgone
        # The reload can keep a vector that a file of a meta-kernel left open; `furnsh`
        # deletes it, so such a pool is stored as an edited one.
        reloaded = _text_pool(list, true)
        reloaded == _text_pool(list, false) || (pool = reloaded)
    end
    ks = build_kernelset(list, pool, old.bodydefs, @atomic(ctx.timedefs), old.ektables; ekprev = old.ekfiles)
    @atomic ctx.ks = ks
    textgone && _pool_x_notify!(ctx, :all, old.pool, ks.pool)
    return nothing
end

"""
    _pool_x_swap_cleared!(ctx) -> Nothing

Swap in the snapshot without kernels and without pool edits, keeping the pairs of
`boddef`, and notify every watcher. Call it under the lock of `ctx`.
"""
function _pool_x_swap_cleared!(ctx::SpiceContext)
    old = KernelSet(ctx)
    ks = build_kernelset(Loaded[], nothing, old.bodydefs, @atomic ctx.timedefs)
    @atomic ctx.ks = ks
    _pool_x_notify!(ctx, :all, old.pool, ks.pool)
    return nothing
end

"""
    _pool_x_swap_timedefs!(ctx, defs) -> Nothing

Set the time defaults of `ctx` to `defs`, and swap in a snapshot whose switch frames read
their times with them if it has a switch frame. Call it under the lock of `ctx`.
"""
function _pool_x_swap_timedefs!(ctx::SpiceContext, defs::TimeDefaults)
    @atomic ctx.timedefs = defs
    old = KernelSet(ctx)
    isempty(old.switch) && return nothing
    @atomic ctx.ks = build_kernelset(old.loaded, old.pooledited ? old.pool : nothing, old.bodydefs, defs, old.ektables; prev = old)
    return nothing
end

"""
    _pool_x_edit!(f!, ctx) -> Nothing

Apply the edit `f!` to the kernel pool of `ctx`. Under the lock of `ctx`, `f!(pool)`
changes a copy of the pool (it replaces values and never mutates a stored vector) and
returns the names whose watchers it notifies, `:all`, or `nothing` for no change. The new
snapshot is then swapped in and the watchers are notified. If `f!` throws, `ctx` is
unchanged.
"""
function _pool_x_edit!(f!, ctx::SpiceContext)
    lock(ctx.lock) do
        old = KernelSet(ctx)
        pool = copy(old.pool)
        names = f!(pool)
        names === nothing && return
        ks = build_kernelset(old.loaded, pool, old.bodydefs, @atomic(ctx.timedefs), old.ektables; prev = old)
        @atomic ctx.ks = ks
        _pool_x_notify!(ctx, names, old.pool, ks.pool)
    end
    return nothing
end

"""
    _pool_x_name(name) -> String

Return the variable name `name` without outer blanks. Throws `SpiceError(:badvarname)` if
that is empty or longer than 32 characters.
"""
function _pool_x_name(name::AbstractString)
    n = String(strip(name))
    (1 <= length(n) <= _TK_MAXNAME) || throw(
        SpiceError(
            :badvarname, "the kernel pool " *
                "variable name '$n' has length $(length(n)); the allowed length is 1 to $_TK_MAXNAME"
        )
    )
    return n
end

# --- Edits ---

"""
    pdpool([ctx,] name, values) -> Nothing

Set the kernel-pool variable `name` to the numbers `values`, as
`pdpool_c`.

A variable of that name is replaced, whatever its type. An empty `values` changes
nothing, as in CSPICE. Blanks around `name` are ignored.

Every table that is built from the pool (body names, frames, clocks) follows the edit.
The edit stays through a later [`furnsh`](@ref) and through the [`unload`](@ref) of a
binary kernel. It is lost at [`kclear`](@ref) and at the `unload` of a text kernel or a
meta-kernel, as in CSPICE.

Throws `SpiceError`:
- `:emptystring` if `name` is the empty string;
- `:badvarname` if `values` is not empty and `name` is blank or longer than 32
  characters.

# Examples
```jldoctest
julia> ctx = SpiceContext();

julia> pdpool(ctx, "BODY999_GM", [42.0]);

julia> gdpool(ctx, "BODY999_GM")
1-element Vector{Float64}:
 42.0
```

See also [`pipool`](@ref), [`pcpool`](@ref), [`dvpool`](@ref), [`lmpool`](@ref).

# References

- [NAIF documentation of `pdpool_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/pdpool_c.html)
"""
function pdpool(ctx::SpiceContext, name::AbstractString, values::AbstractVector{<:Real})
    _chkfstr("pdpool", "variable name", name)     # CHKFSTR of pdpool_c
    isempty(values) && return nothing
    n = _pool_x_name(name)
    v = _vec_of(Float64, values)
    return _pool_x_edit!(pool -> (pool[n] = v; (n,)), ctx)
end

"""
    pipool([ctx,] name, ivals) -> Nothing

Set the kernel-pool variable `name` to the integers `ivals`, as
`pipool_c`.

The pool stores them as `Float64` numbers; [`gipool`](@ref) reads them back as
integers. The rules and the error are those of [`pdpool`](@ref).

# References

- [NAIF documentation of `pipool_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/pipool_c.html)
"""
pipool(ctx::SpiceContext, name::AbstractString, ivals::AbstractVector{<:Integer}) =
    pdpool(ctx, name, ivals)

"""
    pcpool([ctx,] name, cvals) -> Nothing

Set the kernel-pool variable `name` to the strings `cvals`, as
`pcpool_c`.

A string longer than 80 characters is cut to 80, as in the kernel pool of CSPICE. The
rules and the error are those of [`pdpool`](@ref).

# References

- [NAIF documentation of `pcpool_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/pcpool_c.html)
"""
function pcpool(ctx::SpiceContext, name::AbstractString, cvals::AbstractVector{<:AbstractString})
    _chkfstr("pcpool", "variable name", name)     # CHKFSTR of pcpool_c
    isempty(cvals) && return nothing
    n = _pool_x_name(name)
    # The pool of CSPICE holds 80 bytes, and gcpool_c drops the trailing blanks.
    v = _vec_of(String, cvals, s -> String(rstrip(_cut_bytes(String(s), _TK_MAXSTR), ' ')))
    return _pool_x_edit!(pool -> (pool[n] = v; (n,)), ctx)
end

"""
    dvpool([ctx,] name) -> Nothing

Delete the kernel-pool variable `name`, as
`dvpool_c`.

A name that is not in the pool changes nothing and marks no agent for
[`cvpool`](@ref). The deletion is a direct edit of the pool, with the rules of
[`pdpool`](@ref).

Throws `SpiceError(:emptystring)` if `name` is the empty string.

# References

- [NAIF documentation of `dvpool_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dvpool_c.html)
"""
function dvpool(ctx::SpiceContext, name::AbstractString)
    _chkfstr("dvpool", "variable name", name)     # CHKFSTR of dvpool_c
    n = String(strip(name))
    return _pool_x_edit!(ctx) do pool
        haskey(pool, n) || return nothing
        delete!(pool, n)
        return (n,)
    end
end

"""
    clpool([ctx]) -> Nothing

Remove every variable from the kernel pool, as
`clpool_c`.

The loaded kernels are not changed: binary kernels stay usable, and the text kernels
stay in the list of [`ktotal`](@ref) although their variables are gone. A later
[`unload`](@ref) of a text kernel builds the pool again from the text kernels that
stay loaded.

See also [`kclear`](@ref).

# References

- [NAIF documentation of `clpool_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/clpool_c.html)
"""
clpool(ctx::SpiceContext) = _pool_x_edit!(pool -> (empty!(pool); :all), ctx)

function _pool_x_apply!(pool::Dict{String, PoolValue}, tk::TextKernel)
    isempty(tk.assignments) && return nothing
    apply_assignments!(pool, tk)
    return String[a.name for a in notified_assignments(tk)]
end

"""
    lmpool([ctx,] cvals) -> Nothing

Load the text lines `cvals` into the kernel pool as the data section of a text kernel,
as `lmpool_c`.

Each line holds text-kernel assignments (`NAME = value`, `NAME += value`); an
assignment can continue on the next line. Every line is data: `\\begintext` and
`\\begindata` are not markers here, as in CSPICE, so such a line is a malformed
assignment. A tab separates values, as a blank does, and stays a tab inside a quoted
string. The variables are direct edits of the pool, with the rules of
[`pdpool`](@ref).

Throws the errors of a malformed assignment that [`ldpool`](@ref) lists.

!!! warning "Difference from CSPICE"
    A malformed assignment leaves the pool unchanged, and a vector left open with no
    value (`A = (`) is handled differently; see [`ldpool`](@ref).

# Examples
```jldoctest
julia> ctx = SpiceContext();

julia> lmpool(ctx, ["A = 1.5", "B = ( 'x', 'y' )"]);

julia> gdpool(ctx, "A"), gcpool(ctx, "B")
([1.5], ["x", "y"])
```

See also [`ldpool`](@ref), [`furnsh`](@ref).

# References

- [NAIF documentation of `lmpool_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/lmpool_c.html)
"""
function lmpool(ctx::SpiceContext, cvals::AbstractVector{<:AbstractString})
    defs = timedefaults(ctx)
    tk = parse_text_lines("lmpool", cvals, defs.yearbound, defs.check; buffer = true)
    return _pool_x_edit!(pool -> _pool_x_apply!(pool, tk), ctx)
end

"""
    ldpool([ctx,] fname) -> Nothing

Load the variables of the text kernel file `fname` into the kernel pool, as
`ldpool_c`.

Unlike [`furnsh`](@ref), this call does not put the file in the list of loaded kernels:
[`ktotal`](@ref) does not count it and [`unload`](@ref) cannot remove it. Its
variables are direct edits of the pool, with the rules of [`pdpool`](@ref). A
`KERNELS_TO_LOAD` list in the file is not followed. A file whose name ends in `.json`
is read as a [text kernel in JSON](@ref "Text kernels in JSON").

Throws `SpiceError`:
- `:emptystring` if `fname` is empty;
- `:fileopenfailed` if the file does not exist;
- for a malformed assignment, the kind of CSPICE:
  - `:badvarassign` for an assignment without the form `NAME = value`, or with no
    values, as in `A = ( )`;
  - `:badvarname` for a name of more than 32 characters;
  - `:typemismatch` for strings and numbers in one variable, or for an empty string, as
    in `A = ''`;
  - `:numberexpected` for a value that is not a number;
  - `:badtimespec` for an `@` time that cannot be parsed;
- `:badkernel` for a malformed JSON kernel.

!!! warning "Difference from CSPICE"
    A malformed assignment leaves the pool unchanged. CSPICE keeps the assignments of
    the lines before the malformed one.

    A vector left open at the end with no value, as in `A = (`, deletes `A` and marks no
    agent for [`cvpool`](@ref). In CSPICE, `A` then has no values but [`gnpool`](@ref) still
    lists it, and some later calls, such as `dtpool` of `A`, signal an error. `A += (` with
    no value leaves a defined `A` unchanged, as in CSPICE. For an undefined `A`, it changes
    nothing; CSPICE then leaves `A` listed with no values.

# References

- [NAIF documentation of `ldpool_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/ldpool_c.html)
"""
function ldpool(ctx::SpiceContext, fname::AbstractString)
    _chkfstr("ldpool", "file name", fname)
    _isfile(fname) || throw(SpiceError(:fileopenfailed, "ldpool: could not open $fname"))
    defs = timedefaults(ctx)
    tk = parse_text_kernel(String(fname), defs.yearbound, defs.check)
    return _pool_x_edit!(pool -> _pool_x_apply!(pool, tk), ctx)
end

"""
    boddef([ctx,] name, code) -> Nothing

Define `name` as a name of the body with the NAIF ID `code`, as
`boddef_c`.

The pair has priority over the built-in names. A name or a code defined by the kernel
pool (`NAIF_BODY_NAME`, `NAIF_BODY_CODE`) or by the `bodies` of a loaded kernel in
memory or provider (see [`furnsh`](@ref), [`add_ephemeris!`](@ref)) keeps that
definition. The pair stays through [`furnsh`](@ref), [`unload`](@ref) and [`kclear`](@ref),
as in CSPICE. A lookup ignores letter case and blanks around the name;
[`bodc2n`](@ref) returns the name as given here, without the blanks around it. Only
the first 36 characters of a name count, as in CSPICE: a longer name is stored and
looked up by them.

Throws `SpiceError(:emptystring)` if `name` is the empty string,
`SpiceError(:blanknameassigned)` if it is blank, and `SpiceError(:badarg)` if `code` is
not a 32-bit integer.

# Examples
```jldoctest
julia> ctx = SpiceContext();

julia> boddef(ctx, "My Probe", -999);

julia> bodn2c(ctx, "my probe"), bodc2n(ctx, -999)
(-999, "My Probe")
```

# References

- [NAIF documentation of `boddef_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/boddef_c.html)
"""
function boddef(ctx::SpiceContext, name::AbstractString, code::Integer)
    _chkfstr("boddef", "body name", name)              # CHKFSTR of boddef_c
    nm = String(strip(name))
    isempty(nm) && throw(
        SpiceError(
            :blanknameassigned,
            "boddef: an attempt to assign the code $code to a blank string was made"
        )
    )
    id = _int32_arg(code, "body code")
    lock(ctx.lock) do
        old = KernelSet(ctx)
        # An earlier pair of the same name and code changes nothing once this one follows.
        nn = _body_norm(nm)
        defs = filter(d -> d[2] != id || _body_norm(d[1]) != nn, old.bodydefs)
        push!(defs, (nm, id))
        ks = build_kernelset(old.loaded, old.pooledited ? old.pool : nothing, defs, @atomic(ctx.timedefs), old.ektables; prev = old)
        @atomic ctx.ks = ks
    end
    return nothing
end

# --- Reads ---

"""
    expool([ctx,] name) -> Bool

Return `true` if `name` is a numeric variable of the kernel pool, as
`expool_c`.

A character variable gives `false`, as in CSPICE. Use [`dtpool`](@ref) to find a
variable of any type.

!!! warning "Difference from CSPICE"
    Blanks around `name` are ignored; CSPICE ignores only the trailing blanks and keeps
    the leading ones as part of the name.

Throws `SpiceError(:emptystring)` if `name` is the empty string.

# References

- [NAIF documentation of `expool_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/expool_c.html)
"""
function expool(ks::KernelSet, name::AbstractString)
    _chkfstr("expool", "variable name", name)     # CHKFSTR of expool_c
    return get(ks.pool, strip(name), nothing) isa Vector{Float64}
end

"""
    dtpool([ctx,] name) -> Union{Tuple{Int, Symbol}, Nothing}

Return `(n, type)`, the number of values and the type of the kernel-pool variable
`name`, as `dtpool_c`.

`type` is `:N` for numbers and `:C` for strings. The result is `nothing` if the
variable is not in the pool.

!!! warning "Difference from CSPICE"
    Blanks around `name` are ignored; CSPICE ignores only the trailing blanks and keeps
    the leading ones as part of the name.

Throws `SpiceError(:emptystring)` if `name` is the empty string.

# Examples
```jldoctest
julia> ctx = SpiceContext();

julia> pcpool(ctx, "NAMES", ["a", "b"]);

julia> dtpool(ctx, "NAMES"), dtpool(ctx, "ABSENT")
((2, :C), nothing)
```

# References

- [NAIF documentation of `dtpool_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/dtpool_c.html)
"""
function dtpool(ks::KernelSet, name::AbstractString)
    _chkfstr("dtpool", "variable name", name)     # CHKFSTR of dtpool_c
    v = get(ks.pool, strip(name), nothing)
    v === nothing && return nothing
    return length(v), v isa Vector{Float64} ? :N : :C
end

"""
    badkpv([ctx,] caller, name, comp, size, divby, type) -> Bool

Check the number of values and the type of the kernel-pool variable `name`, as
`badkpv_c`, and return `false` if they are as expected.

The number of values `n` must satisfy `n comp size`, where `comp` is one of the
operators of CSPICE, `"="`, `"<"`, `">"`, `"<="` and `"=>"` (not `">="` or `"=<"`);
trailing blanks of `comp` are ignored. `n` must also be a
multiple of `divby`; `divby = 0` fails for every variable, as in CSPICE. `type` is
`'N'` for numbers or `'C'` for strings; letter case is ignored. `caller` is the name
that starts the error messages. Blanks around `name` are ignored, as in
[`dtpool`](@ref); CSPICE ignores only the trailing ones.

CSPICE signals an error and returns `true` for a bad variable; this call throws, so
the result is always `false`.

Throws `SpiceError`:
- `:emptystring` if `caller`, `name` or `comp` is empty;
- `:variablenotfound` if the variable is not in the pool;
- `:unknowncompare` if `comp` is not one of the above;
- `:badvariablesize` if the number of values fails the comparison or is not a multiple
  of `divby`;
- `:badvariabletype` if the variable has the other type;
- `:invalidtype` if `type` is not `'N'` or `'C'`.

# Examples
```jldoctest
julia> ctx = SpiceContext();

julia> pdpool(ctx, "BODY399_RADII", [6378.1366, 6378.1366, 6356.7519]);

julia> badkpv(ctx, "MYPROG", "BODY399_RADII", "=", 3, 1, 'N')
false

julia> try
           badkpv(ctx, "MYPROG", "BODY399_RADII", "=>", 6, 1, 'N')
       catch err
           err.kind
       end
:badvariablesize
```

# References

- [NAIF documentation of `badkpv_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/badkpv_c.html)
"""
function badkpv(
        ks::KernelSet, caller::AbstractString, name::AbstractString,
        comp::AbstractString, size::Integer, divby::Integer, type::AbstractChar
    )
    for (arg, s) in (("caller", caller), ("name", name), ("comp", comp))
        _chkfstr("badkpv", arg, s)
    end
    return _badkpv(ks.pool, caller, name, comp, size, divby, type)
end

# `badkpv` on the pool dictionary, for the checks of a pool that is not yet in a
# `KernelSet` (`build_tk`); the arguments are not empty.
function _badkpv(
        pool::AbstractDict, caller::AbstractString, name::AbstractString,
        comp::AbstractString, size::Integer, divby::Integer, type::AbstractChar
    )
    v = get(pool, String(strip(name)), nothing)
    dim, class = v === nothing ? (0, :X) : (length(v), v isa Vector{Float64} ? :N : :C)
    class === :X && throw(
        SpiceError(
            :variablenotfound, "$caller: the kernel pool " *
                "variable '$name' is not currently present in the kernel pool"
        )
    )
    op = rstrip(comp, ' ')
    ok = op == "=" ? dim == size : op == "<" ? dim < size : op == ">" ? dim > size :
        op == "<=" ? dim <= size : op == "=>" ? dim >= size :
        throw(
            SpiceError(
                :unknowncompare, "$caller: the comparison operator '$comp' is " *
                "not a recognized value; the recognized values are '<', '<=', '=', '=>', '>'"
            )
        )
    ok || throw(
        SpiceError(
            :badvariablesize, "$caller: the kernel pool variable '$name' " *
                "is expected to have a number of components DIM such that DIM $op $size, but it " *
                "has $dim"
        )
    )
    # The rule of CSPICE: a division by zero is replaced by a ratio of 1.
    ratio = divby != 0 ? div(dim, divby) : 1
    divby * ratio == dim || throw(
        SpiceError(
            :badvariablesize, "$caller: the number of " *
                "components of the kernel pool variable '$name' is $dim, which is not divisible by $divby"
        )
    )
    t = _ucase(type)
    (t == 'C' || t == 'N') || throw(
        SpiceError(
            :invalidtype, "$caller: the expected type " *
                "'$type' of the kernel pool variable '$name' is neither 'C' nor 'N'"
        )
    )
    want = t == 'C' ? :C : :N
    class === want || throw(
        SpiceError(
            :badvariabletype, "$caller: the kernel pool " *
                "variable '$name' must be of type " * (
                t == 'C' ? "\"CHARACTER\"; it is numeric" :
                    "\"NUMERIC\"; it is character"
            )
        )
    )
    return false
end

"""
    gnpool([ctx,] name, start=1, room=typemax(Int)) -> Vector{String}

Return the names of the kernel-pool variables that match the template `name`, as
`gnpool_c`.

In the template `*` stands for any substring and `%` for any one character; letter
case is ignored. The result holds at most `room` names, from match number `start`.
The result is empty if nothing matches; there is no `found` flag.

!!! warning "Difference from CSPICE"
    `start` is a 1-based index; CSPICE uses a 0-based one. The matches are in
    ascending order of the name; CSPICE returns them in the order of its hash table.

Throws `SpiceError(:emptystring)` if `name` is the empty string and
`SpiceError(:badarraysize)` if `room < 1`.

# Examples
```jldoctest
julia> ctx = SpiceContext();

julia> pdpool(ctx, "BODY399_GM", [398600.4]); pdpool(ctx, "BODY301_GM", [4902.8]);

julia> gnpool(ctx, "BODY%%%_GM")
2-element Vector{String}:
 "BODY301_GM"
 "BODY399_GM"
```

# References

- [NAIF documentation of `gnpool_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/gnpool_c.html)
"""
function gnpool(ks::KernelSet, name::AbstractString, start::Integer = 1, room::Integer = typemax(Int))
    # CHKFSTR of gnpool_c, before the room check of gnpool_
    _chkfstr("gnpool", "template", name)
    room >= 1 || throw(
        SpiceError(
            :badarraysize, "the amount of room specified as " *
                "available for output was $room; the amount of room must be positive"
        )
    )
    t = String(strip(name))
    hits = sort!(String[k for k in keys(ks.pool) if _matchi(k, t)])
    # Compared before any conversion, so that a start or room of any integer type works
    start > length(hits) && return String[]
    first = start < 1 ? 1 : Int(start)
    return hits[first:min(length(hits), first + Int(min(room, length(hits))) - 1)]
end

"""
    szpool(name) -> Union{Int,Nothing}

Return the value of the kernel-pool size parameter `name` of CSPICE N0067, as
`szpool_c`, or `nothing` if `name` is not such a parameter.

The names are `MAXVAR`, `MAXVAL`, `MAXLIN`, `MAXCHR`, `MXNOTE`, `MAXLEN` and `MAXAGT`;
letter case and blanks are ignored. Of these limits the package has only `MAXLEN`
(32 characters in a variable name) and `MAXCHR` (80 characters in a string value). The
other values are reported for programs that read them and limit nothing here.

Throws `SpiceError(:emptystring)` if `name` is the empty string.

# References

- [NAIF documentation of `szpool_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/szpool_c.html)
"""
function szpool(name::AbstractString)
    _chkfstr("szpool", "parameter name", name)    # CHKFSTR of szpool_c
    key = _squeeze(name)
    for (k, v) in _POOL_X_SIZES
        k == key && return v
    end
    return nothing
end

"""
    stpool([ctx,] item, nth, contin) -> Union{String,Nothing}

Return string number `nth` of the character kernel-pool variable `item`, with
continued elements joined, as
`stpool_c`.

An element that ends with the continuation marker `contin` is joined with the next
element; the marker is removed and the text before it is kept. `nth` counts the joined
strings. The result is `nothing` if the variable is absent, is numeric, or has fewer
strings; this takes the place of the `found` flag.

!!! warning "Difference from CSPICE"
    `nth` is a 1-based index; CSPICE uses a 0-based one.
    Blanks around `item` are ignored; CSPICE ignores only the trailing blanks and keeps
    the leading ones as part of the name.

Throws `SpiceError(:emptystring)` if `item` or `contin` is the empty string.

# Examples
```jldoctest
julia> ctx = SpiceContext();

julia> pcpool(ctx, "PATH", ["/data/kernels/+", "spk/de440s.bsp", "other"]);

julia> stpool(ctx, "PATH", 1, "+"), stpool(ctx, "PATH", 2, "+"), stpool(ctx, "PATH", 3, "+")
("/data/kernels/spk/de440s.bsp", "other", nothing)
```

# References

- [NAIF documentation of `stpool_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/stpool_c.html)
"""
function stpool(ks::KernelSet, item::AbstractString, nth::Integer, contin::AbstractString)
    _chkfstr("stpool", "variable name", item)     # CHKFSTR of stpool_c, item then contin
    _chkfstr("stpool", "continuation marker", contin)
    v = get(ks.pool, String(strip(item)), nothing)
    v isa Vector{String} || return nothing
    mark = rstrip(contin, ' ')
    # A blank marker is one blank (RTRIM), which only a blank element ends in.
    m = isempty(mark) ? " " : mark
    s = pool_string_joined(v, nth, m)
    s === nothing && return nothing
    # `stpool_c` drops the trailing blanks; a blank string is one blank only at size 1.
    r = rstrip(s, ' ')
    isempty(r) || return String(r)
    return _stpool_size(v, nth, m) == 1 ? " " : ""
end

# The SIZE of `stpool_`: RTRIM counts a blank element that ends the string as one character.
function _stpool_size(v::Vector{String}, nth::Integer, mark::AbstractString)
    buf = IOBuffer()
    i = 1
    for _ in 1:(nth - 1)                 # invariant: i is the first element of string k + 1
        i = _joined_from(buf, v, i, mark)[2] + 1
    end
    str, last = _joined_from(buf, v, i, mark)
    return length(str) + (last <= length(v) && isempty(rstrip(v[last], ' ')))
end

# --- Watchers ---

"""
    swpool([ctx,] agent, names) -> Nothing

Watch the kernel-pool variables `names` for the agent `agent`, as
`swpool_c`. An agent is a name that the caller chooses.

After this call, and after every later change of one of the variables,
[`cvpool`](@ref) returns `true` once for `agent`. The names are added to the ones
that the agent watches already. A watch belongs to one context, and two contexts do
not see the watches of each other; CSPICE keeps one table of watches for the process.

Throws `SpiceError(:emptystring)` if `agent` is the empty string.

# Examples
```jldoctest
julia> ctx = SpiceContext();

julia> swpool(ctx, "MY_AGENT", ["BODY399_GM"]);

julia> cvpool(ctx, "MY_AGENT"), cvpool(ctx, "MY_AGENT")
(true, false)

julia> pdpool(ctx, "BODY399_GM", [398600.4]);

julia> cvpool(ctx, "MY_AGENT")
true
```

See also [`dwpool`](@ref), [`poolversion`](@ref).

# References

- [NAIF documentation of `swpool_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/swpool_c.html)
"""
function swpool(ctx::SpiceContext, agent::AbstractString, names::AbstractVector{<:AbstractString})
    _chkfstr("swpool", "agent name", agent)       # CHKFSTR of swpool_c
    a = String(strip(agent))
    lock(ctx.lock) do
        watched = get!(() -> String[], ctx.watch.agents, a)
        for n in names
            s = String(strip(n))
            s in watched || push!(watched, s)
        end
        push!(ctx.watch.notify, a)
    end
    return nothing
end

"""
    cvpool([ctx,] agent) -> Bool

Return `true` if a variable that `agent` watches changed since the last call for that
agent, or since [`swpool`](@ref), as
`cvpool_c`.

A change marks the agents that watch the variable, and this call clears the mark of
`agent`. These calls mark the agents, as in CSPICE:
- an assignment of a text kernel by [`furnsh`](@ref), [`ldpool`](@ref) or
  [`lmpool`](@ref), also when the value does not change, except a vector left open at
  the end of the text;
- [`pdpool`](@ref), [`pcpool`](@ref) and [`pipool`](@ref), also when the value does
  not change;
- [`dvpool`](@ref) of a variable that exists;
- the `furnsh` of a meta-kernel, for the variables `KERNELS_TO_LOAD`, `PATH_SYMBOLS`
  and `PATH_VALUES` that it deletes;
- [`clpool`](@ref), [`kclear`](@ref) and the [`unload`](@ref) of a text kernel, for
  every agent that has a watch.

The load or the unload of a binary kernel marks no agent. An agent without a watch
gives `false`.

Throws `SpiceError(:emptystring)` if `agent` is the empty string.

# References

- [NAIF documentation of `cvpool_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/cvpool_c.html)
"""
function cvpool(ctx::SpiceContext, agent::AbstractString)
    _chkfstr("cvpool", "agent name", agent)       # CHKFSTR of cvpool_c
    a = String(strip(agent))
    return lock(ctx.lock) do
        a in ctx.watch.notify || return false
        delete!(ctx.watch.notify, a)
        return true
    end
end

"""
    dwpool([ctx,] agent) -> Nothing

Delete the watches of `agent`, as the SPICELIB routine
`DWPOOL`.

After this call, [`cvpool`](@ref) returns `false` for `agent` until a new
[`swpool`](@ref). For an agent that has no watch, the call changes nothing. An empty
`agent` is accepted: CSPICE N0067 has no C function for this routine, so nothing checks
for the empty string.

Throws `SpiceError(:updatepending)` if `agent` has a mark that [`cvpool`](@ref) has not
cleared; the watches are then kept.

# Examples
```jldoctest
julia> ctx = SpiceContext();

julia> swpool(ctx, "MY_AGENT", ["BODY399_GM"]);

julia> cvpool(ctx, "MY_AGENT");

julia> dwpool(ctx, "MY_AGENT");

julia> pdpool(ctx, "BODY399_GM", [398600.4]);

julia> cvpool(ctx, "MY_AGENT")
false
```

# References

- [NAIF documentation of `dwpool`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/FORTRAN/spicelib/dwpool.html)
"""
function dwpool(ctx::SpiceContext, agent::AbstractString)
    a = String(strip(agent))
    lock(ctx.lock) do
        a in ctx.watch.notify && throw(
            SpiceError(
                :updatepending,
                "Could not delete AGENT $a from the watch symbol table because AGENT is " *
                    "associated with at least one updated kernel variable."
            )
        )
        delete!(ctx.watch.agents, a)
    end
    return nothing
end

"""
    poolversion([ctx]) -> Int

Return the number of changes of the kernel pool of `ctx` since the context was made.
This call has no CSPICE counterpart.

Keep the value and compare it later to find out whether the pool changed. A call
counts once if the pool after it differs from the pool before it. A call that leaves
every variable with the values it had does not count, even when it marks agents for
[`cvpool`](@ref), as [`pdpool`](@ref) does when it writes the same values.

# Examples
```jldoctest
julia> ctx = SpiceContext();

julia> v = poolversion(ctx);

julia> pdpool(ctx, "A", [1.0]);

julia> poolversion(ctx) - v
1
```

See also [`swpool`](@ref), [`cvpool`](@ref).
"""
poolversion(ctx::SpiceContext) = @atomic ctx.watch.version

# --- Context and default-context forms ---

@_default_context_form pdpool(name::AbstractString, values::AbstractVector{<:Real})
@_default_context_form pipool(name::AbstractString, ivals::AbstractVector{<:Integer})
@_default_context_form pcpool(name::AbstractString, cvals::AbstractVector{<:AbstractString})
@_default_context_form dvpool(name::AbstractString)
@_default_context_form clpool()
@_default_context_form lmpool(cvals::AbstractVector{<:AbstractString})
@_default_context_form ldpool(fname::AbstractString)
@_default_context_form boddef(name::AbstractString, code::Integer)
@_default_context_form swpool(
    agent::AbstractString, names::AbstractVector{<:AbstractString}
)
@_default_context_form cvpool(agent::AbstractString)
@_default_context_form dwpool(agent::AbstractString)
@_default_context_form poolversion()
for f in (:expool, :dtpool)
    @eval @_context_forms $f(name::AbstractString)
end
@_context_forms gnpool(
    name::AbstractString, start::Integer = 1, room::Integer = typemax(Int)
)
@_context_forms stpool(item::AbstractString, nth::Integer, contin::AbstractString)
@_context_forms badkpv(
    caller::AbstractString, name::AbstractString, comp::AbstractString, size::Integer,
    divby::Integer, type::AbstractChar
)
