# The error type of the package and the registry of its kinds.

"""
    Almanac.ERROR_KINDS

The kinds of [`SpiceError`](@ref) that the package can throw, as a sorted tuple of
symbols.

Use it to check a kind that a handler tests: `:spkinsuffdata in Almanac.ERROR_KINDS`. A
`SpiceError` with a kind that is not in the tuple cannot be constructed, so a comparison
with such a kind is never true.
"""
const ERROR_KINDS = (
    :arraysizemismatch, :arraytoosmall, :avaloutofrange, :axisunderflow, :badaction,
    :badarg, :badarraysize, :badattribute, :badattributes, :badaxislength, :badaxisnumbers,
    :badboresightspec, :badboundary, :badcoarsevoxscale, :badcolumdecl, :badcolumndecl,
    :badcommentarea, :badcoordbounds, :baddaf, :baddascommentarea,
    :baddasdirectory, :baddefaultvalue, :baddescrtimes, :baddimensions, :baddirection,
    :baddladescriptor, :badeccentricity, :badendpoints, :badleapseconds,
    :badfinevoxelscale, :badframe, :badframeclass, :badframecount,
    :badframespec, :badframespec2, :badgeometry, :badgm, :badindex, :badinitstate,
    :badkernel, :badlatitudebounds, :badlatituderange, :badlatusrectum, :badlimblocusmix,
    :badlongituderange, :badmeanmotion, :badmeccentricity, :badmethodsyntax, :badmsemimajor,
    :badnumber, :badorbit, :badpartnumber, :badpeccentricity, :badperiapsevalue,
    :badplatecount, :badpriorityspec, :badquatsign, :badradius, :badradiuscount,
    :badrecordcount, :badrefvectorspec, :badsemiaxis, :badsemilatus, :badsourceradius,
    :badstoptime, :badsubscript, :badsurfacemap, :badtermlocusmix, :badtimebounds,
    :badtimecase, :badtimeitem, :badtimespec, :badtimestring, :badtimetype, :badtle,
    :badtypeshapecombo, :badvarassign, :badvariablesize, :badvariabletype,
    :badvarname, :badvector, :badvertexcount, :badvertexindex, :badwindowsize,
    :barraytoosmall, :barycenterephem, :barycenteridcode, :blankfilename, :blankfiletype, :blanknameassigned,
    :bodiesnotdistinct, :bodyandcentersame, :boresightmissing, :boundarymissing,
    :boundarytoobig, :boundsdisagree, :boundsoutoforder, :buffertoosmall, :bug,
    :cantfindframe, :cantgetrotationtype, :cellarraytoosmall, :celltoosmall, :cknonexistrec,
    :ckunknowndatatype, :ckwrongdatatype, :coarsegridoverflow, :columnstoredtwice,
    :columntoosmall, :competingepochspec, :competingframespec, :coordsysnotrec, :countmismatch, :counttoolarge,
    :coveragegap, :crossanglemissing, :dafbeggtend, :daffrnotfound, :dafillegwrite, :dafinvalidaccess,
    :dafinvalidparams, :dafnegaddr, :dafnewconflict, :dafnoresv, :dafnosearch,
    :dafnosuchhandle, :dafwritefail, :dasfilereadfailed, :dasinvalidaccess,
    :dasnosuchaddress, :dasnosuchhandle, :dasnotempty, :daswritefail, :degeneratecase,
    :degenerateinterval, :degeneratesurface, :degreeoutofrange, :dependentvectors,
    :difflinetoolarge, :difflinetoosmall, :dividebyzero, :dskdatanotfound, :dtoutofrange,
    :eccoutofbounds, :eccoutofrange, :ekcolnummismatch, :ekmissingcolumn, :eknosegments,
    :emptysegment, :emptystring, :endpointsmatch, :evecoutofrange, :facenotfound, :filarchmismatch,
    :fileisnotspk, :filenotfound, :fileopenconflict, :fileopenfail, :fileopenfailed, :filereadfailed,
    :fovtoowide, :framechain, :framedatanotfound, :framedeferror, :frameidnotfound,
    :frameinfonotfound, :framemissing, :framenamenotfound, :ftpxfererror, :gridtoolarge,
    :idcodenotfound, :idstringtoolong, :illegalcharacter, :immutablevalue,
    :incompatiblescale, :incompatibleunits, :incompleteframe, :indexoutofrange,
    :inputoutofbounds, :inputstoolarge, :insidebody, :insufficientangles, :intindextoosmall,
    :intlennotpos, :intoutofrange, :invalidaddress, :invalidangle, :invalidarchtype, :invalidargument,
    :invalidaxis, :invalidaxislength, :invalidconststep, :invalidcount, :invaliddatatype,
    :invaliddegree, :invaliddescrtime, :invaliddimension, :invalidelements, :invalidellipse,
    :invalidendpntspec, :invalidepoch, :invalidfiletype, :invalidfixref, :invalidformat, :invalidfov,
    :invalidframe, :invalidframedef, :invalidgeometry, :invalidindex, :invalidlimbtype,
    :invalidlocus, :invalidlonextent, :invalidmetadata, :invalidmethod, :invalidname, :invalidnode,
    :invalidnumint, :invalidnumints, :invalidnumrec, :invalidocctype, :invalidoperation,
    :invalidoption, :invalidplane, :invalidradii, :invalidradius, :invalidrefframe,
    :invalidrollstep, :invalidsclkrate, :invalidsclkstring, :invalidsclktime,
    :invalidsearchstep, :invalidselection, :invalidshadow, :invalidshape,
    :invalidshapecombo, :invalidsize, :invalidstarttime, :invalidstate, :invalidstep,
    :invalidstepsize, :invalidsublist, :invalidsubtype, :invalidtarget, :invalidtermtype,
    :invalidtimeformat, :invalidtimestring, :invalidtolerance, :invalidtype, :invalidvalue, :invalidvertex,
    :irfnotrec, :itemnotfound, :kernelvarnotfound, :lowerboundtoolow, :malformedsegment, :missingdata,
    :missingframevar, :missingkpv, :missingtimeinfo, :missingvalue, :namesnotresolved,
    :noclass, :noconverg, :noconvergence, :nocurrentarray, :nodetoofull, :nodsksegments,
    :noframe, :noframeconnect, :noframedata, :noframeinfo, :nofreenodes, :nointerval, :noleapseconds,
    :noloadeddskfiles, :noloadedfiles, :nomoreroom, :nonconicmotion, :nonemptyentry, :nonemptytree,
    :nonpositiveaxis, :nonpositivemass, :nonpositiveradius, :nonpositivescale,
    :nonpositivevalue, :nonpospacketsize, :nonprintablechars, :nonprintingchar, :nonprintingchars, :nopartition,
    :nosegmentsfound, :noseparation, :nosuchfile, :nosuchhandle, :notarotation,
    :notcomputable, :notdisjoint, :notindexed, :notinpart, :notranslation, :notrecognized,
    :notsupported, :numberexpected, :numcoeffsnotpos, :numericoverflow, :numpacketsnotpos, :numpartsunequal,
    :numstatesnotpos, :objectstooclose, :orbitdecay, :outofrange, :outofroom,
    :partialframespec, :pathmismatch, :pckkrectoolarge, :platelisttoosmall, :pointeroutofrange, :pointnotfound,
    :pointnotinsegment, :pointnotonsurface, :pointoffsurface, :pointonzaxis, :pointtoosmall,
    :ptrarraytoosmall, :querynotparsed, :radiioutoforder, :rayiszerovector, :recordnotfound,
    :recursiontoodeep, :recursiveloading, :refanglemissing, :refvectormissing,
    :segidtoolong, :segmentnotopen, :shapemissing, :shapenotsupported, :sizemismatch,
    :spkinsuffdata, :spkinvalidoption, :spknotasubset, :spkrectoolarge, :spkstructureerror,
    :spktypenotsupp, :suborbital, :subpointnotfound, :syntaxerror, :tablenotloaded,
    :timeconflict, :timeoutofbounds, :timesdontmatch, :timesoutoforder, :timezoneerror,
    :toofewpackets, :toofewplates, :toofewstates, :toofewvertices, :toomanyconjunctions,
    :toomanyhits, :toomanysurfaces, :transferfile, :typemismatch, :typenotsupported, :unallocatednode,
    :undefinedframe, :uninitialized, :uninitializedvalue, :unitsmissing, :unitsnotrec,
    :unknownbff, :unknownckmeta, :unknowncompare, :unknownfilarc, :unknownframe,
    :unknownframespec, :unknownframetype, :unknownkerneltype, :unknownmode, :unknownspktype, :unknownsystem,
    :unmatchendpts, :unnaturalrelation, :unorderedrefs, :unorderedtimes, :unparsedtime,
    :unrecognizedtype, :unresolvednames, :unresolvedtimes, :unsupportedbff,
    :unsupportedspec, :updatepending, :valueoutofrange, :variablenotfound, :varnametoolong, :vectortoobig,
    :vertexnotingrid, :workspacetoosmall, :wrongarchitecture, :wrongdatatype, :wrongsegment,
    :yearoutofrange, :zeroboresight, :zeroboundsextent, :zeroframeid, :zerolengthcolumn,
    :zeroposition, :zeroquaternion, :zerostep, :zerovector, :zerovelocity,
)

# The check is not inlined, so that a throw site in a numeric kernel stays one call.
@noinline function _check_kind(kind::Symbol)
    kind in ERROR_KINDS || throw(ArgumentError(":$(String(kind)) is not in Almanac.ERROR_KINDS"))
    return kind
end

"""
    SpiceError <: Exception
    SpiceError(kind::Symbol, msg) -> SpiceKindError

The abstract type of the exceptions that the package throws for a call that fails. Its
subtypes are [`SpiceKindError`](@ref), which most failures throw, and
[`SpkInsufficientDataError`](@ref), which a call throws for missing SPK data.

Every subtype has the fields `kind` and `msg`. `kind` is a short symbol that names the
failure, such as `:spkinsuffdata`, `:kernelvarnotfound` or `:badarg`; test it to handle
one failure. `msg` is the text for a person. The constructor returns a
`SpiceKindError`. In the docstrings, `SpiceError(:x)` means a `SpiceError` of either
subtype whose `kind` is `:x`.

A kind is the short error message of the CSPICE routine that the call ports (the name in
parentheses of a CSPICE error), in lower case: `:kernelvarnotfound` for
`SPICE(KERNELVARNOTFOUND)`. Sibling calls can therefore
report one failure with different kinds, as in CSPICE: a file that does not exist is
`:nosuchfile` in `furnsh` and `:filenotfound` in `spkobj`. Test the kinds that the
docstring of the call lists. A call throws `:emptystring` for an empty string argument
where its C function in CSPICE does, in most calls before any other check. Not every
docstring lists this kind. A failure that CSPICE does not check has a kind of this
package, mainly `:badarg` for an argument of the wrong size or type, or for an integer
ID outside the 32-bit range of the `SpiceInt` of CSPICE.
[`Almanac.ERROR_KINDS`](@ref) lists every kind; a kind that is not in the list cannot be
constructed.

A call that has a `found` flag in CSPICE returns `nothing` where CSPICE sets the flag to
false, except the calls that [Kernels, contexts and the kernel pool](@ref) lists, such
as [`gdpool`](@ref), which throws `SpiceError(:kernelvarnotfound)` as the example shows.

# Examples
```jldoctest
julia> try
           gdpool(SpiceContext(), "NO_SUCH_VARIABLE")
       catch err
           err isa SpiceError ? err.kind : rethrow()
       end
:kernelvarnotfound
```

See also [`SpkInsufficientDataError`](@ref).
"""
abstract type SpiceError <: Exception end

"""
    SpiceKindError <: SpiceError

A [`SpiceError`](@ref) that carries no data but its `kind` and its `msg`.

Most failures throw this type. Catch `SpiceError` and test `kind`; the name of this type
is needed only to tell it from a subtype with more fields.
"""
struct SpiceKindError <: SpiceError
    kind::Symbol
    msg::String
    SpiceKindError(kind::Symbol, msg::AbstractString) = new(_check_kind(kind), msg)
end
SpiceError(kind::Symbol, msg::AbstractString) = SpiceKindError(kind, msg)

"Throw `SpiceError(kind, msg)` from a call that is not inlined, so that a throw site in a numeric kernel stays one call."
@noinline _throw_spice(kind::Symbol, msg::AbstractString) = throw(SpiceError(kind, msg))

"""
    SpkInsufficientDataError <: SpiceError

The [`SpiceError`](@ref) of a call for a state that the loaded SPK data cannot give.

[`spkezr`](@ref) and every call that reads the SPK segments of the loaded kernels throw
it.

| Field | Meaning |
|---|---|
| `kind` | `:spkinsuffdata`, or `:noloadedfiles` if no SPK file is loaded |
| `msg` | text for a person; it lists the coverage of `body` |
| `target`, `observer` | NAIF ID codes of the two bodies of the call |
| `et` | epoch of the missing data, seconds past J2000 TDB |
| `body` | ID code of the body whose data are missing, or `nothing` if it is not known |
| `loaded` | `true` if the loaded files hold `body` at other epochs than `et` |

`loaded` tells an epoch outside the data (`true`) from a body that is in no loaded file
(`false`). With an aberration correction, `et` is the epoch of the lookup that failed,
which differs from the epoch of the call by the light time. `body` is `nothing` with no
SPK file loaded. The ephemeris tables
throw a [`SpiceKindError`](@ref) with the kind `:spkinsuffdata` for an epoch outside
the table.

# Examples
```jldoctest
julia> err = try
           spkezr(SpiceContext(), 301, 0.0, "J2000", "NONE", 399)
       catch e
           e
       end;

julia> err isa SpkInsufficientDataError
true

julia> (err.kind, err.target, err.observer, err.et, err.body)
(:noloadedfiles, 301, 399, 0.0, nothing)
```
"""
struct SpkInsufficientDataError <: SpiceError
    kind::Symbol
    msg::String
    target::Int
    observer::Int
    et::Float64
    body::Union{Nothing, Int}
    loaded::Bool
    function SpkInsufficientDataError(
            kind::Symbol, msg::AbstractString, target::Integer,
            observer::Integer, et::Real, body::Union{Nothing, Integer}, loaded::Bool
        )
        @assert kind === :spkinsuffdata || kind === :noloadedfiles
        @assert !loaded || body !== nothing
        return new(_check_kind(kind), msg, target, observer, et, body, loaded)
    end
end

Base.showerror(io::IO, e::SpiceError) = print(io, "SpiceError(", e.kind, "): ", e.msg)
Base.showerror(io::IO, e::SpkInsufficientDataError) =
    print(io, "SpkInsufficientDataError(", e.kind, "): ", e.msg)

# The CHKFSTR check of the C interface of CSPICE: an empty string is SPICE(EMPTYSTRING).
# `what` names the argument. An integer code in place of a name needs no check.
@inline function _chkfstr(who::AbstractString, what::AbstractString, s::AbstractString)
    isempty(s) && throw(SpiceError(:emptystring, "$who: the $what is empty"))
    return nothing
end
@inline _chkfstr(::AbstractString, ::AbstractString, ::Integer) = nothing

# The check of a file name argument in the C interface of CSPICE: an empty string is
# SPICE(EMPTYSTRING) in the wrapper, a blank one SPICE(BLANKFILENAME) in the routine.
@inline function _chk_filename(who::AbstractString, path::AbstractString)
    _chkfstr(who, "file name", path)
    _chk_blankname(who, path)
    return nothing
end

# The SPICELIB part of `_chk_filename`: SPICE(BLANKFILENAME) for a blank name.
@inline function _chk_blankname(who::AbstractString, path::AbstractString)
    _isblank(path) && throw(SpiceError(:blankfilename, "$who: the file name is blank"))
    return nothing
end

# `isfile`, with a path that the system cannot look up (a name that is too long) taken as
# absent; `isfile` throws an `IOError` for it, a type that Base does not make public.
function _isfile(path::AbstractString)
    try
        return isfile(path)
    catch e
        e isa InterruptException && rethrow()
        return false
    end
end

# True for the errors of the file system and of I/O, which the file calls report as a
# `SpiceError`; any other error (an interrupt, a fault of the code) passes through.
_io_failure(e) = e isa SystemError || e isa Base.IOError

# The text of a caught error `e` for a `SpiceError`: `showerror` for an I/O error and an
# `ArgumentError`, else the name of its type. The type of `e` is unknown where it is
# caught, so `showerror(io, e)` would be a dynamic call.
function _error_text(@nospecialize(e))
    e isa SystemError && return string("SystemError: ", e.prefix, ": ", Libc.strerror(e.errnum))
    e isa Base.IOError && return sprint(showerror, e)
    if e isa ArgumentError
        msg = e.msg
        msg isa String && return string("ArgumentError: ", msg)
    end
    return string(nameof(typeof(e)))
end

# `open(path, "r")` of a kernel, with a failure of the system open as SPICE(FILEOPENFAILED)
# (a file that the process may not read) or SPICE(FILENOTFOUND) (a file that is gone).
function _open_read(path::AbstractString, who::AbstractString)
    try
        return open(path, "r")
    catch e
        _io_failure(e) || rethrow()
        _isfile(path) || throw(SpiceError(:filenotfound, "$who: no such file: $path"))
        throw(SpiceError(:fileopenfailed, "$who: cannot open $path: $(_error_text(e))"))
    end
end
function _open_read(f, path::AbstractString, who::AbstractString)
    io = _open_read(path, who)
    try
        return f(io)
    finally
        close(io)
    end
end

"True if `x` is in the range of the 32-bit integers, the `SpiceInt` of CSPICE."
@inline _fits_int32(x::Real) = typemin(Int32) <= x <= typemax(Int32)

"""
    _int32_arg(x::Integer, what::String = "ID") -> Int32

Return `x` as an `Int32`. Throws `SpiceError(:badarg)` if `x` is outside the range of
32-bit integers, the `SpiceInt` of CSPICE, which no call of CSPICE can receive. `what`
names the argument in the message. Does not allocate unless it throws.
"""
@inline function _int32_arg(x::Integer, what::String = "ID")
    _fits_int32(x) || _int32_arg_error(x, what)
    return x % Int32
end
@noinline _int32_arg_error(x::Integer, what::String) = throw(
    SpiceError(:badarg, "the $what $x is outside the range of 32-bit integers")
)

"`_int32_arg(x, what)` for an integer `x`; any other argument (a name) as it is."
@inline _int32_arg_or(x::Integer, what::String = "ID") = _int32_arg(x, what)
@inline _int32_arg_or(x, ::String = "ID") = x

"`_int32_arg_or` of each element of the collection `xs`."
@inline function _int32_args(xs, what::String = "ID")
    for x in xs                          # invariant: the integers before `x` are 32-bit
        _int32_arg_or(x, what)
    end
    return nothing
end

"""
    _seg_int32(x => what, ...) -> Nothing

`_int32_arg_or(x, what)` of each pair, in order: throws `SpiceError(:badarg)` for the
first integer `x` that is not a 32-bit integer, and skips a name in place of an ID.
"""
@inline function _seg_int32(args::Pair...)
    foreach(p -> _int32_arg_or(p.first, p.second), args)
    return nothing
end
