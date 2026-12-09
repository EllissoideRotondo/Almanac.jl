# API differences

Almanac.jl keeps the names and the units of CSPICE N0067, its numerical results to
rounding ([Validation](@ref) gives the differences), and its
argument order with the few exceptions below. It departs from CSPICE where the C
interface relies on hidden state, on output arguments or on arguments that only manage
C memory.

The docstring of each ported routine links to its NAIF page, the `_c` page of CSPICE or,
for a Fortran routine that CSPICE does not wrap, the SPICELIB page. That page is the full
specification; the docstring gives the Julia signature, the units and what differs.

## Names, arguments and results

- **Names.** The `_c` suffix is dropped: `spkezr_c` is [`spkezr`](@ref). A call that
  changes a cell, a window or an array of the caller ends in `!`, as [`wninsd!`](@ref).
  The writers keep the CSPICE names: `spkw05(handle, ...)` adds to the file of
  `handle`.
- **Results** are returned. Several results come back as a tuple:
  `state, lt = spkezr(...)`. The exceptions end in `!` and fill a container that the
  caller passes first: the cells below, the windows, and [`dskxv!`](@ref), which writes
  the intercepts into arrays of the caller so that it does not allocate.
- **Arrays.** Vectors and matrices are returned as `SVector` and `SMatrix` of
  StaticArrays.jl. Inputs can be any `AbstractVector` or `AbstractMatrix`.

- **Strings** are returned as a `String`, so no call takes a string length.
- **Memory arguments.** Counts, sizes, `room` and workspaces, which serve only C
  memory, are absent: [`gdpool`](@ref) takes only the name of the variable, and
  [`gfdist`](@ref) has no `nintvls`.
- **Kernel pool names** are compared without the blanks around them:
  `gdpool(" BODY399_RADII")` finds `BODY399_RADII`, and a blank name is refused with
  `SpiceError(:badvarname)`. CSPICE keeps leading blanks as part of the name and stores
  a blank name.
- **Indices** count from 1, where CSPICE counts from 0: window intervals, EK rows.
- **EK column attributes.** The `strlen` of an [`EKColumnAttr`](@ref) is 0 for a column
  that is not of type `:CHR`, where CSPICE gives 1.
- **Cells.** A CSPICE cell becomes a `Vector`, sorted and without duplicates when it is
  a set, or a [`Window`](@ref); neither has a declared size. The calls that fill one
  ([`spkobj!`](@ref), [`spkcov!`](@ref), [`ckobj!`](@ref), [`ckcov!`](@ref),
  [`pckfrm!`](@ref), [`pckcov!`](@ref), [`dskobj!`](@ref), [`dsksrf!`](@ref)) take it
  first, where CSPICE takes it last; SPICE.jl also puts it first, except in `ckobj!` and
  `ckcov!`.

### Allocation

The state and rotation calls ([`spkezr`](@ref), [`spkpos`](@ref), [`spkder`](@ref),
[`pxform`](@ref), [`sxform`](@ref), [`pxder`](@ref)) allocate nothing for a `Float64`
epoch, with integer IDs or with names in any case. A call that throws allocates, and so
does a chain of more than 10 SPK segments from a body to the common center.

## Contexts in place of global state

Loaded kernels, the kernel pool and settings such as [`timdef`](@ref) belong to a
[`SpiceContext`](@ref), not to the process. A call that needs them takes a context as
an optional first argument, written `[ctx,]` in the reference, and uses
[`default_context`](@ref) without one. A call that fills a container takes the context
after it, as in `dskxv!(xptarr, fndarr, [ctx,] ...)`; [`add_ephemeris!`](@ref)
and [`add_frame!`](@ref) take their function first. Every call that reads kernel data
also accepts a [`KernelSet`](@ref), the immutable snapshot of a context that
`KernelSet(ctx)` returns, in place of the context; the
calls that change a context or set or read one of its settings take only a context.
[Contexts and threads](@ref) shows contexts in use.

## Errors and `found` flags

- A call that fails throws a [`SpiceError`](@ref), in place of setting the error flag
  of CSPICE. Most failures throw its subtype [`SpiceKindError`](@ref).
  `SpiceError(:x)` in the docstrings means an error of either subtype whose `kind` is
  `:x`. The `kind` is the CSPICE short message as a lower-case symbol
  (`SPICE(INVALIDDEGREE)` is `:invaliddegree`), and its `msg` is the text. Conditions
  that CSPICE does not check have kinds of Almanac.jl, such as `:badarg`.
  [`Almanac.ERROR_KINDS`](@ref) lists every kind.
- An epoch that is NaN or infinite throws `SpiceError(:badarg)` in the state, rotation
  and geometry calls ([`spkezr`](@ref), [`pxform`](@ref), [`spkcvo`](@ref), ...), where
  CSPICE has no check.
- A semi-axis of an ellipsoid that is NaN throws `SpiceError(:badaxislength)` in the
  ellipsoid calls ([`nearpt`](@ref), [`surfpt`](@ref), ...) and in [`dskrb2`](@ref) for
  the planetodetic system, where CSPICE tests only `<= 0` and returns NaN results.
- An integer argument that CSPICE takes as a 32-bit `SpiceInt` (a body, frame,
  instrument, clock or surface ID, a frame class, the count of comment characters or
  reserved records of a new file) throws `SpiceError(:badarg)` outside the range of
  `Int32`, which no call of CSPICE can receive.
- A [`furnsh`](@ref) that fails leaves the context unchanged. When a file of a
  meta-kernel fails, CSPICE keeps the meta-kernel, the files loaded before that one,
  and the variables `KERNELS_TO_LOAD`, `PATH_SYMBOLS` and `PATH_VALUES` in the pool.
- A malformed assignment in [`ldpool`](@ref) or [`lmpool`](@ref) leaves the pool
  unchanged. CSPICE keeps the assignments of the lines before the malformed one.
- CSPICE loads at most 5300 files in all (`SPICE(NOMOREROOM)`). Almanac has no such
  limit; only a meta-kernel that would load more than 5300 files with itself throws
  `SpiceError(:nomoreroom)`, which ends a list that its own files extend.
- [`furnsh`](@ref) checks the segment addresses of an SPK, PCK or CK file at the load
  and throws `SpiceError(:baddaf)` for addresses that are reversed or outside the file.
  CSPICE loads such a file and reads the addresses only at a query. For an old
  `NAIF/DAF` file, the type is first decided as CSPICE decides it, with the words
  that the file does not hold read as zeros, so the kind is `:baddaf` there too.
- Because each kind is that of the routine a call ports, two calls can report one
  failure with different kinds, as in CSPICE; [`SpiceError`](@ref) gives examples.
- Missing SPK data throw the subtype [`SpkInsufficientDataError`](@ref), whose fields
  name the bodies and the epoch, and say whether the missing body has data at other
  epochs.
- A call that has a `found` flag in CSPICE returns `nothing` when nothing is found:
  [`bodn2c`](@ref) for an unknown name, [`ckgp`](@ref) without pointing data. The
  pool readers [`gdpool`](@ref), [`gcpool`](@ref) and [`gipool`](@ref) are the
  exception: they return the values themselves, so they have no `found` flag and throw
  `SpiceError(:kernelvarnotfound)` for a missing variable. [`expool`](@ref) and
  [`dtpool`](@ref) test first.
- [`ekfind`](@ref) and [`ekpsel`](@ref) throw `SpiceError(:invalidquery)` with the
  message of CSPICE for a query that is not valid, where `ekfind_c` and `ekpsel_c`
  return an error flag and a message.

## File handles and files open for write

- A file handle is an object, a [`DAFHandle`](@ref) or a [`DASHandle`](@ref), passed
  to every call. No call acts on a hidden "current" file.
- A file open for write can also be read, by [`dafopr`](@ref), [`dasopr`](@ref),
  [`ekopr`](@ref) or [`furnsh`](@ref), which CSPICE refuses (`RWCONFLICT`). A reader
  sees a valid file, because a DAF array is complete before its summary is written and
  a DAS file changes on disk only at [`dascls`](@ref).
- A loaded kernel can be opened for write, for instance by [`spkopa`](@ref). A context
  sees only the segments written before it loaded the file, so it sees new segments
  only after it loads the file again. [`dafac`](@ref) and [`dafdc`](@ref) move the data
  of the file in place, as CSPICE does, unless a context has the file loaded or a read
  handle of [`dafopr`](@ref) has it open; they then write a copy of the file, with its mode, beside it and rename the copy over it, so the
  context or the reader keeps the data that it read. [`dascls`](@ref) does the same while a read
  handle or a context maps the file. The replacement needs a writable directory, and
  Windows can refuse to replace a mapped file; the call then throws
  `SpiceError(:dafwritefail)` or `SpiceError(:daswritefail)` and leaves the file as it
  was. A second write open of one file throws `SpiceError(:fileopenconflict)`.
- [`dafgda`](@ref) throws `SpiceError(:filereadfailed)` for a range outside the file and
  returns the doubles of a last record that the file holds in part; CSPICE returns zeros.
- [`dafgsr`](@ref) throws `SpiceError(:dafinvalidparams)` unless
  `1 <= first <= last <= 128`; CSPICE does not check the range and limits it to `1:128`.
- The SPK, CK and binary PCK segment writers check the handle (`:dafnosuchhandle` for a
  closed handle, `:dafinvalidaccess` for one open for reading) before the checks of
  the data: the SPK and CK writers right after the checks of their strings, the binary
  PCK writer after the frame and the times. SPICELIB checks it last,
  when `dafbna` starts the segment, so for an input with several faults the kind can
  differ from that of CSPICE.
- [`dasllc`](@ref) is [`dascls`](@ref): it segregates the file of a write handle, which
  `dasllc_c` does not.

## No state between calls

CSPICE keeps buffers and the results of earlier searches between calls, for speed.
Almanac.jl keeps none, so a query is a function of the loaded kernels and of its
arguments only, with three consequences.

- **Threads.** Queries take no lock, and kernels can be loaded while other threads
  query; see [Contexts and threads](@ref).
- **Settings.** [`timdef`](@ref), [`tsetyr`](@ref), [`tparch`](@ref),
  [`gfstol`](@ref) and [`dskstl`](@ref) change a context, not the process. The value
  set by `gfstol` is the default of the `tol` keyword of every search.
- **Repeatable answers.** Some CSPICE results depend on an earlier call: `ckgp` right
  after `ckgpav` on overlapping segments, the dates of a text kernel loaded after
  certain `str2et` calls, a frame name known only from `FRAME_<id>_NAME` (which
  `namfrm` finds after `frinfo` has read the frame), or the four padding bytes of a binary PCK segment summary,
  which CSPICE fills from the last SPK or CK summary it handled. Almanac.jl always
  returns what CSPICE returns in a new process.

## Porting from SPICE.jl

SPICE.jl returns results, ends mutating calls in `!`, returns `nothing` for a failed
lookup and counts from 1, as Almanac.jl does. A program written for SPICE.jl changes in
these places:

- Results are static arrays, which cannot be changed in place.
- The error type is `Almanac.SpiceError`, with its `kind` field, not
  `SPICE.SpiceError`.
- Windows are a [`Window`](@ref), not a cell.
- Calls take an optional context.
- The memory arguments that SPICE.jl keeps are gone: `start` and `room` of `gdpool`,
  `nintvls` of `gfdist`, `maxn` of `bodvrd`.
- A call that must return a value throws where SPICE.jl returns `nothing`, as `gdpool`
  for a missing variable.
- Where a wrapper of SPICE.jl 0.2.5 has a defect, Almanac.jl gives the result of
  CSPICE: [`ckw02`](@ref) and [`ckw03`](@ref) write every record (SPICE.jl passes one
  fewer); [`pckw02`](@ref) has no degree argument and takes the degree from the record
  length (SPICE.jl passes one three times too large); [`spkw02`](@ref) and
  [`spkw03`](@ref) count the records from the right dimension; [`dskv02`](@ref) and
  [`dskp02`](@ref) count `start` from 1, as the routines they port; [`termpt`](@ref)
  returns only the points found; [`et2utc`](@ref) returns the whole string, which
  SPICE.jl can cut when `prec` is small.
- [`et2utc`](@ref) and [`etcal`](@ref) return a `String63` of
  [InlineStrings.jl](https://github.com/JuliaStrings/InlineStrings.jl), a string stored
  inline, so that they allocate nothing; `String(s)` gives a `String`.
