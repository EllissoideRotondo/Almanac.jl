# DAF files and SPK segments

SPK, CK and binary PCK files are in the DAF (double precision array file) format. A
file handle is a [`DAFHandle`](@ref) object, not an integer. The calls that continue an array
search or an array being added ([`daffna`](@ref), [`daffpa`](@ref), [`dafgs`](@ref),
[`dafgn`](@ref), [`dafws`](@ref), [`dafrs`](@ref), [`dafrn`](@ref), [`dafada`](@ref),
[`dafena`](@ref)) take the handle, which the C calls do not, because the handle holds
the state of the search.

The identifier of an SPK or CK segment (`segid`, `ident`) is the name of its DAF array,
which [`dafgn`](@ref) returns.

The summary of an SPK segment holds 2 doubles (the coverage) and 6 integers (body,
center, frame, type, and the first and last addresses of the data). This example writes
an SPK with one segment and lists the segments of the file:

```@example daf
using Almanac

path = joinpath(mktempdir(), "example.bsp")
h = spkopn(path, "example", 0)
states = [[7000.0, 0, 0, 0, 7.5, 0], [7000.0, 450.0, 0, 0, 7.5, 0]]   # km, km/s
spkw09(h, -77, 399, "J2000", 0.0, 60.0, "probe", 1, states, [0.0, 60.0])
spkcls(h)

daf = dafopr(path)
dafbfs(daf)                                  # begin a forward search
while daffna(daf)                            # move to the next segment
    doubles, integers = dafus(dafgs(daf), 2, 6)
    println(dafgn(daf), ": body ", integers[1], ", center ", integers[2], ", type ", integers[4])
end
dafcls(daf)
```

## DAF files

```@docs
DAFHandle
dafopr
dafopw
dafonw
dafops
save_kernel
dafcls
dafhsf
dafrfr
dafbfs
dafbbs
daffna
daffpa
dafgs
dafgn
dafps
dafus
dafgda
dafgsr
dafbna
dafada
dafena
dafws
dafrs
dafrn
dafac
dafec
dafdc
```

## SPK segments

A loaded file has no handle, so [`spksfs`](@ref) returns the path of the file, or the
`name` given to [`furnsh`](@ref) for a kernel loaded from a handle in memory.
[`spkpvn`](@ref) takes that path or name with the same context.

```@docs
spksfs
spkpvn
spkuds
spksub
```
