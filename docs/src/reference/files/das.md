# DAS and DSK files

DSK and EK files are DAS (direct access segregated) files. A file handle is a
[`DASHandle`](@ref) object, not an integer.

## DAS and DLA files

A DLA (DAS linked array) file is a DAS file whose segments form a doubly linked list;
a DSK file is one. The `dla` calls walk that list.

```@docs
DASHandle
dasopr
dasopw
dasonw
dasops
dascls
dasllc
dashfn
dasrfr
daslla
dashfs
dasrdd
dasrdi
dasrdc
dasadd
dasadi
dasadc
dasudd
dasudi
dasudc
dasac
dasec
dasdc
DLADescr
dlaopn
dlabns
dlaens
dlabfs
dlafns
dlabbs
dlafps
```

## DSK files

The coarse voxel scale `corscl` of a type 2 segment is the number of fine voxels along
one edge of a coarse voxel of its spatial index. The DSK Required Reading of NAIF
([https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/req/dsk.html](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/req/dsk.html))
describes the index.

```@docs
DSKDescr
DSKSegment
dskobj
dskobj!
dsksrf
dsksrf!
dskgd
dskb02
dskz02
dskn02
dskp02
dskv02
dski02
dskd02
dskx02
dskxv
dskxv!
dskxsi
dskgtl
dskstl
dskopn
dskw02
dskmi2
dskrb2
dskcls
pltexp
pltnp
pltnrm
pltar
pltvol
```

## Surface names

```@docs
srfc2s
srfs2c
srfcss
srfscc
```
