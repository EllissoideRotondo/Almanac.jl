# EK files

An entry is the value of one column in one row: one element in a scalar column, one or
more in an array column, or null in a column that allows nulls. A record is a row; the
names of CSPICE use both words. Every call of this page uses 1-based indexing for
segments, rows, columns and elements, following Julia convention.

## Reading EK files

```@docs
EKColumnAttr
EKSegmentSummary
ekopr
ekcls
eknseg
ekssum
ekrcec
ekrced
ekrcei
```

## Writing EK files

```@docs
EKFastLoad
ekopn
ekopw
ekops
ekbseg
ekappr
ekinsr
ekdelr
ekacec
ekaced
ekacei
ekucec
ekuced
ekucei
ekifld
ekaclc
ekacld
ekacli
ekffld
```

## EK queries

```@docs
EKResult
eklef
ekuef
ekntab
ektnam
ekccnt
ekcii
ekpsel
ekfind
eknelt
ekgc
ekgd
ekgi
ekcolumn
```
