# SPK, CK and binary PCK writers

The writers take the arguments of CSPICE in the order of CSPICE, but leave out most
counts and flags that follow from the input. For example, in [`ckw01`](@ref) and
[`ckw03`](@ref) `avvs` is `nothing` for a segment without angular velocity, in place of
the flag `avflag`. An input of the wrong shape throws a [`SpiceError`](@ref) of kind `:badarg`. The DSK writers are on the page [DAS and DSK files](@ref), and the EK writers on the page [EK files](@ref).
[Writing kernels](@ref) shows a writer in use.

## SPK writers

```@docs
spkopn
spkops
spkopa
spkcls
spkpds
spkw01
spkw02
spkw03
spkw05
spkw08
spkw09
spkw12
spkw13
spkw15
spkw17
spkw18
spkw19
spkw20
spkw21
spk14b
spk14a
spk14e
SPK14Writer
```

## Two-line element sets

[`spkw10`](@ref) writes element sets to an SPK segment.

```@docs
spkw10
getelm
evsgp4
```

## CK writers

```@docs
ckopn
ckops
ckcls
ckw01
ckw02
ckw03
ckw04b
ckw04a
ckw04e
CKW04Writer
ckw05
ckw06
```

## Binary PCK writer

```@docs
pckopn
pckops
pckw02
pck03b
pck03a
pck03e
PCK03Writer
pckw20
pckcls
```
