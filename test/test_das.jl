# Group 11: DAS files and the DLA segment list against CSPICE; each engine reads the other's
# files, also for updates, comments, the other byte order and input checks.

# The default run compiles the test code at `@optlevel 0` (until the end of the file),
# because compilation is most of its run time.
FULL || @eval Base.Experimental.@optlevel 0
isdefined(@__MODULE__, Symbol("@apart")) || include("apart.jl")

isdefined(@__MODULE__, :DSKLIB) || include("dskfixtures.jl")

function c_dasonw(path, ftype, ifname, ncomr)
    h = Ref{Cint}(0)
    ccall(
        (:dasonw_, DSKLIB), Cint, (
            Ptr{UInt8}, Ptr{UInt8}, Ptr{UInt8}, Ref{Cint}, Ref{Cint},
            Cint, Cint, Cint,
        ), path, ftype, ifname, ncomr, h, sizeof(path), sizeof(ftype),
        sizeof(ifname)
    )
    c_check()
    return h[]
end
c_dasadi(h, data::Vector{Cint}) = (
    ccall(
        (:dasadi_, DSKLIB), Cint, (
            Ref{Cint}, Ref{Cint},
            Ptr{Cint},
        ), h, length(data), data
    ); c_check()
)
c_dasadd(h, data::Vector{Float64}) = (
    ccall(
        (:dasadd_, DSKLIB), Cint, (
            Ref{Cint}, Ref{Cint},
            Ptr{Float64},
        ), h, length(data), data
    ); c_check()
)
c_dasadc(h, data::String) = (
    ccall(
        (:dasadc_, DSKLIB), Cint, (
            Ref{Cint}, Ref{Cint}, Ref{Cint},
            Ref{Cint}, Ptr{UInt8}, Cint,
        ), h, sizeof(data), 1, sizeof(data), data, sizeof(data)
    ); c_check()
)

"Close the CSPICE write handle `h` without segregation of the file."
function c_close_unsegregated(h)
    ccall((:daswbr_, DSKLIB), Cint, (Ref{Cint},), h)
    c_check()
    ccall((:dasllc_, DSKLIB), Cint, (Ref{Cint},), h)
    return c_check()
end

"""
Copy of the native DAS file `src` in the other byte order at `dst`: the integers of the
file record, every directory record and every integer and double data record are
swapped, and the format string names the other order. The directory chain is followed
in the test, without Almanac.
"""
function byteswapped_das(src, dst)
    raw = read(src)
    out = copy(raw)
    i32(off) = reinterpret(Int32, raw[(off + 1):(off + 4)])[1]
    swap!(off, n, w) = for k in 0:(n - 1)
        out[(off + k * w + 1):(off + k * w + w)] = reverse(raw[(off + k * w + 1):(off + k * w + w)])
    end
    swap!(68, 4, 4)
    native = String(raw[85:92])
    out[85:92] = codeunits(native == "LTL-IEEE" ? "BIG-IEEE" : "LTL-IEEE")
    rec = i32(68) + i32(76) + 2
    next = (2, 3, 1)
    prev = (3, 1, 2)
    while rec > 0                        # invariant: the records before `rec` are converted
        base = (rec - 1) * 1024
        swap!(base, 256, 4)
        typ = i32(base + 32)
        datarec = rec + 1
        prvtyp = typ in 1:3 ? prev[typ] : 0
        pos = 10
        while typ in 1:3 && pos <= 256 && i32(base + 4 * (pos - 1)) != 0
            count = i32(base + 4 * (pos - 1))
            cur = count > 0 ? next[prvtyp] : prev[prvtyp]
            for r in datarec:(datarec + abs(count) - 1)
                cur == 2 && swap!((r - 1) * 1024, 128, 8)
                cur == 3 && swap!((r - 1) * 1024, 256, 4)
            end
            datarec += abs(count)
            prvtyp = cur
            pos += 1
        end
        rec = i32(base + 4)
    end
    write(dst, out)
    return dst
end

group("11. DAS files and DLA segment lists") do
    rng = MersenneTwister(SEED + 11)
    dir = mktempdir()
    full = (-pi, pi, -pi / 2, pi / 2)
    ev, ep = ellipsoid_shape(3.0, 2.5, 2.0, 24, 12)
    cuv, cup = cube_shape(1.0)
    specs = [
        DskSpec(499, 1, 2, "IAU_MARS", 1, Float64[], full, -1.0e9, 1.0e9, 5.0, 4, ev, ep),
        DskSpec(499, 2, 2, "IAU_MARS", 3, Float64[], (-1.0, 1.0, -1.0, 1.0), 0.0, 1.0e3, 1.0, 1, cuv, cup),
        DskSpec(401, 7, 1, "IAU_PHOBOS", 1, Float64[], full, -5.0, 5.0, 4.0, 3, ev, ep),
    ]
    comments = [
        "First comment line", "", "  indented line with trailing blanks   ",
        "x"^300, "last line",
    ]
    cfile = c_write_dsk(
        joinpath(dir, "c.bds"), specs; ifname = "internal name", ncomch = 5000,
        comments
    )

    @apart @testset "(a) a file that CSPICE wrote" begin
        h = dasopr(cfile)
        ch = c_dasopr(cfile)
        @test isopen(h)
        @test dashfn(h) == cfile
        @test dasrfr(h) == SPICE.dasrfr(ch)
        @test dasrfr(h)[1] == "DAS/DSK" && dasrfr(h)[2] == "internal name"
        @test daslla(h) == c_daslla(ch)
        @test dashfs(h) == c_dashfs(ch)
        @test dasec(h) == SPICE.dasec(ch)
        @test dasec(h) == rstrip.(comments)
        lastc, lastd, lasti = daslla(h)
        @test lastc == 0 && lastd > 0 && lasti > 0
        @test dasrdi(h, 1, lasti) == c_dasrdi(ch, 1, lasti)
        @test bits_equal(dasrdd(h, 1, lastd), c_dasrdd(ch, 1, lastd))
        fails = Failures()
        for _ in 1:200
            a = rand(rng, 1:lasti); b = rand(rng, a:min(lasti, a + 700))
            check!(fails, dasrdi(h, a, b) == c_dasrdi(ch, a, b), "dasrdi", a, b)
            a = rand(rng, 1:lastd); b = rand(rng, a:min(lastd, a + 700))
            check!(fails, bits_equal(dasrdd(h, a, b), c_dasrdd(ch, a, b)), "dasrdd", a, b)
        end
        @test isempty(fails)
        @test dasrdi(h, 5, 4) == Int[] && dasrdd(h, 5, 4) == Float64[] && dasrdc(h, 5, 4) == ""
        c_dascls(ch)
        dascls(h)
        @test !isopen(h)
        dascls(h)                        # a second close does nothing
        @test getfat(cfile) == ("DAS", "DSK") == SPICE.getfat(cfile)
        @test Almanac.kernel_arch(cfile) === :DSK
    end

    @apart @testset "(b) a generic DAS file that Almanac wrote" begin
        path = joinpath(dir, "generic.das")
        h = dasonw(path, "TEST", "generic file", 2)
        @test isfile(path)
        ints = Cint[]
        dps = Float64[]
        chars = ""
        for _ in 1:40                    # appends of random sizes, the three types mixed
            a = rand(rng, Cint, rand(rng, 0:700)); append!(ints, a); dasadi(h, a)
            b = randn(rng, rand(rng, 0:400)); append!(dps, b); dasadd(h, b)
            c = randstring(rng, rand(rng, 0:900)); chars *= c; dasadc(h, c)
        end
        push!(dps, NaN, -0.0, Inf, floatmin(Float64), 5.0e-324)
        dasadd(h, dps[(end - 4):end])
        dasac(h, comments)
        @test daslla(h) == (sizeof(chars), length(dps), length(ints))
        @test dasrdi(h, 1, length(ints)) == ints
        @test dasrdc(h, 1, sizeof(chars)) == chars
        summary = dashfs(h)
        dascls(h)
        ch = c_dasopr(path)
        @test SPICE.dasrfr(ch) == ("DAS/TEST", "generic file", 0, 0, 2, sum(length, rstrip.(comments)) + 5)
        @test c_dashfs(ch) == summary
        @test c_dasrdi(ch, 1, length(ints)) == ints
        @test bits_equal(c_dasrdd(ch, 1, length(dps)), dps)
        @test c_dasrdc(ch, 1, sizeof(chars)) == chars
        @test SPICE.dasec(ch) == rstrip.(comments)
        c_dascls(ch)
        @test SPICE.getfat(path) == ("DAS", "TEST") == getfat(path)
        @test alm_das_data(path) == (ints, dps, chars) || bits_equal(alm_das_data(path)[2], dps)

        # A scratch file (`dasops`) holds its data in memory: it has no path and its close
        # writes no file.
        before = Set(readdir(dir))
        hs = dasops()
        @test isopen(hs) && dashfn(hs) == "" && dasrfr(hs)[1] == "DAS/SCR"
        dasadi(hs, Cint[7, 8, 9])
        dasadd(hs, [1.5, -2.5])
        @test dasrdi(hs, 2, 3) == [8, 9] && dasrdd(hs, 1, 2) == [1.5, -2.5] && daslla(hs) == (0, 2, 3)
        dasllc(hs)
        @test !isopen(hs) && Set(readdir(dir)) == before
        @test alm_kind(() -> dasrdi(hs, 1, 1)) === :dasnosuchhandle

        # An empty file, and a file with one data type only.
        e = joinpath(dir, "empty.das")
        dascls(dasonw(e, "TEST", "empty", 0))
        # Regression: the name of a new handle was not cut to the 60 characters of the file.
        hl = dasonw(joinpath(dir, "longname.das"), "TEST", "n"^70, 0)
        @test dasrfr(hl)[2] == "n"^60
        dascls(hl)
        hr = dasopr(joinpath(dir, "longname.das"))
        @test dasrfr(hr)[2] == "n"^60
        dascls(hr)
        ch = c_dasopr(e)
        @test c_daslla(ch) == (0, 0, 0)
        @test c_dashfs(ch) == (h2 = dasopr(e); s = dashfs(h2); dascls(h2); s)
        c_dascls(ch)
        o = joinpath(dir, "onlydp.das")
        h = dasonw(o, "TEST", "doubles", 0)
        dasadd(h, dps[1:129])
        s = dashfs(h)
        dascls(h)
        ch = c_dasopr(o)
        @test c_dashfs(ch) == s
        @test bits_equal(c_dasrdd(ch, 1, 129), dps[1:129])
        c_dascls(ch)
    end

    @apart @testset "(c) updates and comments through dasopw" begin
        path = joinpath(dir, "update.das")
        cp(joinpath(dir, "generic.das"), path)
        ints0, dps0, chars0 = c_das_data(path)
        h = dasopw(path)
        dasudi(h, 10, 14, Cint[1, 2, 3, 4, 5])
        dasudd(h, 3, 4, [1.5, -2.5])
        dasudi(h, 7, 6, Cint[])           # an empty range changes nothing
        dasadi(h, Cint[77, 78])
        dasac(h, ["one more line"])
        dascls(h)
        ints1, dps1, chars1 = c_das_data(path)
        @test ints1 == vcat(ints0[1:9], Cint[1, 2, 3, 4, 5], ints0[15:end], Cint[77, 78])
        @test bits_equal(dps1, vcat(dps0[1:2], [1.5, -2.5], dps0[5:end]))
        @test chars1 == chars0
        ch = c_dasopr(path)
        @test SPICE.dasec(ch) == vcat(rstrip.(comments), "one more line")
        c_dascls(ch)
        # CSPICE changes the file; Almanac reads the change. Then the comments are deleted.
        ch = c_dasopw(path)
        SPICE.dasac(ch, ["from CSPICE"])
        c_dascls(ch)
        h = dasopw(path)
        @test dasec(h)[end] == "from CSPICE"
        dasdc(h)
        @test dasec(h) == String[]
        dascls(h)
        ch = c_dasopr(path)
        @test SPICE.dasrfr(ch)[5:6] == (0, 0)
        @test c_dasrdi(ch, 1, length(ints1)) == ints1
        c_dascls(ch)
        # Comments that need new comment records.
        many = ["line $i" * " y"^(i % 70) for i in 1:400]
        h = dasopw(path)
        dasac(h, many)
        dascls(h)
        ch = c_dasopr(path)
        @test SPICE.dasec(ch; bufsiz = 500) == many
        @test c_das_data(path)[1] == ints1
        c_dascls(ch)
        h = dasopr(path)
        @test dasec(h) == many
        # `dasopw` of a file that a handle has open signals FILEOPENCONFLICT, as
        # CSPICE does.
        @test alm_kind(() -> dasopw(path)) === :fileopenconflict
        dascls(h)
        h = dasopw(path)
        @test alm_kind(() -> dasopw(path)) === :fileopenconflict
        dascls(h)
        # `dasopw` claims the file before it reads it; a read that fails frees the claim.
        bad = joinpath(dir, "notdas.das")
        write(bad, fill(UInt8(0x78), 3000))
        @test alm_kind(() -> dasopw(bad)) === alm_kind(() -> dasopw(bad)) !== :fileopenconflict
        ch = c_dasopw(path)
        @test c_kind(() -> c_dasopw(path)) === :fileopenconflict
        c_dascls(ch)
    end

    unseg = joinpath(dir, "unseg.das")
    uints = Cint[]
    udps = Float64[]
    uchars = ""
    @apart @testset "(d) a file that is not segregated" begin
        ch = c_dasonw(unseg, "TEST", "not segregated", 1)
        # 360 clusters: more than one directory record holds
        for _ in 1:120
            a = rand(rng, Cint, rand(rng, 1:600)); append!(uints, a); c_dasadi(ch, a)
            b = randn(rng, rand(rng, 1:300)); append!(udps, b); c_dasadd(ch, b)
            c = randstring(rng, rand(rng, 1:2000)); uchars *= c; c_dasadc(ch, c)
        end
        c_close_unsegregated(ch)
        @test c_das_data(unseg) == (uints, udps, uchars)      # CSPICE reads its own file
        h = dasopr(unseg)
        @test daslla(h) == (sizeof(uchars), length(udps), length(uints))
        @test dasrdi(h, 1, length(uints)) == uints
        @test bits_equal(dasrdd(h, 1, length(udps)), udps)
        @test dasrdc(h, 1, sizeof(uchars)) == uchars
        ch = c_dasopr(unseg)
        @test dashfs(h) == c_dashfs(ch)
        c_dascls(ch)
        dascls(h)
        # Opened for write and closed, the file is segregated and holds the same data.
        seg = joinpath(dir, "reseg.das")
        cp(unseg, seg)
        dascls(dasopw(seg))
        @test c_das_data(seg) == (uints, udps, uchars)
        @test filesize(seg) < filesize(unseg)
    end

    @apart @testset "(e) the other byte order" begin
        for (name, src) in (
                ("segregated DSK", cfile), ("not segregated", unseg),
                ("generic", joinpath(dir, "generic.das")),
            )
            swapped = byteswapped_das(src, joinpath(dir, "swapped_" * basename(src)))
            @test read(swapped) != read(src)
            ci, cd, cc = c_das_data(src)
            @test c_das_data(swapped)[1] == ci           # CSPICE accepts the converted file
            ni, nd, nc = alm_das_data(swapped)
            @test ni == ci
            @test bits_equal(nd, cd)
            @test nc == cc
            h = dasopr(swapped)
            ch = c_dasopr(swapped)
            @test dasrfr(h) == SPICE.dasrfr(ch)
            @test dashfs(h) == c_dashfs(ch)
            @test dasec(h) == SPICE.dasec(ch; bufsiz = 500)
            c_dascls(ch)
            dascls(h)
            # Regression: `dasopw` took the file and `dascls` wrote it in native order.
            @test alm_kind(() -> dasopw(swapped)) === :unsupportedbff
        end
        # A DSK of the other byte order can be loaded and searched.
        swapped = joinpath(dir, "swapped_c.bds")
        @test dskobj(swapped) == [401, 499]
        ctx = SpiceContext()
        furnsh(ctx, swapped)
        ref = SpiceContext()
        furnsh(ref, cfile)
        fails = Failures()
        for _ in 1:500
            v = V3(randn(rng, 3)) * 8
            d = V3(randn(rng, 3)) * 2 - v
            # the segments differ in their file only
            hit(c) = (r = dskxsi(c, false, 499, (), 0.0, "IAU_MARS", v, d); r === nothing ? r : (r[1], r[2].dskdsc, r[3]))
            check!(fails, hit(ctx) == hit(ref), "dskxsi", v, d)
        end
        @test isempty(fails)
    end

    @apart @testset "(f) the DLA segment list" begin
        h = dasopr(cfile)
        ch = c_dasopr(cfile)
        d = dlabfs(h)
        cd = SPICE.dlabfs(ch)
        n = 0
        fwd = DLADescr[]
        while d !== nothing
            n += 1
            push!(fwd, d)
            @test dla_tuple(d) == dla_tuple(cd)
            d = dlafns(h, d)
            cd = SPICE.dlafns(ch, cd)
        end
        @test cd === nothing && n == length(specs)
        d = dlabbs(h)
        cd = SPICE.dlabbs(ch)
        bwd = DLADescr[]
        while d !== nothing
            push!(bwd, d)
            @test dla_tuple(d) == dla_tuple(cd)
            d = dlafps(h, d)
            cd = SPICE.dlafps(ch, cd)
        end
        @test cd === nothing && bwd == reverse(fwd)
        @test fwd[1].bwdptr == -1 && fwd[end].fwdptr == -1
        c_dascls(ch)
        dascls(h)
        # A DLA file without segments.
        e = joinpath(dir, "nosegment.bds")
        dskcls(dskopn(e, "no segment", 0))
        h = dasopr(e)
        @test dlabfs(h) === nothing && dlabbs(h) === nothing
        @test dasrdi(h, 1, 3) == [1000000, -1, -1]
        dascls(h)
        ch = c_dasopr(e)
        @test SPICE.dlabfs(ch) === nothing
        c_dascls(ch)
        @test dskobj(e) == Int[]
        # `dlaens` stores the sizes of the data appended since `dlabns`; CSPICE reads the
        # same descriptors.
        g = joinpath(dir, "two_segments.dla")
        h = dlaopn(g, "DLA", "two segments", 0)
        for (ni, nd) in ((3, 2), (1, 5))
            dlabns(h)
            dasadi(h, Int32.(1:ni))
            dasadd(h, collect(1.0:nd))
            dlaens(h)
        end
        dascls(h)
        h = dasopr(g)
        ch = c_dasopr(g)
        d, cd = dlabfs(h), SPICE.dlabfs(ch)
        @test (d.isize, d.dsize, d.csize) == (3, 2, 0) && dla_tuple(d) == dla_tuple(cd)
        d, cd = dlafns(h, d), SPICE.dlafns(ch, cd)
        @test (d.isize, d.dbase, d.dsize) == (1, 2, 5) && dla_tuple(d) == dla_tuple(cd)
        c_dascls(ch)
        dascls(h)
        # Regression: a last pointer outside the file gave a BoundsError after dlabns had
        # appended; a far base word gave an InexactError in dlaens, which wraps as SPICELIB.
        h = dasopw(g)
        last = Int(dasrdi(h, 3, 3)[1])
        dasudi(h, 3, 3, [10^6])
        n = daslla(h)
        @test throws_kind(() -> dlabns(h), :dasnosuchaddress)
        @test daslla(h) == n
        dasudi(h, 3, 3, [last])
        dasudi(h, last + 2, last + 2, [-2^31 + 1])
        dlaens(h)
        @test dasrdi(h, last + 3, last + 3)[1] == Almanac._wrap32(n[3] + 2^31 - 1)
        dascls(h)
    end

    @apart @testset "(g) input checks" begin
        missing_file = joinpath(dir, "does_not_exist.das")
        c_open_kind(p) = c_kind(() -> ccall((:dasopr_c, DSKLIB), Cvoid, (Cstring, Ref{Cint}), p, Ref{Cint}(0)))
        @test alm_kind(() -> dasopr(missing_file)) === :filenotfound === c_open_kind(missing_file)
        @test alm_kind(() -> dasopr(" ")) === :blankfilename
        text = joinpath(dir, "text.tk")
        write(text, "KPL/FK\n\\begindata\nA = 1\n" * " "^1100)
        @test alm_kind(() -> dasopr(text)) === :unknownfilarc === c_open_kind(text)
        short = joinpath(dir, "short.das")
        write(short, read(cfile)[1:500])
        @test alm_kind(() -> dasopr(short)) === :filereadfailed
        # Regression: a map past the end, as when `dascls` shrinks the file during a load,
        # threw an ArgumentError, which the retry of `_das_load` does not catch.
        @test open(io -> alm_kind(() -> Almanac._das_mmap(io, Vector{UInt8}, (10_000,))), short) === :dasfilereadfailed
        # A damaged FTP validation string, as a text-mode transfer leaves it.
        damaged = joinpath(dir, "damaged.bds")
        bytes = read(cfile)
        bytes[710] = 0x20
        write(damaged, bytes)
        @test alm_kind(() -> dasopr(damaged)) === :ftpxfererror === c_open_kind(damaged)
        # A directory that points outside the file.
        cut = joinpath(dir, "cut.bds")
        write(cut, read(cfile)[1:(end - 4096)])
        @test alm_kind(() -> dasopr(cut)) === :baddasdirectory
        # Regression: directory records whose clusters overlap made dasopr allocate all
        # the records they claim, about N^2/2, before it failed.
        overlap = joinpath(dir, "overlap.bds")
        n = 64
        bytes = zeros(UInt8, n * 1024)
        bytes[1:8] .= codeunits("DAS/DSK ")
        bytes[9:68] .= UInt8(' ')
        bytes[85:92] .= codeunits("LTL-IEEE")
        put(rec, k, v) = (o = (rec - 1) * 1024 + 4 * (k - 1); bytes[(o + 1):(o + 4)] .= reinterpret(UInt8, [Int32(v)]))
        for k in 2:n    # record k claims records k + 1 to n as doubles, and links to k + 1
            put(k, 1, k - 1); put(k, 2, k < n ? k + 1 : 0); put(k, 6, 128); put(k, 9, 2); put(k, 10, n - k)
        end
        write(overlap, bytes)
        @test alm_kind(() -> dasopr(overlap)) === :baddasdirectory
        # A first directory record past the end of the file.
        one = joinpath(dir, "one.bds")
        write(one, read(cfile)[1:1024])
        @test alm_kind(() -> dasopr(one)) === :dasfilereadfailed === c_open_kind(one)
        # The binary file format: VAX is known but not supported; blanks are not known.
        for (bff, kind) in (("VAX-GFLT", :unsupportedbff), (" "^8, :unknownbff))
            bytes = read(cfile)
            bytes[85:92] = codeunits(bff)
            pb = joinpath(dir, "bff.bds")
            write(pb, bytes)
            @test alm_kind(() -> dasopr(pb)) === kind === c_open_kind(pb)
        end
        # Zeros in place of the format, as in a file from before N0052: the native
        # byte order, as `zzddhppf` assumes for a DAS file.
        bytes = read(cfile)
        bytes[85:92] .= 0x00
        pz = joinpath(dir, "bff_zero.bds")
        write(pz, bytes)
        hz = dasopr(pz)
        chz = c_dasopr(pz)
        lastc, lastd, lasti = daslla(hz)
        @test (lastc, lastd, lasti) == c_daslla(chz)
        @test dasrdi(hz, 1, lasti) == c_dasrdi(chz, 1, lasti)
        @test bits_equal(dasrdd(hz, 1, lastd), c_dasrdd(chz, 1, lastd))
        c_dascls(chz)
        dascls(hz)

        h = dasopr(cfile)
        lastc, lastd, lasti = daslla(h)
        @test alm_kind(() -> dasrdi(h, 0, 3)) === :dasnosuchaddress
        @test alm_kind(() -> dasrdi(h, 1, lasti + 1)) === :dasnosuchaddress
        @test alm_kind(() -> dasrdd(h, lastd, lastd + 1)) === :dasnosuchaddress
        @test alm_kind(() -> dasrdc(h, 1, 1)) === :dasnosuchaddress
        @test alm_kind(() -> dasadi(h, Cint[1])) === :dasinvalidaccess
        @test alm_kind(() -> dasadd(h, [1.0])) === :dasinvalidaccess
        @test alm_kind(() -> dasadc(h, "a")) === :dasinvalidaccess
        @test alm_kind(() -> dasudi(h, 1, 1, Cint[1])) === :dasinvalidaccess
        # the address is checked before the access, as in SPICELIB (F_DAS of tspice)
        @test alm_kind(() -> dasudi(h, 0, 1, Cint[1])) === :invalidaddress
        @test alm_kind(() -> dasudc(h, 0, 1, "a")) === :invalidaddress
        @test alm_kind(() -> dasac(h, ["a"])) === :dasinvalidaccess
        @test alm_kind(() -> dasdc(h)) === :dasinvalidaccess
        @test alm_kind(() -> dlabns(h)) === :dasinvalidaccess
        dascls(h)
        for f in (dashfn, dasrfr, daslla, dashfs, dasec, dlabfs, dlabbs)
            @test alm_kind(() -> f(h)) === :dasnosuchhandle
        end
        @test alm_kind(() -> dasrdi(h, 1, 1)) === :dasnosuchhandle
        # The updates on a closed handle signal DASNOSUCHHANDLE, not `invalidaddress`:
        # `dasudd` calls `daslla` first, which signals it before the addresses are checked.
        @test alm_kind(() -> dasudd(h, 1, 1, [1.0])) === :dasnosuchhandle
        @test alm_kind(() -> dasudi(h, 1, 1, Cint[1])) === :dasnosuchhandle
        @test alm_kind(() -> dasudc(h, 1, 1, "a")) === :dasnosuchhandle
        @test occursin("closed", sprint(show, h))

        @test alm_kind(() -> dasonw(cfile, "TEST", "x", 0)) === :fileopenfail
        # The file is not damaged
        @test isfile(cfile) && getfat(cfile) == ("DAS", "DSK")
        @test alm_kind(() -> dasonw(" ", "TEST", "x", 0)) === :blankfilename
        @test alm_kind(() -> dasonw(joinpath(dir, "n1.das"), " ", "x", 0)) === :blankfiletype
        @test alm_kind(() -> dasonw(joinpath(dir, "n2.das"), "T\x01", "x", 0)) === :illegalcharacter
        @test alm_kind(() -> dasonw(joinpath(dir, "n3.das"), "TEST", "x", -1)) === :invalidcount
        @test alm_kind(() -> dlaopn(joinpath(dir, "n4.das"), "DSK", "x", -1)) === :badrecordcount
        @test !any(isfile, joinpath.(dir, ["n1.das", "n2.das", "n3.das", "n4.das"]))
        # I/O failures: a missing directory, and the directory of a file open for writing
        # removed before the close (the handle stays open).
        @test alm_kind(() -> dasonw(joinpath(dir, "nodir", "n5.das"), "TEST", "x", 0)) === :fileopenfail
        gone = mktempdir()
        g = dasonw(joinpath(gone, "g.das"), "TEST", "x", 0)
        if !Sys.iswindows()     # Windows cannot remove a directory with an open file
            rm(gone; recursive = true)
            @test alm_kind(() -> dascls(g)) === :daswritefail
            @test g.isopen
            mkpath(gone)
        end
        dascls(g)
        @test getfat(joinpath(gone, "g.das"))[1] == "DAS"
        w = dasonw(joinpath(dir, "w.das"), "TEST", "x", 0)
        @test alm_kind(() -> dasac(w, String[])) === :invalidargument
        @test alm_kind(() -> dasac(w, ["tab\there"])) === :illegalcharacter
        @test alm_kind(() -> dasudd(w, 1, 2, [1.0, 2.0])) === :invalidaddress
        # `dasadi` of a value that does not fit in 32 bits throws
        # `:valueoutofrange` and appends none of the values.
        dasadi(w, [7, 8])
        @test alm_kind(() -> dasadi(w, [1, 2^40])) === :valueoutofrange
        @test alm_kind(() -> dasudi(w, 1, 2, [3, 2^40])) === :valueoutofrange
        @test alm_kind(() -> dasudi(w, 1, 2, [3])) === :badarg
        @test (daslla(w)[3], dasrdi(w, 1, 2)) == (2, [7, 8])
        @test occursin("write", sprint(show, w))
        dascls(w)

        # Updates outside the address spaces give the CSPICE error kinds (`dasudd`,
        # `dasudi`); then the same inside, with `dasudc`, on two copies of one file.
        cp(joinpath(dir, "generic.das"), joinpath(dir, "upd_c.das"))
        cp(joinpath(dir, "generic.das"), joinpath(dir, "upd_a.das"))
        ch = c_dasopw(joinpath(dir, "upd_c.das"))
        h = dasopw(joinpath(dir, "upd_a.das"))
        lastc, lastd, lasti = daslla(h)
        c_udi(f, l) = c_kind(
            () -> ccall(
                (:dasudi_, DSKLIB), Cint, (
                    Ref{Cint}, Ref{Cint},
                    Ref{Cint}, Ptr{Cint},
                ), ch, f, l, zeros(Cint, 4)
            )
        )
        c_udd(f, l) = c_kind(
            () -> ccall(
                (:dasudd_, DSKLIB), Cint, (
                    Ref{Cint}, Ref{Cint},
                    Ref{Cint}, Ptr{Float64},
                ), ch, f, l, zeros(4)
            )
        )
        for (f, l) in ((0, 1), (lasti, lasti + 1), (lasti + 2, lasti + 1), (lasti, lasti - 1))
            @test alm_kind(() -> dasudi(h, f, l, zeros(Int, 4))) === c_udi(f, l)
        end
        for (f, l) in ((0, 1), (lastd, lastd + 1), (lastd + 2, lastd + 1), (lastd, lastd - 1))
            @test alm_kind(() -> dasudd(h, f, l, zeros(4))) === c_udd(f, l)
        end
        c_udc(f, l, data) = c_kind(
            () -> ccall(
                (:dasudc_c, DSKLIB), Cvoid, (
                    Cint, Cint, Cint,
                    Cint, Cint, Cint, Ptr{UInt8},
                ), ch, f, l, 0, sizeof(data) - 1, sizeof(data), data
            )
        )
        for (f, l) in ((0, 1), (lastc, lastc + 1), (lastc + 2, lastc + 1), (lastc, lastc - 1))
            @test alm_kind(() -> dasudc(h, f, l, "abcd")) === c_udc(f, l, "abcd")
        end
        @test c_udi(lasti + 2, lasti + 1) === :invalidaddress
        @test alm_kind(() -> dasudc(h, 1, 3, "ab")) === :badarg
        # The same updates with both libraries give the same file; a longer string is cut.
        @test c_udc(lastc - 2, lastc, "XYZ") === :none
        dasudc(h, lastc - 2, lastc, "XYZW")
        @test c_udi(2, 3) === :none && c_udd(2, 3) === :none
        dasudi(h, 2, 3, zeros(Int, 4))
        dasudd(h, 2, 3, zeros(4))
        @test dasrdc(h, lastc - 3, lastc)[2:end] == "XYZ"
        c_dascls(ch)
        dascls(h)
        ci, cd, cc = c_das_data(joinpath(dir, "upd_c.das"))
        ai, ad, ac = c_das_data(joinpath(dir, "upd_a.das"))
        @test ci == ai && bits_equal(cd, ad) && cc == ac
    end

    @apart @testset "(h) a closed file can be deleted" begin
        # `dascls` of a read handle releases the memory maps, since Windows cannot delete a
        # mapped file. `file_held` (Linux) reads open files and maps; Windows: `rm`.
        path = joinpath(dir, "released.bds")
        dskcls(dskopn(path, "released", 0))
        @test !file_held(path)
        # A write handle works in memory, so `dascls` can replace the file.
        h = dasopw(path)
        @test !file_held(path)
        dasadd(h, [1.0, 2.0])
        dasadi(h, [3, 4])
        dascls(h)
        @test !file_held(path)
        h = dasopr(path)
        @test dasrdd(h, 1, 2) == [1.0, 2.0]
        dascls(h)
        @test !file_held(path)
        rm(path)
        @test !ispath(path)
    end

    # `dascls` writes in place, or replaces beside the target while a read
    # handle maps it, so a symbolic link and the mode stay.
    @apart @testset "(i) dascls through a symbolic link keeps the link and the mode" begin
        target = joinpath(dir, "link_target.das")
        h = dasonw(target, "TEST", "link", 0)
        dasadd(h, [1.0, 2.0])
        dascls(h)
        lnk = joinpath(dir, "link.das")
        linked = try
            symlink(target, lnk)
            true
        catch e
            e isa Base.IOError || rethrow()
            false
        end
        if !linked          # Windows without the privilege to create a symbolic link
            skip_notice("11. dascls through a symbolic link", "the process cannot create a symbolic link")
        else
            Sys.iswindows() || chmod(target, 0o664)
            h = dasopw(lnk)
            dasadd(h, [3.0])
            dascls(h)                                # no map of the file: in place
            h = dasopw(lnk)
            r = dasopr(lnk)                          # maps the file
            dasadd(h, [4.0])
            replaced = try
                dascls(h)
                true
            catch e
                # Windows cannot replace a mapped file; the handle stays open.
                (Sys.iswindows() && e isa SpiceError && e.kind === :daswritefail) || rethrow()
                false
            end
            @test dasrdd(r, 1, 3) == [1.0, 2.0, 3.0]
            dascls(r)
            replaced || dascls(h)
            @test islink(lnk)
            Sys.iswindows() || @test filemode(target) & 0o777 == 0o664
            r = dasopr(target)
            @test daslla(r) == (0, 4, 0)
            dascls(r)
        end
    end

    # A handle keeps the resolved path, so `dascls` after a change of the
    # working directory writes the file that it opened.
    @apart @testset "(j) dascls of a file opened by a relative path, after cd" begin
        top = mktempdir(dir)
        sub = mkdir(joinpath(top, "sub"))
        h = cd(() -> dasonw("rel.das", "TEST", "relative", 0), top)
        dasadd(h, [1.0, 2.0])
        cd(() -> dascls(h), sub)
        @test isempty(readdir(sub))
        r = dasopr(joinpath(top, "rel.das"))
        @test dasrdd(r, 1, 2) == [1.0, 2.0]
        dascls(r)
    end

    # The file record and the body come from one handle, so a rename over the path
    # between the two reads cannot combine two files.
    @apart @testset "(k) a file replaced by a rename after it was opened" begin
        path = joinpath(dir, "renamed.das")
        other = joinpath(dir, "renamed_other.das")
        for (p, n, ncomr) in ((path, 3, 0), (other, 900, 20))
            h = dasonw(p, "TEST", "rename", ncomr)
            dasadd(h, collect(1.0:n))
            dascls(h)
        end
        io = open(path, "r")
        if !Sys.iswindows()                   # Windows cannot replace an open file
            mv(other, path; force = true)
        end
        h = Almanac._das_load(io, path, "dasopr", false)
        close(io)
        @test daslla(h) == (0, 3, 0) && dasrdd(h, 1, 3) == [1.0, 2.0, 3.0]
        dascls(h)
    end
end

FULL || @eval Base.Experimental.@optlevel -1    # the level of the session again
