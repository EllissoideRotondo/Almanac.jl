# Group EK 1: read access to an EK file through an owned handle, against CSPICE.
# CSPICE-written files with a seeded random model (all column classes, nulls, pages).

# The code of the EK groups mostly runs once, so the test module is compiled without
# optimization while this file runs; the last line restores the level.
Base.Experimental.@optlevel 0

isdefined(@__MODULE__, :EKLIB) || include("ekfixtures.jl")

"Read every entry of the EK `path` with both engines; returns the number of entries compared."
function ek_compare_file(path, segs::Vector{EKSegSpec})
    hc = c_ekopr(path)
    hn = ekopr(path)
    count = 0
    bad = 0
    try
        @test eknseg(hn) == c_eknseg(hc) == length(segs)
        for (segno, seg) in enumerate(segs)
            sc = c_ekssum(hc, segno)
            sn = ekssum(hn, segno)
            @test sn.tabnam == sc.tabnam == seg.table
            @test sn.nrows == sc.nrows == length(seg.rows)
            @test sn.ncols == sc.ncols == length(seg.cols)
            @test sn.cnames == sc.cnames
            @test [a.dtype for a in sn.cdescrs] == sc.dtypes == [c.dtype for c in seg.cols]
            @test [a.size for a in sn.cdescrs] == sc.sizes
            @test [a.strlen for a in sn.cdescrs] == sc.strlns
            @test [a.indexd for a in sn.cdescrs] == sc.indexd == [c.indexed for c in seg.cols]
            @test [a.nullok for a in sn.cdescrs] == sc.nullok == [c.nullok for c in seg.cols]
            for (c, col) in enumerate(seg.cols), (r, row) in enumerate(seg.rows)
                got, ref = if col.dtype === :CHR
                    ekrcec(hn, segno, r, col.name), c_ekrcec(
                            hc, segno, r, col.name;
                            maxn = col.size == -1 ? 720 : col.size, maxlen = col.strlen == -1 ? 2600 : col.strlen + 1
                        )
                elseif col.dtype === :INT
                    ekrcei(hn, segno, r, col.name), c_ekrcei(hc, segno, r, col.name)
                else
                    ekrced(hn, segno, r, col.name), c_ekrced(hc, segno, r, col.name)
                end
                count += 1
                (got == ref && ek_entry_equal(col, row[c], got)) || (bad += 1)
            end
        end
    finally
        c_ekcls(hc)
        ekcls(hn)
    end
    @test bad == 0
    return count
end

group("EK files: segments, summaries and column entries through a handle") do
    dir = mktempdir()
    # The default run reads the small files that the groups `ek_query` and `ek_threads`
    # load (written once); the exhaustive run reads the whole standard model.
    model, paths = FULL ? ek_standard_files(SEED) : ek_standard_files(SEED + 1; scale = 0.15)
    total = 0
    for ((_, segs), path) in zip(model, paths)
        total += ek_compare_file(path, segs)
    end
    measured("  ek_file: $total column entries read with both engines")
    @test total > (FULL ? 30_000 : 5_000)

    ek_part("input checks") do
        path = paths[1]
        hn = ekopr(path)
        hc = c_ekopr(path)
        @test alm_kind(() -> ekssum(hn, 0)) == c_kind(() -> c_ekssum(hc, 0)) == :indexoutofrange
        @test alm_kind(() -> ekssum(hn, 99)) == c_kind(() -> c_ekssum(hc, 99))
        # No oracle call for a missing segment: `ekrcei_c` reads the segment tree before it
        # checks the segment number, and the search through undefined pages took 10 minutes.
        @test alm_kind(() -> ekrcei(hn, 9, 1, "ID")) == :invalidindex
        @test alm_kind(() -> ekrcei(hn, 1, 1, "NAME")) == c_kind(() -> c_ekrcei(hc, 1, 1, "NAME")) == :wrongdatatype
        @test alm_kind(() -> ekrced(hn, 1, 1, "ID")) == c_kind(() -> c_ekrced(hc, 1, 1, "ID")) == :wrongdatatype
        @test alm_kind(() -> ekrcec(hn, 1, 1, "VAL")) == c_kind(() -> c_ekrcec(hc, 1, 1, "VAL"; maxn = 4, maxlen = 40)) == :wrongdatatype
        @test alm_kind(() -> ekrcei(hn, 1, 1, "NOSUCH")) == c_kind(() -> c_ekrcei(hc, 1, 1, "NOSUCH")) == :bug
        @test alm_kind(() -> ekrcei(hn, 1, 0, "ID")) == c_kind(() -> c_ekrcei(hc, 1, 0, "ID")) == :indexoutofrange
        @test alm_kind(() -> ekrcei(hn, 1, 10^6, "ID")) == c_kind(() -> c_ekrcei(hc, 1, 10^6, "ID"))
        # Column names are compared without regard to case and blanks.
        @test ekrcei(hn, 1, 1, " i d ") == ekrcei(hn, 1, 1, "ID")
        @test ekrced(hn, 1, 2, "epoch") == c_ekrced(hc, 1, 2, "epoch")
        # A row number outside a type 2 segment: CSPICE reads whatever is there.
        @test alm_kind(() -> ekrcei(hn, 2, 10^6, "GID")) == :indexoutofrange
        c_ekcls(hc)
        ekcls(hn)
        ekcls(hn)
        @test alm_kind(() -> eknseg(hn)) == :dasnosuchhandle
        @test alm_kind(() -> ekrcei(hn, 1, 1, "ID")) == :dasnosuchhandle
        @test alm_kind(() -> ekopr(joinpath(dir, "missing.bes"))) == :filenotfound
        # A DAS file that is not an EK.
        other = joinpath(dir, "other.das")
        h = dasonw(other, "TEST", "x", 0)
        dasadi(h, Int32[1, 2, 3])
        dascls(h)
        @test alm_kind(() -> ekopr(other)) == c_kind(() -> c_ekopr(other)) == :wrongarchitecture
    end

    # Regression: a data pointer outside the integer address space is a damaged file.
    ek_part("a damaged data pointer") do
        p = joinpath(dir, "damaged.bes")
        cp(paths[1], p; force = true)
        chmod(p, 0o644)
        hr = ekopr(p)
        segdsc = Almanac._ek_sdsc(hr, 1)
        col = Almanac._ek_find_column(hr, segdsc, "ID")
        addr = Almanac._ek_rplk(hr, segdsc, 1) + 2 + col.ord
        ekcls(hr)
        h = dasopw(p)
        dasudi(h, addr, addr, Int32[typemax(Int32)])
        dascls(h)
        hn = ekopr(p)
        @test alm_kind(() -> ekrcei(hn, 1, 1, "ID")) == :invalidformat
        ekcls(hn)
        # Regression: the writers indexed the file with the damaged pointer.
        hw = ekopw(p)
        @test alm_kind(() -> ekdelr(hw, 1, 1)) == :invalidformat
        ekcls(hw)
        # Regression: a damaged head of the free list of integer pages gave a BoundsError.
        cp(paths[1], p; force = true)
        chmod(p, 0o644)
        h = dasopw(p)
        dasudi(h, 15, 16, Int32[1, 9999])
        dascls(h)
        @test alm_kind(() -> ekopw(p)) == :invalidformat
        # Regression: a damaged metadata base of a segment gave a BoundsError in ekappr.
        cp(paths[1], p; force = true)
        chmod(p, 0o644)
        hr = ekopr(p)
        _, base = Almanac._ek_mloc(hr, 1)
        ekcls(hr)
        h = dasopw(p)
        dasudi(h, base + Almanac._EK_IMDIDX, base + Almanac._EK_IMDIDX, Int32[10^8])
        dascls(h)
        @test alm_kind(() -> ekopw(p)) == :invalidformat
        # Regression: through a handle of dasopw the writers gave a BoundsError.
        h = dasopw(p)
        @test alm_kind(() -> ekappr(h, 1)) == :invalidformat
        dascls(h)
        # Regression: a key count of the segment tree past the file size allocated it.
        cp(paths[1], p; force = true)
        chmod(p, 0o644)
        h = dasopw(p)
        root = Almanac._ek_ibase(Almanac._ek_segtree(h)) + Almanac._EK_TRNKEY
        dasudi(h, root, root, Int32[typemax(Int32)])
        dascls(h)
        @test alm_kind(() -> furnsh(SpiceContext(), p)) == :bug
    end

    # Regression: an EK loaded again after rows were added kept the rows of the first load.
    ek_part("a file loaded again after a change") do
        function ekfile(p, rows; cols = ["N"])
            h = ekopn(p, "reload", 0)
            seg = ekbseg(h, "T", cols, fill("DATATYPE = INTEGER", length(cols)))
            for i in rows
                r = ekappr(h, seg)
                for c in cols
                    ekacei(h, seg, r, c, [i])
                end
            end
            ekcls(h)
            return p
        end
        p = ekfile(joinpath(dir, "reload.bes"), 1:3)
        ctx = SpiceContext()
        eklef(ctx, p)
        if !Sys.iswindows()     # Windows cannot replace a mapped file
            h = ekopw(p)
            ekacei(h, 1, ekappr(h, 1), "N", [4])
            ekcls(h)
            eklef(ctx, p)
            @test ekfind(ctx, "SELECT N FROM T").nmrows == 4
            # Loaded once more with other columns, then unloaded once: the new content.
            furnsh(ctx, p)
            mv(ekfile(joinpath(dir, "other.bes"), 1:2; cols = ["N", "M"]), p; force = true)
            furnsh(ctx, p)
            unload(ctx, p)
            @test ekccnt(ctx, "T") == 2 && ekfind(ctx, "SELECT N FROM T").nmrows == 2
            kclear(ctx)
            eklef(ctx, p)
        end
        # A second `eklef` adds no entry, so one `ekuef` unloads the file, as in CSPICE.
        eklef(ctx, p)
        ekuef(ctx, p)
        @test ekntab(ctx) == 0
        # A file keeps its place while it stays loaded, as `ekuef_` is called only for the
        # last entry of a path.
        a = ekfile(joinpath(dir, "first.bes"), 1:2)
        b = ekfile(joinpath(dir, "second.bes"), 11:12)
        m = joinpath(dir, "first.tm")
        write(m, "\\begindata\nKERNELS_TO_LOAD = ( '$a' )\n\\begintext\n")
        c2 = SpiceContext()
        furnsh(c2, m)
        furnsh(c2, b)
        furnsh(c2, a)
        unload(c2, m)
        @test first(ekgi(ekfind(c2, "SELECT N FROM T"), 1, 1)) == 1
        # `ekuef` unloads a file that `furnsh` loaded twice, as `ekuef_` closes it.
        furnsh(c2, b)
        ekuef(c2, b)
        @test ekfind(c2, "SELECT N FROM T").nmrows == 2
        # A table keeps its column order when a file that defined it is loaded again.
        kclear(c2)
        nm = ekfile(joinpath(dir, "nm.bes"), 1:1; cols = ["N", "M"])
        mn = ekfile(joinpath(dir, "mn.bes"), 2:2; cols = ["M", "N"])
        furnsh(c2, nm)
        furnsh(c2, mn)
        unload(c2, nm)
        furnsh(c2, mn)
        @test first(ekcii(c2, "T", 1)) == "N"
    end
end

Base.Experimental.@optlevel -1
