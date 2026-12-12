# Group 12: DSK type 2 (triangular plates) against CSPICE: plate models from both writers,
# access calls, intercept routines, input checks. CSPICE is called from the main task only.

# The default run compiles the test code at `@optlevel 0` (until the end of the file),
# because compilation is most of its run time.
FULL || @eval Base.Experimental.@optlevel 0
isdefined(@__MODULE__, Symbol("@apart")) || include("apart.jl")

isdefined(@__MODULE__, :DSKLIB) || include("dskfixtures.jl")

const DSK_FULL = (-pi, pi, -pi / 2, pi / 2)

"Text kernel with the frames, the Mars constants and the surface names of the group."
function dsk_text_kernel(dir)
    path = joinpath(dir, "dsk_test.tf")
    write(
        path, """
        KPL/FK
        \\begindata
        BODY499_POLE_RA  = ( 317.269202  -0.10927547  0. )
        BODY499_POLE_DEC = (  54.432516  -0.05827105  0. )
        BODY499_PM       = ( 176.049863 350.891982443297 0. )
        BODY499_RADII    = ( 3.0 2.5 2.0 )
        BODY401_RADII    = ( 1.3 1.1 0.9 )

        FRAME_MARS_TILT          = 1499001
        FRAME_1499001_NAME       = 'MARS_TILT'
        FRAME_1499001_CLASS      = 4
        FRAME_1499001_CLASS_ID   = 1499001
        FRAME_1499001_CENTER     = 499
        TKFRAME_1499001_RELATIVE = 'IAU_MARS'
        TKFRAME_1499001_SPEC     = 'ANGLES'
        TKFRAME_1499001_UNITS    = 'DEGREES'
        TKFRAME_1499001_AXES     = ( 3 1 2 )
        TKFRAME_1499001_ANGLES   = ( 20 -35 50 )

        FRAME_MARS_PCK2          = 1499002
        FRAME_1499002_NAME       = 'MARS_PCK2'
        FRAME_1499002_CLASS      = 2
        FRAME_1499002_CLASS_ID   = 499
        FRAME_1499002_CENTER     = 499

        FRAME_MARS_OFF           = 1499003
        FRAME_1499003_NAME       = 'MARS_OFF'
        FRAME_1499003_CLASS      = 4
        FRAME_1499003_CLASS_ID   = 1499003
        FRAME_1499003_CENTER     = 4
        TKFRAME_1499003_RELATIVE = 'IAU_MARS'
        TKFRAME_1499003_SPEC     = 'ANGLES'
        TKFRAME_1499003_UNITS    = 'DEGREES'
        TKFRAME_1499003_AXES     = ( 1 2 3 )
        TKFRAME_1499003_ANGLES   = ( 10 0 0 )

        FRAME_PHOBOS_FIX         = 1401001
        FRAME_1401001_NAME       = 'PHOBOS_FIX'
        FRAME_1401001_CLASS      = 4
        FRAME_1401001_CLASS_ID   = 1401001
        FRAME_1401001_CENTER     = 401
        TKFRAME_1401001_RELATIVE = 'J2000'
        TKFRAME_1401001_SPEC     = 'ANGLES'
        TKFRAME_1401001_UNITS    = 'DEGREES'
        TKFRAME_1401001_AXES     = ( 3 2 1 )
        TKFRAME_1401001_ANGLES   = ( 30 40 50 )

        NAIF_SURFACE_NAME = ( 'Ellipsoid One', 'ROUGH', 'tilted  cube', 'rough', 'old name', 'Old Name', 'p shape' )
        NAIF_SURFACE_CODE = ( 1, 2, 3, 22, 5, 6, 1 )
        NAIF_SURFACE_BODY = ( 499, 499, 499, 499, 499, 499, 401 )
        \\begintext
        """
    )
    return path
end

"SPK file with Mars (499) at a fixed place relative to the Mars barycentre (4)."
function dsk_offset_spk(dir)
    path = joinpath(dir, "mars_offset.bsp")
    isfile(path) && rm(path)
    h = spkopn(path, "offset", 0)
    states = repeat([0.31, -0.22, 0.13, 0.0, 0.0, 0.0], 1, 4)
    spkw08(h, 499, 4, "J2000", -1.5e9, 1.5e9, "mars offset", 1, states, -2.0e9, 1.5e9)
    spkcls(h)
    return path
end

"The segments of the three test files."
function dsk_specs(rng)
    ev, ep = ellipsoid_shape(3.0, 2.5, 2.0, 60, 30)
    rv, rp = rough_shape(rng, 3.2, 0.08, 72, 36)
    r2v, r2p = rough_shape(rng, 3.6, 0.05, 48, 24)
    wv, wp = patch_shape(r2v, r2p, -pi, 0.0, -pi / 2, pi / 2)
    xv, xp = patch_shape(r2v, r2p, 0.0, pi, -pi / 2, pi / 2)
    s4v, s4p = ellipsoid_shape(4.0, 4.0, 3.9, 36, 18)
    s5v, s5p = ellipsoid_shape(4.5, 4.4, 4.3, 36, 18)
    e4v, e4p = ellipsoid_shape(2.8, 2.6, 2.3, 40, 20)     # crosses the ellipsoid of surface 1
    cv, cp_ = cube_shape(1.0)
    c2v, c2p = cube_shape(1.5)
    pv, pp = ellipsoid_shape(1.3, 1.1, 0.9, 30, 16)
    a = [
        DskSpec(499, 1, 2, "IAU_MARS", 1, Float64[], DSK_FULL, -1.0e9, 1.0e9, 5.0, 4, ev, ep),
        DskSpec(499, 2, 2, "IAU_MARS", 1, Float64[], DSK_FULL, -1.0e9, 1.0e9, 3.0, 3, rv, rp),
        DskSpec(499, 3, 2, "MARS_TILT", 3, Float64[], (-1.0, 1.0, -1.0, 1.0), -1.0e9, 1.0e9, 1.0, 1, cv, cp_),
    ]
    b = [
        DskSpec(499, 4, 1, "MARS_PCK2", 4, [3.0, 1 / 3], DSK_FULL, -1.0e9, 1.0e9, 5.0, 4, e4v, e4p),
        DskSpec(499, 5, 2, "IAU_MARS", 1, Float64[], (-pi, 0.0, -pi / 2, pi / 2), -1.0e9, 1.0e9, 4.0, 2, wv, wp),
        DskSpec(499, 5, 2, "IAU_MARS", 1, Float64[], (0.0, pi, -pi / 2, pi / 2), -1.0e9, 1.0e9, 4.0, 2, xv, xp),
        DskSpec(499, 6, 1, "IAU_MARS", 1, Float64[], DSK_FULL, 0.0, 100.0, 4.0, 3, s4v, s4p),
        DskSpec(499, 6, 1, "IAU_MARS", 1, Float64[], DSK_FULL, 50.0, 200.0, 4.0, 3, s5v, s5p),
        DskSpec(499, 7, 2, "MARS_OFF", 3, Float64[], (-1.5, 1.5, -1.5, 1.5), -1.0e9, 1.0e9, 1.0, 1, c2v, c2p),
    ]
    c = [DskSpec(401, 1, 1, "PHOBOS_FIX", 4, [1.3, 0.2], DSK_FULL, -1.0e9, 1.0e9, 4.0, 3, pv, pp)]
    return a, b, c
end

"""
Random rays for a body of size about 3: `kind` 1 from outside toward the body, 2 from
outside in a random direction, 3 from inside, 4 from outside toward a vertex, an edge
point or the centroid of a plate of `shape` (a grazing ray), 5 with the vertex on a
plate vertex.
"""
function dsk_ray(rng, kind::Int, shape)
    verts, plates = shape
    if kind == 1
        v = V3(randn(rng, 3)) * (4 + 6 * rand(rng))
        return v, V3(randn(rng, 3)) * 2.2 - v
    elseif kind == 2
        return V3(randn(rng, 3)) * (4 + 6 * rand(rng)), V3(randn(rng, 3))
    elseif kind == 3
        return V3(randn(rng, 3)) * 0.8, V3(randn(rng, 3))
    elseif kind == 4
        p = plates[rand(rng, 1:length(plates))]
        a, b, c = verts[p[1]], verts[p[2]], verts[p[3]]
        w = rand(rng, 1:4)
        t = rand(rng)
        target = w == 1 ? a : w == 2 ? (a + b) / 2 : w == 3 ? a + t * (c - a) : (a + b + c) / 3
        v = target * (1.5 + 2 * rand(rng)) + V3(randn(rng, 3)) * (w == 4 ? 3.0 : 0.3)
        return v, target - v
    end
    v = verts[rand(rng, 1:length(verts))]
    return v, rand(rng, Bool) ? -v + V3(randn(rng, 3)) * 0.1 : V3(randn(rng, 3))
end

alloc_dskxsi(ctx, srf, et, fixfid, v, d) = @allocated dskxsi(ctx, false, 499, srf, et, fixfid, v, d)
alloc_dskxv!(x, f, ctx, srf, et, fixfid, v, d) = @allocated dskxv!(x, f, ctx, false, 499, srf, et, fixfid, v, d)
function alloc_dskx02(ks, seg, v, d)
    file = ks.dskfiles[seg.file]
    return @allocated Almanac._dsk_x02(file.ints, file.dps, seg, Almanac._DSK_DEFAULT_TOLS, v, d)
end
dsk_warm(f, args...) = (f(args...); f(args...))

"""
Compare `dskxsi` of the two engines for one ray. Returns (found by CSPICE, the two
agree on found and on the segment, the plates agree, the CSPICE plate is that of
another segment, |dxpt|, the segment that wins has the frame of the ray).
"""
function compare_xsi(ctx, ks, target, srf, et, fixref, v, d)
    cf, cx, cp, chh, cdla, cdsk = c_dskxsi(target, srf, et, fixref, v, d)
    r = dskxsi(ctx, false, target, srf, et, fixref, v, d)
    cf == (r !== nothing) || return cf, false, false, false, NaN, true, NaN
    cf || return false, true, true, false, 0.0, true, 0.0
    xpt, seg, plid = r
    same = dla_tuple(cdla) == dla_tuple(seg.dladsc) && dsk_tuple(cdsk) == dsk_tuple(seg.dskdsc) &&
        SPICE.dashfn(chh) == ks.dskfiles[seg.file].path
    stale = false
    fixfid = Almanac.namfrm(ctx, fixref)
    inframe = seg.dskdsc.frmcde == fixfid
    if same && plid != cp
        # CSPICE returns the plate of the last searched segment with an intercept, not
        # always the closest; Almanac matches the `dskx02` plate in the segment both return.
        sv, sd = v, d
        body = Int32(seg.dskdsc.center)
        segs = ks.dsk[body]
        multfr = any(Almanac._dsk_eligible(g, body, srf, et) && g.dskdsc.frmcde != fixfid for g in segs)
        if !inframe
            _, sv, sd = Almanac._dsk_to_segment(ks, seg.dskdsc, Int32(fixfid), et, v, d)
        elseif !multfr
            maxrad = Almanac._dsk_sph(ks, segs, body, srf)[2] * 1.01
            norm(v) > maxrad && (sv = Almanac._m_surfpt(v, d, maxrad, maxrad, maxrad)[2])
        end
        stale = c_dskx02(chh, cdla, sv, sd)[2] == plid
    end
    dx = cx - xpt
    across = norm(dx - d * (dot(dx, d) / dot(d, d)))
    return true, same, plid == cp, stale, norm(dx), inframe, across
end

"Part of group 12: (a) spatial index, bounds and files of the two writers."
function dsk_part_1(env)
    (; rng, dir, tk, spk, specs_a, specs_b, specs_c, files, wctx, comments) = env
    nident = 0
    for (name, specs) in ((:a, specs_a), (:b, specs_b), (:c, specs_c))
        # The file comparison holds the spatial index of every segment; `dskmi2` is compared
        # directly on the first segment of each file (every segment in the exhaustive run).
        for s in (FULL ? specs : specs[1:1]), makvtl in (true, false)
            z = index_sizes(s)
            cd, ci = c_dskmi2(s; makvtl)
            nd, ni = dskmi2(
                s.verts, s.plates, s.finscl, s.corscl, z.worksz, z.voxpsz,
                z.voxlsz, makvtl, index_spxisz(s)
            )
            @test bits_equal(cd, nd)
            @test ci == ni
            # The matrix form gives the same index.
            md, mi = dskmi2(
                reduce(hcat, s.verts), reduce(hcat, s.plates), s.finscl, s.corscl,
                z.worksz, z.voxpsz, z.voxlsz, makvtl, index_spxisz(s)
            )
            @test bits_equal(md, nd) && mi == ni
        end
        # The coordinate system is the branch of `dskrb2`; the shapes of file `a` are the
        # default sample.
        for s in (FULL || name === :a ? specs : specs[1:1]), (corsys, corpar) in (
                    (1, zeros(10)), (3, zeros(10)),
                    (4, [3.0, 1 / 3, 0, 0, 0, 0, 0, 0, 0, 0]), (4, [2.0, -0.4, 0, 0, 0, 0, 0, 0, 0, 0]),
                )
            c3 = c_dskrb2(s.verts, s.plates, corsys, corpar)
            n3 = dskrb2(s.verts, s.plates, corsys, corpar)
            @test c3 === n3
        end
        cpath = c_write_dsk(joinpath(dir, "c_$name.bds"), specs; ncomch = 300, comments)
        npath = alm_write_dsk(
            joinpath(dir, "n_$name.bds"), specs; ncomch = 300, comments,
            ctx = wctx
        )
        files[name] = (cpath, npath)
        ci, cd, _ = c_das_data(cpath)
        ni, nd, _ = alm_das_data(npath)
        @test ci == ni
        @test bits_equal(cd, nd)
        @test c_das_data(npath)[1] == ci                    # CSPICE reads the Almanac file
        @test bits_equal(c_das_data(npath)[2], cd)
        @test alm_das_data(cpath)[1] == ci                  # and the reverse
        bc = read(cpath)
        bn = read(npath)
        @test length(bc) == length(bn)
        # The bytes can differ only in the padding after the last integer and the last
        # double: CSPICE writes there what its record buffers held before.
        h = dasopr(npath)
        _, _, ncomr, _, free, lastla, _, _ = dashfs(h)
        dascls(h)
        dprec = cld(lastla[2], 128)
        first_data = (2 + ncomr) * 1024
        pad = falses(length(bn))
        pad[(first_data + lastla[2] * 8 + 1):(first_data + dprec * 1024)] .= true
        pad[(first_data + dprec * 1024 + lastla[3] * 4 + 1):end] .= true
        @test all(bc[.!pad] .== bn[.!pad])
        @test all(==(0x00), bn[pad])
        nident += bc == bn
    end
    measured(
        "  DSK writer: $(nident) of 3 files are equal to the CSPICE files byte " *
            "for byte; the others differ only in record padding"
    )
    # A file without the vertex-plate list.
    c0 = c_write_dsk(joinpath(dir, "c_novtl.bds"), specs_a[1:2]; makvtl = false)
    n0 = alm_write_dsk(joinpath(dir, "n_novtl.bds"), specs_a[1:2]; makvtl = false, ctx = wctx)
    @test c_das_data(c0)[1] == alm_das_data(n0)[1]
    @test bits_equal(c_das_data(c0)[2], alm_das_data(n0)[2])
    return nothing
end

"Part of group 12: (b) access calls."
function dsk_part_2(env)
    (; rng, dir, tk, spk, specs_a, specs_b, specs_c, files, wctx, comments) = env
    # `dskobj!` and `dsksrf!` add to IDs that need not be sorted.
    p = files[:a][1]
    @test dskobj!([1000, 499], p) == sort!(unique!([1000; 499; dskobj(p)]))
    @test dsksrf!([7, -1], p, 499) == sort!(unique!([7; -1; dsksrf(p, 499)]))
    # The two files of a pair hold the same integers and doubles (part a), so the default
    # run reads the CSPICE file of each pair and the Almanac file of the first pair only.
    fails = Failures()
    for name in (:a, :b, :c), path in (FULL || name === :a ? files[name] : files[name][1:1])
        check!(fails, dskobj(path) == collect(SPICE.dskobj!(SPICE.SpiceIntCell(10), path)), "dskobj", path)
        for body in (499, 401, 5)
            check!(fails, dsksrf(path, body) == collect(SPICE.dsksrf!(SPICE.SpiceIntCell(10), path, body)), "dsksrf", path, body)
        end
        h = dasopr(path)
        ch = c_dasopr(path)
        d = dlabfs(h)
        cd = SPICE.dlabfs(ch)
        seg = 1
        while d !== nothing
            check!(fails, dsk_tuple(dskgd(h, d)) == dsk_tuple(SPICE.dskgd(ch, cd)), "dskgd", path, seg)
            nb = dskb02(h, d)
            cb = c_dskb02(ch, cd)
            check!(fails, nb[1:3] == cb[1:3] && nb[8:11] == cb[8:11], "dskb02 counts and voxel grid", path, seg)
            check!(fails, nb[4] == cb[4] && nb[5] === cb[5] && nb[6] == cb[6] && nb[7] == cb[7], "dskb02 bounds and scale", path, seg)
            nv, np = dskz02(h, d)
            check!(fails, (nv, np) == SPICE.dskz02(ch, cd), "dskz02", path, seg)
            check!(fails, dskv02(h, d, 1, nv) == c_dskv02(ch, cd, 1, nv), "dskv02 all", path, seg)
            check!(fails, dskp02(h, d, 1, np) == c_dskp02(ch, cd, 1, np), "dskp02 all", path, seg)
            for _ in 1:20
                a = rand(rng, 1:nv); r = rand(rng, 1:50)
                check!(fails, dskv02(h, d, a, r) == c_dskv02(ch, cd, a, r), "dskv02", path, seg, a, r)
                a = rand(rng, 1:np); r = rand(rng, 1:50)
                check!(fails, dskp02(h, d, a, r) == c_dskp02(ch, cd, a, r), "dskp02", path, seg, a, r)
            end
            # Every plate in the exhaustive run, every tenth plate in the default run.
            check!(fails, all(dskn02(h, d, k) == c_dskn02(ch, cd, k) for k in 1:(FULL ? 1 : 10):np), "dskn02", path, seg)
            for item in 1:14
                full = dski02(h, d, item, 1, 10_000_000)
                check!(fails, full == c_dski02(ch, cd, item, 1, 2_000_000), "dski02 all", path, seg, item)
                n = length(full)
                for _ in 1:(n > 1 ? 5 : 0)
                    a = rand(rng, 1:n); r = rand(rng, 1:100)
                    check!(fails, dski02(h, d, item, a, r) == c_dski02(ch, cd, item, a, r), "dski02", path, seg, item, a, r)
                end
            end
            for item in 15:19
                full = dskd02(h, d, item, 1, 10_000_000)
                check!(fails, bits_equal(full, c_dskd02(ch, cd, item, 1, 2_000_000)), "dskd02 all", path, seg, item)
                n = length(full)
                for _ in 1:(n > 1 ? 5 : 0)
                    a = rand(rng, 1:n); r = rand(rng, 1:100)
                    check!(fails, bits_equal(dskd02(h, d, item, a, r), c_dskd02(ch, cd, item, a, r)), "dskd02", path, seg, item, a, r)
                end
            end
            d = dlafns(h, d)
            cd = SPICE.dlafns(ch, cd)
            seg += 1
        end
        c_dascls(ch)
        dascls(h)
    end
    @test isempty(fails)
    return nothing
end

"Part of group 12: (c) dskx02 on single segments."
function dsk_part_3(env)
    (; rng, dir, tk, spk, specs_a, specs_b, specs_c, files, wctx, comments) = env
    nray = 0; nhit = 0; nbad = 0; maxerr = 0.0
    for name in (:a, :b, :c)
        specs = name === :a ? specs_a : name === :b ? specs_b : specs_c
        path = files[name][1]
        h = dasopr(path)
        ch = c_dasopr(path)
        d = dlabfs(h)
        cd = SPICE.dlabfs(ch)
        for s in specs
            scale = maximum(norm, s.verts) / 3
            for k in 1:nsample(100, 2500)
                v, dirv = dsk_ray(rng, rand(rng, 1:5), (s.verts, s.plates))
                kind_scale = k % 2 == 0 ? scale : 1.0
                v *= kind_scale
                cf, cp, cx = c_dskx02(ch, cd, v, dirv)
                r = dskx02(h, d, v, dirv)
                nray += 1
                if cf != (r !== nothing) || (cf && cp != r[1])
                    nbad += 1
                elseif cf
                    nhit += 1
                    maxerr = max(maxerr, norm(cx - r[2]))
                end
            end
            d = dlafns(h, d)
            cd = SPICE.dlafns(ch, cd)
        end
        c_dascls(ch)
        dascls(h)
    end
    measured(
        @sprintf(
            "  dskx02: %d rays on 10 segments, %d intercepts, %d differences in found or plate, max |dxpt| = %.3e km",
            nray, nhit, nbad, maxerr
        )
    )
    @test nbad == 0
    @test maxerr == 0.0
    @test nhit > nsample(250, 8_000)
    # Regression: `xdda` signals ARRAYTOOSMALL from 50000 voxels even for a ray that meets a
    # plate, and Almanac does too. A plate 60000 km long makes about 60006 x 6 x 6 voxels.
    lv = [
        V3(0.0, 0.5, 0.5), V3(60000.0, 0.5, 0.5), V3(0.0, 0.501, 0.5),
        V3(1.0, 0.5, 0.5), V3(1.0, 0.5, 0.501), V3(1.0, 0.501, 0.5),
    ]
    lp = [P3(1, 2, 3), P3(4, 5, 6)]
    lpath = joinpath(dir, "long.bds")
    rm(lpath; force = true)
    lxd, lxi = dskmi2(lv, lp, 1.0e-4, 3, 700_000, 700_000, 700_000, true, 1_600_000)
    lmn, lmx = dskrb2(lv, lp, 3, zeros(10))
    lw = dskopn(lpath, "long", 0)
    dskw02(
        lw, 499, 1, 2, "IAU_MARS", 3, zeros(10), -1.0, 60001.0, 0.0, 1.0, lmn, lmx,
        -1.0e9, 1.0e9, lv, lp, lxd, lxi
    )
    dskcls(lw)
    lh = dasopr(lpath)
    lch = c_dasopr(lpath)
    try
        ld = dlabfs(lh)
        lcd = SPICE.dlabfs(lch)
        b02 = dskb02(lh, ld)
        voxsiz, voxori, n1 = b02[5], b02[6], b02[7][1]
        @test n1 > 50_000
        dirx = V3(1.0, 0.0, 0.0)
        # the vertex in the voxel from which `count` voxels of the ray are in the grid
        from(count) = V3(voxori[1] + (n1 - count + 0.5) * voxsiz, 0.5002, 0.5002)
        for (vtx, kind) in ((V3(-5.0, 0.5002, 0.5002), :arraytoosmall), (from(50_000), :arraytoosmall), (from(49_999), :none))
            @test (vtx, alm_kind(() -> dskx02(lh, ld, vtx, dirx))) ==
                (vtx, kind) == (vtx, c_kind(() -> c_dskx02(lch, lcd, vtx, dirx)))
        end
        @test dskx02(lh, ld, from(49_999), dirx) === nothing && !c_dskx02(lch, lcd, from(49_999), dirx)[1]
    finally
        c_dascls(lch)
        dascls(lh)
    end
    dsk_plate_buffer(dir)
    dsk_shared_lists(dir)
    return nothing
end

"""
    dsk_shared_lists(dir)

Regression: a crafted segment whose 2000 voxels share one list of 500 plates, described
by three DLA descriptors. `dskx02` throws before it tests the plates, as CSPICE does,
and the file loads with the list read once; both took minutes on larger such files.
"""
function dsk_shared_lists(dir)
    g, l = 2000, 500
    path = joinpath(dir, "shared.bds")
    rm(path; force = true)
    fix = zeros(Int, 100_007)
    fix[1:7] .= (g, 1, 1, 1, g, l + 1, 0)
    fix[8:(7 + g)] .= 1:g
    spaixi = vcat(fix, fill(1, g), l, fill(1, l), zeros(Int, 3))
    spaixd = [0.0, 1.0, 100.0, 101.0, 100.0, 100.0, 0.0, 0.0, 0.0, 1.0]
    verts = [0.0 1.0 0.0; 100.0 100.0 101.0; 100.0 100.0 100.0]
    w = dskopn(path, "shared", 0)
    dskw02(
        w, 499, 1, 2, "IAU_MARS", 3, zeros(10), 0.0, Float64(g), 0.0, 101.0, 0.0, 101.0,
        -1.0e9, 1.0e9, verts, reshape([1, 2, 3], 3, 1), spaixd, spaixi
    )
    for _ in 1:2
        dlabns(w)
        dlaens(w)
    end
    dascls(w)
    w = dasopw(path)                     # the empty segments get the first descriptor
    f1 = Int(dasrdi(w, 2, 2)[1])
    d1 = dasrdi(w, f1, f1 + 7)
    p = Int(d1[2])
    while p != -1
        dasudi(w, p + 2, p + 7, d1[3:8])
        p = Int(dasrdi(w, p + 1, p + 1)[1])
    end
    dascls(w)
    v, r = V3(0.1, 0.5, 0.5), V3(1.0, 0.0, 0.0)
    h = dasopr(path)
    ch = c_dasopr(path)
    try
        kind = c_kind(() -> c_dskx02(ch, SPICE.dlabfs(ch), v, r))
        @test kind === :arraytoosmall
        @test alm_kind(() -> dskx02(h, dlabfs(h), v, r)) === kind
        ctx = alm_context([path])
        segs = KernelSet(ctx).dsk[Int32(499)]
        @test length(segs) == 3 && all(s -> alm_kind(() -> dskx02(ctx, s, v, r)) === kind, segs)
    finally
        c_dascls(ch)
        dascls(h)
    end
    return nothing
end

"""
    dsk_plate_buffer(dir)

The plate buffer of `dskx02`. CSPICE splits the voxels of the ray that are not in an
empty coarse voxel into two groups (the first half, then the rest), collects the plate
lists of a group with their repetitions, and signals ARRAYTOOSMALL from 256001 plates
on, before it tests a plate; the second group is collected only if the first has no
hit. The plates are 1200 wedges in the planes y = const of a row of about 440 voxels of
2 km along x: 600 reach along the whole row, 600 along the half x < 440, so a voxel
of that half lists 1200 plates and a voxel of the other half 600. The rays run along
the row beside the wedges; a plate at x = 800 faces the rays along -x at z = 0.5.
"""
function dsk_plate_buffer(dir)
    len = 880.0
    verts = V3[]
    plates = P3[]
    for (i, reach) in enumerate((len, len / 2)), k in 1:600
        y = 0.1 + 0.8 * (k - 1) / 599 + 1.0e-4 * (i - 1)
        append!(verts, (V3(0.0, y, 0.0), V3(reach, y, 0.0), V3(0.0, y, 1.0)))
        push!(plates, P3(length(verts) - 2, length(verts) - 1, length(verts)))
    end
    append!(verts, (V3(800.0, 1.2, 0.2), V3(800.0, 1.8, 0.5), V3(800.0, 1.2, 0.8)))
    push!(plates, P3(length(verts) - 2, length(verts) - 1, length(verts)))
    avext = sum(plates) do p
        a, b, c = verts[p[1]], verts[p[2]], verts[p[3]]
        sum(i -> maximum((a[i], b[i], c[i])) - minimum((a[i], b[i], c[i])), 1:3)
    end / (3 * length(plates))
    xd, xi = dskmi2(verts, plates, 2.0 / avext, 1, 1_000_000, 10_000, 1_000_000, false, 1_200_000)
    mn, mx = dskrb2(verts, plates, 3, zeros(10))
    path = joinpath(dir, "plates.bds")
    rm(path; force = true)
    w = dskopn(path, "plates", 0)
    dskw02(KernelSet(default_context()), w, 499, 1, 2, "IAU_MARS", 3, zeros(10), -1.0, len + 1, 0.0, 2.0, mn, mx, -1.0e9, 1.0e9, verts, plates, xd, xi)
    dskcls(w)
    h = dasopr(path)
    ch = c_dasopr(path)
    try
        d = dlabfs(h)
        cd = SPICE.dlabfs(ch)
        voxsiz, voxori, ext = dskb02(h, d)[5:7]
        @test 400 < ext[1] < 480 && ext[2] <= 3 && ext[3] <= 3     # a row of voxels along x
        px, mx_ = V3(1.0, 0.0, 0.0), V3(-1.0, 0.0, 0.0)
        # A ray along +x from the voxel `k` of the row.
        from(k) = V3(voxori[1] + (k - 0.5) * voxsiz, 1.5, 0.5)
        cases = [
            (from(1), px, :arraytoosmall),                    # the first group
            (V3(len + 1.0, 1.5, 0.5), mx_, :none),            # a hit in the first group
            (V3(len + 1.0, 1.5, 1.5), mx_, :arraytoosmall),   # the second group
            [(from(k), px, :none) for k in 8:16]...,          # about the limit
        ]
        kinds = [c_kind(() -> c_dskx02(ch, cd, v, r)) for (v, r) in cases]
        @test (kinds[1], kinds[3]) == (:arraytoosmall, :arraytoosmall) && kinds[2] === :none
        @test any(==(:none), kinds[4:end]) && any(==(:arraytoosmall), kinds[4:end])
        @test [alm_kind(() -> dskx02(h, d, v, r)) for (v, r) in cases] == kinds
        @test dskx02(h, d, cases[2][1], mx_) == c_dskx02(ch, cd, cases[2][1], mx_)[2:3]
        # A loaded segment bounds the plates of the rest of the ray by its largest lists.
        ctx = alm_context([path])
        seg = KernelSet(ctx).dsk[Int32(499)][1]
        @test [alm_kind(() -> dskx02(ctx, seg, v, r)) for (v, r) in cases] == kinds
        # Regression: a header with grid extents of zero gives no bound (and no write past
        # the bound list) at load; `dskx02` reports the header when the segment is used.
        hd = seg.hdr
        bad = Almanac.DSK02Header(
            hd.nv, hd.np, hd.nvxtot, hd.vtxbds, hd.voxsiz, hd.voxori, (0, 0, 0), hd.cgscal,
            hd.vtxnpl, hd.voxnpt, hd.voxnpl
        )
        badseg = DSKSegment(seg.file, seg.fileid, seg.dladsc, seg.dskdsc, seg.boxctr, seg.boxrad, bad, seg.voxtop)
        ints = KernelSet(ctx).dskfiles[seg.file].ints
        @test Almanac._dsk_voxtop(ints, badseg) == Almanac._DSK_NOTOP
    finally
        c_dascls(ch)
        dascls(h)
    end
    return nothing
end

"Part of group 12: (d) dskxsi on the loaded files."
function dsk_part_4(env)
    (; rng, dir, tk, spk, specs_a, specs_b, specs_c, files, wctx, comments) = env
    (; loadlist, ctx, ks, shape_e, shape_r, shape_w) = env
    surface_lists = (
        (), [1], [2], [3], [4], [5], [6], [7], [1, 2], [2, 5], [3, 7], [5, 6],
        [7, 6, 5, 4, 3, 2, 1],
    )
    rows = Tuple{String, Int, Int, Int, Int, Int, Float64, Float64}[]
    function run_case(label, nfull, fixref, kinds, shapes, epochs, tol)
        n = nsample(nfull ÷ 25, nfull)
        nhit = 0; nfound = 0; nplate = 0; nstale = 0; maxerr = 0.0; maxrot = 0.0; maxacr = 0.0
        for k in 1:n
            srf = surface_lists[rand(rng, 1:length(surface_lists))]
            et = epochs[rand(rng, 1:length(epochs))]
            v, d = dsk_ray(rng, kinds[rand(rng, 1:length(kinds))], shapes[rand(rng, 1:length(shapes))])
            cf, same, plate, stale, err, inframe, across = compare_xsi(ctx, ks, "MARS", srf, et, fixref, v, d)
            nhit += cf
            nfound += !same
            nstale += stale
            nplate += same && cf && !plate && !stale
            same && cf && inframe && (maxerr = max(maxerr, err))
            same && cf && !inframe && (maxrot = max(maxrot, err))
            same && cf && !inframe && (maxacr = max(maxacr, across))
        end
        push!(rows, (label, n, nhit, nfound, nplate, nstale, maxerr, maxrot))
        @test nfound == 0
        @test nplate == 0
        @test maxerr == 0.0          # the segment that wins has the frame of the ray
        # The ray is rotated into the segment frame, so rays differ by rounding: intercepts
        # agree to `tol` across the ray, along it by 1 / angle (9e-15, 8e-12 km).
        @test maxacr <= tol / 100
        @test maxrot <= 100 * tol
        return @test nhit > n ÷ 50          # CSPICE finds no intercept from a vertex below the inner radius bound
    end
    epochs = (0.0, 75.0, 150.0, 1.0e5)
    run_case("IAU_MARS, toward the body", 15_000, "IAU_MARS", (1,), (shape_e,), epochs, 1.0e-11)
    run_case("IAU_MARS, random direction", 8_000, "IAU_MARS", (2,), (shape_e,), epochs, 1.0e-11)
    run_case("IAU_MARS, from inside", 8_000, "IAU_MARS", (3,), (shape_e,), epochs, 1.0e-11)
    run_case("IAU_MARS, vertices and edges", 12_000, "IAU_MARS", (4,), (shape_e, shape_r, shape_w), epochs, 1.0e-11)
    run_case("IAU_MARS, vertex on the surface", 6_000, "IAU_MARS", (5,), (shape_e, shape_r, shape_w), epochs, 1.0e-11)
    run_case("MARS_TILT, mixed", 8_000, "MARS_TILT", (1, 2, 3), (shape_e,), epochs, 1.0e-11)
    run_case("MARS_PCK2, mixed", 8_000, "MARS_PCK2", (1, 2, 3), (shape_e,), epochs, 1.0e-11)
    measured("  dskxsi against CSPICE (13 surface lists, 4 epochs, 9 segments of body 499):")
    measured("    case                              rays    hits  found/segment diff  plate diff  CSPICE stale plate  max |dxpt| km (same frame)  (other frame)")
    for r in rows
        measured(@sprintf("    %-32s %6d  %6d  %18d  %10d  %18d  %.3e  %.3e", r...))
    end
    @test sum(r -> r[6], rows) > 0   # the CSPICE defect shows

    # The other body, and the longitude seam of the two halves of surface 5.
    nbad = 0
    for k in 1:nsample(300, 3000)
        v = V3(randn(rng, 3)) * 5
        d = V3(randn(rng, 3)) - v
        cf, same, plate, stale, err, _ = compare_xsi(ctx, ks, "PHOBOS", (), 10.0, "PHOBOS_FIX", v, d)
        nbad += !(same && (plate || stale) && err <= 1.0e-11)
    end
    @test nbad == 0
    nbad = 0; nhit = 0
    nseam = nsample(400, 4000)
    for k in 1:nseam
        lat = (rand(rng) - 0.5) * 3
        lon = rand(rng, (0.0, pi, -pi)) + (rand(rng, Bool) ? 0.0 : 1.0e-9 * randn(rng))
        target = 3.6 * V3(cos(lon) * cos(lat), sin(lon) * cos(lat), sin(lat))
        v = target * 2 + V3(0.0, 0.0, randn(rng))
        cf, same, plate, stale, err, _ = compare_xsi(ctx, ks, "MARS", [5], 0.0, "IAU_MARS", v, target - v)
        nhit += cf
        nbad += !(same && (plate || stale) && err == 0.0)
    end
    @test nbad == 0 && nhit > 3 * nseam ÷ 4
    return nothing
end

"Part of group 12: (d) dskxv, argument forms and coverage in time."
function dsk_part_5(env)
    (; rng, dir, tk, spk, specs_a, specs_b, specs_c, files, wctx, comments) = env
    (; loadlist, ctx, ks, shape_e, shape_r, shape_w) = env
    n = nsample(1000, 5000)
    vtx = V3[]; dirs = V3[]
    for k in 1:n
        v, d = dsk_ray(rng, rand(rng, 1:4), shape_r)
        push!(vtx, v); push!(dirs, d)
    end
    for (srf, et, fixref) in (
            ((), 0.0, "IAU_MARS"), ([2, 5], 75.0, "IAU_MARS"),
            ([6], 75.0, "IAU_MARS"), ([3, 7], 0.0, "MARS_TILT"),
        )
        cx, cf = c_dskxv("MARS", srf, et, fixref, vtx, dirs)
        nx, nf = dskxv(ctx, false, "MARS", srf, et, fixref, vtx, dirs)
        @test nf == cf
        @test maximum(norm(cx[i] - nx[i]) for i in 1:n if cf[i]) <= (isempty(srf) || fixref != "IAU_MARS" ? 1.0e-11 : 0.0)
        @test all(iszero(nx[i]) for i in 1:n if !nf[i])
        # The matrix form, vectors of plain vectors, and integer IDs give the same.
        mx, mf = dskxv(
            ctx, false, 499, srf, et, Almanac.namfrm(ctx, fixref),
            reduce(hcat, vtx), reduce(hcat, dirs)
        )
        @test mx == nx && mf == nf
        px, pf = dskxv(
            ctx, false, "mars", collect(srf), et, lowercase(fixref),
            Vector.(vtx[1:50]), Vector.(dirs[1:50])
        )
        @test px == nx[1:50] && pf == nf[1:50]
    end
    # Coverage in time of surface 6: the first segment only, both, the second only, none.
    v = V3(10.0, 1.0, 2.0)
    r(et) = dskxsi(ctx, false, "MARS", [6], et, "IAU_MARS", v, -v)
    @test r(0.0)[2].dskdsc.stop == 100.0 && r(25.0)[2].dskdsc.stop == 100.0
    @test r(75.0)[2].dskdsc.stop == 200.0 && r(100.0)[2].dskdsc.stop == 200.0
    @test r(150.0)[2].dskdsc.stop == 200.0 && r(200.0) !== nothing
    @test r(-1.0e-9) === nothing && r(200.0 + 1.0e-9) === nothing && r(1.0e5) === nothing
    for et in (0.0, 25.0, 50.0, 75.0, 100.0, 150.0, 200.0, 201.0, -1.0)
        cf, cx = c_dskxsi("MARS", [6], et, "IAU_MARS", v, -v)
        @test cf == (r(et) !== nothing) && (!cf || cx == r(et)[1])
    end
    # The default context and a KernelSet give what the explicit context gives.
    @test dskxsi(ks, false, 499, (), 0.0, "IAU_MARS", v, -v) == dskxsi(ctx, false, 499, (), 0.0, "IAU_MARS", v, -v)
    kclear()
    foreach(furnsh, loadlist)
    @test dskxsi(false, 499, (), 0.0, "IAU_MARS", v, -v) == dskxsi(ctx, false, 499, (), 0.0, "IAU_MARS", v, -v)
    @test dskxv(false, 499, (), 0.0, "IAU_MARS", [v], [-v]) == dskxv(ctx, false, 499, (), 0.0, "IAU_MARS", [v], [-v])
    xpt, seg, plid = dskxsi(false, 499, [2], 0.0, "IAU_MARS", v, -v)
    @test dskgd(seg).surfce == 2 && dskz02(seg) == (length(shape_r[1]), length(shape_r[2]))
    @test dskb02(seg)[1:2] == dskz02(seg)
    @test dskp02(seg, plid, 1) == dskp02(ctx, seg, plid, 1) == [shape_r[2][plid]]
    @test dskv02(seg, 3, 2) == dskv02(ks, seg, 3, 2) == shape_r[1][3:4]
    @test dskv02(seg, 3, big(2)^70) == dskv02(seg, 3, typemax(Int))   # regression: InexactError
    @test dskn02(seg, plid) == dskn02(ctx, seg, plid) == dskn02(ks, seg, plid)
    @test dski02(seg, 2, 1, 1) == dski02(ctx, seg, 2, 1, 1) == [length(shape_r[2])]
    @test dskd02(seg, 19, 1, 3) == dskd02(ks, seg, 19, 1, 3) == collect(shape_r[1][1])
    @test dskx02(seg, v, -v) == dskx02(ctx, seg, v, -v) == dskx02(ks, seg, v, -v)
    # `dskxsi` moves a far vertex onto a sphere around the body first, so the point can
    # differ from that of `dskx02` in the last bits.
    @test dskx02(seg, v, -v)[1] == plid && norm(dskx02(seg, v, -v)[2] - xpt) <= 1.0e-13
    @test pltnp(
        xpt, dskv02(seg, shape_r[2][plid][1], 1)[1], dskv02(seg, shape_r[2][plid][2], 1)[1],
        dskv02(seg, shape_r[2][plid][3], 1)[1]
    )[2] <= 1.0e-12
    kclear()
    return nothing
end

"Part of group 12: (e) plate utilities."
function dsk_part_6(env)
    (; rng, dir, tk, spk, specs_a, specs_b, specs_c, files, wctx, comments) = env
    (; loadlist, ctx, ks, shape_e, shape_r, shape_w) = env
    maxd = 0.0
    fails = Failures()
    for _ in 1:nsample(200, 2000)
        p = V3(randn(rng, 3)) * 3
        a, b, c = V3(randn(rng, 3)), V3(randn(rng, 3)), V3(randn(rng, 3))
        rand(rng) < 0.05 && (c = a + rand(rng) * (b - a))      # a degenerate plate
        rand(rng) < 0.02 && (b = a; c = a)
        np_, nd = pltnp(p, a, b, c)
        cp_, cd = SPICE.pltnp(collect(p), collect(a), collect(b), collect(c))
        maxd = max(maxd, norm(np_ - cp_), abs(nd - cd))
        check!(fails, pltnrm(a, b, c) == SPICE.pltnrm(collect(a), collect(b), collect(c)), "pltnrm", a, b, c)
        delta = randn(rng)
        check!(fails, collect(pltexp([a, b, c], delta)) == SPICE.pltexp([collect(a), collect(b), collect(c)], delta), "pltexp", a, b, c, delta)
        check!(fails, pltexp(hcat(a, b, c), delta) == pltexp((a, b, c) |> collect, delta), "pltexp matrix form", a, b, c, delta)
    end
    @test isempty(fails)
    # Fixed cases: three vertices exactly on one line, with the longest edge first, second
    # and third. A random plate reaches these branches about once in a thousand.
    for (a, b, c) in (
                (V3(0.0, 0.0, 0.0), V3(2.0, 0.0, 0.0), V3(1.0, 0.0, 0.0)),
                (V3(1.0, 0.0, 0.0), V3(0.0, 0.0, 0.0), V3(2.0, 0.0, 0.0)),
                (V3(2.0, 0.0, 0.0), V3(1.0, 0.0, 0.0), V3(0.0, 0.0, 0.0)),
            ),
            p in (V3(0.5, 1.0, 0.0), V3(-1.0, 2.0, 3.0), V3(5.0, 0.0, 1.0))

        np_, nd = pltnp(p, a, b, c)
        cp_, cd = SPICE.pltnp(collect(p), collect(a), collect(b), collect(c))
        maxd = max(maxd, norm(np_ - cp_), abs(nd - cd))
    end
    @test maxd == 0.0
    fails = Failures()
    for (k, s) in enumerate((specs_a..., specs_b..., specs_c...))
        check!(fails, pltar(s.verts, s.plates) === c_pltar(s.verts, s.plates), "pltar", k)
        check!(fails, pltar(reduce(hcat, s.verts), reduce(hcat, s.plates)) === pltar(s.verts, s.plates), "pltar matrix form", k)
        length(s.plates) >= 4 && check!(fails, pltvol(s.verts, s.plates) === c_pltvol(s.verts, s.plates), "pltvol", k)
    end
    @test isempty(fails)
    ev, ep = shape_e
    @test isapprox(pltvol(ev, ep), 4 / 3 * pi * 3.0 * 2.5 * 2.0; rtol = 2.0e-2)
    @test pltvol(cube_shape(1.0)...) ≈ 8.0 && pltar(cube_shape(1.0)...) ≈ 24.0
    # Regression: the matrix form read column `i` by its index, not as the i-th column.
    cv, cp = cube_shape(1.0)
    @test pltvol(ZeroBased(reduce(hcat, cv)), cp) == pltvol(cv, cp)
    @test pltar(ev, P3[]) == 0.0
    @test alm_kind(() -> pltar(ev[1:2], [P3(1, 2, 1)])) === :toofewvertices
    @test alm_kind(() -> pltar(ev, [P3(1, 2, 0)])) === :indexoutofrange
    @test alm_kind(() -> pltar(ev, [[1.5, 2.0, 3.0]])) === :badarg
    @test alm_kind(() -> pltvol(ev[1:3], ep[1:4])) === :toofewvertices
    @test alm_kind(() -> pltvol(ev, ep[1:3])) === :toofewplates
    @test alm_kind(() -> pltvol(ev, [P3(1, 2, 3), P3(1, 2, 3), P3(1, 2, 3), P3(1, 2, length(ev) + 1)])) === :indexoutofrange
    @test alm_kind(() -> pltnrm([1.0, 2.0], ev[1], ev[2])) === :badarg
    @test alm_kind(() -> pltexp([ev[1], ev[2]], 0.1)) === :badarg
    return nothing
end

"Part of group 12: (e) surface names and codes."
function dsk_part_7(env)
    (; rng, dir, tk, spk, specs_a, specs_b, specs_c, files, wctx, comments) = env
    (; loadlist, ctx, ks, shape_e, shape_r, shape_w) = env
    fails = Failures()
    for (code, body) in (
            (1, 499), (2, 499), (3, 499), (22, 499), (5, 499), (6, 499), (1, 401),
            (7, 499), (1, 5), (-3, 499),
        )
        check!(fails, srfc2s(ctx, code, body) == SPICE.srfc2s(code, body), "srfc2s", code, body)
    end
    for (code, body) in (
            (1, "MARS"), (22, "499"), (1, "phobos"), (6, "Mars"), (5, "MARS"),
            (1, "NO SUCH BODY"), (9, "MARS"),
        )
        check!(fails, srfcss(ctx, code, body) == SPICE.srfcss(code, body), "srfcss", code, body)
    end
    for name in (
            "Ellipsoid One", "ellipsoid   one", " ROUGH ", "rough", "tilted cube",
            "old name", "OLD NAME", "p shape", "12", " -7 ", "nothing", " ", "1.5", "-1.5", "2e1", "x1",
            # Regression: `nparsi_` is `nparsd_` cut toward zero, so it takes pi, commas
            # and blanks inside the number, and the bounds of 32-bit integers after the cut.
            "pi", "-PI", "1,000", "1 000", "2147483647.9", "-2147483648.5", "2147483648", "1d1",
        )
        for body in (499, 401, 5)
            check!(fails, srfscc(ctx, name, body) == SPICE.srfscc(name, body), "srfscc", repr(name), body)
        end
        for body in ("MARS", "401", "NO SUCH BODY")
            check!(fails, srfs2c(ctx, name, body) == SPICE.srfs2c(name, body), "srfs2c", repr(name), body)
        end
    end
    @test isempty(fails)
    # An empty string is an error of the C interface of CSPICE.
    c_empty = c_kind(
        () -> ccall(
            (:srfscc_c, DSKLIB), Cvoid, (Cstring, Cint, Ref{Cint}, Ref{Cint}),
            "", 499, Ref{Cint}(0), Ref{Cint}(0)
        )
    )
    @test alm_kind(() -> srfscc(ctx, "", 499)) === :emptystring === c_empty
    @test alm_kind(() -> srfs2c(ctx, "", "MARS")) === :emptystring
    @test alm_kind(() -> srfs2c(ctx, "ROUGH", "")) === :emptystring
    @test alm_kind(() -> srfcss(ctx, 1, "")) === :emptystring
    # A context without the variables has no names; a bad map is an error.
    empty = SpiceContext()
    @test srfc2s(empty, 1, 499) == ("1", false) && srfscc(empty, "ROUGH", 499) === nothing
    @test srfscc(empty, "17", 499) == 17
    function bad_map(text)
        p = joinpath(dir, "badmap_$(hash(text)).tk")
        write(p, "KPL/FK\n\\begindata\n" * text * "\n\\begintext\n")
        c = SpiceContext()
        furnsh(c, p)
        SPICE.kclear()
        SPICE.furnsh(p)
        ck = c_kind(
            () -> ccall(
                (:srfscc_c, DSKLIB), Cvoid, (Cstring, Cint, Ref{Cint}, Ref{Cint}),
                "X", 499, Ref{Cint}(0), Ref{Cint}(0)
            )
        )
        return alm_kind(() -> srfscc(c, "X", 499)), alm_kind(() -> srfc2s(c, 1, 499)), ck
    end
    for (text, kind) in (
            ("NAIF_SURFACE_NAME = ( 'A' )", :badsurfacemap),
            ("NAIF_SURFACE_NAME = ( 'A' )\nNAIF_SURFACE_CODE = ( 1 )\nNAIF_SURFACE_BODY = ( 'B' )", :badvariabletype),
            ("NAIF_SURFACE_NAME = ( 'A', 'B' )\nNAIF_SURFACE_CODE = ( 1 )\nNAIF_SURFACE_BODY = ( 499, 499 )", :arraysizemismatch),
            ("NAIF_SURFACE_NAME = ( 'A', ' ' )\nNAIF_SURFACE_CODE = ( 1, 2 )\nNAIF_SURFACE_BODY = ( 499, 499 )", :blanknameassigned),
            ("NAIF_SURFACE_NAME = ( 'A' )\nNAIF_SURFACE_CODE = ( 3.0D9 )\nNAIF_SURFACE_BODY = ( 499 )", :intoutofrange),
        )
        @test bad_map(text) == (kind, kind, kind)
    end
    # Regression: the codes and bodies of the map are read by `gipool_`, which rounds a tie
    # away from zero (body 498, both codes 2).
    let p = joinpath(dir, "halfmap.tk")
        write(
            p, "KPL/FK\n\\begindata\nNAIF_SURFACE_NAME = ( 'HALF A', 'HALF B' )\n" *
                "NAIF_SURFACE_CODE = ( 1.5, 2.5 )\nNAIF_SURFACE_BODY = ( 499, 498.5 )\n\\begintext\n"
        )
        c = SpiceContext()
        furnsh(c, p)
        SPICE.kclear()
        SPICE.furnsh(p)
        for (name, body) in (("HALF A", 499), ("HALF B", 499), ("HALF B", 498))
            @test srfscc(c, name, body) == SPICE.srfscc(name, body)
        end
        @test srfscc(c, "HALF B", 499) == 3
    end
    oracle_load(loadlist)
    return nothing
end

"Part of group 12: (e) latsrf and srfnrm."
function dsk_part_8(env)
    (; rng, dir, tk, spk, specs_a, specs_b, specs_c, files, wctx, comments) = env
    (; loadlist, ctx, ks, shape_e, shape_r, shape_w) = env
    lonlat = [[2pi * rand(rng) - pi, pi * rand(rng) - pi / 2] for _ in 1:nsample(100, 400)]
    push!(lonlat, [0.0, pi / 2], [0.0, -pi / 2], [pi, 0.0], [-pi, 0.0])
    fails = Failures()
    for (method, target, fixref, tol) in (
            ("ELLIPSOID", "MARS", "IAU_MARS", 1.0e-13),
            ("ellipsoid", "499", "MARS_TILT", 1.0e-13),
            ("DSK/UNPRIORITIZED", "MARS", "IAU_MARS", 1.0e-13),
            ("DSK/UNPRIORITIZED/SURFACES = 1", "MARS", "IAU_MARS", 1.0e-13),
            ("dsk/unprioritized/surfaces = \"Ellipsoid One\", rough", "MARS", "IAU_MARS", 1.0e-13),
            ("UNPRIORITIZED/DSK/SURFACES=2,5", "MARS", "IAU_MARS", 1.0e-13),
            ("DSK / SURFACES = \"tilted cube\" / UNPRIORITIZED", "MARS", "MARS_TILT", 1.0e-11),
            ("DSK/UNPRIORITIZED/SURFACES = 7, 3", "MARS", "MARS_PCK2", 1.0e-11),
            ("DSK/UNPRIORITIZED/SURFACES = \"p shape\"", "PHOBOS", "PHOBOS_FIX", 1.0e-11),
        )
        for et in (0.0, 75.0)
            cpts = c_latsrf(method, target, et, fixref, lonlat)
            npts = latsrf(ctx, method, target, et, fixref, lonlat)
            within!(fails, maximum(norm(cpts[i] - npts[i]) for i in eachindex(cpts)), tol, "latsrf", method, target, fixref, et)
            check!(fails, latsrf(ctx, method, target, et, fixref, reduce(hcat, lonlat)) == npts, "latsrf matrix form", method, target, fixref, et)
            cn = c_srfnrm(method, target, et, fixref, cpts)
            nn = srfnrm(ctx, method, target, et, fixref, cpts)
            within!(fails, maximum(norm(cn[i] - nn[i]) for i in eachindex(cn)), max(tol, 0.0) * 1.0e3, "srfnrm", method, target, fixref, et)
            check!(fails, all(abs(norm(v) - 1) <= 4eps() for v in nn), "srfnrm unit length", method, target, fixref, et)
            check!(fails, srfnrm(ctx, method, target, et, fixref, reduce(hcat, cpts)) == nn, "srfnrm matrix form", method, target, fixref, et)
        end
    end
    @test isempty(fails)
    # Error kinds of the method string, the target and the frame, as CSPICE.
    c_latsrf_kind(method, target, fixref) = c_kind(
        () -> ccall(
            (:latsrf_c, DSKLIB), Cvoid,
            (Cstring, Cstring, Float64, Cstring, Cint, Ptr{Float64}, Ptr{Float64}), method, target,
            0.0, fixref, 1, [0.1, 0.2], zeros(3)
        )
    )
    c_srfnrm_kind(method, target, fixref, p) = c_kind(
        () -> ccall(
            (:srfnrm_c, DSKLIB), Cvoid,
            (Cstring, Cstring, Float64, Cstring, Cint, Ptr{Float64}, Ptr{Float64}), method, target,
            0.0, fixref, 1, collect(p), zeros(3)
        )
    )
    for (method, target, fixref) in (
            ("DSK", "MARS", "IAU_MARS"),
            ("DSK/UNPRIORITIZED/SURFACES", "MARS", "IAU_MARS"),
            ("DSK/UNPRIORITIZED/SURFACES =", "MARS", "IAU_MARS"),
            ("DSK/UNPRIORITIZED/SURFACES = 1,", "MARS", "IAU_MARS"),
            ("DSK/UNPRIORITIZED/SURFACES = 1 2", "MARS", "IAU_MARS"),
            ("DSK/UNPRIORITIZED/SURFACES = \"\"", "MARS", "IAU_MARS"),
            ("DSK/UNPRIORITIZED/SURFACES = \"open", "MARS", "IAU_MARS"),
            ("DSK/UNPRIORITIZED/SURFACES = nosuchname", "MARS", "IAU_MARS"),
            ("DSK/UNPRIORITIZED/UNPRIORITIZED", "MARS", "IAU_MARS"),
            ("DSK/UNPRIORITIZED/SURFACES = 1/SURFACES = 2", "MARS", "IAU_MARS"),
            ("DSK//UNPRIORITIZED", "MARS", "IAU_MARS"),
            ("DSK/UNPRIORITIZED/BOGUS", "MARS", "IAU_MARS"),
            ("DSK/UNPRIORITIZED/NADIR", "MARS", "IAU_MARS"),
            ("DSK/UNPRIORITIZED/TANGENT", "MARS", "IAU_MARS"),
            ("DSK/ELLIPSOID", "MARS", "IAU_MARS"), ("", "MARS", "IAU_MARS"),
            ("SPHERE", "MARS", "IAU_MARS"), ("ELLIPSOID/NADIR", "MARS", "IAU_MARS"),
            ("ELLIPSOID/NEAR POINT", "MARS", "IAU_MARS"), ("NEAR POINT: ELLIPSOID", "MARS", "IAU_MARS"),
            ("ELLIPSOID/TANGENT", "MARS", "IAU_MARS"), ("ELLIPSOID/BOGUS", "MARS", "IAU_MARS"),
            ("ELLIPSOID ELLIPSOID", "MARS", "IAU_MARS"), ("/ELLIPSOID", "MARS", "IAU_MARS"),
            ("ELLIPSOID", "NO SUCH BODY", "IAU_MARS"), ("ELLIPSOID", "MARS", "NO_SUCH_FRAME"),
            ("ELLIPSOID", "MARS", "IAU_EARTH"), ("ELLIPSOID", "MARS", "J2000"),
            ("DSK/UNPRIORITIZED", "EARTH", "IAU_EARTH"),
            ("DSK/UNPRIORITIZED/SURFACES = 99", "MARS", "IAU_MARS"),
            ("DSK/UNPRIORITIZED/SURFACES = 3", "MARS", "IAU_MARS"),
        )
        nk = alm_kind(() -> latsrf(ctx, method, target, 0.0, fixref, [[0.1, 0.2]]))
        ck = c_latsrf_kind(method, target, fixref)
        @test (method, nk) == (method, ck)
    end
    # Regression: a pair with three components is a `SpiceError` of kind `badarg`.
    @test alm_kind(() -> latsrf(ctx, "ELLIPSOID", "MARS", 0.0, "IAU_MARS", [[0.1, 0.2, 0.3]])) === :badarg
    on = c_latsrf("ELLIPSOID", "MARS", 0.0, "IAU_MARS", [[0.3, 0.4]])[1]
    for (method, p) in (
            ("ELLIPSOID", on * 1.01), ("ELLIPSOID", on * (1 + 1.0e-9)),
            ("DSK/UNPRIORITIZED/SURFACES = 1", on * 1.5),
            ("DSK/UNPRIORITIZED/SURFACES = 1", on * 0.99),
            ("DSK/UNPRIORITIZED/SURFACES = 3", V3(5.0, 0.0, 0.0)),
        )
        nk = alm_kind(() -> srfnrm(ctx, method, "MARS", 0.0, "IAU_MARS", [p]))
        @test (method, nk) == (method, c_srfnrm_kind(method, "MARS", "IAU_MARS", p))
    end
    @test alm_kind(() -> latsrf(ctx, "ELLIPSOID", "EARTH", 0.0, "IAU_EARTH", [[0.1, 0.2]])) !== :none
    # Regression: four radii give ARRAYTOOSMALL, as `bodvcd` does (`zzbodvcd` has room for 3
    # values).
    four = SpiceContext()
    pdpool(four, "BODY402_RADII", [1.0, 1.0, 1.0, 1.0])
    p402 = V3(1.0, 0.0, 0.0)
    try
        SPICE.pdpool("BODY402_RADII", [1.0, 1.0, 1.0, 1.0])
        @test alm_kind(() -> latsrf(four, "ELLIPSOID", "DEIMOS", 0.0, "IAU_DEIMOS", [[0.1, 0.2]])) ===
            :arraytoosmall === c_latsrf_kind("ELLIPSOID", "DEIMOS", "IAU_DEIMOS")
        @test alm_kind(() -> srfnrm(four, "ELLIPSOID", "DEIMOS", 0.0, "IAU_DEIMOS", [p402])) ===
            :arraytoosmall === c_srfnrm_kind("ELLIPSOID", "DEIMOS", "IAU_DEIMOS", p402)
    finally
        SPICE.dvpool("BODY402_RADII")
    end
    # Regression: `latsrf` gives NOFRAMEDATA for an unknown segment frame, because it calls
    # `zzdsksph` first (`dskxsi` and `srfnrm` give NOFRAMEINFO).
    tv = [V3(0.0, 0.0, 1.0), V3(1.0, 0.0, -0.5), V3(-0.5, 0.8, -0.5), V3(-0.5, -0.8, -0.5)]
    tp = [P3(1, 2, 3), P3(1, 3, 4), P3(1, 4, 2), P3(2, 4, 3)]
    fpath = joinpath(dir, "noframe.bds")
    rm(fpath; force = true)
    fxd, fxi = dskmi2(tv, tp, 1.0, 1, 1000, 1000, 1000, true, 103_000)
    fmn, fmx = dskrb2(tv, tp, 1, zeros(10))
    fw = dskopn(fpath, "noframe", 0)
    dskw02(fw, 402, 9, 2, 1_234_567, 1, zeros(10), DSK_FULL..., fmn, fmx, -1.0e9, 1.0e9, tv, tp, fxd, fxi)
    dskcls(fw)
    bad = SpiceContext()
    furnsh(bad, fpath)
    fv = V3(5.0, 0.0, 0.0)
    fp = V3(0.0, 0.0, 1.0)
    fm = "DSK/UNPRIORITIZED/SURFACES = 9"
    # The file is loaded again before each CSPICE call: a call that fails leaves the
    # body half buffered in `zzdsksbf`, and the next call then fails otherwise.
    fresh(f) = (SPICE.unload(fpath); SPICE.furnsh(fpath); f())
    SPICE.furnsh(fpath)
    try
        @test alm_kind(() -> latsrf(bad, fm, "DEIMOS", 0.0, "IAU_DEIMOS", [[0.1, 0.2]])) ===
            :noframedata === fresh(() -> c_latsrf_kind(fm, "DEIMOS", "IAU_DEIMOS"))
        @test alm_kind(() -> dskxsi(bad, false, 402, [9], 0.0, "IAU_DEIMOS", fv, -fv)) ===
            :noframeinfo === fresh(() -> c_kind(() -> c_dskxsi("DEIMOS", [9], 0.0, "IAU_DEIMOS", fv, -fv)))
        @test alm_kind(() -> srfnrm(bad, fm, "DEIMOS", 0.0, "IAU_DEIMOS", [fp])) ===
            :noframeinfo === fresh(() -> c_srfnrm_kind(fm, "DEIMOS", "IAU_DEIMOS", fp))
    finally
        SPICE.unload(fpath)
    end
    return nothing
end

"Part of group 12: (f) tolerances."
function dsk_part_9(env)
    (; rng, dir, tk, spk, specs_a, specs_b, specs_c, files, wctx, comments) = env
    (; loadlist, ctx, ks, shape_e, shape_r, shape_w) = env
    for k in 1:6
        @test dskgtl(ctx, k) === c_dskgtl(k)
    end
    @test alm_kind(() -> dskgtl(ctx, 0)) === :indexoutofrange === c_kind(() -> ccall((:dskgtl_c, DSKLIB), Cvoid, (Cint, Ref{Float64}), 0, Ref(0.0)))
    @test alm_kind(() -> dskgtl(ctx, 7)) === :indexoutofrange
    @test alm_kind(() -> dskstl(ctx, 0, 1.0)) === :indexoutofrange
    @test alm_kind(() -> dskstl(ctx, 5, 1.0)) === :immutablevalue === c_kind(() -> ccall((:dskstl_c, DSKLIB), Cvoid, (Cint, Float64), 5, 1.0))
    @test alm_kind(() -> dskstl(ctx, 6, 1.0)) === :immutablevalue
    # A large plate expansion and segment margin change the intercepts alike in both
    # engines.
    other = alm_context(loadlist)
    vtx = V3[]; dirs = V3[]
    for k in 1:nsample(1000, 3000)
        v, d = dsk_ray(rng, 4, shape_w)
        push!(vtx, v); push!(dirs, d)
    end
    base = dskxv(ctx, false, "MARS", [5], 0.0, "IAU_MARS", vtx, dirs)
    try
        for (k, val) in ((1, 1.0e-2), (2, 1.0e-3), (4, 1.0e-3))
            c_dskstl(k, val)
            dskstl(ctx, k, val)
            @test dskgtl(ctx, k) === val === c_dskgtl(k)
        end
        cx, cf = c_dskxv("MARS", [5], 0.0, "IAU_MARS", vtx, dirs)
        nx, nf = dskxv(ctx, false, "MARS", [5], 0.0, "IAU_MARS", vtx, dirs)
        @test nf == cf && all(cx[i] == nx[i] for i in eachindex(cx) if cf[i])
        @test (nx, nf) != base
        @test dskxv(other, false, "MARS", [5], 0.0, "IAU_MARS", vtx, dirs) == base
        @test dskgtl(other, 1) == 1.0e-10 && dskgtl(other, 2) == 1.0e-8
        on = c_latsrf("ELLIPSOID", "MARS", 0.0, "IAU_MARS", [[0.3, 0.4]])[1] * (1 + 1.0e-5)
        @test srfnrm(ctx, "ELLIPSOID", "MARS", 0.0, "IAU_MARS", [on]) == c_srfnrm("ELLIPSOID", "MARS", 0.0, "IAU_MARS", [on])
        @test alm_kind(() -> srfnrm(other, "ELLIPSOID", "MARS", 0.0, "IAU_MARS", [on])) === :pointnotonsurface
    finally
        for (k, val) in ((1, 1.0e-10), (2, 1.0e-8), (4, 1.0e-7))
            c_dskstl(k, val)
            dskstl(ctx, k, val)
        end
    end
    @test dskxv(ctx, false, "MARS", [5], 0.0, "IAU_MARS", vtx, dirs) == base
    return nothing
end

"Part of group 12: (f) kernel management."
function dsk_part_10(env)
    (; rng, dir, tk, spk, specs_a, specs_b, specs_c, files, wctx, comments) = env
    (; loadlist, ctx, ks, shape_e, shape_r, shape_w) = env
    @test ktotal(ctx, "DSK") == 3 == SPICE.ktotal("DSK")
    @test ktotal(ctx, "ALL") == 5 == SPICE.ktotal("ALL")
    for i in 1:3
        n = kdata(ctx, i, "DSK")
        c = SPICE.kdata(i, "DSK")
        @test n[1:3] == c[1:3] && n[2] == "DSK"
    end
    @test kdata(ctx, 4, "DSK") === nothing
    @test kinfo(ctx, files[:b][1])[1] == "DSK" == SPICE.kinfo(files[:b][1])[1]
    @test getfat(files[:a][2]) == ("DAS", "DSK")
    c2 = alm_context(loadlist)
    v = V3(10.0, 1.0, 2.0)
    xpt, seg, plid = dskxsi(c2, false, 499, [5], 0.0, "IAU_MARS", v, -v)
    unload(c2, files[:b][1])
    @test ktotal(c2, "DSK") == 2
    @test alm_kind(() -> dskxsi(c2, false, 499, [5], 0.0, "IAU_MARS", v, -v)) === :dskdatanotfound
    @test alm_kind(() -> dskv02(c2, seg, 1, 1)) === :nosuchhandle
    @test dskxsi(c2, false, 499, [1], 0.0, "IAU_MARS", v, -v) == dskxsi(ctx, false, 499, [1], 0.0, "IAU_MARS", v, -v)
    # A later file has priority only through the order of the search: the same file
    # loaded twice gives the same answers.
    furnsh(c2, files[:b][2])
    @test dskxsi(c2, false, 499, [5], 0.0, "IAU_MARS", v, -v)[1] == xpt
    # Regression: a segment of an unloaded file read the file loaded at its place.
    c3 = alm_context([tk, spk, files[:b][1]])
    seg3 = dskxsi(c3, false, 499, [5], 0.0, "IAU_MARS", v, -v)[2]
    unload(c3, files[:b][1])
    furnsh(c3, cp(files[:b][1], joinpath(dir, "b_copy.bds"); force = true))
    @test alm_kind(() -> dskv02(c3, seg3, 1, 1)) === :nosuchhandle
    # Regression: a segment failed after the unload of a file loaded before its own.
    c4 = alm_context([tk, spk, files[:a][1], files[:b][1]])
    _, seg4, plid4 = dskxsi(c4, false, 499, [5], 0.0, "IAU_MARS", v, -v)
    plate = dskp02(c4, seg4, plid4, 1)
    unload(c4, files[:a][1])
    @test dskp02(c4, seg4, plid4, 1) == plate
    unload(c2, files[:a][1])
    unload(c2, files[:b][2])
    @test alm_kind(() -> dskxsi(c2, false, 499, (), 0.0, "IAU_MARS", v, -v)) === :nodsksegments
    kclear(c2)
    @test ktotal(c2, "DSK") == 0
    # Regression: segments with equal entry distances are searched in the order of
    # `zzdskbux` (`orderd`, not stable). Four boxes, one square: entry order 3, 2, 1, 4.
    sq = [V3(5.0, -0.5, -0.5), V3(5.0, 0.5, -0.5), V3(5.0, 0.5, 0.5), V3(5.0, -0.5, 0.5)]
    sqp = [P3(1, 2, 3), P3(1, 3, 4)]
    box(srf, xmax) = DskSpec(
        402, srf, 2, "IAU_DEIMOS", 3, Float64[], (-1.0, xmax, -1.0, 1.0), -1.0e9, 1.0e9,
        1.0, 1, sq, sqp
    )
    tpath = alm_write_dsk(
        joinpath(dir, "ties.bds"),
        [box(14, 8.0), box(13, 9.5), box(12, 9.5), box(11, 9.0)]; ctx = wctx
    )
    tie = SpiceContext()
    furnsh(tie, tpath)
    tv, td = V3(10.0, 0.1, 0.2), V3(-1.0, 0.0, 0.0)
    SPICE.furnsh(tpath)
    try
        @test [Int(g.dskdsc.surfce) for g in KernelSet(tie).dsk[Int32(402)]] == [11, 12, 13, 14]
        cf, cx, _, _, _, cdsk = c_dskxsi("DEIMOS", (), 0.0, "IAU_DEIMOS", tv, td)
        txpt, tseg, _ = dskxsi(tie, false, 402, (), 0.0, "IAU_DEIMOS", tv, td)
        @test cf && isapprox(txpt, cx; atol = 1.0e-12)
        @test Int(tseg.dskdsc.surfce) == Int(cdsk.surfce) == 13
    finally
        SPICE.unload(tpath)
    end
    return nothing
end

"Part of group 12: (f) input checks of the intercept and the access calls."
function dsk_part_11(env)
    (; rng, dir, tk, spk, specs_a, specs_b, specs_c, files, wctx, comments) = env
    (; loadlist, ctx, ks, shape_e, shape_r, shape_w) = env
    v = V3(10.0, 1.0, 2.0)
    c_xsi_kind(target, srf, fixref, vtx, d; pri = false) = c_kind(() -> c_dskxsi(target, srf, 0.0, fixref, vtx, d; pri))
    for (target, srf, fixref, vtx, d, pri) in (
            ("MARS", (), "IAU_MARS", v, -v, true),
            ("NO SUCH BODY", (), "IAU_MARS", v, -v, false),
            ("MARS", (), "NO_SUCH_FRAME", v, -v, false),
            ("MARS", (), "IAU_EARTH", v, -v, false), ("MARS", (), "J2000", v, -v, false),
            ("MARS", [99], "IAU_MARS", v, -v, false), ("MARS", [1, 99], "IAU_MARS", v, -v, false),
            ("EARTH", (), "IAU_EARTH", v, -v, false),
            ("MARS", (), "IAU_MARS", v, V3(0.0, 0.0, 0.0), false),
            ("MARS", [1], "IAU_MARS", V3(0.0, 0.0, 0.0), V3(0.0, 0.0, 0.0), false),
        )
        nk = alm_kind(() -> dskxsi(ctx, pri, target, srf, 0.0, fixref, vtx, d))
        @test (target, fixref, nk) == (target, fixref, c_xsi_kind(target, srf, fixref, vtx, d; pri))
    end
    # `dskxsi_`, `dskxv_` keep the frame ID of a call that fails the frame centre check; the
    # next call with that target uses it (IAU_EARTH, no constants here). Almanac: no state.
    try
        _, cx0 = c_dskxsi("MARS", (), 0.0, "IAU_MARS", v, -v)
        vx0 = c_dskxv("MARS", (), 0.0, "IAU_MARS", [v], [-v])[1][1]
        for (name, call) in (
                ("dskxsi", fr -> c_dskxsi("MARS", (), 0.0, fr, v, -v)),
                ("dskxv", fr -> c_dskxv("MARS", (), 0.0, fr, [v], [-v])),
            )
            @test (name, c_kind(() -> call("IAU_EARTH"))) == (name, :invalidframe)
            @test (name, c_kind(() -> call("IAU_MARS"))) == (name, :framedatanotfound)
        end
        @test alm_kind(() -> dskxsi(ctx, false, "MARS", (), 0.0, "IAU_EARTH", v, -v)) === :invalidframe
        @test dskxsi(ctx, false, "MARS", (), 0.0, "IAU_MARS", v, -v)[1] == cx0
        @test alm_kind(() -> dskxv(ctx, false, "MARS", (), 0.0, "IAU_EARTH", [v], [-v])) === :invalidframe
        @test dskxv(ctx, false, "MARS", (), 0.0, "IAU_MARS", [v], [-v])[1][1] == vx0
    finally
        # a change of the pool makes CSPICE look the frame up again
        SPICE.pdpool("ALMANAC_DSK_FRAME_RESET", [0.0])
        SPICE.dvpool("ALMANAC_DSK_FRAME_RESET")
    end
    @test alm_kind(() -> dskxv(ctx, true, "MARS", (), 0.0, "IAU_MARS", [v], [-v])) === :badpriorityspec
    @test alm_kind(() -> dskxv(ctx, false, "MARS", (), 0.0, "IAU_MARS", V3[], V3[])) === :invalidcount
    @test alm_kind(() -> dskxv(ctx, false, "MARS", (), 0.0, "IAU_MARS", [v, v], [-v])) === :badarg
    @test alm_kind(() -> dskxsi(ctx, false, "MARS", (), 0.0, "IAU_MARS", [1.0, 2.0], -v)) === :badarg

    path = files[:a][1]
    h = dasopr(path)
    ch = c_dasopr(path)
    d = dlabfs(h)
    cd = SPICE.dlabfs(ch)
    nv, np = dskz02(h, d)
    c_i02_kind(item, start, room) = c_kind(
        () -> ccall(
            (:dski02_c, DSKLIB), Cvoid, (
                Cint,
                Ref{SPICE.DLADescr}, Cint, Cint, Cint, Ref{Cint}, Ptr{Cint},
            ), ch, cd, item, start - 1,
            room, Ref{Cint}(0), zeros(Cint, 10)
        )
    )
    c_d02_kind(item, start, room) = c_kind(
        () -> ccall(
            (:dskd02_c, DSKLIB), Cvoid, (
                Cint,
                Ref{SPICE.DLADescr}, Cint, Cint, Cint, Ref{Cint}, Ptr{Float64},
            ), ch, cd, item, start - 1,
            room, Ref{Cint}(0), zeros(10)
        )
    )
    for (item, start, room) in (
            (1, 1, 0), (9, 1, -1), (0, 1, 1), (15, 1, 1), (9, 0, 1),
            (9, 3 * np + 1, 1), (4, 4, 1), (14, 100000, 1), (5, 0, 1),
        )
        @test (item, start, alm_kind(() -> dski02(h, d, item, start, room))) == (item, start, c_i02_kind(item, start, room))
    end
    # Item 1 (number of vertices) has one element. For a start index above 1 CSPICE gives
    # INDEXOUTOFRANGE, DASNOSUCHADDRESS or no error, by earlier calls; Almanac the first.
    @test alm_kind(() -> dski02(h, d, 1, 2, 1)) === :indexoutofrange
    # Regression: a start of another integer type than Int gave a raw MethodError.
    @test dski02(h, d, 9, UInt(2), 3) == dski02(h, d, 9, 2, 3)
    @test dskd02(h, d, 19, Int128(2), 3) == dskd02(h, d, 19, 2, 3)
    for (item, start, room) in (
            (19, 1, 0), (14, 1, 1), (20, 1, 1), (19, 0, 1), (19, 3 * nv + 1, 1),
            (15, 25, 1), (16, 7, 1), (17, 4, 1), (18, 2, 1),
        )
        @test (item, start, alm_kind(() -> dskd02(h, d, item, start, room))) == (item, start, c_d02_kind(item, start, room))
    end
    @test alm_kind(() -> dskv02(h, d, 0, 1)) === :indexoutofrange
    @test alm_kind(() -> dskv02(h, d, nv + 1, 1)) === :indexoutofrange
    @test alm_kind(() -> dskp02(h, d, np + 1, 1)) === :indexoutofrange
    @test alm_kind(() -> dskp02(h, d, 1, 0)) === :valueoutofrange
    @test alm_kind(() -> dskn02(h, d, 0)) === :indexoutofrange
    @test alm_kind(() -> dskn02(h, d, np + 1)) === :indexoutofrange
    @test alm_kind(() -> dskx02(h, d, v, V3(0.0, 0.0, 0.0))) === :rayiszerovector
    @test dskv02(h, d, nv, 5) == [shape_e[1][nv]] && dskp02(h, d, np, 5) == [shape_e[2][np]]
    c_dascls(ch)
    dascls(h)
    @test alm_kind(() -> dskz02(h, d)) === :dasnosuchhandle
    @test alm_kind(() -> dskgd(h, d)) === :dasnosuchhandle
    # Files that are not DSK files.
    gen = joinpath(dir, "notdsk.das")
    w = dasonw(gen, "TEST", "x", 0)
    dasadi(w, Cint[1000000, -1, -1])
    dascls(w)
    c_obj_kind(p) = c_kind(
        () -> (
            cell = SPICE.SpiceIntCell(10); ccall(
                (:dskobj_c, DSKLIB), Cvoid,
                (Cstring, Ref{SPICE.Cell{Cint}}), p, cell.cell
            )
        )
    )
    @test alm_kind(() -> dskobj(gen)) === :invalidfiletype === c_obj_kind(gen)
    @test alm_kind(() -> dskobj(tk)) === :invalidarchtype === c_obj_kind(tk)
    @test alm_kind(() -> dskobj(spk)) === :invalidarchtype === c_obj_kind(spk)
    @test alm_kind(() -> dsksrf(gen, 499)) === :invalidfiletype
    @test alm_kind(() -> dskobj(joinpath(dir, "missing.bds"))) === :filenotfound
    c = SpiceContext()
    @test alm_kind(() -> furnsh(c, gen)) !== :none && ktotal(c) == 0
    return nothing
end

"Part of group 12: (f) input checks of the writer."
function dsk_part_12(env)
    (; rng, dir, tk, spk, specs_a, specs_b, specs_c, files, wctx, comments) = env
    (; loadlist, ctx, ks, shape_e, shape_r, shape_w) = env
    s = specs_a[1]
    z = index_sizes(s)
    spaixd, spaixi = c_dskmi2(s)
    mn3, mx3 = c_dskrb2(s.verts, s.plates, 1, zeros(10))
    nmi2(;
        finscl = s.finscl, corscl = s.corscl, worksz = z.worksz, voxpsz = z.voxpsz, voxlsz = z.voxlsz,
        spxisz = index_spxisz(s), verts = s.verts, plates = s.plates
    ) = alm_kind(
        () -> dskmi2(
            verts,
            plates, finscl, corscl, worksz, voxpsz, voxlsz, true, spxisz
        )
    )
    cmi2(;
        finscl = s.finscl, corscl = s.corscl, worksz = z.worksz, voxpsz = z.voxpsz, voxlsz = z.voxlsz,
        spxisz = index_spxisz(s)
    ) = c_kind(
        () -> c_dskmi2(
            s; finscl, corscl,
            sizes = (; worksz, voxpsz, voxlsz), spxisz
        )
    )
    for kw in (
            (finscl = 0.0,), (finscl = -1.0,), (corscl = 0,), (worksz = 10,), (voxpsz = 0,), (voxlsz = 10,),
            (spxisz = 1000,), (corscl = 7,), (corscl = 100,), (finscl = 1.0e-3,), (voxpsz = 100,),
            (worksz = length(s.plates) + 1, voxpsz = 10), (voxlsz = length(s.plates) + 1,),
            (finscl = 0.3, corscl = 1),
            # A grid made from a NaN or Inf is :valueoutofrange, not a BoundsError. The cast of
            # Inf matches the oracle only on x86-64.
            (finscl = Inf,), (finscl = NaN,),
        )
        kw == (finscl = Inf,) && !ORACLE_CAST_X86 && continue
        @test isequal((kw, nmi2(; kw...)), (kw, cmi2(; kw...)))
    end
    # A NaN vertex coordinate gives the extents of the `min` and `max` of f2c, so the index
    # equals that of CSPICE.
    let v = copy(s.verts)
        v[1] = setindex(v[1], NaN, 1)
        sn = DskSpec(s.center, s.surfid, s.dclass, s.frame, s.corsys, s.corpar, s.bounds, s.first, s.last, s.finscl, s.corscl, v, s.plates)
        cd, ci = c_dskmi2(sn)
        nd, ni = dskmi2(v, s.plates, s.finscl, s.corscl, z.worksz, z.voxpsz, z.voxlsz, true, index_spxisz(s))
        @test isequal(nd, cd) && ni == ci
        # At this pole vertex `nearpt` of both stops on a zero denominator.
        @test alm_kind(() -> dskrb2(v, s.plates, 4, [3.0, 0.1])) ===
            c_kind(() -> c_dskrb2(v, s.plates, 4, [3.0, 0.1, zeros(8)...])) === :bug
    end
    @test nmi2(verts = s.verts[1:2], plates = [P3(1, 2, 1)]) === :badvertexcount
    @test nmi2(plates = P3[]) === :badplatecount
    @test nmi2(plates = [P3(1, 2, length(s.verts) + 1)]) === :badvertexindex
    @test alm_kind(() -> dskrb2(s.verts, s.plates, 2, zeros(10))) === :notsupported
    @test alm_kind(() -> dskrb2(s.verts, s.plates, 4, [-1.0, 0.1])) === :valueoutofrange
    @test alm_kind(() -> dskrb2(s.verts, s.plates, 4, [1.0, 1.0])) === :valueoutofrange
    # Regressions: a short corpar or a plate of two or of fractional numbers gave raw errors.
    @test dskrb2(s.verts, s.plates, 4, [3.0]) == dskrb2(s.verts, s.plates, 4, [3.0, 0.0])
    @test alm_kind(() -> dskrb2(s.verts, [[1, 2]], 3, zeros(10))) === :badarg
    @test nmi2(plates = [[1.5, 2.0, 3.0]]) === :badarg

    function w02_kinds(;
            bounds = s.bounds, first = s.first, last = s.last, dclass = s.dclass,
            corsys = s.corsys, frame = s.frame, corpar = zeros(10), plates = s.plates, mn = mn3, mx = mx3,
            ixd = spaixd, ixi = spaixi
        )
        pc = joinpath(dir, "wc.bds")
        pn = joinpath(dir, "wn.bds")
        rm(pc; force = true)
        rm(pn; force = true)
        ch = c_dskopn(pc, "x", 0)
        ck = c_kind(
            () -> c_dskw02(
                ch, s, mn, mx, ixd, Cint.(ixi); bounds, first, last, dclass,
                corsys, frame, corpar, plates
            )
        )
        c_dskcls(ch)
        nh = dskopn(pn, "x", 0)
        nk = alm_kind(
            () -> dskw02(
                wctx, nh, s.center, s.surfid, dclass, frame, corsys, corpar,
                bounds..., mn, mx, first, last, s.verts, plates, ixd, ixi
            )
        )
        dskcls(nh)
        # After a failed call the file has no segment in both engines.
        same = c_das_data(pc)[1] == alm_das_data(pn)[1]
        return nk, ck, same
    end
    tp = 2pi
    cases = Any[
        (frame = "NO_SUCH_FRAME",), (first = 1.0, last = 1.0), (first = 2.0, last = 1.0),
        (bounds = (0.5, 0.5, -1.0, 1.0),), (bounds = (-7.0, 1.0, -1.0, 1.0),),
        (bounds = (tp, 1.0, -1.0, 1.0),), (bounds = (0.0, 7.0, -1.0, 1.0),),
        (bounds = (0.0, -tp, -1.0, 1.0),), (bounds = (-tp, tp, -1.0, 1.0),),
        (bounds = (-1.0, 1.0, -2.0, 1.0),), (bounds = (-1.0, 1.0, pi / 2, pi / 2),),
        (bounds = (-1.0, 1.0, -1.0, 2.0),), (bounds = (-1.0, 1.0, 1.0, -1.0),),
        (bounds = (-1.0, 1.0, -1.0, -pi / 2),), (bounds = (1.0, -1.0, -1.0, 1.0),),
        (bounds = (0.0, tp, 0.0, 1.0),), (bounds = (-tp, 0.0, -pi / 2, 0.0),),
        (mn = -1.0,), (mx = 0.0, mn = 0.0), (mn = 5.0, mx = 4.0), (mn = 3.0, mx = 3.0),
        (corsys = 4, corpar = [0.0, 0.1, 0, 0, 0, 0, 0, 0, 0, 0]),
        (corsys = 4, corpar = [3.0, 1.0, 0, 0, 0, 0, 0, 0, 0, 0]),
        (corsys = 4, corpar = [3.0, 0.2, 0, 0, 0, 0, 0, 0, 0, 0], mn = -10.0),
        (corsys = 4, corpar = [3.0, 0.2, 0, 0, 0, 0, 0, 0, 0, 0], mn = -1.0, mx = 1.0),
        (corsys = 3, bounds = (1.0, -1.0, -1.0, 1.0)), (corsys = 3, bounds = (-1.0, 1.0, 1.0, 1.0)),
        (corsys = 3, mn = 1.0, mx = 1.0), (corsys = 3, bounds = (-9.0, 9.0, -9.0, 9.0), mn = -9.0, mx = 9.0),
        (corsys = 2,), (corsys = 0,), (dclass = 0,), (dclass = 3,),
        (plates = vcat(s.plates[1:(end - 1)], [P3(1, 2, 0)]),),
        (plates = vcat(s.plates[1:(end - 1)], [P3(1, 2, length(s.verts) + 1)]),),
        (ixi = (x = copy(spaixi); x[1] = 0; x),), (ixi = (x = copy(spaixi); x[4] = 0; x),),
        (ixi = (x = copy(spaixi); x[4] = 5; x),), (ixi = (x = copy(spaixi); x[4] = 64; x),),
        (ixi = (x = copy(spaixi); x[1:3] .= 1000; x),), (ixi = (x = copy(spaixi); x[1:3] .= 400; x[4] = 1; x),),
    ]
    nerr = 0
    for kw in cases
        nk, ck, same = w02_kinds(; kw...)
        @test (kw, nk) == (kw, ck)
        @test same
        nerr += nk !== :none
    end
    @test nerr >= 30
    h = dasopr(files[:a][1])
    @test alm_kind(
        () -> dskw02(
            wctx, h, 499, 1, 1, "IAU_MARS", 1, zeros(10), s.bounds..., mn3, mx3,
            0.0, 1.0, s.verts, s.plates, spaixd, spaixi
        )
    ) === :dasinvalidaccess
    dascls(h)
    # Regression: the inputs are checked before the handle; `dskw02` checks the handle in
    # `dlabns`, after them.
    ro = joinpath(dir, "readonly.bds")
    cp(files[:a][1], ro; force = true)
    h = dasopr(ro)
    ch = c_dasopr(ro)
    try
        @test alm_kind(
                () -> dskw02(
                    wctx, h, s.center, s.surfid, s.dclass, "NO_SUCH_FRAME", s.corsys, zeros(10),
                    s.bounds..., mn3, mx3, s.first, s.last, s.verts, s.plates, spaixd, spaixi
                )
            ) === :frameidnotfound === c_kind(
                () -> c_dskw02(ch, s, mn3, mx3, spaixd, Cint.(spaixi); frame = "NO_SUCH_FRAME")
            )
        # Regression: an ID outside 32 bits is :badarg, as in the other segment writers.
        @test alm_kind(
            () -> dskw02(
                wctx, h, s.center, 2^31, s.dclass, s.frame, s.corsys, zeros(10),
                s.bounds..., mn3, mx3, s.first, s.last, s.verts, s.plates, spaixd, spaixi
            )
        ) === :badarg
    finally
        c_dascls(ch)
        dascls(h)
    end
    # Regression: a vertex number or index value beyond 32 bits is a `SpiceError`, the
    # second after `dlabns`, and the segment is not left partial.
    wide = joinpath(dir, "wide.bds")
    rm(wide; force = true)
    wh = dskopn(wide, "x", 0)
    before = daslla(wh)
    w02(plates, ixi) = alm_kind(
        () -> dskw02(
            wctx, wh, s.center, s.surfid, s.dclass, s.frame, s.corsys, zeros(10),
            s.bounds..., mn3, mx3, s.first, s.last, s.verts, plates, spaixd, ixi
        )
    )
    big = Int.(spaixi)
    big[Almanac._DSK_IXIFIX + 1] = 2^40
    @test w02(s.plates, big) === :valueoutofrange
    @test w02(vcat(s.plates[1:(end - 1)], [P3(1, 2, 2^40)]), spaixi) === :badvertexindex
    # CSPICE defect that Almanac fixes: the fine voxel count is a 32-bit product there, so
    # 1000 x 1000 x 4295 voxels pass as 32704.
    @test w02(s.plates, (x = Int.(spaixi); x[1:3] .= (1000, 1000, 4295); x)) === :valueoutofrange
    # Regression: 10^8 voxels on each axis wrapped the 64-bit product (a DomainError).
    @test w02(s.plates, (x = Int.(spaixi); x[1:3] .= 10^8; x)) === :valueoutofrange
    @test daslla(wh) == before
    dskcls(wh)
    @test alm_kind(() -> dskopn(files[:a][1], "x", 0)) === :fileopenfail
    @test alm_kind(() -> dskopn(joinpath(dir, "neg.bds"), "x", -1)) === :badrecordcount
    return nothing
end

"Part of group 12: (g) allocation and inference."
function dsk_part_13(env)
    (; rng, dir, tk, spk, specs_a, specs_b, specs_c, files, wctx, comments) = env
    (; loadlist, ctx, ks, shape_e, shape_r, shape_w) = env
    iau = Int(Almanac.namfrm(ctx, "IAU_MARS"))
    tilt = Int(Almanac.namfrm(ctx, "MARS_TILT"))
    pck2 = Int(Almanac.namfrm(ctx, "MARS_PCK2"))
    v = V3(10.0, 1.0, 2.0)
    miss = V3(0.0, 0.0, 1.0)
    srf = [1, 2, 3, 4, 5, 6, 7]
    for fixfid in (iau, tilt, pck2), (lst, et) in (((), 0.0), (srf, 75.0), ((2, 5), 0.0)),
            (vtx, d) in ((v, -v), (v, miss), (V3(0.1, 0.2, 0.3), miss))
        @test dsk_warm(alloc_dskxsi, ctx, lst, et, fixfid, vtx, d) == 0 skip = STACK_BUFFERS_ESCAPE
    end
    n = 256
    vtx = [dsk_ray(rng, 1, shape_e)[1] for _ in 1:n]
    dirs = [-x + V3(randn(rng, 3)) for x in vtx]
    xpt = Vector{V3}(undef, n)
    fnd = Vector{Bool}(undef, n)
    for fixfid in (iau, tilt)
        @test dsk_warm(alloc_dskxv!, xpt, fnd, ctx, srf, 75.0, fixfid, vtx, dirs) == 0 skip = STACK_BUFFERS_ESCAPE
    end
    seg = dskxsi(ctx, false, 499, [2], 0.0, iau, v, -v)[2]
    @test dsk_warm(alloc_dskx02, ks, seg, v, -v) == 0
    @test dsk_warm(alloc_dskx02, ks, seg, v, miss) == 0
    R = Tuple{V3, DSKSegment, Int}
    @test (@inferred Union{Nothing, R} dskxsi(ctx, false, 499, srf, 0.0, iau, v, -v)) isa R
    @test (@inferred Union{Nothing, R} dskxsi(ctx, false, "MARS", (), 0.0, "IAU_MARS", v, -v)) isa R
    @test (@inferred Union{Nothing, R} dskxsi(ctx, false, 499, (), 0.0, iau, v, miss)) === nothing
    @test (
        @inferred Almanac._dsk_bux(
            ks, Almanac._DSK_DEFAULT_TOLS, Int32(499), srf, 0.0,
            Int32(iau), v, -v
        )
    ) isa Tuple{V3, Int, Int, Bool}
    file = ks.dskfiles[seg.file]
    @test (
        @inferred Almanac._dsk_x02(
            file.ints, file.dps, seg, Almanac._DSK_DEFAULT_TOLS,
            v, -v
        )
    ) isa Tuple{Int, V3, Bool}
    @test (@inferred dskxv!(xpt, fnd, ctx, false, 499, srf, 0.0, iau, vtx, dirs)) isa Tuple{Vector{V3}, Vector{Bool}}
    @test (@inferred dskxv(ctx, false, 499, srf, 0.0, iau, vtx, dirs)) isa Tuple{Vector{V3}, Vector{Bool}}
    @test (@inferred dskgtl(ctx, 1)) isa Float64
    @test (@inferred pltnp(v, vtx[1], vtx[2], vtx[3])) isa Tuple{V3, Float64}
    @test (@inferred pltnrm(vtx[1], vtx[2], vtx[3])) isa V3
    @test isbitstype(DSKSegment) && isbitstype(DLADescr) && isbitstype(DSKDescr)
    return nothing
end

"Part of group 12: (g) time per intercept."
function dsk_part_14(env)
    (; rng, dir, tk, spk, specs_a, specs_b, specs_c, files, wctx, comments) = env
    (; loadlist, ctx, ks, shape_e, shape_r, shape_w) = env
    iau = Int(Almanac.namfrm(ctx, "IAU_MARS"))
    n = nsample(500, 20_000)
    vtx = [dsk_ray(rng, 1, shape_e)[1] for _ in 1:n]
    dirs = [V3(randn(rng, 3)) * 2.2 - x for x in vtx]
    xpt = Vector{V3}(undef, n)
    fnd = Vector{Bool}(undef, n)
    fv = flat(vtx); fd = flat(dirs); cx = zeros(3, n); cf = zeros(Cint, n)
    function c_time(srf, fixref)
        lst = collect(Cint, srf)
        best = Inf
        for _ in 1:3
            t = @elapsed ccall(
                (:dskxv_c, DSKLIB), Cvoid, (
                    Cint, Cstring, Cint, Ptr{Cint}, Float64,
                    Cstring, Cint, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Cint},
                ), 0, "MARS",
                length(lst), lst, 0.0, fixref, n, fv, fd, cx, cf
            )
            best = min(best, t)
        end
        c_check()
        return best / n * 1.0e9
    end
    function n_time(srf, fixfid)
        best = Inf
        for _ in 1:3
            t = @elapsed dskxv!(xpt, fnd, ctx, false, 499, srf, 0.0, fixfid, vtx, dirs)
            best = min(best, t)
        end
        return best / n * 1.0e9
    end
    measured("  time per intercept (ns), best of 3 runs of $n rays, one thread:")
    measured("    case                                      Almanac    CSPICE   ratio")
    for (label, srf, fixref) in (
            ("one segment, 3480 plates (surface 1)", [1], "IAU_MARS"),
            ("one segment, 5040 plates (surface 2)", [2], "IAU_MARS"),
            ("9 segments, all surfaces", Int[], "IAU_MARS"),
            ("9 segments, other frame (MARS_TILT)", Int[], "MARS_TILT"),
        )
        tn = n_time(srf, Int(Almanac.namfrm(ctx, fixref)))
        tc = c_time(srf, fixref)
        measured(@sprintf("    %-40s %9.0f %9.0f %7.2f", label, tn, tc, tn / tc))
        @test tn < 20 * tc           # a coarse bound
    end
    return nothing
end

"Part of group 12: (g) many threads, while another task loads and unloads a DSK."
function dsk_part_15(env)
    (; rng, dir, tk, spk, specs_a, specs_b, specs_c, files, wctx, comments) = env
    (; loadlist, ctx, ks, shape_e, shape_r, shape_w) = env
    if Threads.nthreads() < 2
        skip_notice("12. DSK threads", "Threads.nthreads() == 1")
    else
        iau = Int(Almanac.namfrm(ctx, "IAU_MARS"))
        base = [tk, spk, files[:a][1]]
        extra = files[:b][1]
        n = 2000
        vtx = [dsk_ray(rng, 1, shape_e)[1] for _ in 1:n]
        dirs = [V3(randn(rng, 3)) * 2.2 - x for x in vtx]
        ctxA = alm_context(base)
        ctxB = alm_context([base..., extra])
        q(c, i) = dskxsi(c, false, 499, (), 60.0, iau, vtx[i], dirs[i])
        key(r) = r === nothing ? nothing : (r[1], r[2].dskdsc.surfce, r[3])
        refA = [key(q(ctxA, i)) for i in 1:n]
        refB = [key(q(ctxB, i)) for i in 1:n]
        @test count(refA .!= refB) > n ÷ 2      # the two snapshots give different answers
        shared = alm_context(base)
        bad = Threads.Atomic{Int}(0)
        seenA = Threads.Atomic{Int}(0)
        seenB = Threads.Atomic{Int}(0)
        total = Threads.Atomic{Int}(0)
        nreaders = max(2, Threads.nthreads() - 1)
        cycles = with_furnsh_cycles(shared, extra) do
            readers = [
                Threads.@spawn begin
                    for rep in 1:nsample(8, 40), i in 1:n
                        r = try
                            key(q(shared, i))
                        catch
                            Threads.atomic_add!(bad, 1)
                            continue
                        end
                        if r == refA[i]
                            Threads.atomic_add!(seenA, 1)
                        elseif r == refB[i]
                            Threads.atomic_add!(seenB, 1)
                        else
                            Threads.atomic_add!(bad, 1)
                        end
                        Threads.atomic_add!(total, 1)
                    end
                end for _ in 1:nreaders
            ]
            foreach(wait, readers)
        end
        measured(
            "  DSK threads: $(total[]) intercepts on $nreaders tasks during " *
                "$cycles load/unload cycles; $(seenA[]) saw the set without the file, " *
                "$(seenB[]) the set with it, $(bad[]) saw neither"
        )
        @test bad[] == 0
        @test cycles > 0 && seenA[] > 0
        # A pure parallel loop gives the serial results.
        par = Vector{Any}(undef, n)
        Threads.@threads for i in 1:n
            par[i] = key(q(ctxB, i))
        end
        @test par == refB
    end
    return nothing
end

"""
Part of group 12: (h) segments that cover a part of the body. For these CSPICE takes
branches that a segment over all longitudes and latitudes does not reach: the bounding
sphere of a volume element on one side of the equator (`zzlatbox`, `zzpdtbox`), and the
intercepts of the ray with its latitude cones and longitude planes (`zzrytlat`,
`zzrytpdt`). Three boxes (north of the equator, south of it, across it), each in
latitudinal and in planetodetic coordinates. The frame of every segment is that of the
rays, so the intercepts are equal to the last bit. Own file and own random stream.
"""
function dsk_part_16(env)
    (; dir, tk, spk) = env
    rng = MersenneTwister(SEED + 1216)
    rv, rp = rough_shape(rng, 3.0, 0.05, 72, 36)
    boxes = ((0.3, 2.0, 0.2, 1.2), (0.3, 2.0, -1.2, -0.2), (-2.5, -0.5, -0.4, 0.5))
    specs = DskSpec[]
    shapes = Tuple{Vector{V3}, Vector{P3}}[]
    for (corsys, corpar) in ((1, Float64[]), (4, [3.0, 0.1])), b in boxes
        v, p = patch_shape(rv, rp, b...)
        push!(shapes, (v, p))
        push!(
            specs, DskSpec(
                499, 10 + length(specs) + 1, 2, "IAU_MARS", corsys, corpar, b, -1.0e9, 1.0e9,
                3.0, 3, v, p
            )
        )
    end
    list = [tk, spk, c_write_dsk(joinpath(dir, "c_partial.bds"), specs)]
    oracle_load(list)
    ctx = alm_context(list)
    ks = KernelSet(ctx)
    n = nsample(1200, 12_000)
    nhit = 0; ndiff = 0; nplate = 0; maxerr = 0.0
    hits = zeros(Int, length(specs))
    for k in 1:n
        s = rand(rng, 1:length(specs))
        srf = rand(rng, Bool) ? () : [10 + s]
        v, d = dsk_ray(rng, rand(rng, 1:4), shapes[s])
        cf, same, plate, stale, err, _ = compare_xsi(ctx, ks, "MARS", srf, 0.0, "IAU_MARS", v, d)
        nhit += cf
        ndiff += !same
        nplate += same && cf && !plate && !stale
        same && cf && (maxerr = max(maxerr, err))
        (same && cf && !isempty(srf)) && (hits[s] += 1)
    end
    measured(
        @sprintf(
            "  dskxsi on 6 partial segments: %d rays, %d hits, %d found/segment diff, %d plate diff, max |dxpt| %.1e km",
            n, nhit, ndiff, nplate, maxerr
        )
    )
    @test ndiff == 0
    @test nplate == 0
    @test maxerr == 0.0
    @test nhit > n ÷ 10
    @test all(>(0), hits)             # every segment is hit when it is asked for alone
    return nothing
end

"""
Part of group 12: (h) the volume element routines on inputs that random rays do not
give, each against its routine of CSPICE: a ray from a point of a plane (`inrypl`), a
cone of more than pi/2 (`zzcxbrut`), points on the polar axis (`zzpdcmpl`), the
inclusion tests without margin (`zzinlat0`, `zzinpdt0`) and a ray that crosses the
upper latitude cone twice (`zzrytlat`).
"""
function dsk_part_17()
    # The vertex is on the plane z = 1: -1 (infinitely many points) for a direction in
    # the plane, else the vertex.
    vtx = V3(0.3, -0.4, 1.0)
    plane = SPICE.nvc2pl([0.0, 0.0, 1.0], 1.0)
    for (d, want) in ((V3(1.0, 0.5, 0.0), -1), (V3(0.2, 0.0, 1.0), 1))
        n, x = Almanac._m_inrypl(vtx, d, V3(0.0, 0.0, 1.0), 1.0)
        cn, cx = SPICE.inrypl(collect(vtx), collect(d), plane)
        @test n == cn == want
        @test x == V3(cx) == vtx
    end

    # A cone of half-angle 2 is the cone of pi - 2 about the opposite axis.
    function c_cxbrut(apex, axis, angle, e1, e2)
        x = zeros(3)
        ok = Ref{Cint}(0)
        ccall(
            (:zzcxbrut_, DSKLIB), Cint, (
                Ptr{Float64}, Ptr{Float64}, Ref{Float64}, Ptr{Float64}, Ptr{Float64},
                Ptr{Float64}, Ref{Cint},
            ), collect(apex), collect(axis), angle, collect(e1), collect(e2), x, ok
        )
        c_check()
        return V3(x), ok[] != 0
    end
    apex = V3(0.1, 0.2, -0.3)
    axis = V3(0.2, -0.1, 1.0)
    x, ok = Almanac._dsk_cxbrut(apex, axis, 2.0, apex - axis, apex + V3(1.0, 0.0, 0.0))
    @test ok
    @test (x, ok) == c_cxbrut(apex, axis, 2.0, apex - axis, apex + V3(1.0, 0.0, 0.0))
    # bisection to 1e-15 of a segment of length 1.5: the angle is right to rounding
    @test acos(dot(normalize(x - apex), -normalize(axis))) ≈ pi - 2.0 atol = 1.0e-12
    @test !Almanac._dsk_cxbrut(apex, axis, 2.0, apex - axis, apex - 2 * axis)[2]
    @test !c_cxbrut(apex, axis, 2.0, apex - axis, apex - 2 * axis)[2]

    # Points on the polar axis against the latitudes of the poles and others.
    function c_pdcmpl(re, f, p, lat)
        rel = Ref{Cint}(0)
        ccall(
            (:zzpdcmpl_, DSKLIB), Cint,
            (Ref{Float64}, Ref{Float64}, Ptr{Float64}, Ref{Float64}, Ref{Cint}),
            re, f, collect(p), lat, rel
        )
        c_check()
        return Int(rel[])
    end
    for (p, lat, want) in (
            (V3(0.0, 0.0, 2.0), pi / 2, 0), (V3(0.0, 0.0, 2.0), 1.0, 1),
            (V3(0.0, 0.0, -2.0), -pi / 2, 0), (V3(0.0, 0.0, -2.0), -1.0, -1),
        )
        @test Almanac._dsk_pdcmpl(3.0, 0.1, p, lat) == want == c_pdcmpl(3.0, 0.1, p, lat)
    end

    # The inclusion tests without margin, on the longitude: inside, outside, inside by
    # less than 1e-12, a turn away, and bounds across the longitude pi.
    function c_inlat0(r, lon, lat, b)
        inside = Ref{Cint}(0)
        ccall(
            (:zzinlat0_, DSKLIB), Cint, (
                Ref{Float64}, Ref{Float64}, Ref{Float64}, Ptr{Float64}, Ref{Cint},
                Ref{Cint},
            ), r, lon, lat, collect(b), 0, inside
        )
        c_check()
        return inside[] != 0
    end
    function c_inpdt0(p, lon, b, re, f)
        inside = Ref{Cint}(0)
        corpar = [re; f; zeros(8)]
        ccall(
            (:zzinpdt0_, DSKLIB), Cint, (
                Ptr{Float64}, Ref{Float64}, Ptr{Float64}, Ptr{Float64}, Ref{Cint},
                Ref{Cint},
            ), collect(p), lon, collect(b), corpar, 0, inside
        )
        c_check()
        return inside[] != 0
    end
    b = (-1.0, 1.0, -0.5, 0.5, 1.0, 2.0)
    bpi = (3.0, -3.0, -0.5, 0.5, 1.0, 2.0)
    for (bb, lon, want) in (
            (b, 0.5, true), (b, 1.5, false), (b, -1.0 - 5.0e-13, true),
            (b, 2 * pi - 0.5, true), (b, 0.5 - 2 * pi, true),
            (bpi, Float64(pi), true), (bpi, -Float64(pi), true), (bpi, 0.0, false),
        )
        @test Almanac._dsk_inlat0(1.5, lon, 0.2, bb, 0) == want == c_inlat0(1.5, lon, 0.2, bb)
    end
    bpd = (-1.0, 1.0, -0.5, 0.5, -0.1, 0.1)
    for (plon, lon, want) in ((0.5, 0.5, true), (1.5, 1.5, false), (-0.5, 2 * pi - 0.5, true))
        p = V3(3.0 * cos(plon), 3.0 * sin(plon), 0.0)
        @test Almanac._dsk_inpdt0(p, lon, bpd, 3.0, 0.1, 0) == want == c_inpdt0(p, lon, bpd, 3.0, 0.1)
    end

    # From below the element (latitude 0.17 < 0.3), the ray crosses the cone of upper
    # latitude 0.5 twice inside the element and enters the sphere of the upper radius.
    function c_rytlat(v, d, b, margin)
        n = Ref{Cint}(0)
        x = zeros(3)
        ccall(
            (:zzrytlat_, DSKLIB), Cint, (
                Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ref{Float64}, Ref{Cint},
                Ptr{Float64},
            ), collect(v), collect(d), collect(b), margin, n, x
        )
        c_check()
        return Int(n[]), V3(x)
    end
    blat = (-Float64(pi), Float64(pi), 0.3, 0.5, 0.4, 2.0)
    v = V3(-3.0, -0.2, 0.5)
    d = V3(1.0, 0.05, 0.01)
    n, x = Almanac._dsk_rytlat(v, d, blat, 1.0e-10)
    @test n == 1
    @test (n, x) == c_rytlat(v, d, blat, 1.0e-10)
    return nothing
end

"""
Part of group 12: (h) the offsets of segments in frames centred on another body, two
defects of CSPICE that Almanac fixes. The reference is CSPICE with the one segment
that the call uses; CSPICE with all the files must differ, so that the fixture shows
the defect.

- `zzdsksba` looks up the offset of every segment of the body: a segment of surface 10
  in a frame centred on Deimos (402), for which no SPK data are loaded, makes every
  search for Mars fail, also one for surface 9 only.
- `zzdskbux` (in the loop that collects the hit segments) and `zzdskbun` reuse the
  offset of the segment examined before, in the same frame: segment A (surface 8,
  searched first) and segment B (surface 9) are in `MARS_OFF`, whose centre (the Mars
  barycentre) moves in that frame, and the middles of their coverages are a quarter of
  a Mars day apart. With the offset of A, CSPICE finds that the ray misses B and that
  the intercept on B is in no segment.
"""
function dsk_part_18(env)
    (; dir, tk, spk) = env
    fk = joinpath(dir, "far.tf")
    write(
        fk, """
        KPL/FK
        \\begindata
        FRAME_MARS_FAR           = 1499004
        FRAME_1499004_NAME       = 'MARS_FAR'
        FRAME_1499004_CLASS      = 4
        FRAME_1499004_CLASS_ID   = 1499004
        FRAME_1499004_CENTER     = 402
        TKFRAME_1499004_RELATIVE = 'IAU_MARS'
        TKFRAME_1499004_SPEC     = 'ANGLES'
        TKFRAME_1499004_UNITS    = 'DEGREES'
        TKFRAME_1499004_AXES     = ( 1 2 3 )
        TKFRAME_1499004_ANGLES   = ( 0 0 0 )
        \\begintext
        """
    )
    bv, bp = cube_shape(1.5)
    av, ap = cube_shape(0.05)
    av = [v + V3(0.0, 0.0, 1.3) for v in av]          # inside B, off the rays below
    quarter = 88642.66 / 4                            # a quarter of a Mars day (s)
    spec_b = DskSpec(499, 9, 2, "MARS_OFF", 3, Float64[], (-1.5, 1.5, -1.5, 1.5), -1.0e5, 1.0e5, 1.0, 1, bv, bp)
    spec_a = DskSpec(
        499, 8, 2, "MARS_OFF", 3, Float64[], (-0.05, 0.05, -0.05, 0.05), -1.0e5,
        1.0e5 + 2quarter, 1.0, 1, av, ap
    )
    spec_c = DskSpec(499, 10, 2, "MARS_FAR", 3, Float64[], (-1.5, 1.5, -1.5, 1.5), -1.0e5, 1.0e5, 1.0, 1, bv, bp)
    oracle_load([tk, spk, fk])
    alone = c_write_dsk(joinpath(dir, "off_b.bds"), [spec_b])
    pair = c_write_dsk(joinpath(dir, "off_ba.bds"), [spec_b, spec_a])    # A comes first in the search
    far = c_write_dsk(joinpath(dir, "off_far.bds"), [spec_c])
    v = V3(10.0, -1.5, 0.5)       # near the edge of B, which A's offset moves off the ray
    d = V3(-1.0, 0.0, 0.0)
    ray(srf) = c_dskxsi("MARS", srf, 0.0, "IAU_MARS", v, d)

    oracle_load([tk, spk, fk, alone])
    want_f, want_x = ray(Int[])[1:2]
    want_n = c_srfnrm("DSK/UNPRIORITIZED", "MARS", 0.0, "IAU_MARS", [want_x])[1]
    @test want_f

    # zzdsksba: the segment without SPK data for the centre of its frame is not used.
    list = [tk, spk, fk, far, alone]
    oracle_load(list)
    ctx = alm_context(list)
    @test c_kind(() -> ray([9])) === :spkinsuffdata
    @test alm_kind(() -> dskxsi(ctx, false, "MARS", [10], 0.0, "IAU_MARS", v, d)) === :spkinsuffdata ===
        c_kind(() -> ray([10]))
    r = dskxsi(ctx, false, "MARS", [9], 0.0, "IAU_MARS", v, d)
    @test r !== nothing && r[1] == want_x

    # zzdskbux, zzdskbun: B takes its own offset, not that of A.
    list = [tk, spk, fk, pair]
    oracle_load(list)
    ctx = alm_context(list)
    @test !ray(Int[])[1]
    @test c_kind(() -> c_srfnrm("DSK/UNPRIORITIZED", "MARS", 0.0, "IAU_MARS", [want_x])) === :pointnotinsegment
    r = dskxsi(ctx, false, "MARS", Int[], 0.0, "IAU_MARS", v, d)
    @test r !== nothing && r[1] == want_x && r[2].dskdsc.surfce == 9
    @test srfnrm(ctx, "DSK/UNPRIORITIZED", "MARS", 0.0, "IAU_MARS", [want_x])[1] == want_n
    return nothing
end

group("12. DSK type 2 against CSPICE") do
    rng = MersenneTwister(SEED + 12)
    dir = mktempdir()
    tk = dsk_text_kernel(dir)
    spk = dsk_offset_spk(dir)
    specs_a, specs_b, specs_c = dsk_specs(rng)
    files = Dict{Symbol, NTuple{2, String}}()
    oracle_load([tk, spk])               # the writers need the frame names
    wctx = alm_context([tk, spk])
    comments = ["DSK test file", "second comment line"]
    env = (; rng, dir, tk, spk, specs_a, specs_b, specs_c, files, wctx, comments)

    @apart @testset "(a) spatial index, bounds and files of the two writers" begin
        dsk_part_1(env)
    end

    @apart @testset "(b) access calls" begin
        dsk_part_2(env)
    end

    @apart @testset "(c) dskx02 on single segments" begin
        dsk_part_3(env)
    end

    # All files in both engines.
    loadlist = [tk, spk, files[:a][1], files[:b][1], files[:c][1]]
    oracle_load(loadlist)
    ctx = alm_context(loadlist)
    ks = KernelSet(ctx)
    shape_e = (specs_a[1].verts, specs_a[1].plates)
    shape_r = (specs_a[2].verts, specs_a[2].plates)
    shape_w = (specs_b[2].verts, specs_b[2].plates)

    env = (; env..., loadlist, ctx, ks, shape_e, shape_r, shape_w)

    @apart @testset "(d) dskxsi on the loaded files" begin
        dsk_part_4(env)
    end

    @apart @testset "(d) dskxv, argument forms and coverage in time" begin
        dsk_part_5(env)
    end

    @apart @testset "(e) plate utilities" begin
        dsk_part_6(env)
    end

    oracle_load(loadlist)
    @apart @testset "(e) surface names and codes" begin
        dsk_part_7(env)
    end

    @apart @testset "(e) latsrf and srfnrm" begin
        dsk_part_8(env)
    end

    @apart @testset "(f) tolerances" begin
        dsk_part_9(env)
    end

    @apart @testset "(f) kernel management" begin
        dsk_part_10(env)
    end

    @apart @testset "(f) input checks of the intercept and the access calls" begin
        dsk_part_11(env)
    end

    @apart @testset "(f) input checks of the writer" begin
        dsk_part_12(env)
    end

    oracle_load(loadlist)
    @apart @testset "(g) allocation and inference" begin
        dsk_part_13(env)
    end

    @apart @testset "(g) time per intercept" begin
        dsk_part_14(env)
    end

    @apart @testset "(g) many threads, while another task loads and unloads a DSK" begin
        dsk_part_15(env)
    end

    @apart @testset "(h) segments that cover a part of the body" begin
        dsk_part_16(env)
    end

    @apart @testset "(h) volume element routines on special inputs" begin
        dsk_part_17()
    end

    @apart @testset "(h) offsets of segments in frames centred on another body" begin
        dsk_part_18(env)
    end

    # Regression: a descriptor word outside the integer range is a damaged file.
    @apart @testset "(h) a DSK with a damaged descriptor" begin
        p = joinpath(dir, "damaged.bds")
        cp(files[:a][1], p; force = true)
        chmod(p, 0o644)
        h = dasopw(p)
        d = dlabfs(h)
        dasudd(h, d.dbase + 1, d.dbase + 1, [1.0e300])
        dascls(h)
        @test throws_kind(() -> furnsh(SpiceContext(), p), :invalidformat)
        # Regression: a coarse scale whose cube wraps gave a DivideError in furnsh.
        cp(files[:a][1], p; force = true)
        chmod(p, 0o644)
        h = dasopw(p)
        d = dlabfs(h)
        dasudi(h, d.ibase + 7, d.ibase + 7, Int32[2^22])
        dascls(h)
        @test throws_kind(() -> furnsh(SpiceContext(), p), :invalidformat)
        # Regressions, latitudinal descriptor doubles: an infinite or huge longitude bound
        # gave a DomainError in `furnsh`; a NaN maximum radius an AssertionError.
        for (k, x) in ((17, -Inf), (18, 1.0e308), (22, NaN))
            pk = joinpath(dir, "damaged_$k.bds")
            cp(files[:a][1], pk; force = true)
            chmod(pk, 0o644)
            h = dasopw(pk)
            d = dlabfs(h)
            dasudd(h, d.dbase + k, d.dbase + k, [x])
            dascls(h)
            c = alm_context([tk, spk, pk])
            @test alm_kind(() -> subpnt(c, "NADIR/DSK/UNPRIORITIZED", "MARS", 0.0, "IAU_MARS", "NONE", "MARS BARYCENTER")) isa Symbol
        end
        # Regression: dskd02 of a segment of data type 3 read past the segment (BoundsError).
        p3 = joinpath(dir, "type3.bds")
        rm(p3; force = true)
        h = dskopn(p3, "type 3", 0)
        dlabns(h)
        dasadd(h, [1, 499, 1, 3, 10014, 1, zeros(10)..., -pi, pi, -pi / 2, pi / 2, 1.0, 2.0, -1.0e9, 1.0e9])
        dasadi(h, Int32[1])
        dlaens(h)
        dskcls(h)
        h = dasopr(p3)
        @test throws_kind(() -> dskd02(h, dlabfs(h), 16, 1, 6), :dasnosuchaddress)
        dascls(h)
    end
end

FULL || @eval Base.Experimental.@optlevel -1    # the level of the session again
