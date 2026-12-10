# Group: thread safety by immutable snapshots; CSPICE is not called. The writer cycles one
# context through four load lists: a query has two valid answers, never a mixed one.

# Compile time: in the default run the test code is compiled without optimization
# (`@optlevel 0` until the end of the file).
FULL || @eval Base.Experimental.@optlevel 0
isdefined(@__MODULE__, Symbol("@apart")) || include("apart.jl")

group("7. thread safety", Kernels.FULL_SET_FILES..., Kernels.DE430, Kernels.PCK10) do
    if Threads.nthreads() < 2
        skip_notice(
            "7. thread safety", "Threads.nthreads() == 1; run with " *
                "`julia --threads=8 --project=test test/runtests.jl`"
        )
        return
    end
    rng = MersenneTwister(SEED + 7)
    base = Kernels.full_set()
    epochs = random_epochs(rng, 64, DE440S_COVERAGE...)
    pairs = [(301, 399), (399, 10), (10, 301), (5, 399), (299, 199), (4, 0)]
    nq = length(epochs) * length(pairs)
    qstate(ctx, i) = begin
        et = epochs[(i - 1) % length(epochs) + 1]
        targ, obs = pairs[(i - 1) ÷ length(epochs) + 1]
        spkezr(ctx, targ, et, "J2000", "NONE", obs)
    end
    qrot(ctx, i) = pxform(ctx, "J2000", "IAU_NEPTUNE", epochs[(i - 1) % length(epochs) + 1])
    qder(ctx, i) = begin
        et = epochs[(i - 1) % length(epochs) + 1]
        targ, obs = pairs[(i - 1) ÷ length(epochs) + 1]
        spkder(ctx, targ, et, "IAU_EARTH", obs, Val(2))
    end

    # Reference answers of the two snapshots, computed serially.
    ctxA = alm_context(base)
    ctxB = alm_context([base..., Kernels.DE430, Kernels.PCK10])
    stateA = [qstate(ctxA, i) for i in 1:nq]
    stateB = [qstate(ctxB, i) for i in 1:nq]
    rotA = [qrot(ctxA, i) for i in 1:nq]
    rotB = [qrot(ctxB, i) for i in 1:nq]
    @test all(stateA[i] != stateB[i] for i in 1:nq)
    @test all(rotA[i] != rotB[i] for i in 1:nq)

    @apart @testset "pure-query parallel loop equals the serial results bit for bit" begin
        serial_state = stateA
        serial_rot = rotA
        serial_der = [qder(ctxA, i) for i in 1:nq]
        par_state = similar(serial_state); par_rot = similar(serial_rot)
        par_der = similar(serial_der)
        reps = 20
        ok = Threads.Atomic{Bool}(true)
        for _ in 1:reps
            Threads.@threads for i in 1:nq
                par_state[i] = qstate(ctxA, i)
                par_rot[i] = qrot(ctxA, i)
                par_der[i] = qder(ctxA, i)
            end
            (par_state == serial_state && par_rot == serial_rot && par_der == serial_der) ||
                (ok[] = false)
        end
        @test ok[]
        println("  ", reps * nq * 3, " parallel queries on ", Threads.nthreads(), " threads")
    end

    @apart @testset "queries during furnsh and unload see one valid snapshot" begin
        ctx = alm_context(base)
        stop = Threads.Atomic{Bool}(false)
        cycles = Threads.Atomic{Int}(0)
        writer = Threads.@spawn begin
            while !stop[]
                furnsh(ctx, Kernels.DE430)
                furnsh(ctx, Kernels.PCK10)
                unload(ctx, Kernels.PCK10)
                unload(ctx, Kernels.DE430)
                Threads.atomic_add!(cycles, 1)
                yield()
            end
        end
        # One thread is left to the writer: with 2 threads and 2 spinning readers the writer
        # starves.
        nreaders = max(1, Threads.nthreads() - 1)
        target_cycles = 30                    # writer cycles that the readers must span
        deadline = time() + 120
        readers = map(1:nreaders) do r
            Threads.@spawn begin
                bad = 0; sawA = 0; sawB = 0; rA = 0; rB = 0; round = 0
                while (cycles[] < target_cycles && time() < deadline) || round < 20
                    round += 1
                    for i in 1:nq
                        # Spread the readers over the queries.
                        j = (i + 37 * r + round - 1) % nq + 1
                        s = qstate(ctx, j)
                        if s == stateA[j]
                            sawA += 1
                        elseif s == stateB[j]
                            sawB += 1
                        else
                            bad += 1
                        end
                        R = qrot(ctx, j)
                        if R == rotA[j]
                            rA += 1
                        elseif R == rotB[j]
                            rB += 1
                        else
                            bad += 1
                        end
                    end
                end
                (; bad, sawA, sawB, rA, rB, n = round * nq)
            end
        end
        results = fetch.(readers)                 # rethrows an exception of a reader
        stop[] = true
        fetch(writer)
        total = (;
            bad = sum(r.bad for r in results), sawA = sum(r.sawA for r in results),
            sawB = sum(r.sawB for r in results), rA = sum(r.rA for r in results),
            rB = sum(r.rB for r in results),
        )
        measured(
            "  $(nreaders) readers, $(cycles[]) writer cycles, " *
                "$(2 * sum(r.n for r in results)) queries: states A/B = " *
                "$(total.sawA)/$(total.sawB), rotations A/B = $(total.rA)/$(total.rB), " *
                "invalid = $(total.bad)"
        )
        @test total.bad == 0
        @test total.sawA + total.sawB == sum(r.n for r in results)
        @test total.rA + total.rB == sum(r.n for r in results)
        @test cycles[] >= target_cycles
        # Both snapshots were observed; if not, the run did not exercise the race.
        @test total.sawA > 0 && total.sawB > 0
        # The writer leaves the context as it was.
        @test ktotal(ctx) == length(base)
        @test [qstate(ctx, i) for i in 1:nq] == stateA
        @test [qrot(ctx, i) for i in 1:nq] == rotA
    end

    @apart @testset "independent contexts in parallel" begin
        answers = Vector{Any}(undef, 16)
        Threads.@threads for k in 1:16
            c = SpiceContext()
            furnsh(c, isodd(k) ? Kernels.DE440S : Kernels.DE430)
            answers[k] = [spkezr(c, 301, et, "J2000", "NONE", 10) for et in epochs]
            kclear(c)
        end
        only440 = alm_context([Kernels.DE440S]); only430 = alm_context([Kernels.DE430])
        a = [spkezr(only440, 301, et, "J2000", "NONE", 10) for et in epochs]
        b = [spkezr(only430, 301, et, "J2000", "NONE", 10) for et in epochs]
        @test all(answers[k] == (isodd(k) ? a : b) for k in 1:16)
    end
    # Regression: a program that ended while other threads read a kernel crashed, because
    # the finalizers that run at exit unmapped the kernel under them.
    @apart @testset "exit while other threads read a kernel" begin
        script = """
        using Almanac
        ctx = SpiceContext(); furnsh(ctx, $(repr(Kernels.DE440S)))
        for _ in 1:3
            Threads.@spawn while true
                spkezr(ctx, 301, 1.0e8, "J2000", "NONE", 399)
            end
        end
        sleep(0.5)
        """
        cmd = `$(Base.julia_cmd()) --startup-file=no --threads=4 --project=$(pkgdir(Almanac)) -e $script`
        @test success(pipeline(cmd; stdout = devnull, stderr = devnull))
    end
end

FULL || @eval Base.Experimental.@optlevel -1    # the level of the session again
