# H3 report: every harness run under h3/<wave>/<config>_<node>, its timing, thread use and tail, ym
# against the first 1×40 run, layouts against 4×10, and the worker GC-thread check.
using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
using JLD2, AxisKeys, Printf, Statistics

const ROOT = normpath(joinpath(@__DIR__, ".."))
raw(a) = collect(AxisKeys.keyless_unname(a))

function runs()
    out = NamedTuple[]
    for w in sort(filter(d -> isdir(joinpath(ROOT, "h3", d)) && startswith(d, "w"), readdir(joinpath(ROOT, "h3"))))
        for d in sort(readdir(joinpath(ROOT, "h3", w)))
            f = joinpath(ROOT, "h3", w, d, "harness.jld2")
            isfile(f) || continue
            h = load(f)
            cfg, node = rsplit(d, "_"; limit=2)
            r, tl = only(h["results"]), only(h["timelines"])
            c = h["config"]
            nslots = c.procs == 0 ? h["provenance"].nthreads : c.procs * c.proc_threads
            d_m = [x.stop - x.start for x in tl]
            # tail: from the moment the median thread finished its last member to the end of the call
            lastper = [maximum(x.stop for x in tl if (x.pid, x.thread) == k) for k in unique((x.pid, x.thread) for x in tl)]
            push!(out, (; wave=w, cfg=String(cfg), node=String(node), wall=r.wall, gcpct=100r.gctime/r.wall,
                busy=100sum(d_m)/(nslots*r.wall), tail=maximum(lastper) - median(lastper), med=median(d_m),
                mx=maximum(d_m), n=length(tl), ym=h["ym"], warm=h["warmup"]))
        end
    end
    return out
end

function report()
    R = runs()
    isempty(R) && error("no harness runs under h3/")
    i0 = findfirst(r -> startswith(r.cfg, "L1x40"), R)
    ref = R[something(i0, 1)]
    @printf("%-4s %-10s %-12s %8s %6s %6s %7s %8s %8s %4s  %s\n", "wave", "config", "node", "wall s", "GC %",
        "busy %", "tail s", "member s", "max s", "n", "ym vs $(ref.wave)/$(ref.cfg)")
    for r in R
        same = isequal(raw(r.ym), raw(ref.ym)) ? "identical" : "DIFFERENT"
        @printf("%-4s %-10s %-12s %8.1f %6.1f %6.1f %7.1f %8.1f %8.1f %4d  %s\n", r.wave, r.cfg, r.node, r.wall,
            r.gcpct, r.busy, r.tail, r.med, r.mx, r.n, same)
    end

    walls(cfg) = [r.wall for r in R if r.cfg == cfg]
    base = walls("L4x10")
    isempty(base) && return
    b = mean(base)
    println("\nagainst 4×10 (mean of $(length(base)) runs, $(round(b; digits=1)) s): ratio > 1 means faster than 4×10")
    for cfg in ("L1x40g40", "L8x5", "L20x2", "L40x1", "L4x10g10")
        w = walls(cfg)
        isempty(w) && continue
        @printf("  %-9s runs %d, mean %.1f s, speedup %.3f (runs: %s)\n", cfg, length(w), mean(w), b/mean(w),
            join([@sprintf("%.3f", b/x) for x in w], ", "))
    end
    if length(base) ≥ 2
        @printf("4×10 run-to-run spread: SD %.1f s (%.2f%% of the mean)\n", std(base), 100std(base)/b)
    end
    g = walls("L4x10g10")
    if length(g) ≥ 2 && length(base) ≥ 2
        diff = mean(base) - mean(g)
        se = sqrt(var(base)/length(base) + var(g)/length(g))
        @printf("worker --gcthreads=10 against 4×10: %.1f s faster (%.2f%%), standard error %.1f s; keep rule needs ≥ 5%%\n",
            diff, 100diff/b, se)
    end
end

report()
