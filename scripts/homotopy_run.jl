# SPDX-License-Identifier: GPL-3.0-or-later
#
# One Teocalli run (the child of scripts/homotopy_batch.jl): π_k for k = 2..n of the complex in a facet file, on the contractible model,
# by the Whitehead tower (product route), under a cooperative budget. Every finished degree is appended to the stream at once, so a run
# killed from outside keeps the degrees before the one in progress.
#
#   homotopy/julia.sh -t 8 --gcthreads=8 --heap-size-hint=12G scripts/homotopy_run.jl <stem> <facets.txt> <stream.jsonl> <n> <seconds> <gib> [<ablation>]
#
# Stream lines (JSON, one per line): {"type":"start",…}, one {"type":"degree",…} per degree, {"type":"done",…}.
#
# <ablation> names a configuration of homotopy/ablation_configs.jl (scripts/homotopy_ablation.jl passes it); without it the run is the
# one behind the records: contractible model, product route, Teocalli's defaults.

using Teocalli, JSON3, Dates

stem, facets_path, out = ARGS[1], ARGS[2], ARGS[3]
n = parse(Int, ARGS[4]); seconds = parse(Float64, ARGS[5]); gib = parse(Int, ARGS[6])
include(joinpath(@__DIR__, "..", "homotopy", "ablation_configs.jl"))
cfg = length(ARGS) >= 7 ? ablation_config(ARGS[7]) : nothing
model = cfg === nothing ? :contractible : cfg.model
route = cfg === nothing ? :product : cfg.route
cfg === nothing || cfg.apply!()

io = open(out, "a")
emit(d) = (JSON3.write(io, d); println(io); flush(io))
gd(g) = Dict("free_rank" => g.free_rank, "torsion" => collect(Int, g.torsion))

function package_versions()
    v = Dict{String,String}()
    for (id, m) in Base.loaded_modules
        id.name in ("Teocalli", "Nemo", "AbstractAlgebra", "FLINT_jll", "JSON3") && (v[id.name] = string(pkgversion(m)))
    end
    v
end

dir = pkgdir(Teocalli)
commit = readchomp(`git -C $dir rev-parse HEAD`)            # GIT_OPTIONAL_LOCKS=0 comes from homotopy/julia.sh
dirty = !isempty(readchomp(`git -C $dir status --porcelain`))
dirty && error("Teocalli.jl at $dir has uncommitted changes: a record must cite a commit (homotopy/pin_teocalli.sh)")
facets = Teocalli.read_facets(facets_path)
fsha = Teocalli.facets_sha256(facets_path)
emit(Dict("type" => "start", "stem" => stem, "facets_sha256" => fsha, "n" => n, "model" => String(model), "route" => String(route),
          "budget" => Dict("seconds" => seconds, "bytes" => gib * 2^30), "teocalli_commit" => commit, "teocalli_dirty" => dirty,
          "julia" => string(VERSION), "packages" => package_versions(), "threads" => Threads.nthreads(), "gc_threads" => Threads.ngcthreads(),
          "machine" => Dict("cpu" => Sys.cpu_info()[1].model, "cpu_threads" => Sys.CPU_THREADS, "memory_bytes" => Int(Sys.total_memory()),
                            "os" => "$(Sys.KERNEL) $(Sys.ARCH)"),
          "date" => Dates.format(now(), "yyyy-mm-ddTHH:MM:SS"),
          (cfg === nothing ? () : ("ablation" => cfg.name, "ablation_what" => cfg.what))...))

function on_degree(d)
    e = Dict{String,Any}("type" => "degree", "k" => d.k, "status" => String(d.status), "route" => String(d.route), "seconds" => d.seconds,
                         "cumulative_seconds" => d.cumulative_seconds, "peak_rss_bytes" => d.peak_rss, "peak_heap_bytes" => d.peak_heap,
                         "peak_live_bytes" => d.peak_live, "stage" => d.stage, "stage_homology" => [gd(g) for g in d.stage_homology])
    d.group === nothing || (e["group"] = gd(d.group))
    d.limit === nothing || (e["limit"] = String(d.limit))
    isempty(d.reason) || (e["reason"] = d.reason)
    emit(e)
end

r = Teocalli.homotopy_groups(facets, n; model, route,
                             budget = Teocalli.ResourceBudget(seconds = seconds, bytes = gib * 2^30),
                             name = stem, facets_sha256 = fsha, on_degree)
emit(Dict("type" => "done", "pi1" => r.pi1, "model_counts" => r.counts, "date" => Dates.format(now(), "yyyy-mm-ddTHH:MM:SS")))
close(io)
