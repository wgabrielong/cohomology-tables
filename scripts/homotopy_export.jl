# SPDX-License-Identifier: GPL-3.0-or-later
#
# Write the homotopy records, records/<stem>.homotopy.json (schema cohomology-tables/homotopy-record/1), for all 204 catalogue entries.
#
#   homotopy/julia.sh scripts/homotopy_export.jl --pi1 DIR [--out DIR] [--check]
#
# Inputs: the homology records (records/*.homology.Z.json) and records/MANIFEST.tsv; the gate rerun (cache/homotopy/pi1/,
# cache/homotopy/gate-compare.tsv, from scripts/homotopy_gate.jl) and the Stage 1a certificates it was compared with; the Teocalli run
# streams (cache/homotopy/runs/, from scripts/homotopy_batch.jl); Kenzo's references (data/homotopy/kenzo-references.json, checks only); and
# data/homotopy/sphere-groups.json (checks only). It refuses runs from more than one Teocalli commit or configuration, a dirty Teocalli
# tree, a run whose facets differ from the entry's, an unfinished run, and a sphere table that fails its self-checks. With --check it
# compares with the records in --out instead of writing, and exits 1 on any difference. It reads nothing from Teocalli.jl but the Stage 1a
# certificates (--pi1) and runs without Teocalli loaded.

using JSON3, SHA
include(joinpath(@__DIR__, "..", "homotopy", "HomotopyRecords.jl"))
using .HomotopyRecords
const HR = HomotopyRecords
const D = HR.D

const REPO = normpath(joinpath(@__DIR__, ".."))
args = copy(ARGS)
function opt(name, default)
    i = findfirst(==(name), args)
    i === nothing && return default
    v = args[i + 1]; deleteat!(args, i:i + 1); return v
end
const CHECK = "--check" in args
const PARTIAL = "--partial" in args          # development only: unfinished or missing runs count as pending; never with --out records
const OUT = opt("--out", joinpath(REPO, "records"))
const CACHE = joinpath(REPO, "cache", "homotopy")
const RUNS = opt("--runs", joinpath(REPO, "cache", "homotopy", "runs"))
const PI1_STORED = something(opt("--pi1", nothing), "")
isempty(PI1_STORED) && error("--pi1 DIR is required: the directory of the Stage 1a certificates (Teocalli's results/pi1)")

readjson(p) = JSON3.read(read(p, String), Dict{String,Any})
stream(p) = [JSON3.read(l, Dict{String,Any}) for l in eachline(p) if !isempty(strip(l))]

E = HR.load_entries(REPO)
S = HR.by_space(E)
T = HR.load_sphere_table(joinpath(REPO, "data", "homotopy", "sphere-groups.json"))
bad = HR.sphere_table_selfcheck(T)
isempty(bad) || (foreach(println, bad); error("data/homotopy/sphere-groups.json fails its self-checks"))

# the gate rerun and its comparison with Stage 1a
certs = Dict{String,Any}(); stage1a = Dict{String,Any}()
verdicts = Dict{String,String}()
for l in readlines(joinpath(CACHE, "gate-compare.tsv"))
    (startswith(l, "#") || startswith(l, "stem\t")) && continue
    f = split(l, '\t'); verdicts[f[1]] = f[17]
end
for e in values(E)
    e.heavy && continue
    c = readjson(joinpath(CACHE, "pi1", e.stem * ".json"))
    c["facets_sha256"] == e.complex["facets_sha256"] || error("$(e.stem): the gate certificate is for other facets")
    v = verdicts[e.stem]
    v == "STOP" && error("$(e.stem): the gate comparison stopped (cache/homotopy/gate-compare.tsv)")
    certs[e.stem] = c
    stage1a[e.stem] = D("stage1a_teocalli_commit" => readjson(joinpath(PI1_STORED, e.stem * ".json"))["teocalli_commit"], "verdict" => v,
                        "compared" => "outcome, abelianization (also against H_1 of the homology record), presentation and move hashes, permutation images; both certificates replayed by verify_certificate")
end

# the runs
own = Dict{String,Dict{Int,D}}(); runs = Dict{String,D}(); teo = nothing
for f in sort(readdir(RUNS))
    endswith(f, ".jsonl") || continue
    stem = f[1:end - 6]
    L = stream(joinpath(RUNS, f))
    PARTIAL && !any(l -> l["type"] in ("done", "killed", "ended"), L) && continue
    st = only(l for l in L if l["type"] == "start")
    fin = last([l for l in L if l["type"] in ("done", "killed", "ended")])
    want = startswith(stem, "model_") ? bytes2hex(sha256(read(joinpath(CACHE, "models", stem * ".txt")))) : E[stem].complex["facets_sha256"]
    st["facets_sha256"] == want || error("$stem: the run is for other facets")
    st["teocalli_dirty"] && (PARTIAL ? println("WARNING (--partial): $stem ran from a dirty Teocalli tree") : error("$stem: run from a dirty Teocalli tree"))
    fin["type"] == "done" && fin["pi1"] != "trivial" && error("$stem: Teocalli's gate says $(fin["pi1"])")
    t = D("commit" => st["teocalli_commit"], "julia" => st["julia"], "packages" => st["packages"], "threads" => st["threads"], "gc_threads" => st["gc_threads"],
          "machine" => st["machine"], "model" => st["model"], "route" => st["route"],
          "budget" => D("seconds" => st["budget"]["seconds"], "heap_bytes" => st["budget"]["bytes"], "heap_size_hint" => "$(HR.BUDGET.gib)G",
                        "rss_cap_gib" => HR.BUDGET.rss_cap_gib, "hard_cap_seconds" => st["budget"]["seconds"] + 300))
    if teo === nothing
        global teo = t
    elseif teo != t
        PARTIAL ? println("WARNING (--partial): $stem ran at Teocalli $(t["commit"][1:9]), not $(teo["commit"][1:9])") :
                  error("$stem: Teocalli configuration $(t) differs from $(teo)")
    end
    own[stem] = HR.own_from_stream(L)
    runs[stem] = D("started" => st["date"], "end" => fin["type"], "n" => st["n"])
    haskey(fin, "date") && (runs[stem]["ended"] = fin["date"])
    haskey(fin, "model_counts") && (runs[stem]["model_counts"] = fin["model_counts"])
end

# Kenzo's references (checks only): data/homotopy/kenzo-references.json, extracted by scripts/homotopy_kenzo_refs.jl
kenzo = Dict{String,Dict{Int,Vector{D}}}()
for g in readjson(joinpath(REPO, "data", "homotopy", "kenzo-references.json"))["files"]
    stem = g["stem"]
    haskey(E, stem) || continue
    g["facets_sha256"] == E[stem].complex["facets_sha256"] || error("Kenzo reference $(g["golden_file"]): other facets than $(stem)")
    for x in g["degrees"]
        r = D("model" => g["model"], "expected" => HR.group_dict(HR.group_of(x["group"])), "golden_file" => g["golden_file"], "kenzo_commit" => g["kenzo_commit"])
        haskey(x, "corrected") && (r["kenzo_corrected"] = x["corrected"])
        push!(get!(get!(kenzo, stem, Dict{Int,Vector{D}}()), Int(x["n"]), D[]), r)
    end
end

teo === nothing && PARTIAL && (teo = D())
ctx = HR.Ctx(E = E, S = S, T = T, manifold = HR.manifold_flags(REPO, E), certs = certs, stage1a = stage1a, own = own, kenzo = kenzo,
             teocalli = teo, runs = runs)
HR.compute_routes!(ctx)
PARTIAL && normpath(OUT) == normpath(joinpath(REPO, "records")) && error("--partial never writes to records/")
pending = Dict{Int,D}(k => D("status" => "not_computed", "reason" => "run pending (--partial)") for k in HR.DEGREES)
for (stem, rt) in ctx.routes
    PARTIAL && rt.kind === :computed && !haskey(own, stem) && (own[stem] = pending; runs[stem] = D())
    PARTIAL && rt.kind === :model && !haskey(own, HR.model_stem(rt.model.r)) && (own[HR.model_stem(rt.model.r)] = pending; runs[HR.model_stem(rt.model.r)] = D())
    rt.kind === :computed && !haskey(own, stem) && error("$stem: on the computed route but no run in cache/homotopy/runs")
    rt.kind === :model && !haskey(own, HR.model_stem(rt.model.r)) && error("$stem: no run of $(HR.model_stem(rt.model.r))")
end

ndiff = 0; counts = Dict{String,Int}(); fails = String[]
mkpath(OUT)
for stem in sort(collect(keys(E)))
    rec = HR.record(ctx, stem)
    txt = HR.pretty_json(rec)
    for (where, nm, r) in HR.check_results(rec)
        counts[r] = get(counts, r, 0) + 1
        r == "fail" && push!(fails, "$stem $where $nm")
    end
    p = joinpath(OUT, HR.record_file(stem))
    if CHECK
        (isfile(p) && read(p, String) == txt) || (global ndiff += 1; println("DIFFERS $(HR.record_file(stem))"))
    else
        write(p, txt)
    end
end
println("$(length(E)) records $(CHECK ? "checked" : "written") in $(OUT); checks $(counts)")
isempty(fails) || (println("FAILED CHECKS:"); foreach(println, fails))
CHECK && ndiff > 0 && (println("$ndiff records differ"); exit(1))
isempty(fails) || exit(2)
