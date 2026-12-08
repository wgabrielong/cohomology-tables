# SPDX-License-Identifier: GPL-3.0-or-later
#
# Configuration ablation of the Teocalli runs behind the computed homotopy records: each entry on the computed route is run again with
# one choice switched off or changed (homotopy/ablation_configs.jl: Kenzo's summand route, the reduce model, no perturbation bypass,
# one thread, tight memo tables), and every degree the ablated run computes must equal the group in records/<stem>.homotopy.json. An
# optimisation that changed a result would show up here as a difference; a degree the ablated run does not reach is not compared.
#
# The runs follow the memory rule of the record runs (scripts/homotopy_batch.jl): one child at a time, --heap-size-hint at the
# budget, a resident-size cap of 18 GiB on the child's process tree, a hard time cap of the budget + 300 s.
#
#   homotopy/julia.sh scripts/homotopy_ablation.jl [--only REGEX] [--configs a,b,…] [--quick SECONDS] [--n N]
#                                                  [--seconds S] [--gib G] [--out DIR] [--compare-only]
#
# --quick T   run each entry only up to the last degree its record run (cache/homotopy/runs/<stem>.jsonl) finished within T seconds
#             of its start; without it, up to the record's reach (at most --n, default 16)
# --seconds   the cooperative time budget of each child (default 1800), --gib its heap budget (default 12)
# --out       where the streams and the comparison go (default cache/homotopy/ablation)
# --compare-only  run nothing; compare the streams already in --out
#
# Writes <out>/<config>/<stem>.jsonl (resumable, as in the batch), <out>/compare.tsv (one row per compared or unreached degree) and
# <out>/summary.json; prints one line per configuration and exits 1 if any degree differs from its record.

using JSON3, Dates
include(joinpath(@__DIR__, "..", "homotopy", "HomotopyRecords.jl"))
using .HomotopyRecords
const HR = HomotopyRecords
include(joinpath(@__DIR__, "..", "homotopy", "rsscap.jl"))
include(joinpath(@__DIR__, "..", "homotopy", "ablation_configs.jl"))

const REPO = normpath(joinpath(@__DIR__, ".."))
args = copy(ARGS)
function opt(name, default)
    i = findfirst(==(name), args)
    i === nothing && return default
    v = args[i + 1]; deleteat!(args, i:i + 1); return v
end
const ONLY = Regex(opt("--only", ""))
const CONFIGS = [ablation_config(String(c)) for c in split(opt("--configs", join(getfield.(ABLATION_CONFIGS, :name), ",")), ',')]
const QUICK = (q = opt("--quick", nothing); q === nothing ? nothing : parse(Float64, q))
const N = parse(Int, opt("--n", string(last(HR.DEGREES))))
const SECONDS = parse(Float64, opt("--seconds", string(HR.BUDGET.seconds)))
const GIB = parse(Int, opt("--gib", string(HR.BUDGET.gib)))
const OUT = abspath(opt("--out", joinpath(REPO, "cache", "homotopy", "ablation")))
const COMPARE_ONLY = "--compare-only" in args
const HARD_EXTRA = 300.0
const RECORD_RUNS = joinpath(REPO, "cache", "homotopy", "runs")

stream_lines(path) = isfile(path) ? [JSON3.read(l, Dict{String,Any}) for l in eachline(path) if !isempty(strip(l))] : Dict{String,Any}[]
final_line(path) = any(l -> l["type"] in ("done", "killed", "ended"), stream_lines(path))
append(path, d) = open(io -> (JSON3.write(io, d); println(io)), path, "a")
stamp() = Dates.format(now(), "yyyy-mm-ddTHH:MM:SS")
gstr(g) = g === nothing ? "" : HR.group_string(HR.group_of(g))

"The entries on the computed route with their facet files and the groups their records hold: stem => (facets, space, Dict(k => group))."
function targets()
    T = Dict{String,Any}()
    for f in readdir(joinpath(REPO, "records"))
        endswith(f, ".homotopy.json") || continue
        r = JSON3.read(read(joinpath(REPO, "records", f), String), Dict{String,Any})
        r["route"]["kind"] == "computed" || continue
        occursin(ONLY, r["stem"]) || continue
        D = r["components"][1]["degrees"]
        groups = Dict{Int,Any}(parse(Int, k) => d["group"] for (k, d) in D if d["status"] == "computed")
        T[r["stem"]] = (facets = joinpath(REPO, "cache", "canonical", r["stem"] * ".txt"), sha = r["complex"]["facets_sha256"], space = r["space"], groups = groups)
    end
    return T
end

"The last degree to run for `stem`: the record's reach, cut by --n and, with --quick, by the record run's cumulative time."
function last_degree(stem, groups)
    n = min(N, maximum(keys(groups); init = 1))
    QUICK === nothing && return n
    path = joinpath(RECORD_RUNS, stem * ".jsonl")
    isfile(path) || error("--quick needs the record run $(relpath(path, REPO))")
    ks = [Int(l["k"]) for l in stream_lines(path) if l["type"] == "degree" && l["status"] == "computed" && l["cumulative_seconds"] <= QUICK]
    return min(n, maximum(ks; init = 1))
end

function run_one(cfg, stem, facets, n)
    dir = joinpath(OUT, cfg.name); mkpath(dir)
    stream = joinpath(dir, stem * ".jsonl")
    if final_line(stream)
        println("$(stamp()) SKIP $(cfg.name) $stem (finished before)"); flush(stdout); return
    end
    rm(stream; force = true)
    log = joinpath(dir, stem * ".log")
    t = cfg.threads
    cmd = `$(joinpath(REPO, "homotopy", "julia.sh")) -t $t --gcthreads=$t --heap-size-hint=$(GIB)G $(joinpath(REPO, "scripts", "homotopy_run.jl")) $stem $facets $stream $n $SECONDS $GIB $(cfg.name)`
    t0 = time()
    proc = run(pipeline(cmd; stdout = log, stderr = log); wait = false)
    println("$(stamp()) START $(cfg.name) $stem to π_$n"); flush(stdout)
    verdict, gibs = wait_capped!(proc; seconds = SECONDS + HARD_EXTRA, cap_gib = HR.BUDGET.rss_cap_gib)
    secs = round(time() - t0; digits = 1)
    if verdict === :memory
        append(stream, Dict("type" => "killed", "limit" => "memory", "rss_gib" => round(gibs; digits = 2), "cap_gib" => HR.BUDGET.rss_cap_gib, "seconds" => secs))
    elseif verdict === :time
        append(stream, Dict("type" => "killed", "limit" => "time", "seconds" => secs))
    elseif !final_line(stream)
        append(stream, Dict("type" => "ended", "exitcode" => proc.exitcode, "termsignal" => proc.termsignal, "seconds" => secs,
                            "reason" => "the run ended without a done line; see $(relpath(log, REPO))"))
    end
    println("$(stamp()) END $(cfg.name) $stem $(verdict) $(secs) s"); flush(stdout)
end

T = targets()
stems = sort(collect(keys(T)); by = s -> (filesize(T[s].facets), s))
plan = [(s, last_degree(s, T[s].groups)) for s in stems]
println("$(stamp()) $(length(plan)) entries × $(length(CONFIGS)) configurations: ", join(["$s→π_$n" for (s, n) in plan], ", ")); flush(stdout)

if !COMPARE_ONLY
    for cfg in CONFIGS, (s, n) in plan
        run_one(cfg, s, T[s].facets, n)
    end
end

# ---- comparison ----------------------------------------------------------------------------------------------------------------
rows = Vector{Vector{String}}()
summary = Dict{String,Any}()
ndiff = 0
for cfg in CONFIGS
    c = Dict("agree" => 0, "differ" => 0, "not_reached" => 0, "no_run" => 0)
    for (s, n) in plan
        stream = joinpath(OUT, cfg.name, s * ".jsonl")
        L = stream_lines(stream)
        if isempty(L)
            c["no_run"] += 1; push!(rows, [cfg.name, s, "", "no_run", "", "", ""]); continue
        end
        st = only(l for l in L if l["type"] == "start")
        st["facets_sha256"] == T[s].sha || error("$(relpath(stream, REPO)): the run is of another complex than the record (facets_sha256)")
        seen = Dict{Int,Any}(Int(l["k"]) => l for l in L if l["type"] == "degree")
        for k in 2:n
            want = T[s].groups[k]
            d = get(seen, k, nothing)
            if d === nothing || d["status"] != "computed"
                c["not_reached"] += 1
                why = d === nothing ? "no degree line" : d["status"] * (haskey(d, "limit") ? " ($(d["limit"]))" : "")
                push!(rows, [cfg.name, s, string(k), "not_reached", "", gstr(want), why])
            elseif HR.group_of(d["group"]) == HR.group_of(want)
                c["agree"] += 1; push!(rows, [cfg.name, s, string(k), "agree", gstr(d["group"]), gstr(want), ""])
            else
                c["differ"] += 1; global ndiff += 1
                push!(rows, [cfg.name, s, string(k), "differ", gstr(d["group"]), gstr(want), ""])
            end
        end
    end
    summary[cfg.name] = merge(c, Dict("what" => cfg.what))
    println("$(rpad(cfg.name, 14)) agree $(c["agree"])  differ $(c["differ"])  not reached $(c["not_reached"])  no run $(c["no_run"])")
end
mkpath(OUT)
open(joinpath(OUT, "compare.tsv"), "w") do io
    println(io, join(["config", "stem", "k", "verdict", "ablated", "record", "note"], '\t'))
    foreach(r -> println(io, join(r, '\t')), rows)
end
write(joinpath(OUT, "summary.json"), HR.pretty_json(Dict{String,Any}("schema" => "cohomology-tables/homotopy-ablation/1", "date" => stamp(),
      "quick_seconds" => QUICK, "budget" => Dict("seconds" => SECONDS, "gib" => GIB, "rss_cap_gib" => HR.BUDGET.rss_cap_gib),
      "plan" => [Dict("stem" => s, "n" => n) for (s, n) in plan], "configs" => summary)))
println("$(stamp()) comparison in $(relpath(OUT, REPO)): $(ndiff == 0 ? "no degree differs from its record" : "$ndiff degrees differ from their records")")
ndiff == 0 || exit(1)
