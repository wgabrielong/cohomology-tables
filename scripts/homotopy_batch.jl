# SPDX-License-Identifier: GPL-3.0-or-later
#
# The Teocalli runs behind the homotopy records, one at a time (at most one heavy job runs at once): every entry on the computed route and the
# wedge models of the model route (HomotopyRecords.jobs), each as a child process (scripts/homotopy_run.jl) with --heap-size-hint=12G, a
# cooperative budget of 1800 s and 12 GiB, and a resident-size cap of 18 GiB on its process tree (homotopy/rsscap.jl, the rule of
# Teocalli's slow tests). A child over the cap, or past 1800 s + 300 s, is killed; a child that ends without a `done` line gets an
# `ended` line. Resumable: a stream that already ends with done/killed/ended is skipped, an unfinished one (the batch itself was stopped)
# is started again.
#
#   homotopy/julia.sh scripts/homotopy_batch.jl [--only REGEX] [--n 16]

using Teocalli, JSON3, Dates
include(joinpath(@__DIR__, "..", "homotopy", "HomotopyRecords.jl"))
using .HomotopyRecords
include(joinpath(@__DIR__, "..", "homotopy", "rsscap.jl"))     # process_tree, wait_capped!, kill_tree!

const REPO = normpath(joinpath(@__DIR__, ".."))
args = copy(ARGS)
function opt(name, default)
    i = findfirst(==(name), args)
    i === nothing && return default
    v = args[i + 1]; deleteat!(args, i:i + 1); return v
end
const ONLY = Regex(opt("--only", ""))
const N = parse(Int, opt("--n", string(last(HomotopyRecords.DEGREES))))
const B = HomotopyRecords.BUDGET
const THREADS = 8
const HARD_EXTRA = 300.0
const RUNS = joinpath(REPO, "cache", "homotopy", "runs")
mkpath(RUNS)

stream_lines(path) = isfile(path) ? [JSON3.read(l) for l in eachline(path) if !isempty(strip(l))] : Any[]
final_line(path) = any(l -> l[:type] in ("done", "killed", "ended"), stream_lines(path))
append(path, d) = open(io -> (JSON3.write(io, d); println(io)), path, "a")
stamp() = Dates.format(now(), "yyyy-mm-ddTHH:MM:SS")

J = filter(j -> occursin(ONLY, j[1]), HomotopyRecords.jobs(REPO, joinpath(REPO, "cache", "homotopy", "pi1")))
println("$(stamp()) $(length(J)) jobs: $(join(first.(J), ", "))"); flush(stdout)
for (stem, facets, space) in J
    stream = joinpath(RUNS, stem * ".jsonl")
    if final_line(stream)
        println("$(stamp()) SKIP $stem (finished before)"); flush(stdout); continue
    end
    rm(stream; force = true)
    log = joinpath(RUNS, stem * ".log")
    cmd = `$(joinpath(REPO, "homotopy", "julia.sh")) -t $THREADS --gcthreads=$THREADS --heap-size-hint=$(B.gib)G $(joinpath(REPO, "scripts", "homotopy_run.jl")) $stem $facets $stream $N $(B.seconds) $(B.gib)`
    t0 = time()
    proc = run(pipeline(cmd; stdout = log, stderr = log); wait = false)
    println("$(stamp()) START $stem ($space) pid $(getpid(proc))"); flush(stdout)
    verdict, gibs = wait_capped!(proc; seconds = B.seconds + HARD_EXTRA, cap_gib = B.rss_cap_gib)
    secs = round(time() - t0; digits = 1)
    if verdict === :memory
        append(stream, Dict("type" => "killed", "limit" => "memory", "rss_gib" => round(gibs; digits = 2), "cap_gib" => B.rss_cap_gib, "seconds" => secs,
                            "reason" => "the resident size of the run reached $(round(gibs; digits = 1)) GiB, above the cap of $(B.rss_cap_gib) GiB"))
    elseif verdict === :time
        append(stream, Dict("type" => "killed", "limit" => "time", "seconds" => secs,
                            "reason" => "the run passed the hard cap of $(B.seconds + HARD_EXTRA) s"))
    elseif !final_line(stream)
        append(stream, Dict("type" => "ended", "exitcode" => proc.exitcode, "termsignal" => proc.termsignal, "seconds" => secs,
                            "reason" => "the run ended without a done line (exit code $(proc.exitcode), signal $(proc.termsignal)); see $(relpath(log, REPO))"))
    end
    last_k = maximum((Int(l[:k]) for l in stream_lines(stream) if l[:type] == "degree" && l[:status] == "computed"); init = 1)
    println("$(stamp()) END $stem $(verdict) $(secs) s, computed through π_$(last_k)"); flush(stdout)
end
println("$(stamp()) batch finished")
