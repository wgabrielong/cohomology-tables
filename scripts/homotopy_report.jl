# SPDX-License-Identifier: GPL-3.0-or-later
#
# The tables of docs/HOMOTOPY.md and README.md that summarise the homotopy records, generated from records/*.homotopy.json and written
# between marker lines, so the documents cannot drift from the records:
#
#   <!-- homotopy-report:<name> -->  …  <!-- /homotopy-report:<name> -->
#
#   julia --project=FpKernel scripts/homotopy_report.jl [--records DIR] [--check]
#
# Blocks: routes (entries per route), computed (the simply connected entries: their values, reach and what stopped them), checks (the
# check tallies), statuses (degree tallies). --check writes nothing and exits 1 if a block differs.

using JSON3
include(joinpath(@__DIR__, "..", "homotopy", "HomotopyRecords.jl"))
using .HomotopyRecords
const HR = HomotopyRecords

const REPO = normpath(joinpath(@__DIR__, ".."))
args = copy(ARGS)
i = findfirst(==("--records"), args)
const RECS = i === nothing ? joinpath(REPO, "records") : args[i + 1]
const CHECK = "--check" in args

recs = [JSON3.read(read(joinpath(RECS, f), String), Dict{String,Any}) for f in sort(readdir(RECS)) if endswith(f, ".homotopy.json")]
degs(r) = r["components"][1]["degrees"]
const SPACE = Dict(HR.record_file(r["stem"]) => r["space"] for r in recs)      # record file -> space name
gt(d) = haskey(d, "group") ? HR.group_string(HR.group_of(d["group"])) : ""

function routes_block()
    cnt = Dict{Tuple{String,String},Vector{String}}()
    for r in recs
        push!(get!(cnt, (r["route"]["kind"], r["route"]["name"]), String[]), r["space"])
    end
    order = Dict("computed" => 1, "model" => 2, "carry" => 3, "vanishing" => 4, "nfg" => 5, "not_computed" => 6, "heavy" => 7)
    io = IOBuffer()
    println(io, "| route | kind | entries | examples |")
    println(io, "|---|---|---:|---|")
    for k in sort(collect(keys(cnt)); by = k -> (order[k[1]], k[2]))
        sp = sort(cnt[k]); ex = join(sp[1:min(4, end)], ", ") * (length(sp) > 4 ? ", …" : "")
        println(io, "| $(k[2]) | `$(k[1])` | $(length(sp)) | $(replace(ex, "|" => "\\|")) |")
    end
    println(io, "| **all** | | **$(length(recs))** | |")
    String(take!(io))
end

function computed_block()
    io = IOBuffer()
    println(io, "| space | π_2 … π_k (Teocalli on the entry) | computed through | stopped by | carried over beyond |")
    println(io, "|---|---|---:|---|---|")
    for r in sort([r for r in recs if r["route"]["kind"] == "computed"]; by = r -> r["space"])
        D = degs(r)
        own = [k for k in HR.DEGREES if D[string(k)]["status"] == "computed"]
        reach = isempty(own) ? 1 : maximum(own)
        vals = join(["$(gt(D[string(k)]))" for k in 2:reach], ", ")
        reach == last(HR.DEGREES) && (vals = all(k -> gt(D[string(k)]) == "0", 2:reach) ? "0 in every degree" : vals)
        nxt = reach < last(HR.DEGREES) ? D[string(reach + 1)] : nothing
        stop = nxt === nothing ? "the cap n = $(last(HR.DEGREES))" :
               nxt["status"] == "known_by_theorem" ? (o = nxt["own"]; o["status"] * (haskey(o, "limit") ? " ($(o["limit"]))" : "")) :
               nxt["status"] * (haskey(nxt, "limit") ? " ($(nxt["limit"]))" : "")
        car = [k for k in HR.DEGREES if D[string(k)]["status"] == "known_by_theorem"]
        cs = isempty(car) ? "" : join(["π_$k = $(gt(D[string(k)]))" for k in car], ", ") * " (from " *
             join(unique([get(SPACE, s["source_record"], s["source_record"]) for k in car for s in D[string(k)]["sources"]]), ", ") * ")"
        println(io, "| $(replace(r["space"], "|" => "\\|")) | $(vals) | $(reach) | $(stop) | $(cs) |")
    end
    String(take!(io))
end

function checks_block()
    t = Dict{String,Dict{String,Int}}()
    for r in recs, (w, n, res) in HR.check_results(r)
        get!(t, n, Dict{String,Int}())[res] = get(get!(t, n, Dict{String,Int}()), res, 0) + 1
    end
    io = IOBuffer()
    println(io, "| check | pass | fail |")
    println(io, "|---|---:|---:|")
    for n in sort(collect(keys(t)))
        println(io, "| `$n` | $(get(t[n], "pass", 0)) | $(get(t[n], "fail", 0)) |")
    end
    println(io, "| **all** | **$(sum(get(v, "pass", 0) for v in values(t)))** | **$(sum(get(v, "fail", 0) for v in values(t)))** |")
    String(take!(io))
end

function statuses_block()
    t = Dict{String,Int}()
    for r in recs, c in r["components"], d in values(c["degrees"])
        t[d["status"]] = get(t, d["status"], 0) + 1
    end
    io = IOBuffer()
    println(io, "| status | degrees |")
    println(io, "|---|---:|")
    for s in HR.STATUSES
        println(io, "| `$s` | $(get(t, s, 0)) |")
    end
    println(io, "| **all** | **$(sum(values(t)))** |")
    String(take!(io))
end

blocks = Dict("routes" => routes_block(), "computed" => computed_block(), "checks" => checks_block(), "statuses" => statuses_block())

ndiff = 0
for doc in (joinpath(REPO, "docs", "HOMOTOPY.md"), joinpath(REPO, "README.md"))
    isfile(doc) || continue
    old = read(doc, String); new = old
    for (name, body) in blocks
        re = Regex("(<!-- homotopy-report:$(name) -->\\n)(.*?)(<!-- /homotopy-report:$(name) -->)", "s")
        new = replace(new, re => SubstitutionString("\\1" * replace(body, "\\" => "\\\\") * "\\3"))
    end
    if new != old
        global ndiff += 1
        CHECK ? println("$(relpath(doc, REPO)): the homotopy report blocks differ from the records") : (write(doc, new); println("$(relpath(doc, REPO)): blocks written"))
    end
end
CHECK && (ndiff == 0 ? println("homotopy report blocks match the records") : exit(1))
