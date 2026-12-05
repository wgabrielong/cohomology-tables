# SPDX-License-Identifier: GPL-3.0-or-later
#
# The π_1 gate, rerun here: Teocalli.Pi1 on every facet file of cache/canonical/, compared with the
# Stage 1a certificates (Teocalli's results/pi1/, given as --pi1).
#
#   homotopy/julia.sh scripts/homotopy_gate.jl --pi1 DIR [--out DIR]
#
# Writes <out>/pi1/<stem>.json (the rerun's certificate, the one the homotopy records embed) and
# <out>/gate-compare.tsv (one line per entry). Exits 1, after writing everything, if any entry has
# a different outcome or abelianization than the stored certificate, if either certificate fails
# verify_certificate, if the abelianization differs from H_1 of records/<stem>.homology.Z.json (an
# independent computation, through OSCAR), or if the facet hashes disagree. verify_certificate runs
# without its Smith-form option: that recomputation took over 15 minutes on HMT_32 alone, and the
# comparison with the homology record checks the same group by another code path. A permutation certificate or a move list
# that differs from the stored one while both verify is logged, not an error.

using Teocalli, JSON3, SHA, Dates
const Pi1 = Teocalli.Pi1

const REPO = normpath(joinpath(@__DIR__, ".."))
args = copy(ARGS)
function opt(name, default)
    i = findfirst(==(name), args)
    i === nothing && return default
    v = args[i + 1]; deleteat!(args, i:i + 1); return v
end
const PI1 = something(opt("--pi1", nothing), "")
isempty(PI1) && error("--pi1 DIR is required: the directory of the Stage 1a certificates (Teocalli's results/pi1)")
const OUT = opt("--out", joinpath(REPO, "cache", "homotopy"))
const CANON = joinpath(REPO, "cache", "canonical")
mkpath(joinpath(OUT, "pi1"))

provenance = Teocalli.teocalli_provenance()
index = Dict{String,Dict{String,String}}()
let lines = readlines(joinpath(CANON, "index.tsv")), hdr = split(lines[1], '\t')
    for l in lines[2:end]
        isempty(l) && continue
        row = Dict(String(h) => String(v) for (h, v) in zip(hdr, split(l, '\t')))
        row["heavy"] == "true" && continue          # no facet file: the six heavy entries get stub records
        index[row["stem"]] = row
    end
end

group_str(g) = (parts = String[]; g.free_rank > 0 && push!(parts, g.free_rank == 1 ? "Z" : "Z^$(g.free_rank)");
                append!(parts, ["Z/$m" for m in g.torsion]); isempty(parts) ? "0" : join(parts, " + "))
images_sha(c) = haskey(c, :images) ? bytes2hex(sha256(JSON3.write(c[:images]))) : "-"

cols = ["stem", "space", "facets_sha256", "outcome_stored", "outcome_rerun", "components", "abelianization",
        "kinds", "methods_stored", "methods_rerun", "presentation_sha256", "moves_sha256", "images_sha256",
        "simplified", "verify_stored", "verify_rerun", "verdict", "note"]
rows = Vector{Vector{String}}()
nstop = 0; ndiffer = 0
for stem in sort(collect(keys(index)))
    path = joinpath(CANON, stem * ".txt")
    facets = Teocalli.read_facets(path)
    fsha = Teocalli.facets_sha256(path)
    stored_txt = read(joinpath(PI1, stem * ".json"), String)
    stored = JSON3.read(stored_txt)
    t0 = time()
    r = Pi1.pi1_gate(facets)
    secs = time() - t0
    ab = Pi1.entry_abelianization(r)
    cert = Pi1.certificate_dict(r; facets_sha256 = fsha,
        provenance = Dict{String,Any}("stem" => stem, "space" => index[stem]["space"],
                                      "entry_abelianization" => Dict("free_rank" => ab.free_rank, "torsion" => ab.torsion),
                                      "teocalli_commit" => provenance["teocalli_commit"], "julia_version" => provenance["julia"],
                                      "date" => provenance["date"], "seconds" => round(secs; digits = 3)))
    rerun = JSON3.read(JSON3.write(cert))
    notes = String[]; stop = String[]
    fsha == index[stem]["facets_sha256"] || push!(stop, "facets_sha256 differs from cache/canonical/index.tsv")
    fsha == stored[:facets_sha256] || push!(stop, "facets_sha256 differs from the stored certificate")
    vs = try String(Pi1.verify_certificate(facets, stored_txt; smith = false)) catch e; push!(stop, "stored certificate fails: $(sprint(showerror, e))"); "FAIL" end
    vr = try String(Pi1.verify_certificate(facets, cert; smith = false)) catch e; push!(stop, "rerun certificate fails: $(sprint(showerror, e))"); "FAIL" end
    String(stored[:outcome]) == String(rerun[:outcome]) || push!(stop, "outcome differs")
    length(stored[:components]) == length(rerun[:components]) || push!(stop, "component count differs")
    sab = stored[:entry_abelianization]
    (Int(sab[:free_rank]) == ab.free_rank && collect(Int, sab[:torsion]) == ab.torsion) || push!(stop, "abelianization differs")
    hrec = JSON3.read(read(joinpath(REPO, "records", stem * ".homology.Z.json"), String))
    h1s = [h for h in hrec[:homology] if h[:degree] == 1]       # none on a 0-dimensional complex: H_1 = 0
    h1 = isempty(h1s) ? (rank = 0, torsion = String[], group = "0") : (rank = h1s[1][:rank], torsion = h1s[1][:torsion], group = h1s[1][:group])
    (Int(h1.rank) == ab.free_rank && sort(parse.(Int, h1.torsion)) == ab.torsion) ||
        push!(stop, "abelianization $(group_str(ab)) differs from H_1 = $(h1.group) of the homology record")
    for (a, b) in zip(stored[:components], rerun[:components])
        (a[:abelianization][:free_rank] == b[:abelianization][:free_rank] && collect(a[:abelianization][:torsion]) == collect(b[:abelianization][:torsion])) ||
            push!(stop, "component $(a[:index]) abelianization differs")
        a[:presentation_sha256] == b[:presentation_sha256] || push!(notes, "component $(a[:index]) presentation hash differs")
        a[:kind] == b[:kind] || push!(notes, "component $(a[:index]) certificate kind $(a[:kind]) -> $(b[:kind])")
        get(a, :moves_sha256, "-") == get(b, :moves_sha256, "-") || push!(notes, "component $(a[:index]) move list differs (both verify)")
        get(a, :method, "-") == get(b, :method, "-") || push!(notes, "component $(a[:index]) method $(get(a, :method, "-")) -> $(get(b, :method, "-"))")
        images_sha(a) == images_sha(b) || push!(notes, "component $(a[:index]) permutation images differ (both verify)")
    end
    isempty(notes) || (global ndiffer += 1)
    isempty(stop) || (global nstop += 1)
    open(joinpath(OUT, "pi1", stem * ".json"), "w") do io; JSON3.write(io, cert); println(io); end
    comps = rerun[:components]
    push!(rows, [stem, index[stem]["space"], fsha, String(stored[:outcome]), String(rerun[:outcome]), string(length(comps)), group_str(ab),
                 join((String(c[:kind]) for c in comps), ";"),
                 join((String(get(c, :method, "-")) for c in stored[:components]), ";"), join((String(get(c, :method, "-")) for c in comps), ";"),
                 join((String(c[:presentation_sha256])[1:12] for c in comps), ";"),
                 join((String(get(c, :moves_sha256, "-"))[1:min(end, 12)] for c in comps), ";"),
                 join((images_sha(c)[1:min(end, 12)] for c in comps), ";"),
                 join(("$(c[:simplified][:gens])/$(c[:simplified][:relators])/$(c[:simplified][:length])" for c in comps), ";"),
                 vs, vr, isempty(stop) ? (isempty(notes) ? "match" : "differs, both verify") : "STOP", join(vcat(stop, notes), "; ")])
end
open(joinpath(OUT, "gate-compare.tsv"), "w") do io
    println(io, "# π_1 gate rerun at Teocalli $(provenance["teocalli_commit"]), Julia $(provenance["julia"]), $(provenance["date"]); stored certificates from $(PI1)")
    println(io, join(cols, '\t'))
    foreach(r -> println(io, join(r, '\t')), rows)
end
counts = Dict{String,Int}()
foreach(r -> counts[r[5]] = get(counts, r[5], 0) + 1, rows)
println("entries $(length(rows)); outcomes $(counts); differ but verify $(ndiffer); stop $(nstop)")
nstop == 0 || (println("STOP: see $(joinpath(OUT, "gate-compare.tsv"))"); exit(1))
