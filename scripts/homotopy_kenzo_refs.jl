# SPDX-License-Identifier: GPL-3.0-or-later
#
# Extract the Kenzo references the homotopy records are checked against: π_k that Kenzo's HOMOTOPY-LIST computed on the catalogue's
# complexes, from the golden files Teocalli.jl kept in test/golden/kenzo up to its release (they are not part of the released tree).
# Reads them from a revision of a Teocalli.jl git repository with `git show` (nothing is written there) and writes
# data/homotopy/kenzo-references.json. Checks only: no homotopy record takes a value from it.
#
#   homotopy/julia.sh scripts/homotopy_kenzo_refs.jl <revision> <Teocalli.jl git repository>

using JSON3, SHA

const REPO = normpath(joinpath(@__DIR__, ".."))
length(ARGS) == 2 || error("usage: homotopy/julia.sh scripts/homotopy_kenzo_refs.jl <revision> <Teocalli.jl git repository>")
rev, src = ARGS[1], ARGS[2]
git(args...) = read(`git -C $src $args`, String)      # GIT_OPTIONAL_LOCKS=0 comes from homotopy/julia.sh

commit = strip(git("rev-parse", "$rev^{commit}"))
files = sort(filter(f -> endswith(f, ".json") && !startswith(basename(f), "builtin-"),
                    split(git("ls-tree", "--name-only", "$commit:test/golden/kenzo"), '\n'; keepempty = false)))
isempty(files) && error("no golden files under test/golden/kenzo at $commit")
out = Dict{String,Any}[]
for f in files
    txt = git("show", "$commit:test/golden/kenzo/$f")
    g = JSON3.read(txt, Dict{String,Any})
    degs = Dict{String,Any}[]
    for x in g["degrees"]
        x["status"] == "computed" || continue
        d = Dict{String,Any}("n" => Int(x["n"]), "group" => Dict("free_rank" => Int(x["group"]["free_rank"]), "torsion" => collect(Int, x["group"]["torsion"])))
        haskey(x, "corrected") && (d["corrected"] = x["corrected"])
        push!(degs, d)
    end
    sort!(degs; by = d -> d["n"])
    push!(out, Dict{String,Any}("golden_file" => f, "golden_file_sha256" => bytes2hex(sha256(txt)), "stem" => g["stem"],
                                "facets_sha256" => g["facets_sha256"], "model" => endswith(f, ".contractible.json") ? "contractible" : "reduce",
                                "kenzo_commit" => g["kenzo_commit"], "lisp_version" => g["lisp_version"], "degrees" => degs))
end
doc = Dict{String,Any}(
    "schema" => "cohomology-tables/kenzo-references/1",
    "use" => "Checks only. No homotopy record takes a value from this file: every recorded group comes from a Teocalli.jl computation.",
    "source" => "Kenzo (fork miguelmarco/kenzo) HOMOTOPY-LIST on the catalogue's complexes, from the golden files of Teocalli.jl (test/golden/kenzo) at commit $(commit); " *
                "the reduce model is SageMath's SimplicialSet(K).reduce(), the contractible one the quotient by K._contractible_subcomplex(). " *
                "\"corrected\": \"hurewicz_last_stage\" marks a degree where Kenzo returned no group and the value is H_k of the last stage of its tower.",
    "teocalli_commit" => commit,
    "files" => out)
include(joinpath(REPO, "homotopy", "HomotopyRecords.jl"))
mkpath(joinpath(REPO, "data", "homotopy"))
write(joinpath(REPO, "data", "homotopy", "kenzo-references.json"), HomotopyRecords.pretty_json(doc))
println("$(length(out)) golden files, $(sum(length(o["degrees"]) for o in out)) computed degrees, from Teocalli.jl $(commit)")
