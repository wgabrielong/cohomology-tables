# SPDX-License-Identifier: GPL-3.0-or-later
#
# The comparison of the ablation harness (scripts/homotopy_ablation.jl --compare-only) on made-up streams for S^2: an ablated run that
# agrees with the record passes, one with a wrong group or of another complex fails, and a degree not reached is reported, not compared.
# Runs no Teocalli and reads no facets, so it runs in FpKernel's environment, on CI too:
#
#   julia --project=FpKernel homotopy/test/test_ablation.jl

using Test, JSON3
const REPO = normpath(joinpath(@__DIR__, "..", ".."))
const STEM = "S_2_c8d0b37b"
rec = JSON3.read(read(joinpath(REPO, "records", STEM * ".homotopy.json"), String), Dict{String,Any})
const SHA = rec["complex"]["facets_sha256"]
const GROUPS = Dict(parse(Int, k) => d["group"] for (k, d) in rec["components"][1]["degrees"] if d["status"] == "computed")

"Write one stream per configuration under a fresh directory and run the comparison on it; returns (exit code, compare.tsv rows)."
function compare(streams::Dict{String,Vector{Dict{String,Any}}}; n = 4)
    out = mktempdir(; cleanup = true)
    for (cfg, lines) in streams
        mkpath(joinpath(out, cfg))
        open(joinpath(out, cfg, STEM * ".jsonl"), "w") do io
            foreach(l -> (JSON3.write(io, l); println(io)), lines)
        end
    end
    cfgs = join(sort(collect(keys(streams))), ",")
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) $(joinpath(REPO, "scripts", "homotopy_ablation.jl"))
           --only ^$STEM\$ --configs $cfgs --n $n --out $out --compare-only`
    p = run(pipeline(ignorestatus(cmd); stdout = devnull, stderr = devnull))
    rows = isfile(joinpath(out, "compare.tsv")) ? [split(l, '\t') for l in readlines(joinpath(out, "compare.tsv"))[2:end]] : []
    return p.exitcode, rows
end

start(sha = SHA) = Dict{String,Any}("type" => "start", "stem" => STEM, "facets_sha256" => sha)
degree(k, g) = Dict{String,Any}("type" => "degree", "k" => k, "status" => "computed", "group" => g)
done() = Dict{String,Any}("type" => "done")
good(k) = degree(k, GROUPS[k])

mkpath(joinpath(REPO, "cache", "tmp"))
@testset "ablation comparison" begin
    @test haskey(GROUPS, 4)                      # the record computes S^2 through π_4 at least

    code, rows = compare(Dict("serial" => [start(), good(2), good(3), good(4), done()],
                              "no_bypass" => [start(), good(2), good(3), good(4), done()]))
    @test code == 0
    @test count(r -> r[4] == "agree", rows) == 6

    wrong = Dict{String,Any}("free_rank" => GROUPS[4]["free_rank"] + 1, "torsion" => GROUPS[4]["torsion"])   # one Z too many
    code, rows = compare(Dict("serial" => [start(), good(2), good(3), degree(4, wrong), done()]))
    @test code == 1
    @test any(r -> r[3] == "4" && r[4] == "differ", rows)

    stopped = Dict{String,Any}("type" => "degree", "k" => 4, "status" => "over_budget", "limit" => "memory")
    code, rows = compare(Dict("serial" => [start(), good(2), good(3), stopped, done()]))
    @test code == 0
    @test any(r -> r[3] == "4" && r[4] == "not_reached" && occursin("memory", r[7]), rows)

    code, rows = compare(Dict("serial" => [start("0"^64), good(2), good(3), good(4), done()]))
    @test code == 1                              # a run of another complex is refused
end
