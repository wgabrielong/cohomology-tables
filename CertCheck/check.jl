# SPDX-License-Identifier: GPL-3.0-or-later
#
# Check the integral reduction certificates and the records they bind, space by space:
#
#   julia --project=CertCheck CertCheck/check.jl --certs DIR --cache DIR --records DIR [--only REGEX] [--mode auto|exact|random]
#                                                [--trials N] [--out FILE]
#
# --certs holds <stem>.cert (scripts/integral_certificates.jl writes them), --cache the facet files <stem>.txt, --records the records.
# Prints one line per space and a total; with --out, writes the summary as JSON (schema cohomology-tables/certificate-check/1).
# Exit 0 if every space passes, 1 if one fails or none was checked, 2 on a usage error.

using CertCheck, JSON3, SHA

args = copy(ARGS)
function opt(name, default)
    i = findfirst(==(name), args)
    i === nothing && return default
    i == length(args) && (println(stderr, "$name needs a value"); exit(2))
    v = args[i + 1]; deleteat!(args, i:i + 1); return v
end
certs = opt("--certs", nothing); cache = opt("--cache", nothing); records = opt("--records", nothing)
only = Regex(opt("--only", "")); mode = Symbol(opt("--mode", "auto")); trials = parse(Int, opt("--trials", "4")); out = opt("--out", nothing)
(certs === nothing || cache === nothing || records === nothing || !isempty(args) || !(mode in (:auto, :exact, :random))) &&
    (println(stderr, "usage: check.jl --certs DIR --cache DIR --records DIR [--only REGEX] [--mode auto|exact|random] [--trials N] [--out FILE]"); exit(2))

src = joinpath(@__DIR__, "src", "CertCheck.jl")
results = Any[]
t0 = time()
for f in sort(readdir(certs))
    endswith(f, ".cert") || continue
    stem = f[1:end - 5]
    occursin(only, stem) || continue
    t = time()
    r = check_space(stem; facets = joinpath(cache, stem * ".txt"), certificate = joinpath(certs, f), records, mode, trials)
    r["seconds"] = round(time() - t; digits = 2)
    push!(results, r)
    bad = [k => v for (k, v) in r["checks"] if startswith(string(v), "fail")]
    println(rpad(r["verdict"], 5), rpad(stem, 44), " ", get(r, "mode", "-"), " ", r["seconds"], " s",
            isempty(bad) ? "" : "  " * join(["$k: $v" for (k, v) in bad], "; "))
    flush(stdout)
end
npass = count(r -> r["verdict"] == "pass", results)
println("$npass/$(length(results)) spaces pass; $(round(time() - t0; digits = 1)) s")
if out !== nothing
    doc = Dict("schema" => "cohomology-tables/certificate-check/1", "checker" => VERSION_STRING,
               "checker_sha256" => bytes2hex(sha256(read(src))), "spaces" => results,
               "counts" => Dict("pass" => npass, "fail" => length(results) - npass))
    open(io -> JSON3.pretty(io, doc), out, "w")
end
(isempty(results) || npass < length(results)) && exit(1)
