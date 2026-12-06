# SPDX-License-Identifier: GPL-3.0-or-later
#
# Write the two homotopy columns of records/MANIFEST.tsv from the homotopy records, leaving every other byte of the file as it is:
#
#   homotopy_route  the route's name (records/<stem>.homotopy.json, route.name)
#   homotopy        the record's summary.manifest: `k:G` for the degrees 2, 3, … with a recorded group, up to the first without one;
#                   `0 for n>=2` (aspherical or contractible); `not finitely generated for n>=2`; or `not computed`
#
#   julia --project=FpKernel scripts/homotopy_manifest.jl [--check]
#
# A column the header has is replaced in place; one it lacks is appended. --check writes nothing and exits 1 if the columns are absent or differ.

using JSON3

const REPO = normpath(joinpath(@__DIR__, ".."))
const PATH = joinpath(REPO, "records", "MANIFEST.tsv")
const COLS = ("homotopy_route", "homotopy")
check = "--check" in ARGS

vals = Dict{String,Tuple{String,String}}()
for f in readdir(joinpath(REPO, "records"))
    endswith(f, ".homotopy.json") || continue
    r = JSON3.read(read(joinpath(REPO, "records", f), String))
    vals[String(r[:space])] = (String(r[:route][:name]), String(r[:summary][:manifest]))
end

old = read(PATH, String)
endswith(old, "\n") || error("$PATH does not end with a newline")
lines = split(chop(old; tail = 1), '\n'; keepempty = true)
header = String.(split(lines[1], '\t'))
isp = findfirst(==("space"), header)
at = [findfirst(==(c), header) for c in COLS]
newheader = vcat(header, [c for (c, i) in zip(COLS, at) if i === nothing])
out = IOBuffer()
println(out, join(newheader, '\t'))
ndiff = 0
for l in lines[2:end]
    cells = String.(split(l, '\t'))
    length(cells) == length(header) || error("a row of $PATH has $(length(cells)) fields, the header $(length(header))")
    sp = cells[isp]
    haskey(vals, sp) || error("no homotopy record for the space $(repr(sp))")
    v = vals[sp]
    for (j, i) in enumerate(at)
        if i === nothing
            push!(cells, v[j]); global ndiff += 1
        else
            cells[i] == v[j] || (global ndiff += 1; check && println("$sp: $(COLS[j]) $(repr(cells[i])), would be $(repr(v[j]))"))
            cells[i] = v[j]
        end
    end
    println(out, join(cells, '\t'))
end
new = String(take!(out))
if check
    new == old ? println("MANIFEST.tsv: the homotopy columns hold what this script writes") : (println("MANIFEST.tsv: $ndiff homotopy cells differ or are absent"); exit(1))
else
    new == old || write(PATH, new)
    println("MANIFEST.tsv: $(length(lines) - 1) rows, $ndiff homotopy cells written")
end
