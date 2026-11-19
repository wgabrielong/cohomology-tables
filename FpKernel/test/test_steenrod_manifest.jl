#=
Tests for scripts/steenrod_manifest.jl, which writes the two Steenrod columns
of MANIFEST.tsv, steenrod_ranks and stiefel_whitney, from the Steenrod records.

    julia --project=FpKernel FpKernel/test/test_steenrod_manifest.jl

runs this file on its own; runtests.jl includes it inside its top-level
testset. The script is loaded in-process (helpers.jl: `ManifestUnderTest`, and
`run_manifest` for its `main`). Almost everything is built in mktempdir():
Steenrod records holding what the script reads (`space`, `status`,
`coefficients`, `checks`, `ring_record`, `complex`, `slots`, `operations`, and
at p = 2 `manifold` and `stiefel_whitney`), with the values worked out by hand
below and a complete slot ledger built here; the ring records they bind
(what read_ring_record reads, with as many classes per degree as the space
has); and MANIFEST.tsv files with rows for them. The expected bytes of a
written MANIFEST.tsv are built here independently of the script. One testset
copies the release's own records of RP^2 and M(Z/5,2) from records/ and forges
them (skipped loudly when records/ holds none). The script's check of the real
records/MANIFEST.tsv is in test_release_records.jl. Names carry the mf_
prefix: every test file is included into one module.
=#

isdefined(Main, :FPKERNEL_TEST_HELPERS) || include(joinpath(@__DIR__, "helpers.jl"))

const MF = ManifestUnderTest

### -------------------------------------------------------------------------
### The built spaces
### -------------------------------------------------------------------------

const mf_MIXED, mf_RP4, mf_RP2, mf_S2, mf_CP2, mf_CP2CP2, mf_POINT =
  "mixed primes", "RP^4 (built)", "RP^2 (built)", "S^2 (built)", "CP^2 (built)", "CP^2#CP^2 (built)", "point"

mf_at_every_p(dims) = Dict(p => dims for p in PRIMES)

"""
The fixture's spaces: the dimension D; per p, dim H^d for d = 0..D; per p, the
matrices of the computed slots that are not zero ((op, k, n) => matrix, target
classes × source classes, column i the image of class i; beta with k `nothing`;
every other computed slot is the zero matrix); `sw`, w_0..w_D of a closed
manifold at p = 2, or `nothing` for a complex that is not one; and `p_first`,
whether the record at p = 3 lists its P slots before its beta slots (the items
follow the record's slot order).
"""
const mf_SPACES = Dict(
  # made up to mix the primes; P^1 on H^2 needs D >= 6 at p = 3. At p = 7 nothing
  # lands in H^2 (H^1 = 0), so only beta's entries on H^2 show dim H^2
  mf_MIXED => (D = 6, sw = nothing, p_first = true,
               dims = Dict(2 => [1, 2, 2, 0, 0, 0, 0], 3 => [1, 2, 2, 1, 0, 0, 1], 5 => [1, 2, 2, 1, 0, 0, 0],
                           7 => [1, 0, 1, 1, 0, 0, 0], 11 => [1, 1, 1, 1, 0, 0, 0]),
               mats = Dict(2 => Dict(("Sq", 1, 1) => [1 1; 1 1]),
                           3 => Dict(("P", 1, 2) => [1 0], ("beta", nothing, 1) => [1 2; 2 1]),
                           5 => Dict(("beta", nothing, 1) => [1 2; 2 1]),
                           7 => Dict(("beta", nothing, 2) => fill(3, 1, 1)),
                           11 => Dict(("beta", nothing, 1) => fill(0, 1, 1), ("beta", nothing, 2) => fill(10, 1, 1)))),
  mf_RP4 => (D = 4, sw = [[1], [1], [0], [0], [1]], p_first = false,
             dims = Dict(2 => [1, 1, 1, 1, 1], (p => [1, 0, 0, 0, 0] for p in (3, 5, 7, 11))...),
             mats = Dict(2 => Dict(("Sq", 1, 1) => fill(1, 1, 1), ("Sq", 1, 3) => fill(1, 1, 1),
                                   ("Sq", 2, 2) => fill(1, 1, 1)))),
  mf_RP2 => (D = 2, sw = [[1], [1], [1]], p_first = false,
             dims = Dict(2 => [1, 1, 1], (p => [1, 0, 0] for p in (3, 5, 7, 11))...),
             mats = Dict(2 => Dict(("Sq", 1, 1) => fill(1, 1, 1)))),
  mf_S2 => (D = 2, sw = [[1], Int[], [0]], p_first = false, dims = mf_at_every_p([1, 0, 1]), mats = Dict()),
  mf_CP2 => (D = 4, sw = [[1], Int[], [1], Int[], [1]], p_first = false, dims = mf_at_every_p([1, 0, 1, 0, 1]),
             mats = Dict(2 => Dict(("Sq", 2, 2) => fill(1, 1, 1)))),
  mf_CP2CP2 => (D = 4, sw = [[1], Int[], [1, 1], Int[], [0]], p_first = false, dims = mf_at_every_p([1, 0, 2, 0, 1]),
                mats = Dict(2 => Dict(("Sq", 2, 2) => [1 1]))),
  mf_POINT => (D = 0, sw = [[1]], p_first = false, dims = mf_at_every_p([1]), mats = Dict()))

# The fixture's values, worked out by hand from mf_SPACES.
const mf_EXPECTED = Dict(
  # ascending p, numerically (11 after 7); at p = 3 the record's slot order (P before beta);
  # ranks over F_p: [1 1; 1 1] has rank 1, [1 2; 2 1] rank 1 mod 3 and 2 mod 5
  mf_MIXED => ("2:Sq^1(1)=1 3:P^1(2)=1 3:beta(1)=1 5:beta(1)=2 7:beta(2)=1 11:beta(2)=1", "-"),
  # the slot order (Sq^1(3) before Sq^2(2)), not the order of degrees; Sq^1 on H^2 is 0
  mf_RP4 => ("2:Sq^1(1)=1 2:Sq^1(3)=1 2:Sq^2(2)=1", "w1 w4"),
  mf_RP2 => ("2:Sq^1(1)=1", "w1 w2"),
  mf_S2 => ("none", "1"),
  mf_CP2 => ("2:Sq^2(2)=1", "w2 w4"),
  mf_CP2CP2 => ("2:Sq^2(2)=1", "w2"),
  mf_POINT => ("none", "1"))

mf_dims(space, p) = mf_SPACES[space].dims[p]

### -------------------------------------------------------------------------
### Built records
### -------------------------------------------------------------------------

"""
The slots of a record of dimension D over F_p, in the record spec's order, as
(op, k, n) with beta's k `nothing`, built here without the script: Sq^k (k >= 1)
at p = 2, by (k, n); at odd p beta by n, then P^k (k >= 1) by (k, n); every one
whose image degree is at most D.
"""
function mf_ledger(D, p)
  p == 2 && return Any[("Sq", k, n) for k in 1:D for n in 0:(D - k)]
  out = Any[("beta", nothing, n) for n in 0:(D - 1)]
  k = 1
  while 2k * (p - 1) <= D
    append!(out, [("P", k, n) for n in 0:(D - 2k * (p - 1))])
    k += 1
  end
  return out
end
mf_image(op, k, n, p) = op == "Sq" ? n + k : op == "beta" ? n + 1 : n + 2k * (p - 1)
mf_unstable(op, k, n) = op == "Sq" ? k > n : op == "P" ? 2k > n : false

"The `operations` entries of a computed slot with matrix M."
mf_entries(op, k, n, m, M::AbstractMatrix) =
  [Dict{String,Any}("op" => op, "k" => k, "image_degree" => m, "coefficients" => string.(M[:, i]),
                    "a" => Dict{String,Any}("degree" => n, "index" => i, "label" => "x$(n)_$i"))
   for i in axes(M, 2)]

mf_one(x) = fill(x, 1, 1)

"The `complex` block of a fixture space, shared by its ring and Steenrod records."
mf_complex(space) = (D = mf_SPACES[space].D;
  Dict{String,Any}("dimension" => D, "f_vector" => fill(1, D + 1), "n_vertices" => D + 1, "n_facets" => 1,
                   "facets_sha256" => sha256_hex(space), "canonicalization" => CANONICALIZATION))

"""
The ring record of a fixture space over F_p, with what read_ring_record reads:
dim H^d classes in degree d, each with a label and a representative (the face
[0..d], coefficient 1), and no products.
"""
function mf_ring(space, p; dims = mf_dims(space, p))
  Dict{String,Any}(
    "schema" => RING_RECORD_SCHEMA, "space" => space, "topological_type" => "built for the tests",
    "coefficients" => "F_$p", "complex" => mf_complex(space), "vertex_order_convention" => VERTEX_ORDER_CONVENTION,
    "cohomology" => Any[Dict{String,Any}("degree" => d, "basis_labels" => ["x$(d)_$i" for i in 1:dims[d + 1]],
                                         "invariant_factors" => String[],
                                         "cocycle_representatives" =>
                                           Any[Any[Dict{String,Any}("face" => collect(0:d), "coefficient" => "1")]
                                               for _ in 1:dims[d + 1]])
                        for d in eachindex(dims) .- 1],
    "structure_constants" => Any[], "structure_constants_complete" => true)
end

"""
The Steenrod record of a fixture space over F_p (`mf_fixture` writes it, beside
its ring record, in the writer's form): every slot of the ledger (P first at
p = 3 when the space says so), one entry per source class of every computed
slot, `ring_record` binding the ring record's text, and at p = 2 `manifold` and
`stiefel_whitney`.
"""
function mf_record(space, p)
  s = mf_SPACES[space]
  dims = mf_dims(space, p)
  ledger = mf_ledger(s.D, p)
  p == 3 && s.p_first && (ledger = vcat(filter(x -> x[1] == "P", ledger), filter(x -> x[1] != "P", ledger)))
  slots, ops = Any[], Any[]
  for (op, k, n) in ledger
    m = mf_image(op, k, n, p)
    computed = !mf_unstable(op, k, n)
    slot = Dict{String,Any}("op" => op, "k" => k, "degree" => n, "image_degree" => m,
                            "status" => computed ? "computed" : "zero_by_degree")
    computed || (slot["reason"] = "instability")
    push!(slots, slot)
    computed || continue
    M = get(get(s.mats, p, Dict()), (op, k, n), zeros(Int, dims[m + 1], dims[n + 1]))
    @assert size(M) == (dims[m + 1], dims[n + 1])
    append!(ops, mf_entries(op, k, n, m, M))
  end
  r = Dict{String,Any}("schema" => STEENROD_RECORD_SCHEMA, "space" => space, "coefficients" => "F_$p",
                       "status" => "computed", "complex" => mf_complex(space),
                       "ring_record" => Dict{String,Any}("file" => basename(ring_record_path("", record_stem(space), p)),
                                                         "sha256" => sha256_hex(json_string(mf_ring(space, p)))),
                       "checks" => Dict{String,Any}(n => "pass" for n in steenrod_check_names(p)),
                       "slots" => slots, "operations" => ops)
  if p == 2
    r["manifold"] = Dict{String,Any}("closed" => !isnothing(s.sw))
    r["stiefel_whitney"] = isnothing(s.sw) ? "not_applicable" :
      Any[Dict{String,Any}("degree" => d - 1, "coefficients" => string.(s.sw[d])) for d in eachindex(s.sw)]
  end
  return r
end

"The five records of a fixture space, by p."
mf_records(space) = Dict{Int,Dict{String,Any}}(p => mf_record(space, p) for p in PRIMES)

mf_write(path, d::AbstractDict) = write(path, json_string(d))
mf_path(dir, space, p) = steenrod_record_path(dir, record_stem(space), p)
mf_ring_path(dir, space, p) = ring_record_path(dir, record_stem(space), p)

# The order of the fixture's rows: not sorted, with every kind of space
const mf_ROWS = [mf_RP4, mf_MIXED, mf_POINT, mf_S2, mf_CP2CP2, mf_RP2, mf_CP2]

"""
A MANIFEST.tsv text for the fixture: a header of `space`, `kind`, `note`,
`f_vector` (with `space` moved to column `space_at`) plus `extra` header names,
one row per space in `rows` (empty cells, and among the other cells one with
outer white space, a non-ASCII character and an invalid UTF-8 byte), each line
ended by `eol`, the last one only when `final`.
"""
function mf_manifest_text(; rows = mf_ROWS, eol = "\n", final = true, extra = String[], space_at = 1)
  place(space, others) = vcat(others[1:(space_at - 1)], [space], others[space_at:end])
  header = vcat(place("space", ["kind", "note", "f_vector"]), extra)
  lines = [join(header, '\t')]
  for (i, s) in enumerate(rows)
    note = i == 2 ? " café \xff " : ""                 # outer spaces; é in UTF-8, then a byte that is not UTF-8
    push!(lines, join(vcat(place(s, [isodd(i) ? "lutz" : "", note, join(1:i, ",")]), ["x$i" for _ in extra]), '\t'))
  end
  return join(lines, eol) * (final ? eol : "")
end

"A fixture directory: the five records of each space in `spaces` and their ring records, and MANIFEST.tsv holding `manifest`."
function mf_fixture(; manifest = mf_manifest_text(), spaces = mf_ROWS)
  dir = mktempdir()
  for s in spaces, p in PRIMES
    write(mf_ring_path(dir, s, p), json_string(mf_ring(s, p)))
    mf_write(mf_path(dir, s, p), mf_record(s, p))
  end
  isnothing(manifest) || write(joinpath(dir, "MANIFEST.tsv"), manifest)
  return dir
end

"""
The text MANIFEST.tsv should have after the script appends the two columns to
`old`, built here without the script: cut at each LF (a CR before it stays in
the ending), the header gets the two names, each row its space's values (the
space read from the header's column `space`).
"""
function mf_appended(old::String; values = mf_EXPECTED)
  pieces = split(old, '\n')                   # the last piece follows the last LF ("" if the file ends with one)
  col = findfirst(==("space"), split(rstrip(pieces[1], '\r'), '\t'))
  out = IOBuffer()
  for (i, piece) in enumerate(pieces)
    last_piece = i == length(pieces)
    last_piece && isempty(piece) && break
    cr = endswith(piece, '\r')
    content, ending = (cr ? chop(piece) : piece), (last_piece ? "" : cr ? "\r\n" : "\n")
    add = i == 1 ? "\tsteenrod_ranks\tstiefel_whitney" :
          isempty(strip(content)) ? "" : (v = values[split(content, '\t')[col]]; "\t$(v[1])\t$(v[2])")
    print(out, content, add, ending)
  end
  return String(take!(out))
end

"Every file in `dir`, by name, with its bytes."
mf_snapshot(dir) = Dict(f => read(joinpath(dir, f)) for f in readdir(dir))

"""
Require that the script refuses `dir`, writing and with --check: exit 1, a
message holding every one of `needles`, and nothing written (every file in
`dir` byte-identical, MANIFEST.tsv not replaced, no temporary file).
"""
function mf_refuses(dir, needles...)
  path = joinpath(dir, "MANIFEST.tsv")
  before, inode = mf_snapshot(dir), isfile(path) ? stat(path).inode : nothing
  for args in (["--records", dir], ["--records", dir, "--check"])
    code, out = run_manifest(args)
    ok = code == 1 && occursin("refused, nothing written", out) && all(n -> occursin(n, out), needles)
    @test ok
    ok || @info "steenrod_manifest.jl did not refuse as expected" args code out needles
    @test mf_snapshot(dir) == before
    @test (isfile(path) ? stat(path).inode : nothing) == inode
  end
end

# A provenance of the right shape, for a heavy stub built here
const mf_PROVENANCE = Dict{String,Any}(
  "generator" => "scripts/export_steenrod.jl", "fpkernel_version" => "1.0.0",
  "git_commit" => "0123456789abcdef0123456789abcdef01234567", "git_dirty" => false,
  "source_sha256" => "cd"^32, "source_files" => ["FpKernel/Project.toml", "scripts/export_steenrod.jl"],
  "julia_version" => "1.12.7", "date" => "2026-11-19")

### -------------------------------------------------------------------------

@testset "scripts/steenrod_manifest.jl: MANIFEST.tsv's Steenrod columns" begin

  @testset "the column format: items, their order, ranks mod p, none, -, 1, w1 w2" begin
    dir = mf_fixture()
    for s in mf_ROWS
      got = MF.space_values(dir, s)
      @test got == mf_EXPECTED[s]
      got == mf_EXPECTED[s] || @info "steenrod_manifest.jl values" s got want = mf_EXPECTED[s]
      for p in PRIMES                         # the dimensions come from the ring record
        @test MF.record_dims(dir, mf_records(s)[p], record_stem(s), p) == mf_dims(s, p)
      end
    end
    # the ledger, as the script builds it, against the one built here
    for D in 0:8, p in PRIMES
      @test [(op, op == "beta" ? nothing : k, n) for (op, k, n) in MF.slot_ledger(D, p)] == mf_ledger(D, p)
    end
    @test length(MF.slot_ledger(8, 3)) == 8 + 5 + 1       # beta on H^0..H^7; P^1 on H^0..H^4; P^2 on H^0
    # one record's items, and the ranks, directly
    @test MF.record_ranks(mf_records(mf_MIXED)[3], 3, mf_dims(mf_MIXED, 3)) == ["3:P^1(2)=1", "3:beta(1)=1"]
    @test MF.record_ranks(mf_records(mf_RP4)[2], 2, mf_dims(mf_RP4, 2)) == ["2:Sq^1(1)=1", "2:Sq^1(3)=1", "2:Sq^2(2)=1"]
    @test MF.record_ranks(mf_records(mf_RP4)[3], 3, mf_dims(mf_RP4, 3)) == String[]
    @test MF.record_stiefel_whitney(mf_records(mf_MIXED)[2], mf_dims(mf_MIXED, 2)) == "-"
    @test MF.rank_mod([[1, 2], [2, 1]], 2, 3) == 1          # det = -3
    @test MF.rank_mod([[1, 2], [2, 1]], 2, 5) == 2
    @test MF.rank_mod([[1, 1], [1, 1]], 2, 2) == 1
    @test MF.rank_mod([[0, 0], [0, 0]], 2, 7) == 0
    @test MF.rank_mod([Int[], Int[]], 0, 3) == 0            # into H^m = 0
    @test MF.rank_mod(Vector{Int}[], 3, 3) == 0             # from H^n = 0
    @test MF.rank_mod([[1, 0, 0], [0, 1, 0], [1, 1, 0], [0, 0, 4]], 3, 5) == 3
    @test_throws ArgumentError MF.rank_mod([[1, 2]], 3, 3)
    # the values follow the records: forging one coefficient changes them
    r = mf_records(mf_RP4)[2]
    @test r["operations"][1]["op"] == "Sq" && r["operations"][1]["k"] == 1 && r["operations"][1]["a"]["degree"] == 1
    r["operations"][1]["coefficients"] = ["0"]               # Sq^1 on H^1 becomes 0
    mf_write(mf_path(dir, mf_RP4, 2), r)
    @test MF.space_values(dir, mf_RP4) == ("2:Sq^1(3)=1 2:Sq^2(2)=1", "w1 w4")
    r["stiefel_whitney"][2]["coefficients"] = ["0"]          # w1 = 0
    mf_write(mf_path(dir, mf_RP4, 2), r)
    @test MF.space_values(dir, mf_RP4) == ("2:Sq^1(3)=1 2:Sq^2(2)=1", "w4")
    r["stiefel_whitney"][5]["coefficients"] = ["0"]          # w4 = 0: w = 1
    mf_write(mf_path(dir, mf_RP4, 2), r)
    @test MF.space_values(dir, mf_RP4) == ("2:Sq^1(3)=1 2:Sq^2(2)=1", "1")
  end

  @testset "writing appends the two columns and keeps every other byte: $name" for (name, kw) in (
      "LF, final newline" => (eol = "\n", final = true),
      "LF, no final newline" => (eol = "\n", final = false),
      "CRLF, final newline" => (eol = "\r\n", final = true),
      "CRLF, no final newline" => (eol = "\r\n", final = false),
      "LF, more columns" => (eol = "\n", final = true, extra = ["call", "reproducible"]),
      "LF, space in the third column" => (eol = "\n", final = true, space_at = 3),
      "CRLF, space in the last column" => (eol = "\r\n", final = true, space_at = 4))
    old = mf_manifest_text(; kw...)
    dir = mf_fixture(; manifest = old)
    path = joinpath(dir, "MANIFEST.tsv")
    records_before = filter(kv -> kv.first != "MANIFEST.tsv", mf_snapshot(dir))
    inode = stat(path).inode
    code, out = run_manifest(["--records", dir])
    @test code == 0
    code == 0 || @info "steenrod_manifest.jl output" out
    new = read(path, String)
    @test new == mf_appended(old)
    # line by line: the old line, a tab and the two values, then the old line's ending
    old_lines, new_lines = split(old, '\n'), split(new, '\n')
    @test length(new_lines) == length(old_lines) && count(==('\r'), new) == count(==('\r'), old)
    @test endswith(new, '\n') == endswith(old, '\n')
    @test all(startswith(n, rstrip(o, '\r')) && endswith(n, '\r') == endswith(o, '\r')
              for (o, n) in zip(old_lines, new_lines))
    # the cell with outer white space, a non-ASCII character and an invalid byte, as it was
    @test occursin("\t café \xff \t", new)
    # nothing else was written: the records as they were, no temporary file, and the
    # file replaced by a rename (a new inode)
    @test filter(kv -> kv.first != "MANIFEST.tsv", mf_snapshot(dir)) == records_before
    @test stat(path).inode != inode
    # a second run finds them up to date and writes nothing, not even the same bytes
    inode = stat(path).inode
    code, out = run_manifest(["--records", dir])
    @test code == 0 && occursin("nothing written", out)
    @test read(path, String) == new && stat(path).inode == inode
  end

  @testset "the space is read from the column space, wherever the header puts it" begin
    old = mf_manifest_text(; space_at = 3)
    @test startswith(old, "kind\tnote\tspace\tf_vector\n")
    dir = mf_fixture(; manifest = old)
    @test MF.render_manifest(dir).new == mf_appended(old)
    @test first(run_manifest(["--records", dir, "--check"])) == 1          # the columns are absent
    @test first(run_manifest(["--records", dir])) == 0
    @test first(run_manifest(["--records", dir, "--check"])) == 0
    want = ["$k\t$n\t$s\t$f\t$(mf_EXPECTED[s][1])\t$(mf_EXPECTED[s][2])"
            for (s, k, n, f) in zip(mf_ROWS, [isodd(i) ? "lutz" : "" for i in eachindex(mf_ROWS)],
                                    [i == 2 ? " café \xff " : "" for i in eachindex(mf_ROWS)],
                                    [join(1:i, ",") for i in eachindex(mf_ROWS)])]
    @test read(joinpath(dir, "MANIFEST.tsv"), String) ==
          join(vcat("kind\tnote\tspace\tf_vector\tsteenrod_ranks\tstiefel_whitney", want), '\n') * "\n"
  end

  @testset "a line that is empty or white space only is not a row, and is kept" begin
    old = mf_manifest_text()
    lines = split(old, '\n'; keepempty = true)
    old = join(vcat(lines[1:3], [""], lines[4:5], ["  \t "], lines[6:end]), '\n')
    dir = mf_fixture(; manifest = old)
    @test first(run_manifest(["--records", dir])) == 0
    @test read(joinpath(dir, "MANIFEST.tsv"), String) == mf_appended(old)
    @test MF.render_manifest(dir).rows == length(mf_ROWS)
  end

  @testset "columns already there are replaced in place" begin
    # both columns, not at the end, with stale values, and a column after them
    rows = ["$s\tlutz\tstale ranks\t1,2\tstale sw\tx" for s in mf_ROWS]
    old = join(vcat("space\tkind\tsteenrod_ranks\tf_vector\tstiefel_whitney\textra", rows), "\r\n") * "\r\n"
    dir = mf_fixture(; manifest = old)
    @test first(run_manifest(["--records", dir])) == 0
    want = join(vcat("space\tkind\tsteenrod_ranks\tf_vector\tstiefel_whitney\textra",
                     ["$s\tlutz\t$(mf_EXPECTED[s][1])\t1,2\t$(mf_EXPECTED[s][2])\tx" for s in mf_ROWS]), "\r\n") * "\r\n"
    @test read(joinpath(dir, "MANIFEST.tsv"), String) == want
    # only stiefel_whitney there, before the column space: it is replaced, steenrod_ranks appended
    old = join(vcat("stiefel_whitney\tspace\tkind", ["stale\t$s\tsage" for s in mf_ROWS]), '\n') * "\n"
    dir = mf_fixture(; manifest = old)
    @test first(run_manifest(["--records", dir])) == 0
    want = join(vcat("stiefel_whitney\tspace\tkind\tsteenrod_ranks",
                     ["$(mf_EXPECTED[s][2])\t$s\tsage\t$(mf_EXPECTED[s][1])" for s in mf_ROWS]), '\n') * "\n"
    @test read(joinpath(dir, "MANIFEST.tsv"), String) == want
    @test MF.render_manifest(dir).appended == String[]
  end

  @testset "--check writes nothing, passes only on the values the script writes, and lists the rows that differ" begin
    dir = mf_fixture()
    path = joinpath(dir, "MANIFEST.tsv")
    old, inode = read(path, String), stat(path).inode
    code, out = run_manifest(["--records", dir, "--check"])              # the columns are absent
    @test code == 1 && occursin("lacks steenrod_ranks and stiefel_whitney", out)
    @test all(s -> occursin("$s: steenrod_ranks absent, would be \"$(mf_EXPECTED[s][1])\"", out), mf_ROWS)
    @test read(path, String) == old && stat(path).inode == inode
    @test first(run_manifest(["--records", dir])) == 0
    code, out = run_manifest(["--records", dir, "--check"])
    @test code == 0
    code == 0 || @info "steenrod_manifest.jl --check" out
    # one stale value: that row, and only that one, is listed; nothing is written
    good = read(path, String)
    stale = replace(good, "\t$(mf_EXPECTED[mf_RP2][1])\tw1 w2" => "\t$(mf_EXPECTED[mf_RP2][1])\tw1")
    @test stale != good
    write(path, stale)
    inode = stat(path).inode
    code, out = run_manifest(["--records", dir, "--check"])
    @test code == 1 && occursin("1 of $(length(mf_ROWS)) rows differ", out) &&
          occursin("$mf_RP2: stiefel_whitney \"w1\", would be \"w1 w2\"", out)
    @test read(path, String) == stale && stat(path).inode == inode
    # a record that changes: its row differs
    write(path, good)
    r = mf_records(mf_MIXED)[5]
    @test r["operations"][3]["a"]["degree"] == 1 && r["operations"][3]["a"]["index"] == 2
    r["operations"][3]["coefficients"] = ["2", "4"]          # beta on H^1 at p = 5: [1 2; 2 4], rank 1
    mf_write(mf_path(dir, mf_MIXED, 5), r)
    code, out = run_manifest(["--records", dir, "--check"])
    @test code == 1 && occursin("1 of $(length(mf_ROWS)) rows differ", out) && occursin("5:beta(1)=1 7:beta(2)=1", out)
    @test read(path, String) == good
  end

  @testset "refusals: nothing is written, and the problem is named" begin
    stem(s) = record_stem(s)
    # a row lacks one of its five records
    dir = mf_fixture()
    rm(mf_path(dir, mf_MIXED, 7))
    mf_refuses(dir, "no record $(stem(mf_MIXED)).F7.steenrod.json", "space \"$mf_MIXED\"")
    # a record's space differs from the row's
    dir = mf_fixture()
    r = mf_records(mf_RP4)[3]
    r["space"] = "RP^4"
    mf_write(mf_path(dir, mf_RP4, 3), r)
    mf_refuses(dir, "is the record of the space \"RP^4\", not of \"$mf_RP4\"")
    # a record that is not computed: a heavy space's stub, or a partially computed record
    dir = mf_fixture()
    mf_write(mf_path(dir, mf_POINT, 5), heavy_stub_record(mf_POINT, 5; provenance = mf_PROVENANCE))
    mf_refuses(dir, "$(stem(mf_POINT)).F5.steenrod.json is not computed: its status is \"not computed\"")
    dir = mf_fixture()
    r = mf_records(mf_CP2)[2]
    r["status"] = "partially computed"
    mf_write(mf_path(dir, mf_CP2, 2), r)
    mf_refuses(dir, "is not computed: its status is \"partially computed\"")
    # a record with a check that fails
    dir = mf_fixture()
    r = mf_records(mf_CP2)[2]
    r["checks"]["cartan"] = "fail"
    mf_write(mf_path(dir, mf_CP2, 2), r)
    mf_refuses(dir, "$(stem(mf_CP2)).F2.steenrod.json has a check that fails: cartan")
    # the header has no column space
    dir = mf_fixture(; manifest = replace(mf_manifest_text(), "space\t" => "name\t"; count = 1))
    mf_refuses(dir, "has no column space")
    # every problem is listed, not only the first
    dir = mf_fixture()
    rm(mf_path(dir, mf_MIXED, 2))
    rm(mf_path(dir, mf_S2, 11))
    mf_refuses(dir, "2 problems", "$(stem(mf_MIXED)).F2", "$(stem(mf_S2)).F11")
  end

  @testset "refusals: input that cannot be read as a MANIFEST and its records" begin
    mf_refuses(mf_fixture(; manifest = nothing), "there is no MANIFEST.tsv in")
    mf_refuses(mf_fixture(; manifest = ""), "is empty: it has no header")
    # a row with a field too few, or too many
    for row in ("$mf_S2\tlutz\t", "$mf_S2\tlutz\t\t1\textra")
      lines = split(mf_manifest_text(), '\n')
      lines[5] = row
      mf_refuses(mf_fixture(; manifest = join(lines, '\n')), "line 5 has $(count(==('\t'), row) + 1) fields, " *
                                                             "the header has 4")
    end
    # a column named twice
    for name in ("space", "steenrod_ranks", "stiefel_whitney")
      old = replace(mf_manifest_text(), "\tf_vector\n" => "\t$name\n"; count = 1)
      old = name == "space" ? old : replace(old, "\tkind\t" => "\t$name\t"; count = 1)
      mf_refuses(mf_fixture(; manifest = old), "names the column $name 2 times")
    end
    # records that do not have the record's shape: the p = 5 record of the mixed space
    # (D = 6, dim H^0..H^6 = 1, 2, 2, 1, 0, 0, 0) has the slots beta on H^0..H^5 and the
    # entries beta(x0_1), beta(x1_1), beta(x1_2), beta(x2_1), beta(x2_2), beta(x3_1)
    r5 = mf_records(mf_MIXED)[5]
    @test [s["degree"] for s in r5["slots"]] == 0:5
    @test [(e["a"]["degree"], e["a"]["index"]) for e in r5["operations"]] ==
          [(0, 1), (1, 1), (1, 2), (2, 1), (2, 2), (3, 1)]
    forged = [
      "does not parse" => r -> "{\"space\": ",
      "is not a JSON object" => r -> "[1, 2]\n",
      "has coefficients \"F_3\", not \"F_5\"" => r -> (r["coefficients"] = "F_3"; r),
      "checks are not the 5 record checks for p = 5" => r -> (delete!(r["checks"], "cartan_p1"); r),
      "checks are not the 5 record checks for p = 5" => r -> (r["checks"]["cartan_p1"] = "skipped"; r),
      "checks are not the 5 record checks for p = 5" => r -> (delete!(r, "checks"); r),
      "slots[1]: \"Sq\" is not an operation at p = 5" => r -> (r["slots"][2]["op"] = "Sq"; r["slots"][2]["k"] = 1; r),
      "slots[1]: P with k = 0 is not an operation" => r -> (r["slots"][2]["op"] = "P"; r["slots"][2]["k"] = 0; r),
      "beta has k = 0, not null" => r -> (r["slots"][2]["k"] = 0; r),
      "a second slot for beta on H^1" => r -> (push!(r["slots"], r["slots"][2]); r),
      "status \"not computed\", in a record whose status is computed" =>
        r -> (r["slots"][2]["status"] = "not computed"; r),
      "an entry for beta on H^6, which is not a computed slot" =>
        r -> (push!(r["operations"], mf_entries("beta", nothing, 6, 7, mf_one(1))[1]); r),
      "a second entry for class 1 of beta on H^1" => r -> (push!(r["operations"], r["operations"][2]); r),
      "\"5\" is not a residue in 0:4" => r -> (r["operations"][1]["coefficients"][1] = "5"; r),
      "coefficients are not residue strings" => r -> (r["operations"][1]["coefficients"] = [1, 2]; r),
      "index 0 is not a class of H^1" => r -> (r["operations"][2]["a"]["index"] = 0; r),
      "the record has no operations list" => r -> (delete!(r, "operations"); r),
      "the record has no slots list" => r -> (r["slots"] = "none"; r),
      # against the dimensions of the ring record: an entry too many, too few, or of the
      # wrong length, wherever else the record shows dim H^d or not
      "operations[2]: index 3 is not a class of H^1 (dim H^1 = 2 in the ring record)" =>
        r -> (r["operations"][3]["a"]["index"] = 3; r),
      "operations[2]: 1 coefficients, but dim H^2 = 2 in the ring record" =>
        r -> (r["operations"][3]["coefficients"] = ["1"]; r),
      "the slot of beta on H^1 has no entry for class 2 (dim H^1 = 2 in the ring record)" =>
        r -> (deleteat!(r["operations"], 3); r),
      # H^0 is no operation's target: only beta's entries on H^0 show dim H^0
      "the slot of beta on H^0 has no entry for class 1 (dim H^0 = 1 in the ring record)" =>
        r -> (deleteat!(r["operations"], 1); r),
      "the slot of beta on H^1 has no entry for classes 1, 2" => r -> (deleteat!(r["operations"], 2:3); r),
      # the slot ledger of D = 6 at p = 5: every beta on H^0..H^5, nothing else, no P
      "the slots lack beta on H^1, which a record of dimension 6 over F_5 has" =>
        r -> (deleteat!(r["slots"], 2); deleteat!(r["operations"], 2:3); r),
      "slots[1]: beta on H^1 is stable, so its status is computed, not \"zero_by_degree\"" =>
        r -> (r["slots"][2]["status"] = "zero_by_degree"; deleteat!(r["operations"], 2:3); r),
      "slots[6]: beta on H^6 has the image degree 7 > D = 6, so it is not a slot" =>
        r -> (push!(r["slots"], Dict{String,Any}("op" => "beta", "k" => nothing, "degree" => 6, "image_degree" => 7,
                                                 "status" => "computed")); r),
      "slots[1]: beta on H^1 has image_degree 5, not 2" => r -> (r["slots"][2]["image_degree"] = 5; r),
      "operations[1]: an entry for beta on H^1 with image_degree 5, not 2" =>
        r -> (r["operations"][2]["image_degree"] = 5; r),
      # the ring record it binds
      "ring_record is nothing, not {\"file\": \"$(record_stem(mf_MIXED)).F5.json\"" => r -> (r["ring_record"] = nothing; r),
      "\"file\" => \"$(record_stem(mf_MIXED)).F3.json\"" =>              # in the repr of ring_record
        r -> (r["ring_record"]["file"] = "$(record_stem(mf_MIXED)).F3.json"; r),
      "its ring record $(record_stem(mf_MIXED)).F5.json has the SHA-256 " => r -> (r["ring_record"]["sha256"] = "0"^64; r),
      "its complex block is not its ring record's" => r -> (r["complex"]["n_facets"] = 2; r)]
    for (needle, forge) in forged
      dir = mf_fixture()
      out = forge(mf_records(mf_MIXED)[5])
      out isa AbstractString ? write(mf_path(dir, mf_MIXED, 5), out) : mf_write(mf_path(dir, mf_MIXED, 5), out)
      mf_refuses(dir, "$(record_stem(mf_MIXED)).F5.steenrod.json", needle)
    end
    # the ring record itself: absent, unreadable, changed, or another space's or prime's
    # (with the binding made to match its bytes, so that only what is checked differs)
    for (needle, ring) in [
        "its ring record $(record_stem(mf_MIXED)).F5.json is not in" => nothing,
        "its ring record $(record_stem(mf_MIXED)).F5.json cannot be read" => "{}\n",
        "its ring record $(record_stem(mf_MIXED)).F5.json has the SHA-256 " =>
          json_string(merge(mf_ring(mf_MIXED, 5), Dict{String,Any}("topological_type" => "changed"))),
        "its ring record $(record_stem(mf_MIXED)).F5.json is the record of the space \"other\"" =>
          (json_string(merge(mf_ring(mf_MIXED, 5), Dict{String,Any}("space" => "other"))), :bind),
        "its ring record $(record_stem(mf_MIXED)).F5.json has coefficients \"F_3\", not \"F_5\"" =>
          (json_string(merge(mf_ring(mf_MIXED, 5), Dict{String,Any}("coefficients" => "F_3"))), :bind),
        # ring records with other dimensions, and the binding to them: one more class in
        # H^0 (beta's entries on H^0 are then too few), or in H^1 (the first entry,
        # beta on H^0, then has a coefficient too few)
        "the slot of beta on H^0 has no entry for class 2 (dim H^0 = 2 in the ring record)" =>
          (json_string(mf_ring(mf_MIXED, 5; dims = [2, 2, 2, 1, 0, 0, 0])), :bind),
        "operations[0]: 2 coefficients, but dim H^1 = 3 in the ring record" =>
          (json_string(mf_ring(mf_MIXED, 5; dims = [1, 3, 2, 1, 0, 0, 0])), :bind)]
      dir = mf_fixture()
      path = mf_ring_path(dir, mf_MIXED, 5)
      if isnothing(ring)
        rm(path)
      elseif ring isa Tuple
        write(path, first(ring))
        r = mf_records(mf_MIXED)[5]
        r["ring_record"]["sha256"] = sha256_hex(first(ring))
        mf_write(mf_path(dir, mf_MIXED, 5), r)
      else
        write(path, ring)
      end
      mf_refuses(dir, "$(record_stem(mf_MIXED)).F5.steenrod.json", needle)
    end
    # at p = 7, beta on H^1 has no source (H^1 = 0) and nothing else lands in H^2: only
    # beta's own entry on H^2 shows dim H^2, so dropping it would hide the rank 1
    dir = mf_fixture()
    r = mf_records(mf_MIXED)[7]
    @test count(e -> e["a"]["degree"] == 2, r["operations"]) == 1
    filter!(e -> e["a"]["degree"] != 2, r["operations"])
    mf_write(mf_path(dir, mf_MIXED, 7), r)
    mf_refuses(dir, "$(record_stem(mf_MIXED)).F7.steenrod.json",
               "the slot of beta on H^2 has no entry for class 1 (dim H^2 = 1 in the ring record)")
    # P^1 on H^1 at p = 3 is unstable (2 > 1): computed is refused
    dir = mf_fixture()
    r = mf_records(mf_MIXED)[3]
    s = only(s for s in r["slots"] if s["op"] == "P" && s["degree"] == 1)
    s["status"] = "computed"
    delete!(s, "reason")
    append!(r["operations"], mf_entries("P", 1, 1, 5, zeros(Int, 0, 2)))
    mf_write(mf_path(dir, mf_MIXED, 3), r)
    mf_refuses(dir, "P^1 on H^1 is unstable, so its status is zero_by_degree, not \"computed\"")
    # manifold and stiefel_whitney at p = 2, and Sq^1 on H^1 of RP^2, which only its own
    # entry and w_1 show the dimension of
    for (needle, forge) in [
        "manifold.closed is false but stiefel_whitney is not \"not_applicable\"" =>
          r -> (r["manifold"]["closed"] = false; r),
        "the record has no manifold.closed" => r -> (delete!(r, "manifold"); r),
        "stiefel_whitney is not a list for degrees 0..2" => r -> (pop!(r["stiefel_whitney"]); r),
        "stiefel_whitney[1] is not {degree: 1" => r -> (r["stiefel_whitney"][2]["degree"] = 2; r),
        "\"2\" is not a residue in 0:1" => r -> (r["stiefel_whitney"][3]["coefficients"] = ["2"]; r),
        "stiefel_whitney[1] has 2 coefficients, but dim H^1 = 1 in the ring record" =>
          r -> (r["stiefel_whitney"][2]["coefficients"] = ["1", "0"]; r),
        "the slot of Sq^1 on H^1 has no entry for class 1 (dim H^1 = 1 in the ring record)" =>
          r -> (filter!(e -> !(e["k"] == 1 && e["a"]["degree"] == 1), r["operations"]); r),
        "the slots lack Sq^1 on H^1, which a record of dimension 2 over F_2 has" =>
          r -> (filter!(s -> !(s["k"] == 1 && s["degree"] == 1), r["slots"]);
                filter!(e -> !(e["k"] == 1 && e["a"]["degree"] == 1), r["operations"]); r),
        "Sq^1 on H^1 is stable, so its status is computed, not \"zero_by_degree\"" =>
          r -> (only(s for s in r["slots"] if s["k"] == 1 && s["degree"] == 1)["status"] = "zero_by_degree";
                filter!(e -> !(e["k"] == 1 && e["a"]["degree"] == 1), r["operations"]); r)]
      dir = mf_fixture()
      mf_write(mf_path(dir, mf_RP2, 2), forge(mf_records(mf_RP2)[2]))
      mf_refuses(dir, "$(record_stem(mf_RP2)).F2.steenrod.json", needle)
    end
  end

  @testset "the release's own records, forged: a missing entry, slot or class is refused" begin
    # copies of the records of RP^2 and M(Z/5,2) from records/ (Steenrod and ring records,
    # and their two MANIFEST rows), in which a forgery drops something whose dimension
    # appears nowhere else in the Steenrod record
    spaces = ["RP^2", "M(Z/5,2)"]
    have = all(s -> all(p -> isfile(steenrod_record_path(RECORDS, record_stem(s), p)), PRIMES), spaces) &&
           isfile(joinpath(RECORDS, "MANIFEST.tsv"))
    if !have
      @warn "records/ holds no Steenrod records of $(join(spaces, " and ")): SKIPPING the forged copies of the " *
            "release (records/ has none until Stage 5)"
      @test_skip false
    else
      function mf_release_copy()
        dir = mktempdir()
        for s in spaces, p in PRIMES, f in (steenrod_record_path, ring_record_path)
          cp(f(RECORDS, record_stem(s), p), f(dir, record_stem(s), p))
        end
        lines = readlines(joinpath(RECORDS, "MANIFEST.tsv"))
        col = findfirst(==("space"), split(lines[1], '\t'))
        rows = [l for l in lines[2:end] if !isempty(strip(l)) && split(l, '\t')[col] in spaces]
        @assert length(rows) == length(spaces)
        write(joinpath(dir, "MANIFEST.tsv"), join(vcat(lines[1], rows), '\n') * "\n")
        return dir
      end
      dir = mf_release_copy()
      code, out = run_manifest(["--records", dir, "--check"])               # as released: the columns hold
      @test code == 0
      code == 0 || @info "steenrod_manifest.jl --check on a copy of the release" out
      @test MF.space_values(dir, "RP^2") == ("2:Sq^1(1)=1", "w1 w2")
      @test MF.space_values(dir, "M(Z/5,2)") == ("5:beta(2)=1", "-")
      sq1(x) = x["op"] == "Sq" && x["k"] == 1 && get(x, "degree", get(get(x, "a", Dict()), "degree", -1)) == 1
      beta2(x) = x["op"] == "beta" && get(x, "degree", get(get(x, "a", Dict()), "degree", -1)) == 2
      for (s, p, needle, forge) in [
          ("RP^2", 2, "the slot of Sq^1 on H^1 has no entry for class 1", r -> filter!(!sq1, r["operations"])),
          ("M(Z/5,2)", 5, "the slot of beta on H^2 has no entry for class 1", r -> filter!(!beta2, r["operations"])),
          ("RP^2", 2, "the slots lack Sq^1 on H^1", r -> (filter!(!sq1, r["slots"]); filter!(!sq1, r["operations"]))),
          ("RP^2", 2, "Sq^1 on H^1 is stable, so its status is computed, not \"zero_by_degree\"",
           r -> (only(filter(sq1, r["slots"]))["status"] = "zero_by_degree"; filter!(!sq1, r["operations"]))),
          ("RP^2", 2, "stiefel_whitney[1] has 2 coefficients",
           r -> push!(r["stiefel_whitney"][2]["coefficients"], "0"))]
        dir = mf_release_copy()
        path = steenrod_record_path(dir, record_stem(s), p)
        r = plain(JSON3.read(read(path, String)))
        forge(r)
        write(path, json_string(r))
        mf_refuses(dir, basename(path), needle)
      end
    end
  end

  @testset "a write that cannot be made leaves MANIFEST.tsv as it was" begin
    dir = mf_fixture()
    path = joinpath(dir, "MANIFEST.tsv")
    old, inode = read(path, String), stat(path).inode
    mkdir(joinpath(dir, ".MANIFEST.tsv.tmp"))                      # in the way of the temporary file
    code, out = run_manifest(["--records", dir])
    @test code == 1 && occursin("could not write", out)
    @test read(path, String) == old && stat(path).inode == inode
    rm(joinpath(dir, ".MANIFEST.tsv.tmp"))
    @test first(run_manifest(["--records", dir])) == 0
    @test read(path, String) == mf_appended(old)
  end

  @testset "usage errors exit 2" begin
    dir = mf_fixture()
    for args in (["--bogus"], ["--records"], ["--records", dir, "--records", dir], ["--check", "x"])
      code, out = run_manifest(args)
      @test code == 2 && occursin("usage:", out)
    end
    @test read(joinpath(dir, "MANIFEST.tsv"), String) == mf_manifest_text()
  end
end
