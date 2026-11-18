#=
The gate: before anything is computed from a ring record's basis, check that the
record and the facet file describe the same complex and that the stored basis is
what the record says it is.

For one (space, p), in order:

  1. `facets_sha256`: the ring record reads (a record that does not is
     "ring record unreadable"); its `coefficients`, `space` and
     `vertex_order_convention` are the expected ones (the convention verbatim,
     [`VERTEX_ORDER_CONVENTION`](@ref)); its `complex` block has exactly the
     writer's keys ([`FpKernel.COMPLEX_KEYS`](@ref)), with `canonicalization`
     verbatim ([`CANONICALIZATION`](@ref)); the SHA-256 of the facet file's
     bytes equals the record's `complex.facets_sha256` and the index's. A file
     is hashed as a stream, never held in memory for it. Only after both hashes
     match are its bytes loaded (and refused unless they are still the bytes
     hashed), parsed and expanded into faces, once per file, so a file that no
     record vouches for is never loaded or parsed, whatever it contains. The
     parsed complex must have the record's dimension, vertex count, f-vector
     and `n_facets` (with equal hashes a mismatch there could only be a parser
     bug, but it is checked rather than assumed). So every value in `complex`,
     which Stage 3 copies into each Steenrod record, has been verified.
  2. `cocycles`: every stored representative is a cocycle over F_p.
  3. `basis`: in every degree the stored representatives are independent modulo
     the coboundaries, and there are exactly dim H^d of them, dim H^d computed
     here from our own ranks. With 2, they are a basis of H^d.
  4. `structure_constants`: the record's own `structure_constants_complete` flag
     is not trusted. The ring-record writer (src/records.jl `ring_record`,
     `max_basis = 40`) sets it to `n_basis <= 40`, n_basis being the number of
     basis classes over all degrees, and above the cap writes an empty list and
     `structure_constants_omitted_because`. So the flag must equal
     `n_basis <= MAX_BASIS`, computed here from the stored basis (which check 3
     has just verified). When it is true, `structure_constants_omitted_because`
     must be absent, and the Alexander–Whitney products of the stored
     representatives, in stored coordinates, must reproduce the list on every
     ordered pair with degree sum <= dim (an omitted pair means a zero product).
     When it is false, the list must be empty and the omission note exactly the
     writer's; then there is nothing to compare, and the check is **vacuous**,
     and says so. No list of incomplete records is consulted: a record that
     calls itself incomplete without being over the cap fails.

Each check ends `pass`, `fail` or `vacuous`, with a reason. A check that cannot
be meaningful because an earlier one failed is `skipped`, which counts as a
failure of the pair, since the pair already failed. The gate fails closed: an
exception anywhere is a failure of the check that raised it, with the message
kept (an `InterruptException` is the one exception it never catches, so Ctrl-C
stops a run). Nothing here is relaxed to make a record pass. When check 4 fails
at an odd prime, the reason also says whether one global sign pattern (for
example (−1)^(|a||b|), which is what computing b ∪ a instead of a ∪ b would give)
turns our products into the stored ones; that is a diagnosis, the check still
fails.
=#

"The coefficient primes of the catalogue grid."
const GATE_PRIMES = (2, 3, 5, 7, 11)

"The names of the four gate checks, in order."
const CHECK_NAMES = ("facets_sha256", "cocycles", "basis", "structure_constants")

"""
    VERTEX_ORDER_CONVENTION

The `vertex_order_convention` text of every ring record (src/records.jl
`ring_record`; all 990 F_p records carry it). Check 1 requires it verbatim:
Stage 3 copies the field into every Steenrod record, and check 4 computes the
products in exactly this convention.
"""
const VERTEX_ORDER_CONVENTION =
  "Alexander-Whitney cup product with respect to the ascending order of the " *
  "canonical 0-based vertex labels; see docs/CANONICALIZATION.md"

"""
    CANONICALIZATION

The `complex.canonicalization` text of every ring record (`CANONICAL_FORM_ID`
in src/records.jl; all 1386 ring records carry it): the version of the
canonical facet form that `facets_sha256` hashes and that complex.jl parses.
Check 1 requires it verbatim, and Stage 3 copies it into every Steenrod record
with the rest of `complex`.
"""
const CANONICALIZATION = "cohomology-tables/canonical-facets/1"

"""
    FpKernel.COMPLEX_KEYS

The keys of a ring record's `complex` block, sorted: exactly those that
src/records.jl (`_complex_block`) writes, and that every ring record has.
Check 1 requires exactly these, each once, and verifies each value
(`canonicalization` verbatim, `facets_sha256` against the facet bytes, the rest
against the parsed complex). Stage 3 copies `complex` verbatim into every
Steenrod record, so nothing unverified can ride along in it.
"""
const COMPLEX_KEYS =
  ("canonicalization", "dimension", "f_vector", "facets_sha256", "n_facets", "n_vertices")

"""
    MAX_BASIS

The ring-record writer's cap on structure constants (`max_basis` in
src/records.jl `ring_record`, 40): a record lists its structure constants, and
has `structure_constants_complete == true`, exactly when its total number of
basis classes over all degrees is at most this. Check 4 derives the flag from it.
"""
const MAX_BASIS = 40

# The note src/records.jl `ring_record` writes into
# `structure_constants_omitted_because` when n_basis > max_basis, verbatim.
omitted_because_text(n_basis::Integer) =
  "$n_basis basis classes exceeds max_basis = $MAX_BASIS; the full list would " *
  "have $(n_basis^2) entries. Compute individual products with cup(X, (p,i), (q,j))."

"""
    CheckResult(status, reason)

The outcome of one gate check: `status` is `:pass`, `:fail`, `:vacuous` (check 4
only: a record whose structure constants are omitted, as the writer omits them
above [`MAX_BASIS`](@ref) classes, so there is nothing to compare) or
`:skipped` (not run because an earlier check failed); `reason` says why, in one
line.
"""
struct CheckResult
  status::Symbol
  reason::String
end

"""
    GateResult

The gate's verdict on one (space, p):

* `stem`, `space`, `p`
* `checks`      -- four [`CheckResult`](@ref)s, in the order of `CHECK_NAMES`
* `seconds`     -- wall time of this pair, excluding JIT compilation (see
                   [`FpKernel.timed_net`](@ref)) and parsing the facet file
                   (shared between the primes; see [`PreparedComplex`](@ref))
* `betti`       -- dim H^d(K; F_p) from our own ranks (empty if not reached)
* `n_products`  -- products compared in check 4
* `record`      -- the parsed [`RingRecord`](@ref), or `nothing`
* `cohomology`  -- the [`StoredCohomology`](@ref) built from the record's basis,
                   or `nothing`; set only when [`passed`](@ref) is true, so a
                   caller can compute with it right away (it is shared: never
                   mutate it)
"""
struct GateResult
  stem::String
  space::String
  p::Int
  checks::Vector{CheckResult}
  seconds::Float64
  betti::Vector{Int}
  n_products::Int
  record::Union{Nothing,RingRecord}
  cohomology::Union{Nothing,StoredCohomology}
end

"Whether every check of the pair is `:pass` or `:vacuous`."
passed(r::GateResult) = all(c -> c.status === :pass || c.status === :vacuous, r.checks)

"""
    verdict(r) -> GateResult

`r` without its `record` and `cohomology`: the checks, timings and Betti numbers
only. A driver that keeps every pair's result should keep these, since the
reductions behind `cohomology` are large.
"""
verdict(r::GateResult) =
  GateResult(r.stem, r.space, r.p, r.checks, r.seconds, r.betti, r.n_products, nothing, nothing)

"""
    FpKernel.timed_net(f) -> (value, seconds)

Call `f()` and return its value with the wall seconds it took *minus* the time
Julia spent compiling code during the call (`@timed`'s `compile_time`), so that a
measured cost does not depend on which call first reached a code path. On a
Julia whose `@timed` does not report compile time (before 1.11) `seconds` is the
plain wall time; scripts/export_steenrod.jl therefore also gates one discarded
warm-up pair per prime before it times anything.
"""
function timed_net(f)
  st = @timed f()
  c = hasproperty(st, :compile_time) ? Float64(st.compile_time) : 0.0
  return st.value, max(st.time - c, 0.0)
end

"""
    PreparedComplex

A facet file hashed once, shared by the five primes. The file is hashed as a
stream, so it is never held in memory to be hashed; loading and parsing are
deferred: the gate loads the bytes, and parses (and expands into faces) them,
only after check 1 has found their SHA-256 equal to the ring record's
`facets_sha256` and to the index's, so bytes that no record vouches for are
never loaded or parsed. The bytes loaded must still be the bytes hashed (the
same length and SHA-256), or the parse is refused. The parse happens at most
once per file, and its outcome is kept.

* `path`          -- the file (or the label given to [`prepare_text`](@ref))
* `sha256`        -- lowercase hex SHA-256 of the bytes; `""` if unreadable
* `nbytes`        -- how many bytes were hashed
* `bytes`         -- text given to [`prepare_text`](@ref), held until parsed;
                     always `nothing` for a file
* `error`         -- why the file could not be read or (after a parse) why it
                     could not be loaded again or does not parse; `""` if none
* `parsed`        -- whether the bytes have been parsed yet
* `complex`       -- the parsed `SimplicialComplex`; `nothing` until parsed, or
                     when the file is unreadable or does not parse. Use
                     [`parsed_complex`](@ref), not this field, to get it
* `read_seconds`  -- time spent reading and hashing
* `parse_seconds` -- time spent loading (a file) and parsing, net of JIT
                     compilation (0 until parsed)
"""
mutable struct PreparedComplex
  const path::String
  const sha256::String
  const nbytes::Int
  const order::Symbol
  bytes::Union{Nothing,Vector{UInt8}}
  parsed::Bool
  complex::Union{Nothing,SimplicialComplex}
  error::String
  read_seconds::Float64
  parse_seconds::Float64
end

"""
    prepare_complex(path; order = DEFAULT_ORDER) -> PreparedComplex

Hash a canonical facet file, streaming it in 64 KiB chunks; nothing is kept in
memory and nothing is parsed yet (see [`PreparedComplex`](@ref)). Never throws
for a bad file: a missing or unreadable one is recorded in the result's
`error`, and the gate then fails check 1 for every prime with that message.
"""
function prepare_complex(path::AbstractString; order::Symbol = DEFAULT_ORDER)
  t0 = time()
  sha, n = try
    _stream_sha256(path)
  catch err
    err isa InterruptException && rethrow()
    return PreparedComplex(String(path), "", 0, order, nothing, false, nothing,
                           "cannot read facet file $path: " * _message(err), time() - t0, 0.0)
  end
  return PreparedComplex(String(path), sha, n, order, nothing, false, nothing, "", time() - t0, 0.0)
end

# The lowercase hex SHA-256 of a file's bytes, and how many there are, read in
# 64 KiB chunks so that the file is never held in memory. Only a regular file
# (or a symlink to one) is read: a directory would read as empty, and a FIFO
# would block.
function _stream_sha256(path::AbstractString)
  isfile(path) || throw(ArgumentError(ispath(path) ? "not a regular file" : "no such file"))
  ctx = SHA.SHA2_256_CTX()
  buf = Vector{UInt8}(undef, 1 << 16)
  n = 0
  _open_regular(path) do io
    while !eof(io)
      k = readbytes!(io, buf)
      SHA.update!(ctx, k == length(buf) ? buf : buf[1:k])
      n += k
    end
  end
  return bytes2hex(SHA.digest!(ctx)), n
end

# `f(io)` on `path` opened read-only, provided the opened file is a regular file.
# The test is made on the open descriptor, so a path swapped (say for a FIFO)
# after an earlier check is still refused; O_NONBLOCK keeps opening a FIFO from
# blocking, and has no effect on reading a regular file.
function _open_regular(f, path::AbstractString)
  io = Base.Filesystem.open(path, Base.Filesystem.JL_O_RDONLY | Base.Filesystem.JL_O_NONBLOCK)
  try
    isfile(stat(io)) || throw(ArgumentError("not a regular file"))
    return f(io)
  finally
    close(io)
  end
end

"""
    prepare_text(text; label = "<text>", order = DEFAULT_ORDER) -> PreparedComplex

As [`prepare_complex`](@ref), for facet text already in memory (e.g. a complex
built in a test). `label` stands in for the path in messages.
"""
function prepare_text(text::AbstractString; label::AbstractString = "<text>",
                      order::Symbol = DEFAULT_ORDER)
  t0 = time()
  bytes = Vector{UInt8}(codeunits(String(text)))
  return PreparedComplex(String(label), sha256_hex(bytes), length(bytes), order, bytes, false,
                         nothing, "", time() - t0, 0.0)
end

"""
    parsed_complex(P) -> Union{SimplicialComplex,Nothing}

The complex of `P`, parsing on the first call and keeping the outcome (the
complex, or `nothing` with the reason in `P.error`). For a file, this loads its
bytes, and refuses them unless they are still the bytes `P` hashed. It parses
whatever was hashed: compare `P.sha256` with the records first, as the gate does.
"""
function parsed_complex(P::PreparedComplex)
  P.parsed && return P.complex
  isempty(P.sha256) && return nothing             # unreadable; P.error says why
  (K, err), secs = timed_net(() -> _load_and_parse(P))
  P.complex, P.error, P.parse_seconds = K, err, secs
  P.parsed, P.bytes = true, nothing
  return K
end

function _load_and_parse(P::PreparedComplex)
  bytes, err = isnothing(P.bytes) ? _load_hashed(P) : (P.bytes, "")
  isnothing(bytes) && return nothing, err
  return _parse_bytes(bytes, P.order, P.path)
end

# A file's bytes, loaded now that its hash has been vouched for: at most
# `P.nbytes + 1` of them are read, and they must be the bytes hashed.
function _load_hashed(P::PreparedComplex)
  try
    bytes = _open_regular(io -> read(io, P.nbytes + 1), P.path)
    length(bytes) == P.nbytes && sha256_hex(bytes) == P.sha256 ||
      return nothing, "facet file $(P.path) changed after it was hashed: it no longer has the " *
                      "$(P.nbytes) bytes with SHA-256 $(P.sha256)"
    return bytes, ""
  catch err
    err isa InterruptException && rethrow()
    return nothing, "cannot read facet file $(P.path) again to parse it: " * _message(err)
  end
end

function _parse_bytes(bytes::Vector{UInt8}, order::Symbol, path::String)
  try
    return parse_complex(String(copy(bytes)); order = order), ""
  catch err
    err isa InterruptException && rethrow()
    return nothing, "facet file $path does not parse: " * sprint(showerror, err)
  end
end

# One line, safe for a TSV cell.
_oneline(s::AbstractString) = replace(s, r"[\t\r\n]+" => " ")

_fail(msg) = CheckResult(:fail, _oneline(msg))

# A check that threw fails with the exception's message. Called from inside a
# `catch`, so `rethrow()` re-raises the exception being handled: Ctrl-C stops
# the run instead of becoming a failed check.
function _exception(err)
  err isa InterruptException && rethrow()
  return _fail("exception: " * sprint(showerror, err))
end

"""
    gate(P::PreparedComplex, record_path, p; stem = "", space = "", expected_sha = "") -> GateResult

Run the four checks for one (space, p) against the ring record at
`record_path`. `space` (if non-empty) must equal the record's `space`;
`expected_sha` (if non-empty, e.g. from `cache/canonical/index.tsv`) must equal
the hash of the facet bytes, as the record's `facets_sha256` must; `P` is parsed
only once both match. Never throws for a bad input: every failure is in the
result (an `InterruptException` propagates).
"""
function gate(P::PreparedComplex, record_path::AbstractString, p::Integer;
              stem::AbstractString = "", space::AbstractString = "",
              expected_sha::AbstractString = "")
  parse_before = P.parse_seconds
  (checks, rec, S, betti, nprod, name), seconds =
    timed_net(() -> _gate(P, record_path, Int(p), String(space), String(expected_sha)))
  # A parse done during this call is the facet file's cost, shared by the
  # primes, not this pair's.
  seconds = max(seconds - (P.parse_seconds - parse_before), 0.0)
  ok = all(c -> c.status === :pass || c.status === :vacuous, checks)
  return GateResult(String(stem), name, Int(p), checks, seconds, betti, nprod, rec,
                    ok ? S : nothing)
end

"""
    gate(facet_path, record_path, p; kwargs...) -> GateResult

[`prepare_complex`](@ref) then [`gate`](@ref) for a single prime.
"""
gate(facet_path::AbstractString, record_path::AbstractString, p::Integer; kwargs...) =
  gate(prepare_complex(facet_path), record_path, p; kwargs...)

function _gate(P::PreparedComplex, record_path::AbstractString, p::Int,
               space::String, expected_sha::String)
  checks = [CheckResult(:skipped, "not run") for _ in 1:4]
  betti, nprod = Int[], 0
  S = nothing
  skip_rest!(k) = for j in (k + 1):4
    checks[j] = CheckResult(:skipped, "check $k ($(CHECK_NAMES[k])) failed")
  end

  # 1. the record reads, and the facet file is its input
  rec = try
    read_ring_record(record_path)
  catch err
    err isa InterruptException && rethrow()
    checks[1] = _fail("ring record unreadable: " * _message(err))
    skip_rest!(1)
    return checks, nothing, S, betti, nprod, space
  end
  name = isempty(space) ? rec.space : space
  checks[1] = try
    _check_input(P, rec, p, space, expected_sha)
  catch err
    _exception(err)
  end
  checks[1].status === :pass || (skip_rest!(1); return checks, rec, S, betti, nprod, name)
  K = P.complex

  # 2. the stored representatives are cocycles
  reps = nothing
  checks[2] = try
    reps = representative_cochains(rec, K, p)
    _check_cocycles(K, rec, reps, p)
  catch err
    _exception(err)
  end
  checks[2].status === :pass || (skip_rest!(2); return checks, rec, S, betti, nprod, name)

  # 3. they are a basis of H^*(K; F_p)
  checks[3] = try
    R = reduce_coboundaries(K, p)
    betti = R.betti
    S = stored_cohomology(R, reps, rec.labels)
    _check_basis(S, rec)
  catch err
    _exception(err)
  end
  checks[3].status === :pass || (skip_rest!(3); return checks, rec, S, betti, nprod, name)

  # 4. their products are the stored structure constants
  checks[4] = try
    c, nprod = _check_products(S, rec)
    c
  catch err
    _exception(err)
  end
  return checks, rec, S, betti, nprod, name
end

function _check_input(P::PreparedComplex, rec::RingRecord, p::Int,
                      space::AbstractString, expected_sha::AbstractString)
  rec.coefficients == "F_$p" ||
    return _fail("record coefficients are \"$(rec.coefficients)\", expected \"F_$p\"")
  isempty(space) || rec.space == space ||
    return _fail("record is for space \"$(rec.space)\", expected \"$space\"")
  rec.vertex_order_convention == VERTEX_ORDER_CONVENTION ||
    return _fail("vertex_order_convention is $(repr(rec.vertex_order_convention)), " *
                 "expected exactly $(repr(VERTEX_ORDER_CONVENTION))")
  rec.canonicalization == CANONICALIZATION ||
    return _fail("complex.canonicalization is $(repr(rec.canonicalization)), " *
                 "expected exactly $(repr(CANONICALIZATION)), the canonical form this parser reads")
  # Stage 3 copies `complex` verbatim: every key in it must be one verified here,
  # each once (JSON3 keeps a repeated key, and reads the last occurrence).
  ks = sort!([String(k) for k in keys(rec.raw[:complex])])
  ks == collect(COMPLEX_KEYS) ||
    return _fail("complex has the keys [$(join(ks, ", "))]; the ring-record writer writes exactly " *
                 "[$(join(COMPLEX_KEYS, ", "))], each once, and nothing else may be copied into a " *
                 "Steenrod record unverified")
  isempty(P.sha256) && return _fail(P.error)
  # Both hashes before any loading or parsing: bytes no record vouches for are
  # never loaded or parsed.
  P.sha256 == rec.facets_sha256 ||
    return _fail("sha256 of $(basename(P.path)) is $(P.sha256), the ring record says $(rec.facets_sha256)")
  isempty(expected_sha) || expected_sha == P.sha256 ||
    return _fail("sha256 of $(basename(P.path)) is $(P.sha256), the index says $expected_sha")
  K = parsed_complex(P)
  isnothing(K) && return _fail("hash matches but " * P.error)
  (dimension(K) == rec.dimension && K.n_vertices == rec.n_vertices && f_vector(K) == rec.f_vector) ||
    return _fail("hash matches but the parsed complex has dimension $(dimension(K)), " *
                 "$(K.n_vertices) vertices, f = $(f_vector(K)); the record says " *
                 "$(rec.dimension), $(rec.n_vertices), $(rec.f_vector)")
  length(K.facets) == rec.n_facets ||
    return _fail("hash matches but the parsed complex has $(length(K.facets)) facets; " *
                 "the record's complex.n_facets says $(rec.n_facets)")
  return CheckResult(:pass, "sha256 $(first(P.sha256, 12))... matches; f = $(f_vector(K))")
end

function _check_cocycles(K::SimplicialComplex, rec::RingRecord,
                         reps::Vector{Vector{SparseVec}}, p::Int)
  bad = String[]
  n = 0
  for d in 0:dimension(K), (i, z) in enumerate(reps[d + 1])
    n += 1
    δz = coboundary(K, d, z, p)
    iszero(δz) && continue
    push!(bad, "degree $d class $i ($(rec.labels[d + 1][i])): δz is non-zero on $(nnz(δz)) faces")
  end
  isempty(bad) || return _fail("$(length(bad)) of $n representatives are not cocycles over F_$p: " *
                               join(first(bad, 5), "; ") * (length(bad) > 5 ? "; ..." : ""))
  return CheckResult(:pass, "all $n representatives are cocycles over F_$p")
end

function _check_basis(S::StoredCohomology, rec::RingRecord)
  bad = String[]
  for d in 0:dimension(S.K)
    b = S.bases[d + 1]
    m, h = b.m, betti(S, d)
    isempty(b.dependent) ||
      push!(bad, "degree $d: class(es) $(join(b.dependent, ", ")) depend on the earlier ones modulo B^$d")
    m == h || push!(bad, "degree $d: $m stored classes but dim H^$d = $h")
    length(rec.invariant_factors[d + 1]) == m && all(==("0"), rec.invariant_factors[d + 1]) ||
      push!(bad, "degree $d: invariant_factors $(rec.invariant_factors[d + 1]) do not describe $m free summands")
  end
  isempty(bad) || return _fail(join(bad, "; "))
  return CheckResult(:pass, "stored classes are a basis modulo coboundaries; dim H^* = $(S.reduction.betti)")
end

"""
    stored_products(S, rec) -> Dict

The record's `structure_constants` as `((a, i), (b, j)) => residues`, after
checking every entry against the stored basis: degrees and indices in range,
labels equal to `basis_labels`, `product_degree == a + b <= dim`, as many
coefficients as classes in the product degree, residues mod p, no pair twice.
Throws an `ArgumentError` naming the first bad entry (and, for a bad residue,
the coefficient).
"""
function stored_products(S::StoredCohomology, rec::RingRecord)
  D, p = dimension(S.K), S.p
  out = Dict{Tuple{Tuple{Int,Int},Tuple{Int,Int}},Vector{Int}}()
  for (k, e) in enumerate(rec.structure_constants)
    w = "structure_constants[$k]"
    for (x, nm) in ((e.a, "a"), (e.b, "b"))
      0 <= x.degree <= D || throw(ArgumentError("$w.$nm: degree $(x.degree) outside 0:$D"))
      1 <= x.index <= n_classes(S, x.degree) ||
        throw(ArgumentError("$w.$nm: no class $(x.index) in degree $(x.degree)"))
      x.label == S.labels[x.degree + 1][x.index] ||
        throw(ArgumentError("$w.$nm: label \"$(x.label)\", but class $(x.index) of degree " *
                            "$(x.degree) is \"$(S.labels[x.degree + 1][x.index])\""))
    end
    n = e.a.degree + e.b.degree
    e.product_degree == n || throw(ArgumentError("$w: product_degree $(e.product_degree) != $n"))
    n <= D || throw(ArgumentError("$w: product degree $n exceeds the dimension $D"))
    length(e.coefficients) == n_classes(S, n) ||
      throw(ArgumentError("$w: $(length(e.coefficients)) coefficients for $(n_classes(S, n)) classes in degree $n"))
    key = ((e.a.degree, e.a.index), (e.b.degree, e.b.index))
    haskey(out, key) && throw(ArgumentError("$w: the pair $key appears twice"))
    out[key] = [_named_residue(c, p, () -> "$w ($(e.a.label)·$(e.b.label)).coefficients[$m]")
                for (m, c) in enumerate(e.coefficients)]
  end
  return out
end

_classname(S, x) = S.labels[x[1] + 1][x[2]]

function _check_products(S::StoredCohomology, rec::RingRecord)
  D, p = dimension(S.K), S.p
  # The completeness flag is derived, never trusted: the writer sets it to
  # n_basis <= max_basis, with n_basis over all degrees (check 3 has verified
  # the stored classes, so their count is dim H^*).
  n_basis = sum(d -> n_classes(S, d), 0:D)
  complete = n_basis <= MAX_BASIS
  rec.structure_constants_complete == complete ||
    return _fail("structure_constants_complete is $(rec.structure_constants_complete), but the record " *
                 "has $n_basis basis classes and the ring-record writer sets the flag to " *
                 "n_basis <= max_basis = $MAX_BASIS, i.e. $complete"), 0
  omitted = get(rec.raw, :structure_constants_omitted_because, nothing)
  if !complete
    isempty(rec.structure_constants) ||
      return _fail("structure_constants_complete is false ($n_basis basis classes > max_basis = " *
                   "$MAX_BASIS) but the record stores $(length(rec.structure_constants)) structure " *
                   "constants; the writer stores none above the cap"), 0
    want = omitted_because_text(n_basis)
    omitted == want ||
      return _fail("structure_constants_complete is false ($n_basis basis classes > max_basis = " *
                   "$MAX_BASIS) but structure_constants_omitted_because is $(repr(omitted)), " *
                   "expected the writer's $(repr(want))"), 0
    return CheckResult(:vacuous, "structure_constants_complete is false, as it must be with $n_basis " *
                                 "basis classes (> max_basis = $MAX_BASIS), and the record stores no " *
                                 "structure constants, so there is nothing to compare"), 0
  end
  haskey(rec.raw, :structure_constants_omitted_because) &&
    return _fail("structure_constants_complete is true ($n_basis basis classes <= max_basis = " *
                 "$MAX_BASIS) but the record has structure_constants_omitted_because " *
                 "$(repr(omitted)); the writer adds it only above the cap"), 0
  stored = stored_products(S, rec)
  pairs = [((a, i), (b, j)) for a in 0:D for i in 1:n_classes(S, a) for b in 0:(D - a) for j in 1:n_classes(S, b)]
  ours = Dict(key => cup(S, key[1], key[2]) for key in pairs)
  theirs(key) = get(() -> zeros(Int, n_classes(S, key[1][1] + key[2][1])), stored, key)
  bad = [key for key in pairs if ours[key] != theirs(key)]
  scope = "all $(length(pairs)) pairs with degree sum <= $D"
  if !isempty(bad)
    ex = join(("$(_classname(S, k[1]))·$(_classname(S, k[2])): ours $(ours[k]), stored $(theirs(k))"
               for k in first(bad, 3)), "; ")
    msg = "$(length(bad)) of $(length(pairs)) products differ ($scope): $ex"
    p > 2 && (msg *= ". " * _sign_diagnosis(S, pairs, ours, theirs))
    return _fail(msg), length(pairs)
  end
  return CheckResult(:pass, "AW products reproduce $scope ($(length(stored)) non-zero stored)"),
         length(pairs)
end

# Whether a single sign pattern ε(|a|, |b|) makes stored = ε·ours on every pair
# compared, or stored(a, b) = ours(b, a). Diagnosis only.
function _sign_diagnosis(S, pairs, ours, theirs)
  p = S.p
  patterns = ("(-1)^(|a||b|)" => (a, b) -> a * b,
              "(-1)^|a|" => (a, b) -> a,
              "(-1)^|b|" => (a, b) -> b,
              "(-1)^(|a|+|b|)" => (a, b) -> a + b,
              "-1" => (a, b) -> 1,
              "(-1)^(|a||b|+|a|)" => (a, b) -> a * b + a,
              "(-1)^(|a||b|+|b|)" => (a, b) -> a * b + b)
  fits = String[]
  for (name, e) in patterns
    fit = all(k -> theirs(k) == mod.((isodd(e(k[1][1], k[2][1])) ? -1 : 1) .* ours[k], p), pairs)
    fit && push!(fits, "stored = $name * ours")
  end
  if all(k -> haskey(ours, (k[2], k[1])), pairs) && all(k -> theirs(k) == ours[(k[2], k[1])], pairs)
    push!(fits, "stored(a, b) = ours(b, a)")
  end
  return isempty(fits) ? "No tested global sign pattern explains the difference" :
         "Sign diagnosis: " * join(fits, " and ") * " on every pair compared"
end

### -------------------------------------------------------------------------
### Report rows
### -------------------------------------------------------------------------

"Columns of the gate report TSV."
const GATE_REPORT_HEADER = ["stem", "space", "p", "check1", "check2", "check3", "check4",
                            "seconds", "message"]

"""
    gate_message(r) -> String

One line for the report: the failing checks' reasons when the pair failed, or a
short summary when it passed.
"""
function gate_message(r::GateResult)
  if passed(r)
    s = "dim H^* = $(r.betti); $(r.n_products) products compared"
    r.checks[4].status === :vacuous && (s *= "; check 4 vacuous: " * r.checks[4].reason)
    return _oneline(s)
  end
  parts = ["check $k ($(CHECK_NAMES[k])): $(c.reason)" for (k, c) in enumerate(r.checks)
           if c.status === :fail]
  return _oneline(join(parts, " | "))
end

"""
    gate_report_row(r) -> Vector{String}

The TSV row for one pair, in the order of `GATE_REPORT_HEADER`.
"""
gate_report_row(r::GateResult) =
  [r.stem, _oneline(r.space), string(r.p), (string(c.status) for c in r.checks)...,
   string(round(r.seconds; digits = 3)), gate_message(r)]
