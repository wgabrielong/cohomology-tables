#=
Steenrod records: the JSON object that scripts/export_steenrod.jl writes for one
(space, p), `<stem>.F<p>.steenrod.json`, assembled from a gate result that
passed. The format is the Steenrod record specification, version 1 (schema
"cohomology-tables/steenrod-record/1"); `json_string` (records.jl) writes it.

Why a file of its own, included last, and not a section of records.jl (where the
plan's layout puts the writer): a record is built from everything else in the
package -- the gate's `GateResult` (gate.jl), the squares (sq.jl), the Bockstein
(bockstein.jl), the reduced powers and their chains (powers.jl,
maysteenrod.jl), and the manifold decision with the Wu and Stiefel–Whitney
classes (wu.jl) -- while records.jl must come first, because the gate and the
chains build on its readers, hashes and JSON writer. records.jl stays the
reading layer plus the verbatim copy of src/records.jl's writer; this file only
assembles a Dict for that writer.

A computed record, for a (space, p) whose gate passed:

* `schema`, then `space`, `topological_type`, `coefficients`, `complex` (the
  ring record's block, its six keys, every one verified by the gate) and
  `vertex_order_convention`, copied from the gate-verified ring record;
  `ring_record` = {file, sha256} binds the stored basis to the bytes the gate
  read (the file is re-hashed here, and must still have them).
* `slots`: the three-state ledger, one entry per (op, k, n) whose image degree
  m is at most D = dim K. p = 2: Sq^k for k >= 1, n >= 0, m = n + k, ordered by
  (k, n), `zero_by_degree` when k > n (instability). Odd p: beta for
  0 <= n <= D - 1 (m = n + 1, always computed), then P^k for k >= 1 with
  m = n + 2k(p-1) <= D, ordered by (k, n), `zero_by_degree` when 2k > n. Every
  other slot is `computed`, also when its source or target group is 0. `reason`
  is present exactly on the slots that are not `computed`. `status` is
  "computed" when every slot is `computed` or `zero_by_degree`, else
  "partially computed"; this builder never leaves a slot `not computed`: an
  operation that fails throws, and the pair gets no record.
* `operations`: one entry per source class in every computed slot, zero images
  included, in slot order and then by class index; `coefficients` are the
  residue strings of the image in the stored basis of H^m (`[]` when H^m = 0).
  Sq is `sq_matrix`, beta `bockstein_matrix`, P^k `power_matrix` with
  `KOSZUL_DEFAULT`; none of them is called on a `zero_by_degree` slot (where
  `power_matrix` and `steenrod_chain` throw).
* `zero_by_degree`: the rules that apply, in this order: `instability` when
  some slot is zero by it; `dimension` always (some operation, e.g. Sq^(D+1)
  on H^0, always has its image degree above D); at odd p `reduced_powers_vanish`
  when no P slot is computed, which happens exactly when D < 2p.
* p = 2 only: `manifold` = {closed, criterion, failed (only when not closed)}
  from `closed_manifold(K)` (which throws, so that the pair gets no record,
  when the links it builds would pass `_W_MAX_LINK_WORK` before K is decided);
  when closed, `wu` and
  `stiefel_whitney` hold v_0..v_D and w_0..w_D from `wu_classes` and
  `stiefel_whitney` with `sqm = (k, m) -> sq_matrix(S, k, m)` and that same
  decision, as [{degree, coefficients}]. Otherwise, and at every odd p, both
  are the string "not_applicable".
* `homology_record` = {file, sha256}: the integral homology record
  `<stem>.homology.Z.json`, read from the directory of the ring record the gate
  read (`read_homology_record`), whose `complex` block (all six keys) and
  `space` must equal the ring record's, and the SHA-256 of its bytes. Without
  it, or with another complex's or space's, the pair fails (an ArgumentError):
  the checks read the integral homology from it.
* `method` (texts; at odd p, P's object lists every chain used by a computed
  slot whose source and target groups are both non-zero, with its term count
  and `chain_terms_sha256`, and its `independence` text; `method.checks` =
  {products, homology, definitions, statuses}; these texts are the Stage 4
  specification's as Amendment A words them, `products` chosen by
  `structure_constants_complete`), `checks` (name => "pass" / "fail" /
  "not_applicable" from `steenrod_checks` (checks.jl) on the record built here,
  its operations, `wu` and `stiefel_whitney` exactly as they are written: the
  eleven names of `STEENROD_CHECK_NAMES_2` at p = 2 (checks 1 to 9, 15 and
  16), the five of `STEENROD_CHECK_NAMES_ODD` at odd p; a check that fails is
  recorded as "fail", and the record is still built), `provenance` as given
  (checked to have exactly `STEENROD_PROVENANCE_KEYS`), and `cost` = {wall_ms}:
  the gate's seconds plus the time of reading the homology record, of the
  operations (the manifold decision and Wu/SW included) and of the checks,
  each net of JIT compilation (`timed_net`), the facet parse shared by the
  primes excluded.

A heavy stub (a catalogue space with no ring record) has exactly `schema`,
`space`, `coefficients`, `status` = "not computed", `not_computed_because`,
`ring_record` = null and `provenance`.
=#

"Schema identifier of the Steenrod records this package writes."
const STEENROD_RECORD_SCHEMA = "cohomology-tables/steenrod-record/1"

"""
    STEENROD_PROVENANCE_KEYS

The keys of a Steenrod record's `provenance` object, sorted: `date` (UTC,
`YYYY-MM-DD`), `fpkernel_version`, `generator`, `git_commit` (40 or 64 hex
digits, or `"unknown"`), `git_dirty` (Bool), `julia_version`, `source_files`
(sorted relative paths) and `source_sha256` (64 lowercase hex digits).
[`steenrod_record`](@ref) and [`heavy_stub_record`](@ref) refuse a provenance
with any other key set or a value of another shape; scripts/export_steenrod.jl
computes it.
"""
const STEENROD_PROVENANCE_KEYS = ("date", "fpkernel_version", "generator", "git_commit",
                                  "git_dirty", "julia_version", "source_files", "source_sha256")

"""
    steenrod_record_path(dir, stem, p) -> String

`<dir>/<stem>.F<p>.steenrod.json`, the Steenrod record of one space over F_p.
"""
steenrod_record_path(dir::AbstractString, stem::AbstractString, p::Integer) =
  joinpath(dir, "$(stem).F$(p).steenrod.json")

### -------------------------------------------------------------------------
### Fixed texts
### -------------------------------------------------------------------------

const _SQ_INSTABILITY = "Sq^k x = 0 for k > |x|"
const _P_INSTABILITY = "P^k x = 0 for 2k > |x|"

_dimension_statement(D::Int) =
  "an operation whose image degree exceeds the dimension D = $D is zero; such operations " *
  "are not listed in slots"

_reduced_powers_statement(D::Int) =
  "every P^k vanishes on this complex for degree reasons: a nonzero P^k needs 2k <= n and " *
  "n + 2k(p-1) <= D, hence D >= 2p; here D = $D"

_heavy_reason(space::AbstractString) =
  "no ring record: the catalogue marks $space heavy (its cohomology ring was measured not to " *
  "finish), so there is no stored basis to express operations in"

const _METHOD_SQ =
  "Sq^k x = x cup_(n-k) x for x in H^n(K; F_2), with the cup-i coproduct of Medina-Mardones " *
  "(arXiv:2105.08025, Def. 7): for U = {u_1 < ... < u_(N-i)} in {0..N}, U^0 = {u_j : u_j = j " *
  "mod 2} (j counted from 1) and U^1 = U \\ U^0, (a cup_i b)(s) = sum over U of " *
  "a(d_(U^0) s) b(d_(U^1) s), where d_V deletes the vertices at the positions V. It is " *
  "evaluated pairwise over the support of the stored representative: an ordered pair (t, t') " *
  "of support faces contributes to the (n+k)-face s = t u t' when the positions of s \\ t " *
  "and s \\ t' are (U^0, U^1). The image is checked to be a cocycle, and its coordinates are " *
  "taken in the stored basis of H^(n+k)."

const _METHOD_BETA =
  "beta: H^n(K; F_p) -> H^(n+1)(K; F_p), the Bockstein of 0 -> Z/p -> Z/p^2 -> Z/p -> 0, by " *
  "the integral lift: the residues 0..p-1 of the stored representative are lifted to an " *
  "integer cochain A, the integral coboundary (delta A)(s) = sum_i (-1)^i A(d_i s) is taken, " *
  "p is checked to divide every entry, and (delta A)/p is reduced mod p, with no further " *
  "sign. The image is checked to be a cocycle, and its coordinates are taken in the stored " *
  "basis of H^(n+1)."

const _METHOD_P_FORMULA =
  "(P^k x)(s) = eps * sum over the terms (c; F_1, ..., F_p) of the chain of " *
  "c * x(s|F_1) * ... * x(s|F_p), on every N-face s = [v_0 < ... < v_N] of K, " *
  "N = n + 2k(p-1), s|F = (v_i for i in F). The chain is the homogeneous part of the " *
  "Kaufmann-Medina-Mardones May-Steenrod representative of P^k on degree-n cochains " *
  "(surjection degree (n - 2k)(p-1), no Bockstein) acting on the standard N-simplex through " *
  "the surjection operad with McClure-Smith signs, including ComCH's normalising " *
  "coefficient (-1)^(floor(q/2) + s) * (((p-1)/2)!)^[q odd], q = -n, s = -k. The image is " *
  "checked to be a cocycle, and its coordinates are taken in the stored basis of H^N."

const _METHOD_P_REFERENCES = [
  "R. M. Kaufmann and A. M. Medina-Mardones, Cochain level May-Steenrod operations, " *
  "Forum Math. 33 (2021) 1507-1526",
  "A. M. Medina-Mardones, arXiv:2105.08025",
]

const _METHOD_P_KOSZUL =
  "(-1)^(n p (p-1)/2) (FpKernel.KOSZUL_DEFAULT = true), decided by the suspension tests " *
  "(FpKernel/test/test_powers.jl): with it, [P^1 sz] = s[P^1 z] on the suspensions of CP^3 " *
  "(sz of degree 3) and HP^2 (sz of degree 5) at p = 3, even exactly on cochains, and P^0 = " *
  "id; with no sign both fail for every class (P^1(sz) = -s(P^1 z) on cochains). The double " *
  "suspension of CP^3 (degree 4) pins the n = 4 chain that HP^2 uses. The sign is 1 on " *
  "even-degree classes, the only ones the catalogue applies P^k to."

const _METHOD_P_CONSTRUCTION =
  "built natively by FpKernel (src/maysteenrod.jl); equal term for term to ComCH's reference " *
  "tables in data/steenrod_chains/ (ComCH commit e38bb8a63e75eb6f41381d8a49d614148d117cdb), " *
  "which nothing reads at run time"

# method.P.independence: the text of the Stage 4 specification (Amendment A), verbatim.
const _METHOD_P_INDEPENDENCE =
  "At odd p there is no second evaluation route: the chains are FpKernel's own construction, " *
  "and ComCH's tables only cross-check it in the tests. So the correctness of P^k rests on the " *
  "tests in FpKernel/test/test_powers.jl (P^1 y = y^3 on CP^3; P^1 an isomorphism H^4 -> H^8 on " *
  "HP^2; the suspensions of CP^3 and HP^2 and the double suspension of CP^3, which fixed the " *
  "sign) and, where one applies, on the mathematical checks (the checks field)."

const _METHOD_WU =
  "The Wu classes v_k in H^k(K; F_2), k = 0..n, n = dim K, defined by " *
  "<v_k cup y, [K]> = <Sq^k y, [K]> for every y in H^(n-k), where <z, [K]> is the " *
  "coordinate of z in H^n = F_2; solved through the cup pairing H^k x H^(n-k) -> H^n, which " *
  "is checked to be non-degenerate, with Sq^k as in Sq, and each solution re-checked by cup " *
  "products. Computed only when the manifold criterion holds (manifold.closed); coordinates " *
  "in the stored basis."

const _METHOD_SW =
  "w = Sq(v), Wu's formula: w_m = sum over i + j = m, j <= i, of Sq^j v_i, with Sq^0 = id. " *
  "Computed only when the manifold criterion holds (manifold.closed); coordinates in the " *
  "stored basis."

# method.checks: the texts of the Stage 4 specification, verbatim (statuses as
# Amendment A words it).
const _METHOD_CHECKS_PRODUCTS_STORED =
  "cup products are read from the ring record's structure_constants (complete; a pair it omits " *
  "has product 0); the gate's check 4 has verified every pair against FpKernel's own " *
  "Alexander-Whitney products"

const _METHOD_CHECKS_PRODUCTS_COMPUTED =
  "the ring record stores no structure constants (structure_constants_complete is false), so the " *
  "cup products the checks need are computed by FpKernel: the Alexander-Whitney product of the " *
  "stored representatives, in stored-basis coordinates"

const _METHOD_CHECKS_HOMOLOGY =
  "invariant factors and orientability are read from the homology record (homology_record)"

const _METHOD_CHECKS_DEFINITIONS = "docs/STEENROD.md, section Checks"

const _METHOD_CHECKS_STATUSES =
  "pass: at least one substantive instance was compared and none failed; fail: some instance " *
  "failed; not_applicable: no instance failed and none was substantive (none could be made to " *
  "fail by the record's own operations, wu or stiefel_whitney), or the check's precondition " *
  "does not hold"

_method_checks(complete::Bool) =
  Dict{String,Any}("products" => complete ? _METHOD_CHECKS_PRODUCTS_STORED : _METHOD_CHECKS_PRODUCTS_COMPUTED,
                   "homology" => _METHOD_CHECKS_HOMOLOGY, "definitions" => _METHOD_CHECKS_DEFINITIONS,
                   "statuses" => _METHOD_CHECKS_STATUSES)

### -------------------------------------------------------------------------
### The slot ledger
### -------------------------------------------------------------------------

# One slot: the operation, its index (nothing for beta), the source degree n,
# the image degree m, and whether it is zero by instability.
const _Slot = @NamedTuple{op::String, k::Union{Int,Nothing}, n::Int, m::Int, zero::Bool}

# Every (op, k, n) with image degree at most D, in the record's order.
function _steenrod_slots(D::Int, p::Int)
  slots = _Slot[]
  if p == 2
    for k in 1:D, n in 0:(D - k)
      push!(slots, (op = "Sq", k = k, n = n, m = n + k, zero = k > n))
    end
  else
    for n in 0:(D - 1)
      push!(slots, (op = "beta", k = nothing, n = n, m = n + 1, zero = false))
    end
    k = 1
    while 2k * (p - 1) <= D
      for n in 0:(D - 2k * (p - 1))
        push!(slots, (op = "P", k = k, n = n, m = n + 2k * (p - 1), zero = 2k > n))
      end
      k += 1
    end
  end
  return slots
end

_instability(p::Int) = p == 2 ? _SQ_INSTABILITY : _P_INSTABILITY

function _slot_entry(s::_Slot, p::Int)
  e = Dict{String,Any}("op" => s.op, "k" => s.k, "degree" => s.n, "image_degree" => s.m,
                       "status" => s.zero ? "zero_by_degree" : "computed")
  s.zero && (e["reason"] = "instability: " * _instability(p))
  return e
end

# The matrix of a computed slot in the stored bases, checked for shape and
# residues. Never called on a zero_by_degree slot.
function _slot_matrix(S::StoredCohomology, s::_Slot)
  s.zero && error("internal error: $(s.op) on degree $(s.n) is zero by instability and is never computed")
  M = s.op == "Sq" ? sq_matrix(S, s.k, s.n) :
      s.op == "beta" ? bockstein_matrix(S, s.n) :
      s.op == "P" ? power_matrix(S, s.k, s.n; koszul = KOSZUL_DEFAULT) :
      error("internal error: unknown operation $(s.op)")
  size(M) == (n_classes(S, s.m), n_classes(S, s.n)) ||
    error("internal error: the $(s.op) matrix on degree $(s.n) is $(size(M, 1))×$(size(M, 2)); " *
          "H^$(s.m) × H^$(s.n) needs $(n_classes(S, s.m))×$(n_classes(S, s.n))")
  all(x -> 0 <= x < S.p, M) ||
    error("internal error: the $(s.op) matrix on degree $(s.n) has an entry outside 0:$(S.p - 1)")
  return M
end

### -------------------------------------------------------------------------
### The computed part of a record
### -------------------------------------------------------------------------

# A list of classes v_0..v_D as [{degree, coefficients}], checked.
function _class_list(S::StoredCohomology, v::AbstractVector, what::AbstractString)
  D = dimension(S.K)
  length(v) == D + 1 || error("internal error: $what has $(length(v)) classes for degrees 0..$D")
  return map(0:D) do d
    x = v[d + 1]
    length(x) == n_classes(S, d) && all(t -> 0 <= t <= 1, x) ||
      error("internal error: $what in degree $d is $x, not $(n_classes(S, d)) residues mod 2")
    Dict{String,Any}("degree" => d, "coefficients" => [string(t) for t in x])
  end
end

# Everything a record computes: slots, operations, rules, Wu/SW and method.
function _steenrod_body(S::StoredCohomology, rec::RingRecord, p::Int)
  D = dimension(S.K)
  slots = _steenrod_slots(D, p)
  operations = Dict{String,Any}[]
  chains = Dict{String,Any}[]
  for s in slots
    s.zero && continue
    M = _slot_matrix(S, s)
    for i in 1:n_classes(S, s.n)
      label = rec.labels[s.n + 1][i]
      label == S.labels[s.n + 1][i] ||
        error("internal error: class $i of degree $(s.n) is labelled $(repr(S.labels[s.n + 1][i])), " *
              "the ring record says $(repr(label))")
      push!(operations, Dict{String,Any}(
        "op" => s.op, "k" => s.k,
        "a" => Dict{String,Any}("degree" => s.n, "index" => i, "label" => label),
        "image_degree" => s.m, "coefficients" => [string(x) for x in M[:, i]]))
    end
    if s.op == "P" && n_classes(S, s.n) > 0 && n_classes(S, s.m) > 0
      c = steenrod_chain(p, s.k, s.n)
      c.N == s.m || error("internal error: the chain of P^$(s.k) on degree $(s.n) lives on the $(c.N)-simplex")
      push!(chains, Dict{String,Any}("k" => s.k, "n" => s.n, "N" => c.N, "terms" => length(c.terms),
                                     "terms_sha256" => chain_terms_sha256(c)))
    end
  end

  rules = Dict{String,Any}[]
  any(s -> s.zero, slots) &&
    push!(rules, Dict{String,Any}("rule" => "instability", "statement" => _instability(p)))
  push!(rules, Dict{String,Any}("rule" => "dimension", "statement" => _dimension_statement(D)))
  if p != 2
    no_power = !any(s -> s.op == "P" && !s.zero, slots)
    no_power == (D < 2p) ||
      error("internal error: a computed P slot exists exactly when D >= 2p (D = $D, p = $p)")
    no_power && push!(rules, Dict{String,Any}("rule" => "reduced_powers_vanish",
                                              "statement" => _reduced_powers_statement(D)))
  end

  manifold, wu, sw = nothing, "not_applicable", "not_applicable"
  if p == 2
    dec = closed_manifold(S.K)
    dec.dimension == D || error("internal error: the manifold decision has dimension $(dec.dimension), K has $D")
    manifold = Dict{String,Any}("closed" => dec.closed, "criterion" => dec.criterion)
    if dec.closed
      sqm = (k, m) -> sq_matrix(S, k, m)
      v = wu_classes(S, sqm; decision = dec)                # the decision just stored, not made again
      w = stiefel_whitney(S, sqm, v; decision = dec)
      wu, sw = _class_list(S, v, "the Wu class"), _class_list(S, w, "the Stiefel-Whitney class")
    else
      isempty(dec.failed) && error("internal error: a complex decided not closed names no failed condition")
      manifold["failed"] = dec.failed
    end
  end

  method = if p == 2
    Dict{String,Any}("Sq" => _METHOD_SQ, "wu" => _METHOD_WU, "stiefel_whitney" => _METHOD_SW)
  else
    KOSZUL_DEFAULT || error("internal error: method.P.koszul_sign describes KOSZUL_DEFAULT = true")
    Dict{String,Any}("beta" => _METHOD_BETA,
                     "P" => Dict{String,Any}("formula" => _METHOD_P_FORMULA,
                                             "references" => copy(_METHOD_P_REFERENCES),
                                             "koszul_sign" => _METHOD_P_KOSZUL,
                                             "chains" => chains,
                                             "construction" => _METHOD_P_CONSTRUCTION,
                                             "independence" => _METHOD_P_INDEPENDENCE))
  end
  method["checks"] = _method_checks(rec.structure_constants_complete)
  entries = [_slot_entry(s, p) for s in slots]
  status = all(e -> e["status"] in ("computed", "zero_by_degree"), entries) ? "computed" : "partially computed"
  return (slots = entries, operations = operations, rules = rules,
          manifold = manifold, wu = wu, sw = sw, method = method, status = status)
end

### -------------------------------------------------------------------------
### Records
### -------------------------------------------------------------------------

# JSON3 -> plain Dict/Vector (to copy a verified block verbatim)
_plain_json(x::JSON3.Object) = Dict{String,Any}(String(k) => _plain_json(v) for (k, v) in x)
_plain_json(x::JSON3.Array) = Any[_plain_json(v) for v in x]
_plain_json(x) = x

# The ring record's `complex` block, copied verbatim: exactly COMPLEX_KEYS, every
# value equal to the one the gate verified.
function _complex_block(rec::RingRecord)
  cx = _plain_json(rec.raw[:complex])
  sort!(collect(keys(cx))) == collect(COMPLEX_KEYS) ||
    throw(ArgumentError("the ring record's complex has the keys $(sort!(collect(keys(cx)))), " *
                        "not exactly $(collect(COMPLEX_KEYS))"))
  (cx["canonicalization"] == rec.canonicalization && cx["dimension"] == rec.dimension &&
   cx["f_vector"] == rec.f_vector && cx["facets_sha256"] == rec.facets_sha256 &&
   cx["n_facets"] == rec.n_facets && cx["n_vertices"] == rec.n_vertices) ||
    error("internal error: the ring record's complex block differs from its parsed fields")
  return cx
end

"""
    FpKernel._homology_binding(rec, stem) -> (HomologyRecord, Dict)

The integral homology record of the ring record `rec`'s complex: `<stem>.homology.Z.json`
in the directory `rec` was read from (the records directory the gate used),
read with [`read_homology_record`](@ref), and the record's `homology_record`
field `{file, sha256}`, the SHA-256 of the bytes read (hashed before and after
the parse, which must agree). Fails closed with an `ArgumentError` when the file
is missing or unreadable, repeats a key, is not over Z, or describes another
complex or space: its `complex` block (all six keys) and its `space` must equal
the ring record's, since the checks read the invariant factors and the top
group from it.
"""
function _homology_binding(rec::RingRecord, stem::AbstractString)
  dir = dirname(rec.path)
  path = homology_record_path(dir, stem, "Z")
  file = basename(path)
  what = "the homology record $file (in $(isempty(dir) ? "." : dir))"
  isfile(path) ||
    throw(ArgumentError("$what is missing: the checks read the integral homology from it, so no " *
                        "Steenrod record is built without it"))
  sha = file_sha256(path)
  H = try
    read_homology_record(path)
  catch err
    err isa InterruptException && rethrow()
    throw(ArgumentError("$what does not read: " * _message(err)))
  end
  _refuse_repeated_keys(H.raw, file)
  file_sha256(path) == sha || throw(ArgumentError("$what changed while it was read"))
  H.coefficients == "Z" ||
    throw(ArgumentError("$what has coefficients $(repr(H.coefficients)), not \"Z\""))
  H.space == rec.space ||
    throw(ArgumentError("$what is for the space $(repr(H.space)); the ring record $(basename(rec.path)) " *
                        "is for $(repr(rec.space))"))
  hx, rx = _plain_json(H.raw[:complex]), _complex_block(rec)
  if hx != rx
    diff = [k for k in sort!(collect(union(keys(hx), keys(rx)))) if !isequal(get(hx, k, missing), get(rx, k, missing))]
    throw(ArgumentError("$what describes another complex: its complex block differs from the ring " *
                        "record's in " * join(("$k ($(repr(get(hx, k, nothing))), the ring record " *
                                               "$(repr(get(rx, k, nothing))))" for k in diff), ", ")))
  end
  return H, Dict{String,Any}("file" => file, "sha256" => sha)
end

# The provenance as a Dict{String,Any}, after checking its key set and shapes.
function _provenance(prov::AbstractDict)
  d = Dict{String,Any}(String(k) => v for (k, v) in prov)
  ks = sort!(collect(keys(d)))
  ks == collect(STEENROD_PROVENANCE_KEYS) ||
    throw(ArgumentError("provenance has the keys [$(join(ks, ", "))]; a Steenrod record's " *
                        "provenance has exactly [$(join(STEENROD_PROVENANCE_KEYS, ", "))]"))
  bad(k, why) = throw(ArgumentError("provenance.$k = $(repr(d[k])): $why"))
  for k in ("generator", "fpkernel_version", "julia_version")
    d[k] isa AbstractString && !isempty(d[k]) || bad(k, "not a non-empty string")
    d[k] = String(d[k])
  end
  d["git_commit"] isa AbstractString &&
    (d["git_commit"] == "unknown" || occursin(r"^([0-9a-f]{40}|[0-9a-f]{64})$", d["git_commit"])) ||
    bad("git_commit", "neither 40 or 64 lowercase hex digits nor \"unknown\"")
  d["git_commit"] = String(d["git_commit"])
  d["git_dirty"] isa Bool || bad("git_dirty", "not a boolean")
  d["source_sha256"] isa AbstractString && occursin(r"^[0-9a-f]{64}$", d["source_sha256"]) ||
    bad("source_sha256", "not 64 lowercase hex digits")
  d["source_sha256"] = String(d["source_sha256"])
  fs = d["source_files"]
  fs isa AbstractVector && !isempty(fs) && all(f -> f isa AbstractString && !isempty(f), fs) &&
    issorted(fs) && allunique(fs) || bad("source_files", "not a sorted list of distinct relative paths")
  d["source_files"] = String[f for f in fs]
  d["date"] isa AbstractString && occursin(r"^[0-9]{4}-[0-9]{2}-[0-9]{2}$", d["date"]) ||
    bad("date", "not a YYYY-MM-DD date")
  d["date"] = String(d["date"])
  return d
end

"""
    steenrod_record(g::GateResult, p; provenance, details = nothing) -> Dict{String,Any}

The Steenrod record of the (space, p) that `g` gated, ready for
[`json_string`](@ref): Sq^k (p = 2), or beta and P^k (odd p), of every stored
class in every slot of the ledger, in the stored basis of the ring record the
gate read; at p = 2 also the manifold decision and, on a closed manifold, the
Wu and Stiefel–Whitney classes; the binding to the integral homology record and
the record checks ([`steenrod_checks`](@ref), evaluated on the record built
here). See the header of steenrod_record.jl for every field, and
[`STEENROD_PROVENANCE_KEYS`](@ref) for `provenance` (computed by
scripts/export_steenrod.jl).

`g` must have passed (`passed(g)`, with its `record` and `cohomology`), `p` must
be `g.p`, `g.stem` must be set, the ring record must be `<stem>.F<p>.json` and
still have the bytes the gate read (it is re-hashed), and the directory it was
read from must hold `<stem>.homology.Z.json` with the ring record's `complex`
block and `space`: an `ArgumentError` otherwise. An operation that fails
propagates its exception (an `ArgumentError`, or an `ErrorException` for a
broken invariant); there is no partial record. A check that fails does not
throw: the record says `"fail"` for it. When `details` is a vector, the
[`RecordCheck`](@ref)s of the checks are appended to it (the driver prints those
of a failed check). `cost.wall_ms` is `g.seconds` plus the time of reading the
homology record, of the operations and of the checks, each net of JIT
compilation ([`FpKernel.timed_net`](@ref)).
"""
function steenrod_record(g::GateResult, p::Integer; provenance::AbstractDict,
                         details::Union{Nothing,AbstractVector} = nothing)
  prov = _provenance(provenance)
  passed(g) && !isnothing(g.record) && !isnothing(g.cohomology) ||
    throw(ArgumentError("the gate did not pass for $(g.stem) p=$(g.p): no Steenrod record is built " *
                        "from a basis the gate has not verified ($(gate_message(g)))"))
  p == g.p || throw(ArgumentError("p = $p, but the gate result is for p = $(g.p)"))
  p = Int(p)
  S, rec = g.cohomology, g.record
  S.p == p && rec.coefficients == "F_$p" ||
    throw(ArgumentError("the gate result's cohomology is over F_$(S.p) and its record over " *
                        "$(rec.coefficients), not F_$p"))
  isempty(g.stem) && throw(ArgumentError("the gate result carries no stem (pass `stem` to gate)"))
  file = basename(rec.path)
  file == "$(g.stem).F$(p).json" ||
    throw(ArgumentError("the ring record is $file, not $(g.stem).F$(p).json"))
  sha = file_sha256(rec.path)
  sha == rec.sha256 ||
    throw(ArgumentError("the ring record $(rec.path) has changed since the gate read it: its SHA-256 " *
                        "is now $sha, the gate read $(rec.sha256)"))
  # the homology record first: without it no record is built, so nothing is computed for nothing
  (H, homology), hseconds = timed_net(() -> _homology_binding(rec, g.stem))
  body, seconds = timed_net(() -> _steenrod_body(S, rec, p))
  record = Dict{String,Any}(
    "schema" => STEENROD_RECORD_SCHEMA,
    "space" => rec.space,
    "topological_type" => rec.topological_type,
    "coefficients" => rec.coefficients,
    "ring_record" => Dict{String,Any}("file" => file, "sha256" => rec.sha256),
    "homology_record" => homology,
    "complex" => _complex_block(rec),
    "vertex_order_convention" => rec.vertex_order_convention,
    "status" => body.status,
    "slots" => body.slots,
    "operations" => body.operations,
    "zero_by_degree" => body.rules,
    "wu" => body.wu,
    "stiefel_whitney" => body.sw,
    "method" => body.method,
    "provenance" => prov)
  p == 2 && (record["manifold"] = body.manifold)
  # the checks read the record as it is written (everything above), not a recomputation
  results, cseconds = timed_net(() -> steenrod_check_details(record, S, rec, H))
  record["checks"] = Dict{String,Any}(c.name => c.status for c in results)
  isnothing(details) || append!(details, results)
  record["cost"] = Dict{String,Any}("wall_ms" => round(Int, 1000 * (g.seconds + hseconds + seconds + cseconds)))
  return record
end

"""
    heavy_stub_record(space, p; provenance) -> Dict{String,Any}

The record of a catalogue space that has no ring record because the catalogue
marks it heavy: exactly `schema`, `space`, `coefficients` (`"F_<p>"`), `status`
= `"not computed"`, `not_computed_because`, `ring_record` = `nothing` (null) and
`provenance` (checked as for [`steenrod_record`](@ref)). Throws an
`ArgumentError` for an empty space name or a `p` that is not prime (or exceeds
[`MAX_PRIME`](@ref)).
"""
function heavy_stub_record(space::AbstractString, p::Integer; provenance::AbstractDict)
  prov = _provenance(provenance)
  isempty(space) && throw(ArgumentError("a heavy stub needs the space's name"))
  _check_prime(p)
  return Dict{String,Any}(
    "schema" => STEENROD_RECORD_SCHEMA,
    "space" => String(space),
    "coefficients" => "F_$(Int(p))",
    "status" => "not computed",
    "not_computed_because" => _heavy_reason(space),
    "ring_record" => nothing,
    "provenance" => prov)
end
