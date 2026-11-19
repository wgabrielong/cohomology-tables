#=
FpKernel: simplicial cochains over F_p, independent of OSCAR and of the main
package, so that it can check the ring records rather than repeat them.

Load it with `julia --project=FpKernel`. The module docstring below is the API
reference that the Steenrod stages build on.
=#

"""
    FpKernel

Simplicial cochain algebra over `F_p` (and over `Z` for the Bockstein's integral
lift), built to check the ring records under `records/` and then to compute
Steenrod operations in the bases they name. It depends only on `SHA`, `JSON3`
and `Test`: no OSCAR, no `CohomologyTables`.

# Conventions

* Vertices are the canonical 0-based labels; a face is a sorted vertex vector.
  `d_i σ` deletes the vertex at 0-based position `i`.
* Coboundary: `(δα)(σ) = Σ_i (−1)^i α(d_i σ)`.
* Cup: `(α ∪ β)(v_0..v_{a+b}) = α(v_0..v_a)·β(v_a..v_{a+b})`, no sign.
* A modulus `p` is a prime, at most `MAX_PRIME` = 2^31 − 1 (so that a product
  of two residues fits in an `Int`), or `0` meaning the integers.
* Coordinates are always in the **stored basis** of a ring record, classes
  numbered from 1 within each degree, as `structure_constants` numbers them.
* Faces are numbered 1..f_d within each degree in [`DEFAULT_ORDER`](@ref)
  (reverse lexicographic). The numbering is internal and never changes a result.

# Complexes (complex.jl)

* `SimplicialComplex`; `parse_facets(text)`, `parse_complex(text; order)`,
  `read_complex(path; order)`, `complex_from_facets(facets; order)`,
  `canonical_text(K)`. Building refuses, before expanding anything, a facet of
  more than `MAX_FACET_VERTICES` (16) vertices or more than
  `MAX_FACE_ENUMERATION` (2^22) facet subsets in all
* `dimension(K)`, `f_vector(K)`, `n_faces(K, d)`, `faces(K, d)`, `face(K, d, i)`,
  `face_index(K, d, f)` (0 if absent; **throws** if `length(f) != d + 1`)
* `coboundary(K, d, α, p)`, `coboundary_column(K, d, j, p)`, `is_cocycle(K, d, α, p)`
* Fields for walking the incidence directly: `K.facet_idx[d+1][i+1, j]` is the
  number of `d_i` of the j-th d-face; cofaces in `K.coface_ptr/idx/pos` (see
  the `SimplicialComplex` docstring)

# Sparse vectors and echelon bases (linalg.jl)

* `SparseVec(idx, val)` (trusted), `sparse_mod(idx, val, p)` (normalising),
  `sparse_from_dense(x, p)`, `dense(v, n)`, `check_sparse(v, p; n)`. The
  reduction entry points (`reduce_vec`, `in_span`, `add_reduced!`,
  `StoredBasis`, `coords`) canonicalise a non-canonical vector (unsorted,
  repeated indices, integer values) as `sparse_mod` would, and every reduction
  loop checks that the pivot drops at each step, so it throws rather than hangs
* `v[i]`, `iszero(v)`, `pivot(v)` (largest index), `FpKernel.nnz(v)`
* `modp(x, p)`, `inv_mod(a, p)`, `axpy(λ, x, y, p)` (= y + λx),
  `linear_combination(cs, vs, p)`, `reduce_mod(v, p)` (Z → F_p);
  unexported: `FpKernel.add`, `FpKernel.sub`, `FpKernel.scale`
* `Echelon(n, p)`, `reduce_vec(E, v)`, `in_span(E, v)`, `add_reduced!(E, v)`,
  `FpKernel.rank(E)`, `FpKernel.pivots(E)`

# Cohomology bases (basis.jl)

* `reduce_coboundaries(K, p; own_basis = false)` → `CoboundaryReduction` with
  `B[d+1]` (echelon basis of the coboundaries B^d), `ranks`, `betti`, and with
  `own_basis` the cocycle basis `essential`; `betti_numbers(K, p)`,
  `is_coboundary(R, d, z)`
* `StoredBasis(B, d, reps)`, `is_independent(SB)`, `coords(SB, z)`
* `stored_cohomology(R, reps, labels)` → `StoredCohomology` (`S.K`, `S.p`,
  `S.reps[d+1][i]`, `S.labels[d+1][i]`, `S.bases[d+1]`, `S.reduction`);
  `own_cohomology(K, p)` (own-basis mode, same type)
* `coords(S, d, z)` (stored-basis coordinates; throws unless `z` reduces to 0),
  `cochain(S, d, x)`, `n_classes(S, d)`, `betti(S, d)`, `is_basis(S)`, `is_prime(p)`
  (trial division, overflow-safe for every `Int`)
* `MAX_PRIME` (2^31 − 1): every function that validates a prime (the
  reductions, the gate, the Bockstein, the chains and `power*`, the manifold
  decision's prime, `heavy_stub_record`, `coefficient_prime`) refuses a larger
  `p` with an `ArgumentError` before testing it for primality

# Cup products (cup.jl)

* `cup(K, p, a, α, b, β)` on cochains; `cup(S, (a, i), (b, j))` and
  `cup(S, a, x, b, y)` on classes, in stored coordinates; `product_table(S)`

# Records (records.jl)

* `read_ring_record(path)` → `RingRecord` (`path` it was read from, `sha256`
  of the file, `space`, `topological_type`, `coefficients`, `dimension`,
  `n_vertices`, `n_facets`, `f_vector`, `facets_sha256`, `canonicalization`,
  `vertex_order_convention`, `labels`, `invariant_factors`, `representatives`,
  `structure_constants::Vector{StructureConstant}`,
  `structure_constants_complete`, `raw` JSON)
* `read_homology_record(path)` → `HomologyRecord` (`path` it was read from,
  `space`, `coefficients`, `dimension`, `facets_sha256`, `groups`,
  `invariant_factors`, `torsion`, `ranks`, `raw` JSON)
* `representative_cochains(rec, K, p)`, `coefficient_prime(rec)`,
  `parse_residue(s, p)`, `ring_record_path(dir, stem, p)`,
  `homology_record_path(dir, stem, coeff)`
* `record_prefix(name; kind)`, `record_stem(name)`, `sha256_hex(x)`,
  `file_sha256(path)`
* The ring records' JSON writer, copied verbatim: `json_string(dict)` and
  `FpKernel._write_atomic(path, text)` (also `FpKernel._json`,
  `FpKernel._json_string`)

# The gate (gate.jl)

* `prepare_complex(path)` / `prepare_text(text)` → `PreparedComplex` (hashed
  once per facet file, a file as a stream without holding it in memory; the
  gate loads and parses it, once, only after the record's and the index's
  `facets_sha256` both match, and only if the bytes loaded are still the bytes
  hashed; `parsed_complex(P)`)
* `gate(P, record_path, p; stem, space, expected_sha)` → `GateResult`
  (`checks::Vector{CheckResult}` with `status` `:pass`/`:fail`/`:vacuous`/
  `:skipped` and `reason`; `betti`; `seconds`, net of JIT compilation and of
  the shared parse; `record`; `cohomology`, the `StoredCohomology` of the
  record's basis when the pair passed); `passed(r)`, `verdict(r)` (the result
  without the heavy `record`/`cohomology`)
* `GATE_PRIMES`, `CHECK_NAMES`, `GATE_REPORT_HEADER`, `gate_report_row(r)`,
  `gate_message(r)`, `stored_products(S, rec)`
* `VERTEX_ORDER_CONVENTION` and `CANONICALIZATION` (the texts check 1 requires
  verbatim in `vertex_order_convention` and `complex.canonicalization`),
  `FpKernel.COMPLEX_KEYS` (the exact key set check 1 requires of `complex`, so
  that Stage 3 can copy `complex` verbatim: every value in it is verified),
  `MAX_BASIS` (the writer's cap, from which check 4 derives
  `structure_constants_complete`; check 4 is vacuous only on a record that is
  over it), `FpKernel.timed_net(f)` (value and wall seconds net of JIT
  compilation; use it for Stage 3's `cost`)

# Sharing and mutation (read this before Stage 3)

* Nothing is copied on the way out. A `CoboundaryReduction`'s echelon bases
  `R.B[d+1]` are the very objects held by every `StoredBasis` (`SB.B`) and
  `StoredCohomology` (`S.bases[d+1].B`, `S.reduction`) built from it, and `S.reps`,
  `S.labels`, `SB.cols`, `SB.coef`, `SB.owner`, a `GateResult`'s `cohomology`,
  and a complex's `faces(K, d)`, `face(K, d, i)` and `K.facets` are held by
  reference too. Never mutate any of them: `add_reduced!` on `R.B[d+1]` or on
  `SB.B` (to build a quotient, say) would silently change the span that every
  later `coords` reduces against. A caller that needs to extend a basis works on
  a `deepcopy`.
* `face_index(K, d, f)` throws an `ArgumentError` on a face of the wrong length
  (`length(f) != d + 1`); it returns 0 only for a face of the right length that
  is not in `K`. A Steenrod chain factor with |F_j| ≠ n + 1 contributes 0 by the
  formula, so Stage 3 must check the length first and never look such a factor up.
* `SparseVec(idx, val)` trusts its input. Accumulate (face, value) pairs in any
  order and canonicalise with `sparse_mod` before using `pivot`, `v[i]`,
  `iszero`, `==` or `axpy` on the result (the reductions canonicalise for you).

# Steenrod squares (sq.jl)

* `sq_cochain(K, n, k, α)`: the F_2 cochain `Sq^k α = α ∪_{n−k} α`, by the cup-i
  coproduct of Medina-Mardones (arXiv:2105.08025, Def. 7), evaluated pairwise
  over the support of `α`; `k == 0` is the identity, `k > n` or `n + k > dim` give 0
* `sq(S, k, (n, i))`, `sq_matrix(S, k, n)`: Sq^k of stored classes in stored
  coordinates (`S` over F_2), the matrix of size
  `(n_classes(S, n + k), n_classes(S, n))`; nothing is built when a group is 0

Every operation in stored coordinates (Sq, β, P^k) fails closed on a
`StoredCohomology` built by hand: the stored classes of its source and target
degrees must be bases (checked before the zero-group fast path), and the target
representatives cocycles (checked after it), else an `ArgumentError`.

# The Bockstein (bockstein.jl)

* `bockstein_cochain(K, n, α, p)` (the residue lift of `α`) and
  `bockstein_of_lift(K, n, A, p)` (an explicit integer lift): `(δA)/p mod p`,
  after checking that p divides every entry of the integral `δA`
* `bockstein(S, (n, i))`, `bockstein_matrix(S, n)`: β in stored coordinates, for
  every p (2 included); nothing is built when a group is 0
* `expected_bockstein_rank(H, n, p)`: the number of invariant factors of
  H_n(K; Z) with p-adic valuation 1, read from a `homology.Z` record: the rank of β

# May–Steenrod chains (maysteenrod.jl)

* `steenrod_chain(p, k, n)` → `SteenrodChain` (`p`, `k`, `n`, `N`, `terms`, each
  `(c, [F_1, ..., F_p])`): the chain of Sq^k (p = 2) or P^k (odd p) on degree-n
  cochains, on the standard N-simplex, built natively after
  Kaufmann–Medina-Mardones as ComCH builds it (ComCH's MIT notice is in the
  file); memoised, each call returns a copy. Throws an `ArgumentError` for
  p > `MAX_PRIME` (before primality is tested), for instability (k > n at
  p = 2, 2k > n at odd p, decided by comparison, so an absurd k never wraps into
  a stable one), for an N or surjection degree that does not fit in an `Int`,
  for N > `MAX_CHAIN_DIMENSION` (15), for p > `FpKernel._MAY_MAX_PRIME` (7, the
  largest prime with 2p ≤ 15: above it only `P^0` is left, and its construction
  escapes the next bounds), and beyond the work bounds
  `FpKernel._MAY_MAX_SURJECTIONS` (10^5 surjections in ψ) and
  `FpKernel._MAY_MAX_WORK` (10^9 (surjection, cut) pairs), which also refuse some
  stable requests with N far below 15 (`P^0` at p = 7 on degree 2); every
  request is built or refused within about a second
* `chain_terms_sha256(c)`: the `terms_sha256` of ComCH's reference tables in
  `data/steenrod_chains/`, which only the tests read

# Reduced powers (powers.jl)

* `power_cochain(K, n, k, α, p; koszul)`, `power(S, k, (n, i); koszul)`,
  `power_matrix(S, k, n; koszul)`: P^k (odd p), or Sq^k (p = 2), by evaluating
  `steenrod_chain(p, k, n)`: `(Op α)(σ) = ε Σ_t c_t ∏_j α(σ|F_j)`, with
  `koszul = KOSZUL_DEFAULT = true` (ε = (−1)^(n·p(p−1)/2), decided by the
  suspension tests). They throw for instability even when a group is 0: such a
  slot is recorded as zero by degree, never computed. When they build the chain
  they throw wherever `steenrod_chain` does, `FpKernel._MAY_MAX_PRIME` and the
  work bounds included

# Manifolds, Wu and Stiefel–Whitney classes (wu.jl, and complex.jl)

* `link_facets(K, face)` (complex.jl): the facets of the link of a face, in K's labels
* `closed_manifold(K)` → `ManifoldDecision` (`closed`, `dimension`, `failed`, a
  witness; `criterion` = `MANIFOLD_CRITERION`; `facets_sha256`, the SHA-256 of
  `canonical_text(K)`, naming the complex decided): whether K is a connected closed
  F_2-homology manifold, decided from the facets alone (pure, connected, every
  (n−1)-face in two facets, every link of a face of dimension ≤ n−2 an F_2-homology
  sphere). In dimension 0 the point is one, S^0 is not. The link checks cost about
  f_n·3^(n+1) facet subsets, charged link by link: once the links built would pass
  `FpKernel._W_MAX_LINK_WORK` (2^25, a few seconds; the catalogue needs at most
  9.1 million in all) it throws an `ArgumentError` instead; a complex failing at
  a face before that is decided
* `wu_classes(S, sqm; decision)`, `stiefel_whitney(S, sqm, v; decision)`: v_0..v_n
  and w = Sq(v) in stored coordinates, `sqm(k, m)` being the matrix of Sq^k on
  H^m (the records pass `(k, m) -> sq_matrix(S, k, m)`). They fail closed on
  their own: they check the algebra (H^n = F_2, the unit, and in `wu_classes`
  non-degenerate pairings) and that `S.K` is decided closed, by
  `closed_manifold(S.K)` unless the caller passes that `decision` (accepted only
  when its `facets_sha256` is S.K's)

# The record checks (checks.jl)

* `steenrod_check_details(record, S, rec, H)` → `Vector{RecordCheck}`: the
  checks of a Steenrod record (the `Dict` being built, or a parsed one), with
  `S` the gate's `StoredCohomology`, `rec` its `RingRecord` and `H` the
  integral `HomologyRecord`: eleven at p = 2 (`STEENROD_CHECK_NAMES_2`: checks
  1 to 9, then 15 `wu_definition` and 16 `sw_equals_sq_of_wu`), five at odd p
  (`STEENROD_CHECK_NAMES_ODD`; `steenrod_check_names(p)`). Pure. The
  operations are read from the record's `slots` and `operations` (a
  `zero_by_degree` slot, as every unstable slot must be, is the zero matrix; an
  instance needing a `not computed` slot, a stable one, is skipped), and at
  p = 2 `manifold.closed` and the Wu and Stiefel–Whitney classes from its
  `manifold`, `wu` and `stiefel_whitney`; products from `structure_constants`
  when complete, else `cup(S, (a, i), (b, j))`, memoised; invariant factors and
  the top group from `H`; `sq1_equals_bockstein` alone recomputes (β by
  `bockstein_matrix`). A `RecordCheck` has `name`, `status` (`"pass"`,
  `"fail"`, `"not_applicable"`), `n_instances`, `n_substantive`, `n_failed`,
  `n_skipped`, `first_failure` (one line, stored labels) and `note` (a
  precondition that does not hold);
  `record_check_summary(c)` is one line on it. The instances, liveness and
  status rules are in the header of checks.jl
* `steenrod_checks(record, S, rec, H)` → `Dict` name => status: the record's
  `checks` field
* Both throw an `ArgumentError` for inputs that do not belong together or a
  record whose slots and entries they cannot read (among them a slot whose
  status is not `zero_by_degree` exactly when it is unstable; at p = 2 also one
  whose `manifold.closed`, `wu` and `stiefel_whitney` do not fit together, or
  one said closed whose cohomology is not F_2 in the top degree or does not
  have Poincaré duality's dimensions); a check that fails is a status, never an
  exception

# Steenrod records (steenrod_record.jl)

* `steenrod_record(g::GateResult, p; provenance, details = nothing)` → `Dict`
  for `json_string`: the record of a (space, p) whose gate passed (the slot
  ledger, every operation of every computed slot, `zero_by_degree`, at p = 2
  `manifold`, `wu` and `stiefel_whitney`, `method` with `method.checks`,
  `homology_record` = {file, sha256} of `<stem>.homology.Z.json` beside the
  ring record (required, with the ring record's `complex` block and `space`),
  `checks` from `steenrod_checks` on the record itself, `provenance`, `cost`
  covering the gate, the operations and the checks); `details`, a vector,
  receives the `RecordCheck`s
* `heavy_stub_record(space, p; provenance)`: the `not computed` record of a
  heavy space, which has no ring record; `steenrod_record_path(dir, stem, p)`
  (`<stem>.F<p>.steenrod.json`); `STEENROD_RECORD_SCHEMA`,
  `STEENROD_PROVENANCE_KEYS` (scripts/export_steenrod.jl computes the
  provenance and writes the files)
"""
module FpKernel

using SHA
using JSON3

include("linalg.jl")
include("complex.jl")
include("basis.jl")
include("cup.jl")
include("records.jl")
include("gate.jl")
include("sq.jl")
include("bockstein.jl")
include("maysteenrod.jl")
include("powers.jl")
include("wu.jl")
include("checks.jl")
include("steenrod_record.jl")

"The FpKernel version, from its Project.toml."
kernel_version() = pkgversion(@__MODULE__)

# complexes
export SimplicialComplex, DEFAULT_ORDER, FACE_ORDERS, MAX_FACET_VERTICES,
       MAX_FACE_ENUMERATION, parse_facets, parse_complex,
       read_complex, complex_from_facets, canonical_text, dimension, f_vector,
       n_faces, faces, face, face_index, coboundary, coboundary_column, is_cocycle
# sparse linear algebra
export SparseVec, modp, inv_mod, pivot, sparse_mod, sparse_from_dense, dense,
       check_sparse, axpy, linear_combination, reduce_mod, Echelon, reduce_vec,
       in_span, add_reduced!
# cohomology bases and products
export is_prime, MAX_PRIME, CoboundaryReduction, reduce_coboundaries, betti_numbers,
       is_coboundary, StoredBasis, is_independent, coords, StoredCohomology,
       stored_cohomology, own_cohomology, n_classes, betti, is_basis, cochain,
       cup, product_table
# records
export RING_RECORD_SCHEMA, HOMOLOGY_RECORD_SCHEMA, sha256_hex, file_sha256,
       ClassRef, StructureConstant, RingRecord, read_ring_record, coefficient_prime,
       parse_residue, representative_cochains, HomologyRecord, read_homology_record,
       ring_record_path, homology_record_path, json_string, record_prefix,
       record_stem
# the gate
export GATE_PRIMES, CHECK_NAMES, VERTEX_ORDER_CONVENTION, CANONICALIZATION, MAX_BASIS, CheckResult,
       GateResult, passed, verdict, PreparedComplex, prepare_complex, prepare_text,
       parsed_complex, gate, stored_products, GATE_REPORT_HEADER, gate_message,
       gate_report_row, kernel_version
# Steenrod operations
export sq_cochain, sq, sq_matrix, bockstein_cochain, bockstein_of_lift, bockstein,
       bockstein_matrix, expected_bockstein_rank, SteenrodChain, steenrod_chain,
       chain_terms_sha256, MAX_CHAIN_DIMENSION, KOSZUL_DEFAULT, power_cochain, power,
       power_matrix
# manifolds, Wu and Stiefel–Whitney classes
export link_facets, ManifoldDecision, MANIFOLD_CRITERION, closed_manifold, wu_classes,
       stiefel_whitney
# the record checks
export STEENROD_CHECK_NAMES_2, STEENROD_CHECK_NAMES_ODD, steenrod_check_names, RecordCheck,
       steenrod_check_details, steenrod_checks, record_check_summary
# Steenrod records
export STEENROD_RECORD_SCHEMA, STEENROD_PROVENANCE_KEYS, steenrod_record, heavy_stub_record,
       steenrod_record_path

end # module
