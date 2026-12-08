# Steenrod operations

The release adds a third family of records to `records/`: the stable
cohomology operations of every catalogue space with ring records, as matrices
in the bases those ring records name. This document is the authoritative
description of these records. It is written for a mathematician who reads
them and for a maintainer who regenerates them.

The records are computed by `FpKernel/`, a separate Julia package that loads
neither OSCAR nor the main package. It depends only on `SHA`, `JSON3` and
`Test`. Before computing anything, it re-checks every stored basis it uses
(the gate, under [Reproducing](#reproducing)). So the records also check the
ring records independently, rather than read them a second time through the
same code.

## What is computed

For each of the 198 spaces with ring records, and each p in {2, 3, 5, 7, 11},
FpKernel computes the following, in the basis of the ring record
`<stem>.F<p>.json`:

* at p = 2, the Steenrod squares Sq^k : H^n(K; F_2) → H^(n+k)(K; F_2), for
  k ≥ 1;
* at odd p, the Bockstein β : H^n(K; F_p) → H^(n+1)(K; F_p) and the reduced
  powers P^k : H^n(K; F_p) → H^(n+2k(p−1))(K; F_p), for k ≥ 1;
* at p = 2, on the complexes decided to be closed manifolds, the Wu classes
  v_k and the Stiefel–Whitney classes w = Sq(v).

That gives 198 × 5 = 990 computed records. The six catalogue entries marked
`heavy` (`PG64`, `PG128`, `AG_5_3`, `Hom_n9_655_compl_K4`, `Hom_C6_compl_K5`
and `Hom_C5_K5`) have no ring records, so there is no stored basis to express
an operation in. Each of them gets a `not computed` stub for every p, 30 in
all. `records/` therefore holds 1020 Steenrod records.

**Files.** A record is `records/<stem>.F<p>.steenrod.json`. It sits beside
the ring record `<stem>.F<p>.json` that holds its basis, and beside the
integral homology record `<stem>.homology.Z.json` that its checks read.
`<stem>` is the ring record's stem (see
[Generated records](../README.md#generated-records)). Every ring record over a
finite field has its Steenrod record: 990 of each.

**Three states, never zero by default.** Every operation a record covers is
in one of three states:

* `computed`: its matrix is stored, zero images included;
* `zero_by_degree`: it vanishes for a stated reason, either instability or an
  image degree above the dimension;
* `not computed`: with a reason.

A record's `status` follows from the states of its operations:

* `computed` when every operation is computed or zero by degree;
* `partially computed` when some operation is not computed;
* `not computed` when there is nothing to compute in (the stubs).

In the release every record is complete. There are 990 `computed` records,
none `partially computed`, and 30 `not computed` stubs, and no operation is
`not computed`.

## The record

A computed record has these keys (the writer sorts them):

| key | content |
|---|---|
| `schema` | `"cohomology-tables/steenrod-record/1"` |
| `space`, `topological_type`, `coefficients` | copied from the ring record; `coefficients` is `"F_2"`, `"F_3"`, … |
| `ring_record` | `{"file": "<stem>.F<p>.json", "sha256": …}`, the SHA-256 of that file's bytes; this binds the basis |
| `homology_record` | `{"file": "<stem>.homology.Z.json", "sha256": …}`, likewise |
| `complex`, `vertex_order_convention` | copied verbatim from the ring record, after the gate has verified every value |
| `status` | `"computed"` (or `"partially computed"`, which the release does not contain) |
| `slots` | the ledger of operations |
| `operations` | the matrices, one entry per source class of every computed slot |
| `zero_by_degree` | the rules that make operations vanish on this record |
| `manifold` | at p = 2 only: whether K is a closed manifold, and how that was decided |
| `wu`, `stiefel_whitney` | at p = 2 on a closed manifold, the classes; otherwise the string `"not_applicable"` |
| `method` | the formulas, with references, and the sources the checks read |
| `checks` | check name → `"pass"`, `"fail"` or `"not_applicable"` |
| `provenance` | the code and the run that made the record |
| `cost` | `{"wall_ms": <integer>}` |

Files use the ring records' JSON layout: sorted keys, dictionaries indented
by two spaces, arrays inline, and a trailing newline. The writer renders a
float as a string, so a record contains no float: times are integer
milliseconds.

### slots

There is one entry per operation (op, k, n) whose image degree m is at most
D = dim K:

```
{"op": "Sq" | "beta" | "P", "k": k or null, "degree": n, "image_degree": m,
 "status": "computed" | "zero_by_degree" | "not computed", "reason": "..."}
```

* **p = 2.** op is `Sq`, for every k ≥ 1 and n ≥ 0 with m = n + k ≤ D. The
  status is `zero_by_degree` exactly when k > n (instability). Otherwise it
  is `computed`.
* **Odd p.** op is `beta` (with k `null`) for 0 ≤ n ≤ D − 1, where
  m = n + 1; these slots are always `computed`. op is `P` for every k ≥ 1 and
  n ≥ 0 with m = n + 2k(p − 1) ≤ D. Its status is `zero_by_degree` exactly
  when 2k > n. Otherwise it is `computed`.
* **Trivial slots.** A slot whose source or target group is 0 is
  `computed`.
* **`reason`** is present exactly when the status is not `computed`. For
  `zero_by_degree` it is `"instability: Sq^k x = 0 for k > |x|"` or
  `"instability: P^k x = 0 for 2k > |x|"`.
* **Order.** At p = 2, by (k, degree). At odd p, every `beta` slot first, by
  degree, then `P` by (k, degree).
* **β at p = 2.** There is no `beta` slot at p = 2, because β = Sq^1 there.
  The check `sq1_equals_bockstein` compares the two (see
  [Checks](#checks)).

The release has these slots:

* p = 2: 451 computed and 826 zero by degree;
* p = 3: 599 β and 6 P computed, 36 P zero by degree;
* p = 5: 599 β computed, 1 P zero by degree;
* p = 7 and p = 11: 599 β slots each, all computed.

### operations

There is one entry for every source basis class in every computed slot, zero
images included:

```
{"op": ..., "k": k or null, "a": {"degree": n, "index": i, "label": "<stored label>"},
 "image_degree": m, "coefficients": ["<residue>", ...]}
```

* **`coefficients`** are the coordinates of Op(x_i) in the stored basis of
  H^m. They are residue strings `"0"` … `"p−1"`, one per class of H^m, in the
  stored order. They are `[]` when H^m = 0.
* **`a`** names the source class. `index` counts from 1 within the degree, as
  in the ring record's `structure_constants`, and `label` is the ring
  record's basis label.
* A computed slot whose source group is 0 has no entries.
* **Order.** As the slots, then by `a.index`. This is the shape that
  `oracle/sq_oracle.py --compare` reads.

The release holds 1810 entries at p = 2, 1671 at p = 3, 1653 at p = 5, 1629 at
p = 7 and 1613 at p = 11.

Example: the whole of `operations` in `records/RP_2_28dc0cdb.F2.steenrod.json`,
as the file has it:

```
  "operations": [{
    "a": {
      "degree": 1,
      "index": 1,
      "label": "x1"
    },
    "coefficients": ["1"],
    "image_degree": 2,
    "k": 1,
    "op": "Sq"
  }],
```

That is Sq^1 x1 = x2, where x2 = x1·x1 in the ring record. The record's other
slots are Sq^1 and Sq^2 on H^0, both `zero_by_degree` by instability. Sq^2 x1
would land in degree 3 > D = 2, which the dimension rule covers.

### zero_by_degree

This is a list of `{"rule", "statement"}` objects, in this order, holding only
the rules that apply to the record:

1. `instability`: `"Sq^k x = 0 for k > |x|"` (p = 2) or
   `"P^k x = 0 for 2k > |x|"` (odd p). It is listed when some slot is zero by
   it.
2. `dimension`: `"an operation whose image degree exceeds the dimension D =
   <D> is zero; such operations are not listed in slots"`. Every record has
   it.
3. `reduced_powers_vanish`, at odd p when no `P` slot with 2k ≤ n is
   computed: `"every P^k vanishes on this complex for degree reasons: a
   nonzero P^k needs 2k <= n and n + 2k(p-1) <= D, hence D >= 2p; here D =
   <D>"`.

In the release:

* `dimension` is on all 990 records.
* `instability` is on 196 records at p = 2, 25 at p = 3, 1 at p = 5 and none
  at p = 7 or 11.
* `reduced_powers_vanish` is on 194 records at p = 3 and on all 198 at
  p = 5, 7 and 11.

### ring_record and homology_record

`ring_record.sha256` is the SHA-256 of the ring record's bytes. Every
coordinate in the Steenrod record refers to that file: to its `basis_labels`
and `cocycle_representatives`.

`homology_record` binds `<stem>.homology.Z.json` in the same way. Its
`complex` block (all six keys) and its `space` must equal the ring record's;
the exporter refuses the pair otherwise. The checks read two things from it:
the invariant factors of H_n(K; Z), and the group in the top degree.

`FpKernel/test/test_release_records.jl` recomputes both hashes for every
record in `records/`.

### manifold, wu, stiefel_whitney

`manifold` exists at p = 2 only:

```
{"closed": true | false, "criterion": "<fixed text>", "failed": "<first failed condition, with a witness>"}
```

`failed` is present only when `closed` is false. See
[Closed manifolds](#closed-manifolds-wu-and-stiefel-whitney-classes).

When `closed` is true, `wu` and `stiefel_whitney` are lists with one entry
per degree d = 0 … D:

```
[{"degree": d, "coefficients": [...]}, ...]
```

Each entry holds the coordinates of v_d or w_d in the stored basis of H^d
(`[]` where H^d = 0). Otherwise both keys hold `"not_applicable"`, as they do
on every odd-p record.

### method

* **`method.Sq`** (p = 2): the formula, as text.
* **`method.beta`** (odd p): the integral lift, as text.
* **`method.P`** (odd p): an object with these keys:
  * `formula`, `references`;
  * `koszul_sign`, the sign with its evidence;
  * `chains`;
  * `construction`, `independence`.

  `chains` lists one `{"k", "n", "N", "terms", "terms_sha256"}` per chain the
  record evaluated on a slot with a non-zero source and target. In the
  release there are only two: CP^3 (k = 1, n = 2, N = 6, 1 term) and HP^2
  (k = 1, n = 4, N = 8, 177 terms), both at p = 3. Everywhere else `chains`
  is `[]`. Their `terms_sha256` equal those of ComCH's reference tables
  `p3_k1_n2` and `p3_k1_n4` in [`data/steenrod_chains/`](../data/steenrod_chains/README.md).
* **`method.wu`** and **`method.stiefel_whitney`** (p = 2): the definitions.
* **`method.checks`**: what the checks read:
  * `products`, the source of the cup products (see [Checks](#checks));
  * `homology`;
  * `definitions`, which points to this document's Checks section;
  * `statuses`, what the three statuses mean.

### The checks field

`checks` is an object with exactly the check names for its p: eleven at
p = 2 and five at odd p. Each value is `"pass"`, `"fail"` or
`"not_applicable"`. The checks are defined under [Checks](#checks). No
released record has a `"fail"`.

### provenance and cost

| key | content |
|---|---|
| `generator` | `"scripts/export_steenrod.jl"` |
| `fpkernel_version` | from `FpKernel/Project.toml` |
| `git_commit` | `git rev-parse HEAD` at the export, or `"unknown"` without git |
| `git_dirty` | whether `git status --porcelain -- FpKernel scripts/export_steenrod.jl` printed anything, i.e. whether the code that ran differs from that commit; untracked files count, the gitignored `Manifest.toml` does not; true when git cannot tell |
| `source_sha256` | the SHA-256 of the text of `"<relpath>\t<sha256>\n"` lines, sorted by relpath, over `FpKernel/Project.toml`, `FpKernel/src/*.jl` and `scripts/export_steenrod.jl` |
| `source_files` | those relpaths |
| `julia_version` | the Julia that ran |
| `date` | the UTC date of the export, `YYYY-MM-DD` |

Every released record carries the same provenance:

* `git_commit` `b82b470c67563b477045e856dbf5d0ca4d91a9bb`;
* `git_dirty` false;
* `fpkernel_version` `1.0.0` and `julia_version` `1.12.7`;
* `date` `2026-11-19`;
* `source_sha256`
  `ce6833af12242689a7495f76cdcfa7330a6190ac490b3578d023419f367ecc27`.

`git_commit` names the commit whose code made a record. That commit can come
before the commit that adds the record: the release records were exported
from `b82b470` and committed after it. What ties a record to code is
`source_sha256`. [Reproducing](#reproducing) shows how to recompute it from a
checkout.

`cost.wall_ms` is the time the pair's gate, operations and checks took, net
of JIT compilation and of the facet parse that the five primes share. It is a
measurement, not a property of the space. A re-run from the same clean
commit, on the same Julia, writes the same bytes, except for `provenance.date`
and `cost`. The largest value in the release is 952 ms, HP^2 at p = 2.

### The stubs

A heavy space's record has exactly these seven keys:

* `schema`, `space` and `coefficients`;
* `status`, which is `"not computed"`;
* `ring_record`, which is `null`;
* `not_computed_because`, which reads `"no ring record: the catalogue marks
  <name> heavy (its cohomology ring was measured not to finish), so there is
  no stored basis to express operations in"`;
* `provenance`.

Stubs have no operation, check, `cost` or `topological_type` field. FpKernel
cannot read the topological type without a ring record.

## Conventions and signs

**Basics.** These are the conventions of the ring records, which FpKernel
re-implements:

* **Vertices** are the canonical 0-based labels of
  [CANONICALIZATION.md](CANONICALIZATION.md), ordered as integers. A face is
  a sorted vertex list, and d_i deletes the vertex at 0-based position i.
* **The coboundary** is (δα)(σ) = Σ_i (−1)^i α(d_i σ).
* **The cup product** is Alexander–Whitney's, with no sign:
  (α ∪ β)(v_0 … v_(a+b)) = α(v_0 … v_a)·β(v_a … v_(a+b)).
* **Coordinates** are taken in the stored basis. The classes of H^m are the
  ring record's `cocycle_representatives` of degree m, numbered from 1. The
  coordinates of a cocycle z are the unique c for which z − Σ_i c_i·rep_i is
  a coboundary. Every image is checked to be a cocycle before its
  coordinates are taken.

### Sq^k

For x ∈ H^n, Sq^k x = x ∪_(n−k) x. The cup-i product is Medina-Mardones'
(arXiv:2105.08025, Def. 7). On the standard N-simplex, let
U = {u_1 < … < u_(N−i)} ⊆ {0 … N}, with j counted from 1. Set
U^0 = {u_j : u_j ≡ j (mod 2)} and U^1 = U ∖ U^0. Then

```
(α ∪_i β)(σ) = Σ_U α(d_(U^0) σ) · β(d_(U^1) σ),
```

where d_V deletes the vertices at the positions in V.

* On an (n+k)-simplex, only the U with |U| = 2k and |U^0| = |U^1| = k
  contribute.
* At i = 0 this is the Alexander–Whitney product, so Sq^n x = x². At k = 0 it
  is the identity.
* Over F_2 there are no signs.

FpKernel evaluates the formula pairwise over the support of the stored
representative. An ordered pair (t, t′) of support faces contributes to the
face σ = t ∪ t′ when the positions of σ ∖ t and σ ∖ t′ are (U^0, U^1). The
oracle evaluates the same formula one simplex at a time (see
[Independence](#independence)).

### β

β is the Bockstein of 0 → Z/p → Z/p² → Z/p → 0, computed by the integral
lift:

1. The residues 0 … p − 1 of the stored representative are read as an
   integer cochain A.
2. The integral coboundary δA is taken.
3. p is checked to divide every entry.
4. (δA)/p is reduced mod p, with no further sign.

The same code serves every p. The records store β at odd p; at p = 2 the
checks compare it with Sq^1.

### P^k

**The chain.** For each (p, k, n) it needs, FpKernel builds the chain-level
representative of P^k on degree-n cochains. It lives on the standard
N-simplex, with N = n + 2k(p − 1), and is a list of terms (c; F_1, …, F_p):
c is a residue, and each F_j is a face of [0 … N] with n + 1 vertices.

* It is the Kaufmann–Medina-Mardones May–Steenrod map, acting through the
  surjection operad with McClure–Smith signs. Only the summands whose factors
  all have dimension n are kept.
* `FpKernel/src/maysteenrod.jl` is a native port of ComCH's construction.
  Nothing reads ComCH or its tables at run time.

**The grading.** ComCH grades homologically: a cochain of degree n has
q = −n, and the upper index k is s = −k.

* The surjection degree is (2s − q)(p − 1) = (n − 2k)(p − 1), with no
  Bockstein. It is negative exactly when 2k > n, which is instability.
* The representative carries the normalising coefficient
  (−1)^(⌊q/2⌋ + s) · (((p − 1)/2)!)^[q odd].
* ⌊q/2⌋ is floor division: Python's `//`, Julia's `fld`. It is not Julia's
  `÷`, which truncates; the two differ exactly when n is odd. At p = 3,
  k = 1 the coefficient is +1, −1, −1, +1 for n = 2, 3, 4, 5. With `÷` it
  would be +1, +1, −1, −1.

**The evaluation.** For an N-face σ = [v_0 < … < v_N] of K,

```
(P^k α)(σ) = ε · Σ_t c_t · α(σ|F_1) · α(σ|F_2) ⋯ α(σ|F_p),     σ|F = (v_i for i ∈ F),
```

with the Koszul sign ε = (−1)^(n·p(p−1)/2) of pairing α^⊗p with the chain.

* For odd p, p(p − 1)/2 is odd exactly when p ≡ 3 (mod 4). So ε = (−1)^n at
  p = 3, 7 and 11, and ε = 1 at p = 5.
* On even-degree classes ε = 1. Those are the only classes the catalogue
  applies P^k to.

**How the sign was decided.** The suspension tests in
`FpKernel/test/test_powers.jl` decided ε; it was not guessed.

* Suspend K by two new vertices a < b, ordered after every vertex of K:
  ΣK = K ∪ K∗a ∪ K∗b.
* Put σz(τ ∪ {a}) = z(τ), and σz = 0 elsewhere. Then δσ = σδ exactly.
* On ΣCP^3 (σz of degree 3) and ΣHP^2 (degree 5), at p = 3:
  * with the Koszul sign, [P^1 σz] = σ[P^1 z] holds for every class, even
    exactly on cochains;
  * with ε = 1 it fails for every class, and P^1(σz) = −σ(P^1 z) exactly on
    cochains.
* The double suspension Σ²CP^3, [P^1 σ²y] = σ²[y³] in degree 8, pins the
  n = 4 chain that HP^2 uses. In even degree the two choices of ε agree.
* Independently, P^0 = id with the Koszul sign, but P^0 = −id in odd degrees
  without it.

`method.P.koszul_sign` states this in every odd-p record.

**Two notes.**

* **p = 5, factor order.** The chain-level suspension identity takes the
  terms of the n + 1 chain whose faces all end at the last vertex, deletes
  that vertex, and asks for λ times the n chain. At p = 3 it holds term for
  term, with λ = −1, for n = 2 → 3, 3 → 4 and 4 → 5. At p = 5 it holds, with
  λ = 1, only up to the order of the factors. For P^1 and n = 2 → 3, the
  restricted terms are 3·(the Alexander–Whitney term of the n = 2 chain) plus
  3·(the same term with its factors reordered), and 3 + 3 = 6 ≡ 1. Evaluation
  multiplies the factors' values, so their order does not matter there; only
  a term-for-term comparison sees it. The release evaluates no chain at p = 5.
* **HP^2.** On HP^2 at p = 3, P^1 u = c·u² with c = 1 in the stored basis:
  the record's P^1 x4 is `["1"]`, and x4·x4 = 1·x8 in `structure_constants`.
  c depends on the choice of generator: replacing u by −u gives c = −1 = 2.
  The invariant fact is that P^1 : H^4 → H^8 is an isomorphism.

### Suspension of Sq

Sq^k(σz) = σ(Sq^k z) holds exactly on cochains, because a is the last vertex
of every face that contains it. Here is why:

* A term of the formula for Sq^k on degree n + 1 is non-zero on a face only
  if both its factors contain a.
* So the face is τ ∪ {a}, with a last, and U avoids a's position.
* The parity rule then splits U exactly as it does on τ.

`FpKernel/test/test_sq.jl` checks this through the route the records use. It
does so on built complexes, and on the stored classes of CP^2 (Sq^2 on ΣCP^2),
HP^2 (Sq^4 on ΣHP^2) and RP^2 … RP^4. Where Sq^k is not zero it requires
σ[Sq^k z] ≠ 0, so that the test can fail.

## Closed manifolds, Wu and Stiefel-Whitney classes

At p = 2 every record decides whether K is a connected closed F_2-homology
manifold. The decision is combinatorial, from the facets alone; the
topological type label is not consulted. With n = dim K, the conditions are
checked in this order, and the first that fails is reported in
`manifold.failed`, with a witness:

1. pure: every facet has dimension n;
2. connected: the 1-skeleton is connected (in dimension 0: exactly one
   vertex);
3. every (n−1)-face lies in exactly two facets;
4. for every face of dimension d ≤ n − 2, its link has the reduced
   F_2-homology of S^(n−1−d).

`manifold.criterion` holds the full text. The Wu computation then checks the
algebra as well: H^n = F_2, and the pairing H^k × H^(n−k) → F_2 is
non-degenerate.

In dimension 0, conditions 3 and 4 concern no non-empty face. So the point
is closed: it is the only connected closed 0-manifold, and its record has
v = w = 1. S^0 is not closed, because it is not connected.

**Two labels disagree with the decision.**

* `S^0`, labelled "0-sphere". It is a closed 0-manifold, but it is not
  connected, so the criterion rejects it. Its `failed` reads "not connected:
  K has 2 connected components (vertices 0 and 1 lie in different ones)".
* `Hom_C6_compl_K5_small`, labelled "Hom complex, 4-dimensional". The label
  names no manifold, but the complex is decided a closed F_2-homology
  4-manifold. That is all the records claim: it is not shown to be a
  topological manifold. Its Wu and Stiefel–Whitney classes are computed, and
  w = 1.

**Wu and Stiefel–Whitney classes.** Let K be closed of dimension n. Write
⟨z, [K]⟩ for the coordinate of z in H^n = F_2.

* The Wu class v_k ∈ H^k(K; F_2) is the unique class with
  ⟨v_k ∪ y, [K]⟩ = ⟨Sq^k y, [K]⟩ for every y ∈ H^(n−k).
* It exists and is unique because the pairing is non-degenerate.
* v_k = 0 when 2k > n, since then Sq^k vanishes on H^(n−k).

Then w = Sq(v), that is, w_m = Σ Sq^j v_i over i + j = m with 0 ≤ j ≤ i,
where Sq^0 = id. FpKernel solves for v through the cup pairing, re-checks
each solution by cup products, and stores the coordinates of v and w.

For a closed smooth manifold these are the Stiefel–Whitney classes of the
tangent bundle (Wu's formula; Milnor and Stasheff, §11). For every complex the
criterion admits, they are the classes Sq(v), which depend only on the
cohomology ring and the squares.

**The release.** 178 of the 198 complexes are decided closed: 128 orientable
and 50 not. By dimension:

| dimension | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| closed | 1 | 1 | 15 | 139 | 14 | 5 | 2 | 1 |

These 20 are not closed, each with the first condition it fails:

| space | dim | fails |
|---|---:|---|
| `S^0` | 0 | 2, connected: two components |
| `NotIConnected(5,2)` | 6 | 1, pure: it has a 5-dimensional facet |
| `Matching(5)` | 1 | 3: the vertex 0 lies in 3 facets |
| `Chessboard(3,3)`, `Chessboard(4,4)`, `Matching(6)` | 2, 3, 2 | 3: an (n−1)-face lies in 1 facet |
| `Matching(7)`, `SumComplex(5,[0,1,3])` | 2 | 3: an edge lies in 3 facets |
| `rand2_n25` | 2 | 3: an edge lies in 7 facets |
| `HMT_4`, `HMT_8`, `HMT_16`, `HMT_32` | 2 | 3: an edge lies in 4, 8, 16, 32 facets |
| `M(Z/3,1)`, `M(Z/4,1)`, `M(Z/5,2)`, `M(Z/7,3)`, `M(Z/8,4)`, `M(Z/9,2)`, `M(Z/11,2)` | 2, 2, 3, 4, 5, 3, 3 | 3: an (n−1)-face lies in q facets (3, 4, 5, 7, 8, 9, 11) |

No complex fails condition 4 first.

## Checks

Every computed record carries `checks`: identities its own data must satisfy,
evaluated on the record exactly as it is written. There are eleven at p = 2
and five at odd p. `FpKernel/src/checks.jl` implements them, and the names
below are the keys of `checks`. The numbers 1 to 16 follow the order in which
the checks were specified; checks 15 and 16 were added after 14.

### What the checks read

* **Operations, Wu and Stiefel–Whitney classes** come from the record:
  `operations`, `wu` and `stiefel_whitney`. A `zero_by_degree` slot is the
  zero matrix, and a slot above the dimension does not exist. An instance
  that needs a `not computed` slot (none in the release) is skipped and is
  not substantive.
* **Cup products of basis classes** come from one of two sources. When the
  ring record's `structure_constants_complete` is true, they are read from
  `structure_constants`, where a pair it omits has product 0; the gate's
  check 4 has verified every pair against FpKernel's own Alexander–Whitney
  products. Otherwise FpKernel computes them: the Alexander–Whitney product
  of the stored representatives, in stored coordinates. A product of vectors
  is the bilinear extension, and a product above degree D is never formed.
  `method.checks.products` says which source applies. The second source is
  used on 22 records, the ones that store no structure constants:
  * at p = 2: `HMT_32`, `Hom_C6_compl_K5_small`, `(S^2xS^1)#20`,
    `(S^2twistS^1)#20`, `Sigma_26` and `rand2_n25`;
  * at each odd p: `Hom_C6_compl_K5_small`, `(S^2xS^1)#20`, `Sigma_26` and
    `rand2_n25`.
* **Integral homology** comes from the homology record: the invariant
  factors of H_n(K; Z) and the group in the top degree.
* **A second route.** `sq1_equals_bockstein` alone recomputes something: β of
  each stored representative at p = 2, by the integral lift. That is its
  point: it compares two routes to Sq^1.

### Instances, liveness and statuses

Each check is evaluated over a finite set of **instances**, defined per check
below, and every instance is evaluated.

* **Live terms.** A term is a composite of operations and products applied to
  basis classes. It is live when:
  * every group it passes through is non-zero: the source, each intermediate
    group and the target;
  * no operation in it is zero by instability at its degree. That means
    Sq^k on H^m with k > m, or P^k on H^m with 2k > m.
* **Substantive instances.** An instance is substantive when:
  * its target group is non-zero;
  * at least one term on either side is live;
  * it is not a diagonal tautology.
* **Diagonal tautologies.** These are three cases with x = y in which both
  sides vanish by graded commutativity, whatever the operations are:
  * `cartan` with k odd and x·x = 0;
  * `beta_derivation` with |x| odd;
  * `cartan_p1` with |x| odd.
* **Non-substantive instances** cannot be made to fail by the record's own
  data: each is 0 = 0 for degree reasons, or a diagonal tautology. They are
  still evaluated, and a mismatch in one is still a failure. The rank checks
  (3 and 10) also compare with the homology record, so a degree that is not
  substantive there still fails if the homology record predicts a non-zero
  rank.
* **Statuses.**
  * `fail`: some instance does not hold.
  * `pass`: no instance fails, and at least one is substantive.
  * `not_applicable`: no instance fails and none is substantive, or the
    check's precondition does not hold.
* **Structural refusals.** The check functions refuse a record they cannot
  read consistently, rather than score it. Such a record raises an
  `ArgumentError`, and the pair gets no record. The cases are:
  * a slot or entry of the wrong shape: an operation that does not exist at
    p (Sq^0, P^0, `Sq` at odd p, β with a k), or an image degree other than
    the one its op, k and n give;
  * an unstable slot whose status is not `zero_by_degree`, or a stable slot
    that is marked `zero_by_degree`;
  * for checks 15 and 16, `manifold.closed` true while the stored cohomology
    lacks H^D = F_2 or has dim H^k ≠ dim H^(D−k).

  The exporter never writes such a record.

Below, H^m means H^m(K; F_p) with its stored basis, D = dim K, and "basis
class" means a stored class. ⟨z, [K]⟩ is the coordinate of z in H^D = F_2.

### The eleven checks at p = 2

1. **`sq_top_equals_square`**. For each basis class x ∈ H^n with n ≥ 1 and
   2n ≤ D: Sq^n x = x·x. Substantive iff H^(2n) ≠ 0.
2. **`sq1_equals_bockstein`**. For each basis class x ∈ H^n with
   1 ≤ n ≤ D − 1: the record's Sq^1 x equals β x, computed from the stored
   representative by the integral lift. Substantive iff H^(n+1) ≠ 0.
3. **`sq1_rank_matches_torsion`**. For each n with 1 ≤ n ≤ D − 1:
   rank(Sq^1 : H^n → H^(n+1)) equals the number of invariant factors f of
   H_n(K; Z) with v_2(f) = 1. Substantive iff H^n ≠ 0 and H^(n+1) ≠ 0. A
   mismatch in any degree is a failure.
4. **`adem_sq1_sq1`**. For each basis class x ∈ H^n with n ≥ 1 and
   n + 2 ≤ D: Sq^1 Sq^1 x = 0. Substantive iff H^n, H^(n+1) and H^(n+2) are
   all non-zero.
5. **`adem_sq1_sq2`**. For each basis class x ∈ H^n with n + 3 ≤ D:
   Sq^1 Sq^2 x = Sq^3 x. Substantive iff H^(n+3) ≠ 0 and one side is live:
   Sq^1 Sq^2 (n ≥ 2 and H^(n+2) ≠ 0) or Sq^3 (n ≥ 3).
6. **`adem_sq2_sq2`**. For each basis class x ∈ H^n with n + 4 ≤ D:
   Sq^2 Sq^2 x = Sq^3 Sq^1 x. Substantive iff H^(n+4) ≠ 0 and one side is
   live: Sq^2 Sq^2 (n ≥ 2 and H^(n+2) ≠ 0) or Sq^3 Sq^1 (n ≥ 2 and
   H^(n+1) ≠ 0).
7. **`cartan`**. For every ordered pair of basis classes x ∈ H^a and
   y ∈ H^b with a, b ≥ 1, and every k with 1 ≤ k ≤ a + b and a + b + k ≤ D:
   Sq^k(x·y) = Σ Sq^i x · Sq^j y, summed over i + j = k with 0 ≤ i ≤ a and
   0 ≤ j ≤ b, where Sq^0 = id.
   * Substantive iff the target H^(a+b+k) ≠ 0, some term is live, and the
     instance is not the diagonal tautology (x = y, k odd, x·x = 0).
   * The left side is live when H^(a+b) ≠ 0, and the term (i, j) when
     H^(a+i) ≠ 0 and H^(b+j) ≠ 0.
   * a, b ≥ 1, because a unit factor would make the instance a tautology.
8. **`sw_top_equals_euler_char`**. Precondition: K is closed and D ≥ 1 (on
   the point the identity is a tautology). The coordinate of w_D in
   H^D = F_2 equals χ(K) mod 2, where χ = Σ_d (−1)^d dim H^d(K; F_2) is taken
   from the stored basis sizes. One instance, always substantive.
9. **`w1_zero_iff_orientable`**. Precondition: K is closed, D ≥ 1 and
   H^1 ≠ 0. (When H^1 = 0, w_1 = 0 is forced, and the check would test only
   the homology record.)
   * The identity: w_1 = 0 if and only if the homology record's group in
     degree D is `"Z"`. One instance, always substantive.
   * It holds for every complex the criterion admits. Such a complex is a
     normal pseudomanifold, so H^D(K; Z) is Z or Z/2. Sq^1 into the top
     degree vanishes exactly in the first case, and v_1 = w_1.

Checks 10 to 14 are the odd-p checks below. The last two p = 2 checks tie the
record's Wu and Stiefel–Whitney classes to its squares and products:

15. **`wu_definition`**. Precondition: K is closed (D ≥ 0, so the point is
    included). For each k with 0 ≤ k ≤ D and each basis class y ∈ H^(D−k):
    ⟨v_k·y, [K]⟩ = ⟨Sq^k y, [K]⟩.
    * v_k is the record's `wu` vector, and Sq^k y comes from its operations
      (Sq^0 = id; a `zero_by_degree` slot gives 0).
    * Substantive iff H^k ≠ 0 and H^(D−k) ≠ 0.
    * It reads every coefficient of `wu`, since v_k pairs non-degenerately
      with H^(D−k), and every Sq entry into the top degree.
16. **`sw_equals_sq_of_wu`**. Precondition: K is closed. For each m with
    0 ≤ m ≤ D: w_m = Σ Sq^j v_i over i + j = m with 0 ≤ j ≤ i (Sq^0 = id).
    w_m and v_i come from the record's `stiefel_whitney` and `wu`, and Sq^j
    from its operations. Substantive iff H^m ≠ 0. It reads every coefficient
    of `stiefel_whitney`.

With 15 and 16, some check reads every stored Wu and Stiefel–Whitney
coefficient. Checks 8 and 9 compare w with facts from outside the record:
χ and orientability.

### The five checks at odd p

10. **`beta_rank_matches_torsion`**. For each n with 0 ≤ n ≤ D − 1:
    rank(β : H^n → H^(n+1)) equals the number of invariant factors f of
    H_n(K; Z) with v_p(f) = 1. At n = 0 the expected rank is 0, since
    H_0(K; Z) is free. Substantive iff H^n ≠ 0 and H^(n+1) ≠ 0. A mismatch in
    any degree is a failure. (Check 3 starts at n = 1, because Sq^1 on H^0 is
    zero by instability.)
11. **`beta_beta_zero`**. For each basis class x ∈ H^n with n ≥ 1 and
    n + 2 ≤ D: ββx = 0. Substantive iff H^n, H^(n+1) and H^(n+2) are all
    non-zero.
12. **`beta_derivation`**. For every ordered pair of basis classes x ∈ H^a and
    y ∈ H^b with a, b ≥ 1 and a + b + 1 ≤ D:
    β(x·y) = β(x)·y + (−1)^a x·β(y).
    * Substantive iff H^(a+b+1) ≠ 0, some term is live, and the instance is
      not the diagonal tautology (x = y, a odd).
    * The left side is live when H^(a+b) ≠ 0, β(x)·y when H^(a+1) ≠ 0, and
      x·β(y) when H^(b+1) ≠ 0.
13. **`p_top_equals_power`**. For each k ≥ 1 and each basis class x ∈ H^(2k)
    with 2kp ≤ D: P^k x = x^p, where x^p = x·(x·(⋯·x)) has p factors.
    Substantive iff H^(2kp) ≠ 0.
14. **`cartan_p1`**. For every ordered pair of basis classes x ∈ H^a and
    y ∈ H^b with a, b ≥ 1 and a + b + 2(p − 1) ≤ D:
    P^1(x·y) = P^1x·y + x·P^1y, where P^0 = id.
    * Substantive iff the target is non-zero, some term is live, and the
      instance is not the diagonal tautology (x = y, a odd).
    * The left side is live when H^(a+b) ≠ 0, P^1x·y when a ≥ 2 and
      H^(a+2(p−1)) ≠ 0, and x·P^1y when b ≥ 2 and H^(b+2(p−1)) ≠ 0.

### The release tallies

There are 6138 statuses in all, over the 990 computed records: 2091 `pass`,
0 `fail` and 4047 `not_applicable`.

At p = 2 (198 records):

| check | pass | fail | not_applicable |
|---|---:|---:|---:|
| `sq_top_equals_square` | 139 | 0 | 59 |
| `sq1_equals_bockstein` | 135 | 0 | 63 |
| `sq1_rank_matches_torsion` | 135 | 0 | 63 |
| `adem_sq1_sq1` | 110 | 0 | 88 |
| `adem_sq1_sq2` | 1 | 0 | 197 |
| `adem_sq2_sq2` | 1 | 0 | 197 |
| `cartan` | 98 | 0 | 100 |
| `sw_top_equals_euler_char` | 177 | 0 | 21 |
| `w1_zero_iff_orientable` | 127 | 0 | 71 |
| `wu_definition` | 178 | 0 | 20 |
| `sw_equals_sq_of_wu` | 178 | 0 | 20 |
| all eleven | 1279 | 0 | 899 |

At odd p (198 records each), as pass / fail / not_applicable:

| check | p = 3 | p = 5 | p = 7 | p = 11 |
|---|---|---|---|---|
| `beta_rank_matches_torsion` | 122 / 0 / 76 | 118 / 0 / 80 | 111 / 0 / 87 | 103 / 0 / 95 |
| `beta_beta_zero` | 58 / 0 / 140 | 56 / 0 / 142 | 49 / 0 / 149 | 41 / 0 / 157 |
| `beta_derivation` | 42 / 0 / 156 | 39 / 0 / 159 | 36 / 0 / 162 | 36 / 0 / 162 |
| `p_top_equals_power` | 1 / 0 / 197 | 0 / 0 / 198 | 0 / 0 / 198 | 0 / 0 / 198 |
| `cartan_p1` | 0 / 0 / 198 | 0 / 0 / 198 | 0 / 0 / 198 | 0 / 0 / 198 |
| all five | 223 / 0 / 767 | 213 / 0 / 777 | 196 / 0 / 794 | 180 / 0 / 810 |

Many checks are `not_applicable` almost everywhere. That is correct, and
nothing forces them into `pass`:

* `adem_sq1_sq2` passes only on RP^5 and `adem_sq2_sq2` only on CP^3.
* `p_top_equals_power` has one instance in the whole catalogue, CP^3 at
  p = 3. At p ≥ 5 it needs 2p ≤ D, so D ≥ 10, and every catalogue complex has
  D ≤ 8.
* `cartan_p1` has no instance at all, at any p (see below).

The test suite shows, for every check, a case where it passes, a forged case
where it fails, and a case where it is not applicable
(`FpKernel/test/test_checks.jl`).

### What a pass means

Liveness is decided by degrees. So a substantive instance need not be able to
fail in a particular ring: its live terms may pass only through products that
vanish there. On T^4 at p = 2, for example, every z ∈ H^2 has z·z = 0. A
`pass` therefore means that a substantive instance was compared and none
failed. It does not mean that some instance could have failed. The statuses
text in `method.checks` claims only the converse: `not_applicable` means that
nothing compared could be made to fail by the record's own data.

On the release records, a forgery analysis (described in the next section)
shows that no pass is vacuous. For each of the 2091 passes, some forgery of
the record's own data makes that check fail:

* For 1848 passes, a single forged coefficient is enough.
* The other 243 need several coordinated changes:
  * `adem_sq1_sq1` (41 records) and `beta_beta_zero` (39, 40, 41 and 41
    records at p = 3, 5, 7, 11) need two. These are records where the
    operation vanishes on both H^n and H^(n+1), as on T^3: after a forged
    Sq^1 x = y, Sq^1 Sq^1 x is still 0 until Sq^1 y is forged too.
  * `sq1_rank_matches_torsion` (5 records) needs two to four. On the Klein
    bottle and N_3 … N_6, Sq^1 : H^1 → H^2 = F_2 is a row with 2 to 4
    non-zero entries, and no single change alters its rank.
  * `w1_zero_iff_orientable` (36 non-orientable records) needs as many
    changes as w_1 has non-zero coordinates, from 2 to 10.

In each of these 243 cases, a single forged coefficient that the check reads
is caught by another check of the same record.

### What the checks do not cover

**The method.** A forgery analysis over `records/` asks of every stored
coefficient whether a single forged change would be caught.

* Each residue in `operations`, `wu` and `stiefel_whitney` is changed, alone,
  to each of the other p − 1 residues, and every check of its record is
  evaluated again: 176640 forgeries in all.
* A coefficient is *seen* when at least one of those forgeries makes some
  check fail. An entry is *unguarded* when no forgery of any one of its
  coefficients does.
* `FpKernel/test/test_release_forgery.jl` runs the analysis with FpKernel's
  own check code, `steenrod_check_details`, on `records/` and the facet cache
  (see [Reproducing](#reproducing)). It first reproduces all 6138 stored
  statuses. It then requires every figure of the analysis itself, in this
  section and in the previous one: its counts, the coefficient table, the
  unguarded entries, the coefficients never seen or seen for some changes
  only, the forgeries that break each pass, the scaling of β, and the
  examples of `L(3,1)`, the Wu manifold and `hyperbolic vol 1.26370924`. So
  it fails if one of them stops holding. It does not check what the text
  adds to explain those figures or to say what else verifies the entries,
  such as the T^3 and T^4 examples, the "why" column of the table of
  unguarded entries, the `cartan_p1` bullet and the list under "What
  verifies them instead".
* The figures were first obtained by an independent recomputation of the
  checks from the definitions above, in standard-library Python. It reads the
  records, the ring and homology records and the cached facets, never
  FpKernel, and is not shipped in the repository. It gives the same figures.

**What it finds:**

| p | stored | coefficients | caught for every change | for some changes only | never | unguarded entries |
|---|---|---:|---:|---:|---:|---:|
| 2 | Sq | 9098 | 9098 | 0 | 0 | 0 |
| 2 | `wu`, `stiefel_whitney` | 1912 each | 1912 each | 0 | 0 | 0 |
| 3 | β | 7537 | 7494 | 19 | 24 | 3 |
| 3 | P^1 | 2 | 1 | 0 | 1 | 1 |
| 5 | β | 7484 | 7468 | 15 | 1 | 0 |
| 7 | β | 7434 | 7425 | 9 | 0 | 0 |
| 11 | β | 7410 | 7409 | 1 | 0 | 0 |

Besides these, 148 Sq entries and 532, 535, 542 and 550 β entries (at
p = 3, 5, 7, 11) have no coefficient at all, because their target group is 0.

* **At p = 2, nothing is unguarded.** Every Sq coefficient, changed alone, is
  caught by some check. The Wu manifold's Sq^2 on H^3, into the top degree, is
  such an entry: `wu_definition` reads every Sq entry into the top degree of a
  closed manifold, and catches it. Every `wu` coefficient is caught by
  `wu_definition` and `sw_equals_sq_of_wu`, and every `stiefel_whitney`
  coefficient by `sw_equals_sq_of_wu`.

There are four unguarded entries, all at p = 3. No single forged change to
them makes any check fail:

| space | entry | stored | why |
|---|---|---|---|
| `HP^2` | P^1 x4 ∈ H^8 | `1` | no check reads it: `p_top_equals_power` needs a class in H^2, and HP^2 has none; `cartan_p1` has no instance |
| `Matching(7)` | β x1 ∈ H^2 = F_3^21 | 21 coefficients, 14 non-zero | D = 2, so only the rank check has an instance; a single change leaves the rank 1 |
| `(S^2twistS^1)#L_3_1` | β x1_2 ∈ H^2 = F_3 | `0` | β x1_1 = 2, so the rank stays 1 whatever β x1_2 is; nothing else that can fail reads it |
| `(S^2twistS^1)#2#L_3_1` | β x1_3 ∈ H^2 = F_3^2 | `1`, `1` | no single change makes it 0, so the rank stays 1 |

* **Single β coefficients that no check sees one at a time.** These are the
  24 coefficients of the three β entries above, and one more at p = 5: the
  first coefficient (3) of β x1_1 on `hyperbolic vol 1.26370924`. There,
  β : H^1 → H^2 is an invertible 2 × 2 matrix whatever that coefficient is.
* **β's normalisation.** The 44 coefficients seen for some changes only are
  all β coefficients. The one check that sees them is
  `beta_rank_matches_torsion`, which sees only a change of rank. In 41 of
  them the stored value is non-zero and only the change to 0 is caught. On
  `L(3,1)` at p = 3, for example, β x1 = 2: changing it to 0 drops the rank of
  β : H^1 → H^2, while changing it to 1 multiplies β by 2 and is caught by
  nothing. This is general. Every odd-p check is invariant under β → λβ for
  λ ∈ F_p^×, since the rank, ββ = 0 and the derivation identity are all
  homogeneous in β. Scaling all of β by each λ = 2 … p − 1 leaves every
  status of every odd-p record unchanged.
* **`sw_top_equals_euler_char` in odd dimension.** A closed odd-dimensional
  F_2-homology manifold has χ = 0, so there the check only confirms that the
  stored w_D is 0. A wrong w_D still fails it. 145 of its 177 passes are in
  odd dimension.
* **`cartan_p1` has no catalogue instance.** Its instances need classes in
  degrees a, b ≥ 1 with a + b + 2(p − 1) ≤ D. At p = 3 that means D ≥ 6, and
  the four complexes with D ≥ 6 (CP^3, HP^2, S^6, NotIConnected(5,2)) have no
  such pair. At p ≥ 5 it needs D ≥ 10. Only the built complexes in
  `test_checks.jl` exercise it.

**What verifies them instead:**

* **Every Sq entry is checked by the oracle.** `oracle/sq_oracle.py`
  recomputes all 1810 Sq entries independently and compares them exactly (see
  [Independence](#independence)).
* **Every β and P entry is checked by the odd-p oracle.**
  `oracle/odd_oracle.py` recomputes all 6564 β and 2 P entries independently
  and compares them exactly, which fixes β's scale and the four unguarded
  entries (see [Independence](#independence)).
* **β is checked by the tests.** `FpKernel/test/test_bockstein.jl` holds:
  * the integral-lift formula, checked exactly on cochains; for instance, β
    of a coboundary δW is −δ⌊δW/p⌋;
  * β x = x² on RP^2 and RP^3 at p = 2;
  * on the catalogue's Moore and lens spaces, β ≠ 0 exactly at the Z/p
    summands with v_p = 1.

  Also, at p = 2, `sq1_equals_bockstein` compares the same integral-lift
  code with Sq^1 x = x ∪_(n−1) x from the cup-i formula. It passes on the 135
  records where H^n and H^(n+1) are both non-zero for some 1 ≤ n ≤ D − 1,
  and is `not_applicable` on the other 63.
* **P^k is checked by the tests.** `FpKernel/test/test_powers.jl` checks that
  P^1 : H^4 → H^8 is an isomorphism on HP^2, in the stored basis and in its
  own basis, independently of the face order, and that P^1 y = y³ on CP^3.
  Its suspension tests fix the sign, and Σ²CP^3 pins the n = 4 chain that
  HP^2 uses. `FpKernel/test/test_maysteenrod.jl` requires that chain to equal
  ComCH's reference table `p3_k1_n4`, all 177 terms.
* **The release regeneration test** catches any change to a stored entry.
  `FpKernel/test/test_release_records.jl`, run with the facet cache,
  regenerates every computed record from the files beside it, and requires it
  to equal the committed record in everything but `provenance` and `cost`.
  This test re-runs the same code, so it vouches for the files, not for the
  mathematics; the tests above vouch for the code.

## Independence

**At p = 2.** `oracle/sq_oracle.py` is an independent implementation of the
squares. It is written from the formula in standard-library Python and
shares no code with FpKernel. It computes its own coordinates in the stored
basis, and it evaluates Sq^k x one simplex at a time, summing over the U of
each (n+k)-face, where FpKernel pairs up support faces. Compared against
`records/` (see [Reproducing](#reproducing)), all 198 F_2 records agree: the
1810 Sq entries (331 of them non-zero) are equal exactly. See
[oracle/README.md](../oracle/README.md).

**At odd p.** `oracle/odd_oracle.py` is the second route. It recomputes
β from its definition (the integral lift, with two different lifts that must
agree) and P^k from Kaufmann and Medina-Mardones's cochain-level formula with
May's constants, in standard-library Python, sharing no code with FpKernel
and reading neither `FpKernel/` nor ComCH's tables. It computes its own
coordinates in the stored basis. Compared against `records/` (see
[oracle/README.md](../oracle/README.md#the-odd-p-oracle-odd_oraclepy)), all
792 odd-p records agree: the 6564 β entries and the 2 P entries
(P^1 x2 = x6 on CP^3 and P^1 x4 = x8 on HP^2, both at p = 3) are equal
exactly. The comparison needs the facet cache, so it runs locally; CI runs
the oracle's own tests (`oracle/test_odd_oracle.jl`).

This settles what the record checks cannot see at odd p:

* **The scale and sign of β.** Every odd-p check is invariant under
  β → λβ (see [What the checks do not cover](#what-the-checks-do-not-cover)).
  The oracle's β comes from the definition alone, so a scaled β would
  disagree with it.
* **The four unguarded entries** (P^1 x4 on HP^2, and the three β entries at
  p = 3) are among the entries compared.
* **The sign of P^1 on HP^2.** No record check reads it; the oracle reaches
  the same sign from its own constants.

Before the oracle, P^k rested on FpKernel's own construction of the
May–Steenrod chains (`FpKernel/src/maysteenrod.jl`), on its tests against
ComCH's reference tables ([`data/steenrod_chains/`](../data/steenrod_chains/README.md),
24 tables with 1571 terms, generated by ComCH at commit
`e38bb8a63e75eb6f41381d8a49d614148d117cdb`; nothing reads them at run time),
on the suspension tests that fixed the sign, and on the closed forms
P^1 y = y³ on CP^3 and P^1 an isomorphism H^4 → H^8 on HP^2. Those still
hold. The records' `method.P.independence` field was written before the
oracle and still says that there is no second route.

β is also checked by `FpKernel/test/test_bockstein.jl`: the cochain
identities of the integral lift, β on suspensions, and closed forms, among
them the β values of the catalogue's Moore and lens spaces (see
[What verifies them instead](#what-the-checks-do-not-cover)). At p = 2,
`sq1_equals_bockstein` compares the same integral-lift code with
Sq^1 x = x ∪_(n−1) x from the cup-i formula, and passes on 135 records.

## Results at a glance

Non-zero entries of `operations`, by p:

| p | records with a non-zero operation | non-zero entries | by operation |
|---|---:|---:|---|
| 2 | 87 | 331 | Sq^1: 317, Sq^2: 13, Sq^4: 1 |
| 3 | 25 | 29 | β: 27, P^1: 2 |
| 5 | 17 | 22 | β: 22 |
| 7 | 9 | 9 | β: 9 |
| 11 | 1 | 1 | β: 1 (`M(Z/11,2)`) |

* **P^1 is non-zero only on CP^3 and HP^2.** On CP^3, P^1 y = y³ in H^6, and
  on HP^2, P^1 : H^4 → H^8 is an isomorphism. At p = 3, stable P slots exist
  on four complexes (CP^3, HP^2, S^6 and NotIConnected(5,2)); on the last two
  the source group H^2 is 0.
* **Every P^k at p ≥ 5 is zero for degree reasons.** A non-zero P^k needs
  2k ≤ n and n + 2k(p − 1) ≤ D, hence D ≥ 2p ≥ 10, and every catalogue complex
  has D ≤ 8.
* **β is non-zero exactly where some H_n(K; Z) has an invariant factor f with
  v_p(f) = 1**, that is, a Z/p summand in its p-primary part. Higher
  p-torsion alone (Z/p², …) is invisible to β. This is what
  `beta_rank_matches_torsion` checks, degree by degree, and no record fails
  it.
  * At p = 3, 26 spaces have 3-torsion, but only 23 have β ≠ 0. `L(9,1)`,
    `L(9,2)` and `M(Z/9,2)` have β = 0 at p = 3: their only 3-torsion is
    Z/9.
  * At p = 5, 7 and 11 the two counts agree: 17, 9 and 1 spaces (the last is
    `M(Z/11,2)`).
* **At p = 2, Sq^1 = β is non-zero on 81 spaces**, exactly those with a
  v_2 = 1 invariant factor. Another 11 spaces have only 2-torsion with
  v_2 ≥ 2: `G6`, `L(4,1)`, `L(8,1)`, `L(8,3)`, `M(Z/4,1)`, `M(Z/8,4)`,
  `Nil_Oo1_4`, `P_3`, `P_5`, `P_7` and `P_9`.
* **Stiefel–Whitney classes.** Of the 178 closed complexes, 121 have w = 1.
  w_1 ≠ 0 on 50, exactly the non-orientable ones, and w_2 ≠ 0 on 15. For
  example:
  * RP^2: w_1, w_2;
  * RP^4: w_1, w_4;
  * RP^5: w_2, w_4;
  * CP^2: w_2, w_4;
  * HP^2: w_4, w_8;
  * the Wu manifold: w_2, w_3;
  * CP^3, K3, S^2xS^2 and T^2: w = 1.

## Reproducing

Run every command from the repository root. `WORK` is any directory outside
the repository, for scratch output, for example `WORK=$(mktemp -d)`.

**Line endings.** The SHA-256 bindings are over the committed bytes of the
ring and homology records, and the `file_sha256` values in
`data/steenrod_chains/index.json` are over the committed bytes of the tables.
Converting line endings changes those bytes. A converted ring or homology
record no longer matches its binding, which fails the release test, and a
converted table fails `scripts/steenrod_chains.py --check`. The repository's
`.gitattributes` marks `records/**` and `data/**` as `-text`, so git never
converts them, whatever `core.autocrlf` says, and a fresh `git clone` is
byte-exact there.

The exception is a working tree that git checked out with
`core.autocrlf=true` from a commit older than `.gitattributes`, such as a
clone made before this release. Updating it keeps its converted copies of the
files the update does not change, and `git status` shows nothing. A fresh
clone restores the committed bytes, and so do these two commands, run in that
working tree:

```sh
git rm -r -q --cached -- records data
git checkout HEAD -- records data
```

Otherwise only a tool outside git that rewrites line endings, such as an
editor or an archive extractor, can break the bindings.

**Julia.** The release was made with Julia 1.12.7. `FpKernel/Project.toml`
declares `julia = "1.10"` (any 1.x from 1.10 on). The Tests workflow,
[.github/workflows/tests.yml](../.github/workflows/tests.yml), runs the
FpKernel suite on Julia 1.10, 1.12 and the latest 1.x release. GitHub's
runners have no facet cache, so there the suite's catalogue parts, which
include regenerating the 990 computed records, are skipped: only Julia 1.12.7
has regenerated those. On Julia 1.10 one more check is skipped: the bound on
what hashing a 10 MB facet file may allocate, which 1.10 exceeds for a reason
not yet measured.

**FpKernel's environment.** Set it up once; it installs `JSON3` and its
dependencies. `FpKernel/Manifest.toml` is gitignored. An environment set up
before `FpKernel/Project.toml` required JSON3 1.14.4 should run
`Pkg.resolve()` once, since Pkg warns until then, or `Pkg.update("JSON3")` if
its JSON3 is older than 1.14.4.

```sh
julia --project=FpKernel -e 'using Pkg; Pkg.instantiate()'
```

**The facet cache.** This step runs in the main environment. It needs
OSCAR, SageMath for the entries built by a Sage constructor, the pinned facet
lists of the nine `SurfaceOfGenus` entries in `cache_dir()` (which
`scripts/rebuild_pins.jl` writes, with Sage), and a network connection the
first time a Manifold Page or arXiv model is fetched (see the README's
Installation).

```sh
julia --project=. scripts/export_facets.jl
```

It writes `cache/canonical/<stem>.txt`, the canonical facet text of each of
the 198 spaces, checked against the `facets_sha256` of all seven ring
records, and `cache/canonical/index.tsv`. `cache/` is gitignored, since these
are facet lists, which this repository does not redistribute. The exporter,
the oracle and the catalogue parts of the FpKernel tests read it. The run
ends with its summary:

```
entries    204, 198 with ring records
exported   198
verified   198 (SHA-256 equal to facets_sha256 in all seven ring records)
failures   0
index      <repository>/cache/canonical/index.tsv: 204 rows, 198 with a verified file
wall time  <seconds> s
```

**The gate.** This verifies every stored basis the records use, on all 990
pairs:

* the facet hash;
* that every stored representative is a cocycle;
* their independence and count;
* their Alexander–Whitney products against `structure_constants`.

It writes nothing under `records/`.

```sh
julia --project=FpKernel scripts/export_steenrod.jl --gate-only --report "$WORK/gate.tsv"
```

It prints `gate: 990 (space, p) pairs, 990 passed (22 with check 4 vacuous),
0 failed`. Check 4 is vacuous on the 22 records that store no structure
constants.

**The release export.** This is the command that made the release; it writes
the 1020 records into `records/`:

```sh
julia --project=FpKernel scripts/export_steenrod.jl --out records --report "$WORK/export.tsv"
```

To check the release without touching `records/`, give `--out` a directory
outside the repository, such as `"$WORK/steenrod"`. The records written there
equal the committed ones in everything but `provenance` and `cost`.
`provenance` differs wherever the run does: in `git_commit` after a later
commit, in `source_sha256` when FpKernel's sources or the exporter are not
those of the release (see the provenance hash below), in `git_dirty` when
`FpKernel/` or the exporter has local changes, in `julia_version` on a Julia
other than 1.12.7, and in `date` on another day. The run takes seconds and
ends:

```
  checks: 2091 pass, 0 fail, 4047 not_applicable over 990 computed records
  ...
steenrod: 1020 records written (990 computed, 30 not computed: heavy), 0 pairs failed
report written to WORK/export.tsv
```

`--only` and `--p` restrict a run, and also take comma-separated lists:

```sh
julia --project=FpKernel scripts/export_steenrod.jl --out "$WORK/some" --only RP^2,K3 --p 2,3 --report "$WORK/some.tsv"
```

The exporter's policies:

* **The output directory.** `--out` is required to compute records (exit 2
  without it). It must be the repository's `records/` or a directory outside
  the repository. Any other directory inside the repository is refused with
  exit 2, before anything is read or created.
* **What it writes.** It writes nothing but files named
  `<stem>.F<p>.steenrod.json` in `--out`, each one atomically.
* **It deletes nothing.** A pair that fails keeps whatever record an earlier
  run left for it. The scan after the run lists such a record, and it makes
  the exit status 1.
* **Stubs.** It writes the heavy stubs only when the run covers the whole
  catalogue, or when `--only` names a heavy space.
* **A failed check.** A record with a failed check is still written, and says
  `"fail"`. The pair is listed under `CHECK FAILURES` with the details of
  each failed check, and the exit status is 1.
* **Exit status.**
  * 0 when every pair was written and no check failed.
  * 1 when a pair failed the gate or its computation (after the other pairs
    are written), when a record written has a failed check, or when `--out`
    holds records the run should account for but did not write.
  * 2 on a usage or input error.
* **The report.** `--report` (default `cache/steenrod_export.tsv`) must lie
  outside `--out`, `--records` and `--cache`; inside the repository, it may
  only lie directly in `cache/`.

The header of `scripts/export_steenrod.jl` has the full description.

**The MANIFEST columns.** `records/MANIFEST.tsv` carries two Steenrod
columns, both basis-independent:

* `steenrod_ranks` holds, over all five primes, the rank r of every
  operation on H^n that is not zero, as `<p>:<op>(<n>)=<r>`. For example it
  is `2:Sq^1(1)=1` on RP^2 and `2:Sq^2(2)=1 3:P^1(2)=1` on CP^3; it is `none`
  when every operation is zero.
* `stiefel_whitney` holds the degrees i ≥ 1 with w_i ≠ 0, for example
  `w1 w2` on RP^2. It is `1` when w = 1, and `-` when K is not closed.

`scripts/steenrod_manifest.jl` writes them from the Steenrod records, and
preserves every other byte of the file. It reads each record against the ring
record it binds, whose classes give the dimension of every group:

```sh
julia --project=FpKernel scripts/steenrod_manifest.jl            # writes the two columns
julia --project=FpKernel scripts/steenrod_manifest.jl --check    # writes nothing
```

`--check` exits 0 when both columns hold what the script would write. Among
the refusals its header lists (exit 1, nothing written) are:

* a row that lacks one of its five records;
* a record that is not computed;
* a record with a check `fail`;
* a record whose slots and entries do not fill the slot ledger of its
  dimension and the dimensions its ring record gives. So no slot, entry or
  class can be missing from a rank.

**The oracle.** The first command runs the oracle over the 198 F_2 ring
records; the second compares its output with the Steenrod records in
`records/`:

```sh
python3 -I -B oracle/sq_oracle.py --all --cache cache/canonical --records records --out "$WORK/oracle"
python3 -I -B oracle/sq_oracle.py --compare "$WORK/oracle" --steenrod records --out "$WORK/compare.json"
```

The first prints a `pass` line per space on standard error, then its summary;
the second prints one line. The two summaries are:

```
198/198 spaces pass, 0 failed; 1810 operations (331 non-zero); <seconds> s; summary in WORK/oracle/summary.json
compare: {'agree': 198, 'disagree': 0, 'missing': 0, 'oracle_failed': 0}; 1810 Sq entries agree; written to WORK/compare.json
```

The oracle's own tests build their complexes in code:

```sh
python3 -I -B oracle/test_sq_oracle.py
```

**The chain tables.** This check needs no ComCH:

```sh
python3 -I -B scripts/steenrod_chains.py --check
```

It re-checks the 24 committed tables against `index.json`: their shapes,
hashes and bytes, the known values and the suspension identity. It never
imports comch. Its last line is:

```
OK: 24 tables listed, 1571 terms verified, 19 of 19 suspension pairs verified, 5 of 5 fixed vectors matched, 0 problems, 0 warnings (comch not imported)
```

Regenerating the tables does need ComCH, installed at the pinned commit; see
[data/steenrod_chains/README.md](../data/steenrod_chains/README.md).

**The FpKernel tests.** The first command runs the whole suite, and the
second the release test alone:

```sh
julia --project=FpKernel FpKernel/test/runtests.jl
julia --project=FpKernel FpKernel/test/test_release_records.jl
```

* **The cache.** The suite's catalogue parts need the facet cache. Without it
  they are skipped with a warning, never silently passed.
* **What the release test checks.** It checks `records/` as a whole:
  * the file set, exactly the 1020 names;
  * the writer's byte form;
  * the SHA-256 bindings;
  * the check names, with no `fail`;
  * one provenance: one commit, one `source_sha256`, `git_dirty` false;
  * the stubs;
  * the MANIFEST columns, as `steenrod_manifest.jl --check`.

  With the cache, it also regenerates every computed record and requires it
  to equal the committed one, `provenance` and `cost` aside.
* **The forgery analysis.** Its figures under
  [What a pass means](#what-a-pass-means) and
  [What the checks do not cover](#what-the-checks-do-not-cover) are
  reproduced by a test that the suite does not include, for its cost: it
  evaluates the checks of a record once for each of the 176640 forgeries,
  which takes about two minutes. It reads `records/` and the facet cache,
  and skips with a warning without them:

  ```sh
  julia --project=FpKernel FpKernel/test/test_release_forgery.jl
  ```
* **Another directory.** `FPKERNEL_RELEASE_RECORDS=<dir>` points the release
  test at a directory laid out like `records/` (ring, homology and Steenrod
  records side by side, and a `MANIFEST.tsv` whose Steenrod columns
  `steenrod_manifest.jl --records <dir>` wrote), to check an export before it
  is committed. A directory that holds only an export's Steenrod records fails
  the test. So does an export made while `FpKernel/` or the exporter has
  local changes, since its records have `git_dirty` true.

**The provenance hash.** This command recomputes `source_sha256` from a
checkout:

```sh
for f in FpKernel/Project.toml FpKernel/src/*.jl scripts/export_steenrod.jl; do
  printf '%s\t%s\n' "$f" "$(shasum -a 256 "$f" | cut -d' ' -f1)"
done | LC_ALL=C sort | shasum -a 256
```

It prints `ce6833af12242689a7495f76cdcfa7330a6190ac490b3578d023419f367ecc27  -`
as long as FpKernel's sources and the exporter are those that made the
release, the files of `b82b470`. Later commits change two of them, and a
re-export with them still differs from the release only in `provenance` and
`cost`: `FpKernel/Project.toml` requires JSON3 1.14.4 or a later 1.x, since
earlier versions call `Base.memhash`, which Julia 1.13 removed, and the
exporter reads git's output to its end, which Julia 1.10 needs. To recompute
the release's hash, run the command in a checkout of `b82b470`.

## Licensing

* `records/`, the Steenrod records included, is CC0-1.0.
* `data/steenrod_chains/` is CC0-1.0. It is reference data generated with
  ComCH: computed data, like `records/`.
* `FpKernel/src/maysteenrod.jl` is `GPL-3.0-or-later AND MIT`. It is a port of
  ComCH's May–Steenrod construction, and keeps ComCH's MIT notice
  (Copyright (c) 2020 Anibal M. Medina-Mardones) in its header.
  [LICENSES/MIT.txt](../LICENSES/MIT.txt) holds the licence text.
* The rest of `FpKernel/`, `scripts/` and `oracle/` is GPL-3.0-or-later, like
  the package source.
* [REUSE.toml](../REUSE.toml) is the authoritative statement, together with
  the SPDX headers of the three files in `oracle/`, which it does not cover.

See [PROVENANCE.md](PROVENANCE.md#steenrod-chain-tables) for where the chain
tables come from.

## References

* A. M. Medina-Mardones, *New formulas for cup-i products and fast computation
  of Steenrod squares*, [arXiv:2105.08025](https://arxiv.org/abs/2105.08025);
  Comput. Geom., [doi:10.1016/j.comgeo.2022.101921](https://doi.org/10.1016/j.comgeo.2022.101921).
  The cup-i formula, Def. 7.
* R. M. Kaufmann and A. M. Medina-Mardones, *Cochain level May–Steenrod
  operations*, Forum Math. **33** (2021), 1507–1526. The chain-level reduced
  powers.
* ComCH, by A. M. Medina-Mardones, MIT licence:
  <https://github.com/ammedmar/comch>, commit
  `e38bb8a63e75eb6f41381d8a49d614148d117cdb` (2026-07-24, "Prepare release
  0.2.0", the code of PyPI 0.2.0).
* J. E. McClure and J. H. Smith, *Multivariable cochain operations and little
  n-cubes*, J. Amer. Math. Soc. **16** (2003). The sign convention of the
  surjection operad.
* N. E. Steenrod and D. B. A. Epstein, *Cohomology Operations*, Annals of
  Mathematics Studies **50**, Princeton University Press (1962).
* J. P. May, *A general algebraic approach to Steenrod operations*, in *The
  Steenrod Algebra and its Applications*, Lecture Notes in Mathematics
  **168**, Springer (1970), 153–231.
* J. Milnor and J. D. Stasheff, *Characteristic Classes*, Annals of
  Mathematics Studies **76**, Princeton University Press (1974), §11, for
  Wu's formula w = Sq(v).
