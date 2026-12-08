# Homotopy groups

Release 1.1 adds a fourth family of records to `records/`: the homotopy groups
π_n, for n = 2, …, 16, of every catalogue entry. One record per entry,
`<stem>.homotopy.json`: 204 records, of which six are stubs for the heavy
entries. This document is the authoritative description of these records. It is
written for a mathematician who reads them and for a maintainer who regenerates
them.

## The rule: every value is computed

Every group a record states comes from a computation by
[Teocalli.jl](#teocallijl), a Julia translation of the parts of Kenzo that the
Whitehead tower needs. The computation runs either on the entry itself
(`computed`), or on another record or a model of the universal cover, from which
a cited theorem carries the value over (`known_by_theorem`). Toda's tables, Kenzo
and theorem formulas are **checks only**: no recorded value is taken from them.

Two kinds of theorem statement carry no data, and are recorded as statements:

* **vanishing**: an aspherical or contractible space has π_n = 0 for all n ≥ 2
  (`vanishing_by_theorem`);
* **not finitely generated**: for most connected sums of 3-manifolds, π_n is not
  finitely generated for any n ≥ 2 (`not_finitely_generated`).

So a reader can trust every group in a record to the extent they trust a
Teocalli computation and the cited theorem that carried it, and the checks say
how far each value was confirmed independently.

## Statuses

Each record covers π_2 … π_16 and gives every degree exactly one status. A
degree is never zero by default.

| status | meaning | has a group |
|---|---|---|
| `computed` | Teocalli's Whitehead tower on this entry's complex | yes |
| `known_by_theorem` | a Teocalli value carried over from another record (or from the record's model) by the theorem in `route.carry_over` | yes |
| `vanishing_by_theorem` | π_n = 0 by the theorem in `route` (aspherical, or contractible) | yes, 0 |
| `not_finitely_generated` | π_n is not finitely generated, by the theorem in `route` | no |
| `over_budget` | the computation, or the one it would be carried from, ran out of time or memory (`limit`) | no |
| `not_computed` | not reached, or no route computes it (the reason is in the degree or in `route`) | no |

Precedence, per degree: `computed` > `known_by_theorem` > `over_budget` /
`not_computed`. If a degree is both computed and carried over, the computed
value is recorded and the carried value becomes a check (`carry_over`). Past
the source's reach, a carried degree inherits the source degree's status and
reason.

Over the release:

<!-- homotopy-report:statuses -->
| status | degrees |
|---|---:|
| `computed` | 135 |
| `known_by_theorem` | 233 |
| `vanishing_by_theorem` | 1110 |
| `not_finitely_generated` | 810 |
| `over_budget` | 58 |
| `not_computed` | 729 |
| **all** | **3075** |
<!-- /homotopy-report:statuses -->

## Routes

Each entry takes exactly one route. The route is chosen from the entry's
`topological_type`, its homology record and its π_1 gate result
(`homotopy/HomotopyRecords.jl`, `route`). The export refuses an entry that no
rule covers, or whose gate contradicts the route its type implies: the computed
route needs a trivial π_1, the others a nontrivial one.

<!-- homotopy-report:routes -->
| route | kind | entries | examples |
|---|---|---:|---|
| Whitehead tower (Teocalli.jl) | `computed` | 26 | (S^2xS^2)#(S^2xS^2), CP^2, CP^2#(S^2xS^2), CP^2#-CP^2, … |
| universal cover ∨_2 S^2 | `model` | 1 | M(Z/3,1) |
| universal cover ∨_3 S^2 | `model` | 1 | M(Z/4,1) |
| universal cover ∨_62 S^2 | `model` | 1 | Matching(7) |
| universal cover S^2 | `carry` | 1 | RP^2 |
| universal cover S^2 × R | `carry` | 4 | RP^2xS^1, RP^3#RP^3, S^2twistS^1, S^2xS^1 |
| universal cover S^2 × S^3 | `carry` | 1 | S^2 x Poincare sphere |
| universal cover S^3 | `carry` | 26 | L(10,1), L(10,3), L(3,1), L(4,1), … |
| universal cover S^3 × R | `carry` | 2 | S^3twistS^1, S^3xS^1 |
| universal cover S^4 | `carry` | 1 | RP^4 |
| universal cover S^5 | `carry` | 1 | RP^5 |
| aspherical (2-complex, free π_1) | `vanishing` | 2 | Chessboard(3,3), Matching(6) |
| aspherical (E^3 geometry) | `vanishing` | 10 | B2, B3, B4, G2, … |
| aspherical (H^2 × R geometry) | `vanishing` | 12 | N_10 x S^1, N_3 x S^1, N_4 x S^1, N_5 x S^1, … |
| aspherical (H^3 geometry) | `vanishing` | 21 | Weber-Seifert space, hyperbolic vol 0.94270736, hyperbolic vol 0.98136883, hyperbolic vol 1.01494161, … |
| aspherical (Nil geometry) | `vanishing` | 5 | Nil_Oo1_1, Nil_Oo1_2, Nil_Oo1_3, Nil_Oo1_4, … |
| aspherical (SL_2 geometry) | `vanishing` | 6 | Sigma(2,3,7), Sigma(2,5,7), Sigma(3,4,5), Sigma(3,4,7), … |
| aspherical (S^1) | `vanishing` | 1 | S^1 |
| aspherical (graph) | `vanishing` | 1 | Matching(5) |
| aspherical (surface) | `vanishing` | 13 | Klein bottle, N_3, N_4, N_5, … |
| contractible | `vanishing` | 2 | S^0, point |
| not finitely generated | `nfg` | 54 | (S^2twistS^1)#10, (S^2twistS^1)#11, (S^2twistS^1)#12, (S^2twistS^1)#13, … |
| not computed | `not_computed` | 6 | HMT_16, HMT_32, HMT_4, HMT_8, … |
| not computed (heavy) | `heavy` | 6 | AG_5_3, Hom_C5_K5, Hom_C6_compl_K5, Hom_n9_655_compl_K4, … |
| **all** | | **204** | |
<!-- /homotopy-report:routes -->

* **Whitehead tower (`computed`).** These are the simply connected entries.
  Teocalli's `homotopy_groups` runs on the contractible model of the canonical
  facets (see [How the values were computed](#how-the-values-were-computed)).
  Past its own reach, four kinds of entry take carried-over values:
  * CP^2 from S^5 for k ≥ 3 (the Hopf fibration S^1 → S^5 → CP^2);
  * S^2×S^2, CP^2#CP^2 and CP^2#−CP^2 from S^2 ⊕ S^3 for k ≥ 3 (Duan and
    Liang: a simply connected closed 4-manifold with b_2 = 2 has the π_k of
    S^2 × S^3);
  * S^3×S^2 from S^3 ⊕ S^2 (products);
  * HP^2 from π_{k−1}(S^3) for 3 ≤ k ≤ 10 (S^3 → S^11 → HP^2).
* **Universal cover (`carry`).** A covering map induces isomorphisms on π_n for
  n ≥ 2. The values come from the record of the cover:
  * spherical 3-manifolds, RP^3 and the Poincaré sphere, from S^3;
  * S^3×S^1 and S^3twistS^1 (cover S^3 × R ≃ S^3), from S^3;
  * RP^2 and the four S^2 × R manifolds (S^2×S^1, S^2twistS^1, RP^2×S^1,
    RP^3#RP^3), from S^2;
  * RP^4 from S^4, and RP^5 from S^5;
  * S^2 × Poincaré sphere (cover S^2 × S^3), from S^3×S^2.
* **Model of the universal cover (`model`).** A two-complex whose gate
  presentation simplifies to ⟨a | a^q⟩ has π_1 = Z/q. The universal cover of a
  finite 2-complex X with finite π_1 = G is a simply connected 2-complex with
  χ = |G|·χ(X), hence ≃ ∨_r S^2 with r = q·χ(X) − 1. Teocalli runs on a model,
  r copies of ∂Δ^3 glued at a vertex. The record stores the model's facets and
  their SHA-256, and the model's run (`model.degrees`), and carries its values
  over. This route covers M(Z/3,1) (r = 2), M(Z/4,1) (r = 3) and Matching(7)
  (π_1 = Z/3, χ = 21, r = 62).
* **Aspherical (`vanishing`).** The universal cover is contractible:
  * a graph has a tree as universal cover;
  * a connected 2-complex whose π_1 the gate certifies free (its final
    presentation has no relators) and with H_2 = 0. Here π_2 = H_2 of the
    universal cover is a finitely generated projective Z[F]-module: the
    cellular chain complex of the cover splits, since Z has projective
    dimension 1 over Z[F]. By Bass (1964) it is free, of rank
    rank H_2(X) = 0, so X ≃ ∨S^1. The rule goes by the certificate and the
    homology record, not by name, and it checks χ = 1 − b_1. It covers
    Chessboard(3,3) (b_1 = 4, χ = −3) and Matching(6) (b_1 = 16, χ = −15);
  * a closed surface other than S^2 and RP^2 has R^2;
  * closed 3-manifolds with E^3, Nil, H^2 × R or H^3 geometry have R^3
    (Scott 1983);
  * the Brieskorn spheres Σ(p,q,r) with 1/p + 1/q + 1/r < 1 have the
    universal cover of SL(2,R) as geometry (Milnor 1975). The inequality is
    checked from the entry's name.
* **Contractible (`vanishing`).** The point, and each component of S^0, is a
  single vertex.
* **Not finitely generated (`nfg`).** These are the 54 connected sums of
  3-manifolds. π_1 = G_1 * G_2 with both factors nontrivial and not
  Z/2 * Z/2, so the universal cover is ≃ ∨_∞ S^2. By Hilton–Milnor it has
  infinitely many basic products of weight n − 1, each contributing
  π_n(S^n) = Z. The summands are read from the entry's name, which must name
  at least two and none that is S^3.
* **Not computed.** RP^4#K3 and RP^4#11(S^2xS^2), whose universal covers are
  simply connected 4-manifolds with b_2 = 44 that this release does not compute;
  the two-complexes whose presentation simplifies neither to ⟨a | a^q⟩ nor to
  a free group (HMT_4 … HMT_32, whose final presentations still have 3 to 31
  relators); and the six heavy entries,
  which have no facet cache and no gate result.

Disconnected entries are recorded per component: S^0 has two components, each a
point.

## The π_1 gate

The routes need π_1, and the record carries it. `scripts/homotopy_gate.jl`
reruns `Teocalli.Pi1` on every facet file of the cache. For each entry it
compares the result with the Stage 1a certificate made when the gate was
developed, on:

* the outcome;
* the abelianization, which is also compared with H_1 of the entry's homology
  record, a computation through OSCAR;
* each component's presentation and move hashes, and permutation images;
* `verify_certificate` on both certificates.

All 198 entries match. 28 are trivial and 170 nontrivial, and none is unknown.
Each record embeds the rerun's certificate (`pi1.certificate`), so anyone with
the facets and Teocalli can replay it. It also stores the certificate's SHA-256
over canonical JSON (`pi1.certificate_sha256`) and the comparison
(`pi1.stage1a_comparison`).

## Checks

Each degree Teocalli computed on the entry, and each degree a model computed,
carries `checks`: a name mapped to `{result, expected, statement, …}`, where
`result` is `pass` or `fail`. A check appears only where it has an expected
value. A `fail` blocks the release until it is resolved by hand, and the record
then says which side was wrong.

| check | applies to | expected value |
|---|---|---|
| `kenzo_golden` | degrees Kenzo also computed on the same complex | Kenzo's HOMOTOPY-LIST, reduce and contractible models (`references`); `kenzo_corrected: hurewicz_last_stage` marks a degree where Kenzo returned no group and H_k of its last stage stands in |
| `hurewicz` | simply connected entries, up to the first nonzero H̃_h | π_k = 0 for k < h, π_h ≅ H_h (from the homology record) |
| `contractible` | π_1 = 1 and H̃_* = 0 (derived from the records) | 0 |
| `toda` | π_1 = 1, H̃_* = Z in one degree m ≥ 2 only (≃ S^m) | π_k(S^m) from the sphere table |
| `hilton_milnor` | π_1 = 1, H̃_* free in one degree m ≥ 2 only (≃ ∨_r S^m), and the models | ⊕_w π_k(S^{w(m−1)+1})^{W(r,w)}, with W from Witt's formula |
| `moore` | π_1 = 1, H̃_* = Z/q in one degree m ≥ 2 only (≃ M(Z/q,m)) | π_{m+1} = Γ(Z/q) for m = 2, Z/q ⊗ Z/2 for m ≥ 3 |
| `four_manifold_pi3` | simply connected closed 4-manifolds with b_2 ≥ 1 | Z^{b(b+1)/2 − 1} (J. H. C. Whitehead) |
| `duan_liang` | simply connected closed 4-manifolds with b_2 = 2, k ≥ 3 | π_k(S^2) ⊕ π_k(S^3) from the sphere table |
| `fibration_identity` | CP^2, CP^3, HP^2 | π_k(S^5), π_k(S^7) (k ≥ 3); π_{k−1}(S^3) (3 ≤ k ≤ 10) |
| `product` | S^2×S^2, S^3×S^2 | sums of sphere groups |
| `carry_over` | computed degrees that a carry-over also covers | the carried Teocalli value |

At the entry level, `checks.label` compares the entry's H_1 (and H_2) with what
its topological type implies. For example, L(p,q) has H_1 = Z/p, Σ_g has
Z^{2g}, N_g has Z^{g−1} ⊕ Z/2, a homology sphere has 0, and the S^3-cover route
needs H_2 = 0. The homology release checks only Lutz's published headers, so
this is the only check on these labels.

Closed 4-manifolds are the entries that `records/MANIFEST.tsv` decides are
closed manifolds (its `stiefel_whitney` column is not `-`). The homotopy types
are derived from the records, not asserted: "≃ ∨S^m" holds when π_1 = 1 and H̃_*
is free and concentrated in one degree m ≥ 2, and "contractible" when π_1 = 1
and the space is acyclic.

Over the release:

<!-- homotopy-report:checks -->
| check | pass | fail |
|---|---:|---:|
| `carry_over` | 28 | 0 |
| `contractible` | 15 | 0 |
| `duan_liang` | 11 | 0 |
| `fibration_identity` | 20 | 0 |
| `four_manifold_pi3` | 6 | 0 |
| `hilton_milnor` | 17 | 0 |
| `hurewicz` | 46 | 0 |
| `kenzo_golden` | 118 | 0 |
| `label` | 136 | 0 |
| `moore` | 5 | 0 |
| `product` | 10 | 0 |
| `toda` | 36 | 0 |
| **all** | **448** | **0** |
<!-- /homotopy-report:checks -->

The two reference files these checks read are data, kept in this repository:

* `data/homotopy/sphere-groups.json` is π_d(S^n) for d ≤ 10 from Toda's
  tables. It holds only the cells within the computed reach, plus S^7 up to
  π_10 for CP^3. It passes three self-checks:
  * π_d(S^2) = π_d(S^3);
  * π_d(S^4) ≅ π_{d−1}(S^3) ⊕ π_d(S^7);
  * every cell in the stable range equals its stable stem.

  A transcription error would show up as a failed check.
* `data/homotopy/kenzo-references.json` is Kenzo's values, extracted by
  `scripts/homotopy_kenzo_refs.jl` from the golden files that Teocalli.jl kept
  in `test/golden/kenzo` before its release (Teocalli commit
  94aaac09ea20563928a9fd6606946270c7a77cda; Kenzo commit 7fc399c of
  `miguelmarco/kenzo`). It records each file's name and SHA-256.

## The record

`records/<stem>.homotopy.json`, schema `cohomology-tables/homotopy-record/1`. It
is JSON with sorted keys and a one-space indent, like the other records.

| field | content |
|---|---|
| `schema`, `space`, `topological_type`, `stem` | as in the other records |
| `degrees` | `[2, 16]`, the degrees every component covers |
| `complex`, `source` | copied from the entry's homology record (`facets_sha256` binds the record to the canonical facets) |
| `route` | `kind`, `name`; the `theorem` and `citation` of vanishing, nfg and model routes, or the `reason` of a route that computes nothing; `carry_over` with its `sources` (record files, or `model`), `degrees`, `degree_shift`, `theorem` and `citation` |
| `pi1` | `outcome`, the embedded `certificate`, `certificate_sha256`, `stage1a_comparison`, `method` |
| `components` | one per component (two on S^0); each has `degrees`, keyed "2" … "16" |
| `model` | model route only: `description`, `r`, `q`, `facets`, `facets_sha256`, the model run's `degrees`, `run` |
| `checks` | `label`, the entry-level checks |
| `summary` | `manifest`, the MANIFEST.tsv text; `statuses`, the count of degrees per status |
| `provenance` | `teocalli`: the one Teocalli configuration of the release (commit, Julia, package versions, threads, machine, budget); `runs`: the run's start and end; `kenzo_commits`; `generator` |

The fields of a degree:

* `status`;
* `group` as `{free_rank, torsion}`, with torsion orders ascending, and
  `group_text` (Z^r + Z/m + …);
* for a computed degree: `method`, `stage` and `stage_homology` (the Whitehead
  tower stage and its H_1 … H_k), `cost` (seconds of this degree, cumulative
  seconds of the run, peak resident size), and `checks`;
* for a carried degree: `sources` (`source_record`, `source_degree`,
  `source_status`) and `origin`, the computed degrees the value ultimately
  comes from;
* on a computed entry, a carried degree also has `own`, what the entry's own
  run recorded there;
* for a degree without a group: `reason`, and `limit` (`time` or `memory`)
  where a budget ran out.

The stubs of the six heavy entries have no `complex`, `pi1` or `source`, and
every degree is `not_computed`.

## How the values were computed

### Teocalli.jl

Teocalli.jl is a Julia translation of the parts of Kenzo (Sergeraert, Rubio and
others; modules by Heras and Romero) that the Whitehead tower needs. It is
GPL-3.0-or-later, and was cross-checked against Kenzo 7fc399c and known
theorems. `homotopy_groups` builds the tower one stage per degree, killing all
of π_{k−1} at once with the fibre K(π_{k−1}, k−2). Its groups are typed
throughout, never parsed from printed homology, and it always computes H_k of
the last stage. Each record's `provenance.teocalli.commit` names the commit
that every value of the release was computed with. The export refuses a run
from any other commit, or from a tree with uncommitted changes.

### Runs

The environment `homotopy/` runs a clone of Teocalli.jl that
`homotopy/pin_teocalli.sh` checks out at one fixed commit in `cache/teocalli`,
so later commits there cannot change a run. `scripts/homotopy_batch.jl` runs
the jobs one at a time. Each job is a separate process
(`scripts/homotopy_run.jl`) with:

* `--heap-size-hint=12G`, 8 threads;
* Teocalli's cooperative budget of 1800 s and 12 GiB of GC heap;
* an 18 GiB cap on its resident size (`homotopy/rsscap.jl`), past which the
  whole process tree is killed and the degree in progress becomes
  `over_budget`;
* a hard cap of 2100 s.

Every finished degree is streamed to `cache/homotopy/runs/<stem>.jsonl`, so a
killed run keeps the degrees it finished.

Memory ended 28 of this release's 29 runs; only SumComplex(5,[0,1,3]) reached
π_16. Teocalli's own budget stopped 13 of them. The other 15, Chessboard(4,4)
and rand2_n25 among them, were killed at the 18 GiB resident cap partway through
a degree. No run reached the time limit. Either way, the record says
`over_budget` with `limit: memory` from that degree on.

**Known limitation of Teocalli.jl v0.1.0.** Its `ResourceBudget` bounds the
Julia GC heap, not the resident memory of the process. In these 15 runs the
resident size grew well past the heap (CP^2#CP^2, for instance, was at 15.7 GiB
resident against 9.2 GiB of heap at its last finished degree), so the budget
did not stop them. That is not the intended behaviour. The external 18 GiB cap
is what bounds memory in this release, and the pin stays at 4e67d5a.

The model is always the contractible
one: the quotient of the canonical complex by a contractible subcomplex, which
is reduced.

<!-- homotopy-report:computed -->
| space | π_2 … π_k (Teocalli on the entry) | computed through | stopped by | carried over beyond |
|---|---|---:|---|---|
| (S^2xS^2)#(S^2xS^2) | Z^4, Z^9 | 3 | over_budget (memory) |  |
| CP^2 | Z, 0, 0, Z, Z/2, Z/2, Z/24 | 8 | over_budget (memory) | π_9 = Z/2 (from S^5) |
| CP^2#(S^2xS^2) | Z^3, Z^5, Z^5 + (Z/2)^5 | 4 | over_budget (memory) |  |
| CP^2#-CP^2 | Z^2, Z^2, (Z/2)^2, (Z/2)^2 | 5 | over_budget (memory) | π_6 = (Z/12)^2, π_7 = (Z/2)^2 (from S^2, S^3) |
| CP^2#CP^2 | Z^2, Z^2, (Z/2)^2, (Z/2)^2, (Z/12)^2 | 6 | over_budget (memory) | π_7 = (Z/2)^2 (from S^2, S^3) |
| CP^3 | Z, 0, 0, 0, 0, Z, Z/2, Z/2, Z/24 | 10 | over_budget (memory) |  |
| Chessboard(4,4) | Z^15, Z^120 | 3 | over_budget (memory) |  |
| HP^2 | 0, 0, Z, Z/2, Z/2, Z/12, Z/2 | 8 | over_budget (memory) |  |
| Hom_C6_compl_K5_small | Z^58 | 2 | over_budget (memory) |  |
| K3 | Z^22 | 2 | over_budget (memory) |  |
| M(Z/11,2) | Z/11, Z/11 | 3 | over_budget (memory) |  |
| M(Z/5,2) | Z/5, Z/5, 0, Z/5, Z/5 | 6 | over_budget (memory) |  |
| M(Z/7,3) | 0, Z/7, 0, 0, Z/7, 0 | 7 | over_budget (memory) |  |
| M(Z/8,4) | 0, 0, Z/8, Z/2, (Z/2)^2, Z/2 + Z/4 + Z/16 | 7 | over_budget (memory) |  |
| M(Z/9,2) | Z/9, Z/9, 0 | 4 | over_budget (memory) |  |
| NotIConnected(5,2) | 0, 0, 0, Z^6, (Z/2)^6, (Z/2)^6 | 7 | over_budget (memory) |  |
| S^2 | Z, Z, Z/2, Z/2, Z/12, Z/2 | 7 | over_budget (memory) |  |
| S^2xS^2 | Z^2, Z^2, (Z/2)^2, (Z/2)^2, (Z/12)^2 | 6 | over_budget (memory) | π_7 = (Z/2)^2 (from S^2, S^3) |
| S^3 | 0, Z, Z/2, Z/2, Z/12, Z/2 | 7 | over_budget (memory) |  |
| S^3xS^2 | Z, Z^2, (Z/2)^2, (Z/2)^2, (Z/12)^2 | 6 | over_budget (memory) | π_7 = (Z/2)^2 (from S^3, S^2) |
| S^4 | 0, 0, Z, Z/2, Z/2, Z + Z/12, (Z/2)^2 | 8 | over_budget (memory) |  |
| S^5 | 0, 0, 0, Z, Z/2, Z/2, Z/24, Z/2 | 9 | over_budget (memory) |  |
| S^6 | 0, 0, 0, 0, Z, Z/2, Z/2, Z/24, 0 | 10 | over_budget (memory) |  |
| SumComplex(5,[0,1,3]) | 0 in every degree | 16 | the cap n = 16 |  |
| Wu manifold | Z/2, Z/4, 0, Z + Z/2 | 5 | over_budget (memory) |  |
| rand2_n25 | Z^475 | 2 | over_budget (memory) |  |
<!-- /homotopy-report:computed -->

The budget, not the method, sets these limits. The cost grows quickly with the
degree: the groups of the tower's fibres, and so the effective complexes, grow
with every stage killed.

### Ablation: the optimisations change no value

Teocalli makes several choices for speed that should not change any group.
`scripts/homotopy_ablation.jl` tests this by running every entry on the
computed route again, under the same memory rule, with one choice switched
off or changed (`homotopy/ablation_configs.jl`):

| configuration | what changes |
|---|---|
| `route_summand` | Kenzo's route: one stage per cyclic summand, instead of one stage per degree with the product fibre |
| `model_reduce` | the reduce model (a spanning tree collapsed), instead of the quotient by a greedy contractible subcomplex |
| `no_bypass` | the bottom perturbation computed on every generator (`Teocalli.BYPASS[] = false`) |
| `serial` | one thread: no parallel regions, no locks on the shared tables |
| `memo_tight` | memo tables that stop storing after 64 results unless each is hit once per 64, and shed at any size, so results are recomputed rather than reused |

Each degree an ablated run computes is compared with the group in the
record. A degree the run does not reach is reported, not compared.

For this release, all 26 computed entries ran under each of the five
configurations, with a 600 s budget each. Each entry went up to the last
degree that its record run had finished within 60 s (`--quick 60`), which
gives 123 degrees per configuration, from π_2 up to π_16 of
SumComplex(5,[0,1,3]):

- **No group differs from its record.** All five configurations agree on all
  123 degrees, except one degree on the summand route: π_3 of
  Chessboard(4,4) (Z^120) ran out of time there and was not compared.
- The summary and the table of all 615 (configuration, entry, degree) rows
  (614 compared, all agreeing, and the one not reached) are in
  [`data/homotopy/ablation/`](../data/homotopy/ablation/).

This shows that the record values do not depend on these optimisations. It
does not show that the method is right: every configuration runs the same
effective-homology machinery. The checks above and the Kenzo references do
that work.

## Reproducing

The facet cache `cache/canonical/` is needed (see the README's
[Prerequisites](../README.md#prerequisites)), as are a Teocalli.jl checkout,
the directory of its Stage 1a π_1 certificates (`results/pi1`) and Julia 1.12.
All Julia runs go through `homotopy/julia.sh`, which keeps every write inside
the repository.

```bash
homotopy/pin_teocalli.sh <commit> <Teocalli.jl>                 # Teocalli.jl at the release commit, in cache/teocalli
homotopy/julia.sh -e 'using Pkg; Pkg.resolve()'                 # the environment, offline
homotopy/julia.sh scripts/homotopy_gate.jl --pi1 <pi1 dir>      # the π_1 gate, rerun and compared
homotopy/julia.sh scripts/homotopy_batch.jl                     # the Teocalli runs (hours; one at a time)
homotopy/julia.sh scripts/homotopy_export.jl --pi1 <pi1 dir>    # records/*.homotopy.json
julia --project=FpKernel scripts/homotopy_manifest.jl           # the two MANIFEST.tsv columns
julia --project=FpKernel scripts/homotopy_report.jl             # the tables of this document and the README
julia --project=FpKernel homotopy/test/test_homotopy_records.jl # the release test
homotopy/julia.sh scripts/homotopy_ablation.jl --quick 60 --seconds 600   # the ablation (hours; one run at a time)
```

`homotopy_export.jl --check` compares with `records/` instead of writing, and
`homotopy_manifest.jl --check` and `homotopy_report.jl --check` do the same for
their outputs. The release test needs only `records/` and `data/`, so CI runs
it. It checks that:

* there is one record per entry;
* every record regenerates byte for byte from the inputs the records
  themselves store (Teocalli's degrees, the Kenzo references, the
  certificates). Routes, carry-overs, checks, labels, summaries and hashes are
  all derived again;
* every recorded group traces back to a computed degree;
* no check fails;
* the sphere table passes its self-checks;
* the MANIFEST columns hold the records' values;
* every Kenzo reference matches `data/homotopy/kenzo-references.json`.

## What is not covered

* π_n beyond the budget's reach (the table above), and every degree carried
  from it.
* π_1 itself, beyond the gate's certificate of (non)triviality.
* Universal covers other than those listed. RP^4#K3 and RP^4#11(S^2xS^2) are
  examples.
* The HMT two-complexes, whose gate presentations keep their relators, so
  π_1 is neither certified free nor reduced to a cyclic group.
* Rational homotopy (Stage 2 of the plan) and H_*(ΩX), for later releases.

## References

* A. Hatcher, *Algebraic Topology*, Cambridge University Press, 2002.
* H. Toda, *Composition Methods in Homotopy Groups of Spheres*, Annals of
  Mathematics Studies 49, Princeton University Press, 1962.
* P. Scott, The geometries of 3-manifolds, *Bull. London Math. Soc.* 15 (1983)
  401–487.
* J. Milnor, On the 3-dimensional Brieskorn manifolds M(p,q,r), in *Knots,
  Groups, and 3-Manifolds*, Annals of Mathematics Studies 84 (1975) 175–225.
* J. Milnor, A unique decomposition theorem for 3-manifolds, *Amer. J. Math.*
  84 (1962) 1–7.
* P. J. Hilton, On the homotopy groups of the union of spheres, *J. London
  Math. Soc.* 30 (1955) 154–172.
* J. H. C. Whitehead, A certain exact sequence, *Ann. of Math.* 52 (1950)
  51–110.
* H. Duan and C. Liang, Circle bundles over 4-manifolds, *Arch. Math.* 85
  (2005) 278–282, doi:10.1007/s00013-005-1214-4, arXiv:math/0502469.
* H. Bass, Projective modules over free groups are free, *J. Algebra* 1 (1964)
  367–373.
* F. Sergeraert, J. Rubio and others, Kenzo; the fork
  <https://github.com/miguelmarco/kenzo>, commit 7fc399c.
