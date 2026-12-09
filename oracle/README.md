<!--
SPDX-FileCopyrightText: 2026 Wern Juin Gabriel Ong
SPDX-License-Identifier: GPL-3.0-or-later
-->

# `oracle/`: an independent check of the Steenrod squares

`sq_oracle.py` recomputes Sq^k over F_2 for every space with a ring record. It
works from the canonical facet text and the `records/<stem>.F2.json` ring
record, and gives the results in the basis that record names. It is the p = 2
cross-check of `FpKernel`: the Sq matrices in FpKernel's Steenrod records
(`<stem>.F2.steenrod.json`) are accepted only if they agree with these exactly.

It is independent by construction:

- **No shared code.** It is written from the mathematics alone (the cup-i
  formula below and the plan's conventions) and does not read `FpKernel/` or
  the Julia exporter.
- **No dependencies.** It uses only the Python standard library, and runs
  under `python3 -I`.
- **A different evaluation.** Sq^k x is evaluated one simplex at a time: for
  every (n+k)-face σ, it sums over the subsets U of Medina-Mardones' formula.
  FpKernel instead pairs up faces of the representative's support. Both
  evaluate the same formula, so their matrices must agree exactly.

The oracle covers p = 2 only. Of odd p, the Steenrod records say in their
`method.P.independence` that the correctness of P^k rests on the tests in
`FpKernel/test/test_powers.jl` (P^1 y = y^3 on CP^3; P^1 an isomorphism
H^4 -> H^8 on HP^2; the suspensions of CP^3 and HP^2 and the double
suspension of CP^3, which fixed the sign) and, where one applies, on the
mathematical checks in the records (their `checks` field), not on this
oracle.

That was written before the odd primes had an oracle of their own.
`odd_oracle.py` (see [The odd-p oracle](#the-odd-p-oracle-odd_oraclepy)
below) recomputes β and P^k at p = 3, 5, 7, 11 from the definitions and the
Kaufmann–Medina-Mardones formula. So the normalisations that the records' own
checks cannot see now have a second route: the scale of β, and the sign of
P^1 on HP^2.

## Running

Run it from the repository root, with Python 3.9 or later and the standard
library only (tested with 3.12.4 and 3.9.6). `-B` keeps Python from writing
bytecode (`__pycache__/`) into the repository.

Its output is not meant to be committed. Below, `WORK` is a directory outside
the repository, such as a scratch directory.

```sh
# one space, in the basis its ring record names
python3 -I -B oracle/sq_oracle.py --facets cache/canonical/<stem>.txt \
    --record records/<stem>.F2.json --out "$WORK/<stem>.json"

# one complex without a record: in its own basis (for experiments and tests)
python3 -I -B oracle/sq_oracle.py --facets some_complex.txt --out "$WORK/some_complex.json"
```

Other options:

- `--stems a,b,c`: a subset of stems, for `--all` or `--compare`.
- `--stem`: the stem written into a single space's output. By default it is
  the facet file's name without `.txt`.
- `--no-check-products`: skip the Alexander–Whitney recheck of the structure
  constants.
- `--face-order`: lex, revlex (the default), colex or revcolex. The results do
  not depend on it.

### Checking FpKernel's Steenrod records

The check has three steps:

```sh
# 1. The oracle over every ring record: WORK/oracle/<stem>.json for each of
#    the 198 stems, and WORK/oracle/summary.json
python3 -I -B oracle/sq_oracle.py --all --cache cache/canonical --records records \
    --out "$WORK/oracle"

# 2. FpKernel's records at p = 2, exported outside the repository. Skip this
#    step once the release has put them in records/, and pass
#    --steenrod records to step 3.
julia --project=FpKernel scripts/export_steenrod.jl --out "$WORK/steenrod" --p 2 \
    --report "$WORK/steenrod_report.tsv"

# 3. The comparison, stem by stem
python3 -I -B oracle/sq_oracle.py --compare "$WORK/oracle" --steenrod "$WORK/steenrod" \
    --out "$WORK/compare.json"
```

**Step 1** prints one line per space on stderr
(`pass  <stem>  ops=<n> nonzero=<n> t=<seconds>s`). It then prints this line on
stdout and exits with 0:

```
198/198 spaces pass, 0 failed; 1810 operations (331 non-zero); <seconds> s; summary in WORK/oracle/summary.json
```

**Step 3** prints this line and exits with 0:

```
compare: {'agree': 198, 'disagree': 0, 'missing': 0, 'oracle_failed': 0}; 1810 Sq entries agree; written to WORK/compare.json
```

If a stem does not agree, step 3 first lists it on stderr, with its status
(`disagree`, `missing` or `oracle_failed`) and the problems found, and the exit
status is 1. Comparing with `records/` before the release, for example, lists
all 198 stems as `missing`.

Exit codes:

| exit code | single space | `--all` | `--compare` |
|---|---|---|---|
| 0 | it passed | every space passed | every stem agrees |
| 1 | – | a space failed, or `--stems` names a stem with no ring record | a stem disagrees, is missing or failed in the oracle, or no stem was compared |
| 2 | a check failed (nothing is written), or a usage error | a usage error | a usage error |

## Method

**Complex.** The facet text is the format in `docs/CANONICALIZATION.md`:
0-based labels, one facet per line, no trailing newline. The oracle parses it
strictly, generates every face, and indexes each degree. A cochain over F_2 is
a Python `int` used as a bitset over face indices.

**Linear algebra.** Column j of δ^d is the bitset of the (d+1)-faces that
contain face j, since (δα)(σ) = Σ_i α(d_i σ) over F_2.

- Each B^d = im δ^(d−1) is put in echelon form, with the pivot at the largest
  index.
- Clearing skips any column of δ^d whose index is a pivot of B^d: δ^d kills
  that pivot's vector, so the column is a combination of columns with smaller
  index.
- dim H^d = f_d − rank δ^d − rank δ^(d−1), from the oracle's own ranks.

**Stored basis.** A cocycle has a unique normal form modulo B^d: no bit set at
any pivot of B^d.

- The stored representatives are reduced to normal form, then against each
  other. Each reduced vector carries the combination of *stored*
  representatives it equals.
- `coords(z)` reduces the normal form of z against those vectors, and so
  returns coordinates in the stored basis.

**Steenrod squares** (Medina-Mardones, arXiv:2105.08025, Def. 7). Let U =
{u_1 < … < u_(N−i)} ⊆ {0..N}, with j counted from 1. Set U^0 = {u_j : u_j ≡ j
(mod 2)} and U^1 = U ∖ U^0. Then

- Δ_i[0..N] = Σ_U d_(U^0)[0..N] ⊗ d_(U^1)[0..N], where d_V deletes the
  vertices at the positions in V;
- for |x| = n, Sq^k x = x ∪_(n−k) x. On an (n+k)-simplex σ this is
  (Sq^k x)(σ) = Σ x(d_(U^0)σ) · x(d_(U^1)σ), summed over |U| = 2k with
  |U^0| = |U^1| = k.

The oracle evaluates this on every (n+k)-face of the complex. It does so for
each basis class x ∈ H^n and each k = 1..n with n + k ≤ dim.

Separately, it computes x ∪ x by the plain Alexander–Whitney formula
(a ∪ b)(v_0..v_(p+q)) = a(v_0..v_p)·b(v_p..v_(p+q)), and requires
Sq^n x = x ∪ x as cochains.

## Checks (fail closed)

A space produces operations only if every check passes. Otherwise the oracle
reports the check that failed and the reason, and no operations.

| check | what it requires |
|---|---|
| `record_coefficients` | the record is over `F_2` |
| `facets_sha256` | sha256 of the facet file bytes equals `complex.facets_sha256` |
| `facet_text_canonical` | the text is canonical: sorted facets, labels 0..n−1, maximal facets, no trailing newline |
| `complex_matches_record` | the dimension and f-vector equal the record's |
| `record_shape`, `representative_faces`, `representative_coefficients` | the representatives are well formed: sorted faces of the complex, no repeated face, residues `0`/`1` |
| `representatives_are_cocycles` | δz = 0 for every stored representative |
| `representative_count` | each degree has as many representatives as dim H^d computed here |
| `representatives_independent` | the representatives are independent modulo B^d |
| `stored_basis_coordinates` | each representative has its unit vector as coordinates |
| `images_are_cocycles` | every Sq^k x is a cocycle |
| `sq_top_equals_aw_square` | Sq^n x = x ∪ x on cochains (Alexander–Whitney) |
| `sq_top_equals_stored_square` | the coordinates of Sq^n x equal the stored square in `structure_constants` |
| `structure_constants_shape` | the structure constants are well formed (integer degrees in 0..dim, indices in range, residues `0`/`1`) and their labels match `basis_labels` |
| `structure_constants_aw` | every stored structure constant is reproduced by Alexander–Whitney from the stored representatives (skip with `--no-check-products`) |

A failure can also name `facet_file` or `ring_record` (a file that cannot be
read), `facet_text` (the text does not parse), or `exception` (an unexpected
error, reported with its traceback).

Six F_2 records have `structure_constants_complete` false: HMT_32,
Hom_C6_compl_K5_small, (S^2xS^1)#20, (S^2twistS^1)#20, Sigma_26 and
rand2_n25. They store no structure constants. On them
`structure_constants_shape` passes on the empty list, while
`sq_top_equals_stored_square` and `structure_constants_aw` are
`not_applicable`, and say so.

## Output

`<stem>.json` holds one space that passed:

| field | content |
|---|---|
| `schema` (`cohomology-tables/sq-oracle/1`), `stem`, `space`, `p` (= 2), `oracle_version`, `status` (`pass`) | identity of the run |
| `basis` | `stored`, or `own` without a record |
| `ring_record` | `{file, sha256}` of the ring record bytes, which binds the basis; `null` in own-basis mode |
| `facets` | `{file, sha256}` |
| `dimension`, `f_vector`, `dim_H_F2` | the complex and its cohomology |
| `operations` | one entry per source class for every (n, k) above, sorted by (n, k, index), zero images included |
| `n_operations`, `n_nonzero_operations` | their number, and how many have a non-zero image |
| `validation` | check name → `pass` / `not_applicable` |
| `validation_notes` | counts and reasons |
| `method`, `provenance` | formulas, the sha256 of `sq_oracle.py`, the Python version |
| `timings` | seconds per phase |

In own-basis mode the output also has `basis_labels` and `representatives`.

Each entry of `operations` has the shape

```json
{"op": "Sq", "k": 1, "a": {"degree": 1, "index": 1, "label": "x1"},
 "image_degree": 2, "coefficients": ["1"]}
```

Coefficients are in the stored basis of H^(n+k), and are `[]` when that group
is 0.

`<stem>.FAILED.json` replaces it for a space that fails. It has no
`operations`, and gives `failed_check`, `error` and the checks so far.

`summary.json` gives counts, every failure, and one row per stem.

`--compare ORACLE_DIR` reads `ORACLE_DIR/summary.json`. For each stem the
oracle passed, it reads `<stem>.F2.steenrod.json` from the `--steenrod`
directory. A stem agrees only if all of the following hold:

- the record is bound to the same ring record as the oracle's output (the
  same `ring_record` file and sha256);
- its coefficients are `F_2`;
- its Sq entries, keyed by (degree, k, index), are exactly the oracle's: none
  missing or extra, and for each the same image degree, label and
  coefficients.

Entries for other operations are ignored. With `--out`, the comparison is
also written as JSON: the counts, `all_agree`, `n_sq_entries_agreeing`, and one
row per stem with its status and any problems.

## Tests

```sh
python3 -I -B oracle/test_sq_oracle.py
```

The tests use only complexes built by code; no record or cache file is read.
The whole suite runs in under a second. It covers:

- **The cup-i coproduct.**
  - Δ_0 is the Alexander–Whitney diagonal on [0..N] for N ≤ 6.
  - Restricted to bidegree 2⊗2, Δ_1[0..3] is (0,2,3)⊗(0,1,2) + (0,1,3)⊗(1,2,3).
    This is ComCH's docstring vector.
  - The term counts are C(N+1, N−i).
  - On random cochains, the operations satisfy the cup-i coboundary identity
    δ(a ∪_i b) = δa ∪_i b + a ∪_i δb + a ∪_(i−1) b + b ∪_(i−1) a.
- **The cochain level.** Sq^0 = id, and Sq^n x = x ∪ x.
- **Known spaces.**
  - Kühnel's RP^n for n = 2, 3, 4 (ported from `src/spaces.jl`):
    Sq^j x^k = C(k, j) x^(k+j), and x^k generates H^k.
  - The boundaries of simplices (S^1 … S^6) have no non-zero Sq, and Sq^k of
    a coboundary is a coboundary there.
  - For the suspension of RP^2 (two cone points ordered after K),
    Sq^1(σx) = σ(x²), both on cochains and in H^3.
- **The linear algebra.**
  - Ranks with clearing equal ranks without it, in all four face orders.
  - The normal form modulo B^d is unique.
- **The stored-basis gate,** on a synthetic record for RP^2 ⊔ RP^2 with a
  non-trivial basis change.
  - Coordinates come out in the stored basis.
  - They do not depend on the face order.
  - Shifting a representative by a coboundary changes nothing.
  - Each of the following fails closed: a wrong hash, a trailing newline, a
    non-cocycle, dependent representatives, a coboundary representative, a
    wrong count, a bad coefficient, an unknown face, a wrong stored square,
    a structure constant whose degree is negative or not an integer.
- **The CLI,** run as a subprocess: single-space mode, own-basis mode, the
  batch with one failing space, and `--compare` on synthetic Steenrod records.

## Performance

These figures are from a single core on an Apple-silicon laptop:

- The batch over all 198 ring records takes about 1.5 s in total, including
  the product recheck.
- The largest input, S^2 × Poincaré sphere (33,296 faces), takes about 0.1 s.
- The most expensive space is `Hom_C6_compl_K5_small`, at about 0.1 s. Its 58
  classes in H^2 each need a pass over the 3- and 4-faces.

Elimination is cheap because nearly every column becomes a pivot without any
reduction. With the default order, the most XOR steps any space needs is
7,876 (`HMT_32`), and the whole catalogue needs about 56,000.

## The odd-p oracle (`odd_oracle.py`)

`odd_oracle.py` recomputes the Bockstein β and the reduced powers P^k over
F_p, for p = 3, 5, 7 and 11. Like `sq_oracle.py`, it works from the canonical
facet text and the ring record `records/<stem>.F<p>.json`, and gives its
results in the basis that record names. It is the odd-p cross-check of the β
and P matrices in FpKernel's `<stem>.F<p>.steenrod.json`.

### Independence

- **No shared code.** It was written from the definitions and the literature:
  the definition of β, and Kaufmann and Medina-Mardones, "Cochain level
  May–Steenrod operations" (Forum Math. 33 (2021), arXiv:2010.02571), with
  May's constants (May, "A general algebraic approach to Steenrod
  operations", 1970). From the repository it took only the record formats and
  the conventions in `docs/STEENROD.md` and `docs/CANONICALIZATION.md`. It
  does not read `FpKernel/`, the Julia exporter, `scripts/steenrod_chains.py`
  or ComCH's tables in `data/steenrod_chains/`.
- **Its own sign conventions, checked rather than copied.** The surjection
  operad's boundary, its C_p action and the sign of the interval cut were
  fixed here. They were checked for consistency while the oracle was written
  (ψ a chain map, the cut a C_p-equivariant chain map, the suspension
  identity), not by the repository's tests, which check the oracle's outputs
  (see [Tests](#tests-1)). The normalising constant of P^k is May's.
- **No dependencies.** It uses only the Python standard library, and runs
  under `python3 -I -B`.
- **Shared with `sq_oracle.py`:** the facet parser, the stored-basis
  machinery (generalised from bitsets to sparse vectors mod p), the CLI shape
  and the JSON writer.

### Method

**Linear algebra.** This is the method of `sq_oracle.py`, carried out over
F_p.

- A cochain is a sparse dict {face index: residue}.
- The coboundary is (δα)(σ) = Σ_i (−1)^i α(d_i σ).
- B^d is put in echelon form, with the pivot at the largest index and pivot
  coefficient 1, and with clearing.
- Coordinates are taken in the stored basis: normal form modulo B^d, then
  reduction against the stored representatives, each reduced vector carrying
  the combination of stored representatives it equals.

**β.** β is the connecting map of 0 → Z/p → Z/p² → Z/p → 0, computed from its
definition:

1. Lift the stored representative x (residues 0 … p − 1) to an integer
   cochain X.
2. Take the integer coboundary δX, with the sign above.
3. Require p | δX.
4. Set βx = [(δX)/p mod p], with no further sign.

The same is done with the symmetric lift (residues in −(p−1)/2 … (p−1)/2),
and both lifts must give the same coordinates. The records' own checks
(rank, ββ = 0, derivation) are blind to replacing β by λβ, so the scale of β
comes from this definition alone.

**P^k.** The chain level comes from Kaufmann–Medina-Mardones, Def. 18. They
define a C_p-equivariant chain map ψ : W(p) → X(p), from the minimal
resolution to the surjection operad:

- W(p) has ∂e_(2m+1) = T e_(2m) and ∂e_(2m) = N e_(2m−1), with T = ρ − 1
  and N = 1 + ρ + … + ρ^(p−1).
- ψ(e_0) = (1, 2, …, p), ψ(e_(2m+1)) = h T ψ(e_(2m)) and
  ψ(e_(2m)) = h N ψ(e_(2m−1)).
- h = s + i s π + … + i^(p−1) s π^(p−1). Here s prepends 1 (and is 0 on a
  sequence that starts with 1); i prepends 1 and raises the other values by
  1; and π deletes a single 1 and lowers the other values (0 unless 1 occurs
  once).
- ρ relabels a ↦ a + 1 (mod p).

The signs in X(p) follow the Koszul convention. A surjection u is the top
generator of the tensor product, in value order, of the normalised chains on
Δ^(|u⁻¹(a)|−1).

- The boundary deletes the i-th occurrence (counted from 0) of the value a,
  with sign (−1)^(i + Σ_(b<a)(|u⁻¹(b)| − 1)).
- A relabelling carries the Koszul sign of permuting those factors.

A surjection u acts on the standard N-simplex by the interval cut. For each
0 = j_0 ≤ j_1 ≤ … ≤ j_L = N, interval t is [j_(t−1) … j_t], and the face of
value a is the union of its intervals (the term is zero if a vertex repeats).
The sign is (−1)^e, where e is the sum of:

- the Koszul sign of regrouping the intervals by value, an interval having
  degree l_t = j_t − j_(t−1);
- Σ_(a<b) (m_b − 1)·X_a, where m_a is the number of intervals of value a and
  X_a is the sum of their degrees;
- for each value a, the partial sums l_(a,1) + … + l_(a,i) of its interval
  degrees, for i < m_a. This is the join x∗y of simplices, taken with sign
  (−1)^|x|.

For a degree-n cochain x, D_d(x)(σ) = ⟨x^⊗p, Δ_(ψ(e_d)) σ⟩, with the
Koszul pairing ⟨x_1 ⊗ … ⊗ x_p, c_1 ⊗ … ⊗ c_p⟩ =
(−1)^(Σ_(a<b) |x_b||c_a|) Π x_a(c_a). On even-degree classes that pairing
sign is +1. Then

```
P^k x = (−1)^k · ν(−n) · D_((n−2k)(p−1))(x),
ν(q)  = (−1)^(q(q−1)m/2) · (m!)^q,     m = (p − 1)/2.
```

This is KMM Def. 10 (May's constant ν(q)), written with KMM §6.4's
cohomological indices k = −s and n = −q.

- At p = 3 and k = 1, the constant is +1, −1, −1, +1 for n = 2, 3, 4, 5.
- For |x| = 2k it is +1, and D_0 is the iterated Alexander–Whitney product.

The oracle evaluates P^k one simplex at a time. For the standard
(n + 2k(p − 1))-simplex it builds the terms (c; F_1, …, F_p) with every
dim F_a = n, merging terms that differ only in the order of their factors.
It then sums c·Π x(σ|F_a) over every face σ of that dimension. It computes
every slot with 2k ≤ n and n + 2k(p − 1) ≤ dim, so P^2 and higher are
included when the dimension allows; the catalogue's dimension (at most 8)
allows only P^1 at p = 3.

### Checks (fail closed)

The input checks are those of `sq_oracle.py`, over F_p:

- `record_coefficients` requires one of `F_3`, `F_5`, `F_7` or `F_11`.
- `representative_coefficients` requires the residue strings `"0"` …
  `"p−1"`. A term with coefficient `"0"` is accepted.
- `facets_sha256`, `facet_text_canonical`, `complex_matches_record`,
  `record_shape`, `representative_faces`, `representatives_are_cocycles`
  (mod p), `representative_count`, `representatives_independent`,
  `stored_basis_coordinates`, `structure_constants_shape` and
  `structure_constants_aw` are as in the table above. Products are recomputed
  by Alexander–Whitney mod p.

The operation checks are new:

| check | what it requires |
|---|---|
| `bockstein_lift_divisible` | p divides the integer coboundary of each lifted representative |
| `bockstein_lift_independent` | the 0 … p−1 lift and the symmetric lift give the same β coordinates |
| `beta_beta_zero` | ββ = 0, as a product of the oracle's β matrices |
| `images_are_cocycles` | every βx and P^k x is a cocycle mod p |
| `p_top_equals_aw_power` | P^k x = x^p on cochains for \|x\| = 2k (iterated Alexander–Whitney) |
| `p_top_equals_stored_power` | for \|x\| = 2k, the coordinates of P^k x equal x^p computed from the record's `structure_constants` |

### Output and comparison

- **Batch output.** It writes `<stem>.F<p>.json` (or
  `<stem>.F<p>.FAILED.json`) and `summary.json`, which has per-prime
  totals.
- **Fields.** The fields are those of `sq_oracle.py`, with these changes:
  - `p` is the prime;
  - `dim_H_Fp` replaces `dim_H_F2`;
  - `n_beta` and `n_P` count the entries;
  - `P_slots` lists each (k, n) with its constant.
- **Entries.** They have the records' shape: `{"op": "beta", "k": null, …}`
  or `{"op": "P", "k": k, …}`, with residue strings. They come in the order
  of the records: every β by degree, then P by (k, n), then by source index.
- **Comparison.** `--compare` keys entries by (op, degree, k, index) and
  requires, per (stem, p), the same ring-record binding (file and sha256),
  `coefficients` `F_<p>`, and exactly the same β and P entries. Sq entries
  and other keys are ignored. A disagreement lists every differing entry in
  `differences`.

```sh
python3 -I -B oracle/odd_oracle.py --facets cache/canonical/<stem>.txt \
    --record records/<stem>.F3.json --out "$WORK/<stem>.F3.json"
python3 -I -B oracle/odd_oracle.py --facets some_complex.txt --p 5 --out "$WORK/own.json"
python3 -I -B oracle/odd_oracle.py --all --cache cache/canonical --records records \
    --out "$WORK/odd" [--p 3,5] [--stems a,b]
python3 -I -B oracle/odd_oracle.py --compare "$WORK/odd" --steenrod records \
    --out "$WORK/odd-compare.json"
```

The exit codes are those of `sq_oracle.py`. `--kmax K` restricts P^k to
k ≤ K. On the release records the two commands print:

```
792/792 (space, p) pass, 0 failed; 6564 beta and 2 P entries (61 non-zero); <seconds> s; summary in WORK/odd/summary.json
compare: {'agree': 792, 'disagree': 0, 'missing': 0, 'oracle_failed': 0}; 6564 beta and 2 P entries agree; written to WORK/odd-compare.json
```

The two P entries are P^1 x2 = x6 on CP^3 and P^1 x4 = x8 on HP^2, both at
p = 3. In the stored basis of HP^2, x4·x4 = x8, so P^1 u = +u² for that
generator. The oracle reaches this sign independently: its degree-4 constant
is fixed from P^1 y = y³ on CP^3 through the suspension. When the oracle was
written, it was also checked on the real complexes that [P^1 σy] = σ[y³] in
H^7(ΣCP^3), that [P^1 σ²y] = σ²[y³] in H^8(Σ²CP^3) and that
[P^1 σu] = σ[P^1 u] in H^9(ΣHP^2). Each holds exactly on cochains and is
non-zero in cohomology.

### Tests

```sh
julia --project=FpKernel oracle/test_odd_oracle.jl
```

The tests are in Julia and treat the oracle as a black box: they build every
complex and every ring record in code, write them to a temporary folder, and
run `python3 -I -B oracle/odd_oracle.py` as a subprocess (`PYTHON` names
another interpreter). They load nothing of FpKernel, so the answers they
expect come from the mathematics, not from the code the oracle checks. The
182 tests run in about 10 s, on CI too. They cover:

- **Known spaces** (own-basis mode).
  - On the Moore spaces M(Z/q, n), built as mapping cones of the degree-q map
    S¹ → S¹ and suspended for n = 1, 2, 3 at p = 3, 5, 7: β is an isomorphism
    H^n → H^(n+1) for q = p, and zero for q = p². M(Z/2, 1) is acyclic mod p.
  - Spheres S^1, S^3 and S^6 have no non-zero operation at p = 3 and 5.
- **The stored-basis gate,** on a record for M(Z/3,1) ⊔ M(Z/3,1) with the
  basis (x_b, 2x_a) of H¹ and (w_a, w_a + w_b) of H², where w_c = βx_c is
  computed in the test from the integer coboundary, and the structure
  constants are the test's own Alexander–Whitney products.
  - The oracle's β is (2, 1) and (2, 0) in those coordinates: this pins both
    the scale and the sign of β (β → −β fails it).
  - The same operations in all four face orders; a representative moved by a
    coboundary and a zero-coefficient term change nothing.
- **Thirteen forgeries, each refused** with exit code 2, no output file, and
  the named check failed: a wrong hash, a trailing newline, the wrong
  coefficients field (`F_2`, `Z`, `F_13`, none), a non-cocycle (a dropped
  term or a rescaled term), dependent representatives, a coboundary
  representative, a wrong count, a bad residue (`"3"`, `"-1"`, `"01"`, a
  number), an unknown face, a wrong structure constant, a structure constant
  that is not a residue, and a stored cube a³ ≠ 0 on S² × S⁴ where P¹a = 0
  (`p_top_equals_stored_power`; the honest record passes it).
- **The CLI.**
  - Single-space mode, own-basis mode (and its missing `--p`).
  - A batch with one failing space.
  - `--compare` on synthetic records: agree, a β sign slip, a wrong binding,
    a dropped entry, missing.

What they do not reach: the oracle's internals (the surjection operad's signs,
the interval cut, May's constant) are tested only through its outputs. No
complex small enough to build in code has y³ ≠ 0 (CP^3 is the smallest), so
P^1 y = y³ in cohomology, its sign, and the Cartan formula with non-zero terms
are checked on the real CP^3 and HP^2 complexes only: by the comparison with
FpKernel's records above and by `p_top_equals_stored_power`. That needs the
facet cache, so it runs locally, not on CI.

### Performance

These figures are from a single core on an Apple-silicon laptop:

- The batch over all 792 (stem, p) pairs takes about 8 s, including the
  product recheck.
- No space takes more than about 0.1 s.
- The P^1 chain on degree 4 at p = 3 (HP^2) has 177 terms after merging, and
  is built in well under a second.
- Chains grow quickly with p and n. At p = 5, the P^1 chain on degree 3 has
  about 400,000 raw terms and takes about 40 s to build. The catalogue needs
  no such chain.
