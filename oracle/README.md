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

The oracle covers p = 2 only. At odd p there is no second route: FpKernel
builds the May–Steenrod chains itself (`FpKernel/src/maysteenrod.jl`), and
ComCH's reference tables in `data/steenrod_chains/` only cross-check that
construction in FpKernel's tests. There the correctness of P^k rests on the
tests in `FpKernel/test/test_powers.jl` (P^1 y = y^3 on CP^3; P^1 an
isomorphism H^4 -> H^8 on HP^2; the suspensions of CP^3 and HP^2 and the
double suspension of CP^3, which fixed the sign) and, where one applies, on
the mathematical checks in the records (their `checks` field), not on this
oracle.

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
