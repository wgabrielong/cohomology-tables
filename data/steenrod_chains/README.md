# Steenrod chain tables

This directory holds **generated reference data**. `scripts/steenrod_chains.py`
computed it once with [ComCH](https://github.com/ammedmar/comch) at a pinned
commit. Do not edit the files by hand: `--check` (below) rejects any table
whose bytes, hashes or known values do not match.

The tables are an independent reference, not an input. FpKernel computes
every chain natively (`FpKernel/src/maysteenrod.jl`). FpKernel's tests require
its native chains to equal these tables exactly: the same terms and the same
residues (see the factor order under Format). Nothing reads the tables at run
time.

## What a table is

For a prime `p`, an operation index `k` and a cochain degree `n`, the file
`p{p}_k{k}_n{n}.json` holds a chain on the standard `N`-simplex `[0..N]`. It is
an element of `C_n(Δ^N)^{⊗p}` over `F_p`: the value on the top simplex of
ComCH's chain-level representative of

- `Sq^k` on degree-`n` cochains when `p = 2`, with `N = n + k`;
- `P^k` on degree-`n` cochains when `p` is odd, with `N = n + 2k(p−1)`.

Each table is the output of
`Steenrod.chain_operations(p, -k, -n, bockstein=False, shape='simplex', convention='McClure-Smith')`.
ComCH grades homologically, so a cochain of degree `n` has `q = −n`, and the
upper index `k` is `s = −k`.

| tables | reference for |
|---|---|
| `p3_k1_n2`, `p3_k1_n4` (`N` = 6, 8) | FpKernel's `P^1` chains in the catalogue's degrees (CP^3 on `H^2`, HP^2 on `H^4`) |
| `p3_k1_n3`, `p3_k1_n5` (`N` = 7, 9) | FpKernel's `P^1` chains in odd degrees, which the suspension tests (ΣCP^3, ΣHP^2) use |
| `p2_k{k}_n{n}` for `1 ≤ k ≤ n`, `n + k ≤ 9` (20 tables) | FpKernel's `p = 2` chains; each also equals the Medina-Mardones cup-`(n−k)` formula behind FpKernel's `Sq^k` |

## Evaluation

Let `σ = [v_0 < … < v_N]` be a simplex of a complex, and `α` an `F_p`-cochain
of degree `n`. Then

```
(Op α)(σ) = ε · Σ_t  c_t · α(σ|F_1) · α(σ|F_2) ⋯ α(σ|F_p),     σ|F = (v_i)_{i ∈ F}.
```

- The coefficients already include ComCH's normalisation
  `(−1)^(⌊q/2⌋ + s) · (((p−1)/2)!)^[q odd]`, with `q = −n` and `s = −k`.
  Do not apply it again. If it is ever recomputed, `⌊q/2⌋` is floor division:
  Python's `//`, Julia's `fld`, **not** `÷`. They differ exactly when `n` is odd.
- `ε` is the sign of pairing `α^{⊗p}` with the chain: either `1`, or the Koszul
  sign `(−1)^(n·p(p−1)/2)`. At `p = 2` it does not matter. At `p = 3` the
  Koszul choice is `(−1)^n`, so the two choices differ only on `p3_k1_n3` and
  `p3_k1_n5`. The suspension identity below (`λ_3 = −1`) settles it: given
  ComCH's tables, the Koszul sign makes `P^1` commute with suspension, and
  `ε = 1` would make it anticommute. FpKernel's suspension tests confirm this
  end to end.
- Every face has exactly `n + 1` vertices, because ComCH keeps only the
  homogeneous summands. No factor ever has to be skipped.

## The suspension identity

Take consecutive tables `T_n` and `T_{n+1}` (the same `p` and `k`), on
`[0..N]` and `[0..N+1]`. The terms of `T_{n+1}` whose faces all end at the
last vertex `N + 1`, with that vertex deleted from every face, are exactly the
terms of `T_n` with every coefficient multiplied by `λ_p` (mod `p`), where
`λ_2 = +1` and `λ_3 = −1`. In Python:

```
sorted([c, [f[:-1] for f in F]] for c, F in T_{n+1} if all(f[-1] == N + 1 for f in F))
    == sorted([(λ_p * c) % p, F] for c, F in T_n)
```

`--check` verifies this on all 19 consecutive pairs of the release: the 16
pairs at `p = 2`, and `n = 2 → 3 → 4 → 5` at `p = 3`.

Why it matters: suspend a complex `K` by two new vertices `a` and `b`, ordered
after every vertex of `K`. Let `σz(τ ∪ {a}) = z(τ)` on the cone `K*a`, and `0`
elsewhere. Every simplex that contains `a` ends at `a`, and `σz` vanishes on
faces without `a`. So evaluating `T_{n+1}` on `σz` keeps exactly the terms
above, and with evaluation signs `ε_n` the identity gives, at cochain level,

```
Op_{n+1}(σz) = ε_{n+1} · ε_n · λ_p · σ(Op_n z).
```

At `p = 3`, the Koszul sign gives `ε_{n+1} ε_n = −1 = λ_3`, so `P^1` commutes
with suspension, as a stable operation must. With `ε = 1` it would
anticommute.

The identity also pins the global sign of every `p = 3` table, which the
cocycle check cannot see. Flipping one table's sign breaks the identity with
its neighbours, and the fixed vector `p3_k1_n2` (`P^1 x = x^3`, coefficient
`+1`) anchors the chain.

## Format

A table is a JSON object with these fields:

| field | content |
|---|---|
| `p`, `k`, `n`, `N` | as above |
| `s`, `q` | ComCH's arguments: `s = −k`, `q = −n` |
| `convention` | `"McClure-Smith"`: the sign convention of the surjection operad (ComCH's default here) |
| `comch_commit` | the ComCH commit that produced the table |
| `comch_pinned` | `true` when that commit and every module's SHA-256 matched the pin |
| `terms` | a list of `[c, [F_1, …, F_p]]` |
| `terms_sha256` | the SHA-256 of the compact JSON of `terms` exactly as stored, `json.dumps(terms, separators=(",", ":"))` |

In each term:

- `c` is a residue in `1..p−1`. Zero terms are dropped.
- Each `F_j` is a strictly increasing list of the `n + 1` vertex indices of a
  face of `[0..N]`.
- The factor order is ComCH's: `F_j` is the `j`-th tensor factor, the join of
  the intervals in the `j`-th fibre of the surjection, as ComCH builds it.
  Exact comparison depends on this order. Evaluation does not, since the
  factors' values are multiplied.

The terms are unique and sorted lexicographically by `(F_1, …, F_p)`.

Test vectors for an independent hash: `terms_sha256` is
`29907dde4d61bc88a1cdce30cdb61637d1837c9a56d9094be6341dce9f5c43dc` for
`p3_k1_n2`,
`173fc48cb6d89552e8b022c08602de417c8df9e47a56d685d499ec8de6b50b93` for
`p3_k1_n3` and
`0d9e06d309a92f632840322884a7c1ca12f5d3fcf6c7a33171203c56919dce73` for
`p2_k1_n2`.

`index.json` lists every table: `file`, `p`, `k`, `n`, `N`, `term_count`,
`terms_sha256` and `file_sha256`, the SHA-256 of the file's bytes. It also
records the ComCH commit and version, `comch_pinned`, `unpinned_reason`
(`null` when pinned), the call and the convention.

The files use the layout of the ring records: sorted keys, 2-space indent,
inline arrays, trailing newline. The one exception is that `terms` has one
term per line. Output is deterministic, so regenerating with the pinned ComCH
reproduces every file byte for byte.

## Known values

`--check` verifies all of these:

- Five tables equal fixed vectors, which the script pins as literal term
  lists (`FIXED_TABLES`) together with their `terms_sha256`:
  - `p2_k1_n2` = `((0,1,3),(1,2,3)) + ((0,2,3),(0,1,2))`. This is ComCH's own
    docstring and unit-test vector: `Sq^1` as the cup-1 square on the
    3-simplex.
  - `p3_k1_n2` = `1·((0,1,2),(2,3,4),(4,5,6))`. The surjection has degree 0, so
    this is the triple Alexander–Whitney cup product, and `P^1 x = x^3` holds
    at cochain level.
  - `p2_k1_n3` (4 terms), `p2_k2_n5` (18 terms) and `p3_k1_n3` (19 terms) are
    ComCH's own printed output of `Steenrod.chain_operations(p, s, q)`, stored
    in its notebook `notebooks/steenrod_operations.ipynb` at the pinned commit
    (`cells[10]`, `cells[12]` and `cells[16]`). The notebook was last changed
    in commit `85ff216`, before the pin, but the McClure–Smith simplex code
    these calls run is the same at both commits. Everything else that changed
    in between is code they never reach (the Berger–Fresse sign branch, the
    Barratt–Eccles operad, the Cartan and Adem code, deprecated aliases and
    the version string), tests and docstrings.
- Every `p = 2` table equals the Medina-Mardones cup-`(n−k)` formula
  (arXiv:2105.08025, Def. 7) term for term.
- On the standard `(N+1)`-simplex, `Op α` is a cocycle for random coboundaries
  `α`. A wrong term breaks this; a wrong global sign does not.
- The suspension identity holds on all 19 consecutive pairs. A wrong global
  sign breaks this.

Term counts, 1,571 in all:

- `p = 2`: 264 in all. `k = 1`, `n = 1..8`: 1, 2, 4, 6, 9, 12, 16, 20.
  `k = 2`, `n = 2..7`: 1, 3, 9, 18, 36, 60. `k = 3`, `n = 3..6`: 1, 4, 16, 40.
  `k = 4`, `n = 4, 5`: 1, 5.
- `p = 3`: `n = 2`: 1. `n = 3`: 19. `n = 4`: 177. `n = 5`: 1110.

## Regenerating

Install ComCH at the pinned commit into a virtual environment in the
gitignored `cache/` directory. Then run, from the repository root:

```sh
python3 -m venv cache/comch-venv
cache/comch-venv/bin/pip install "comch @ git+https://github.com/ammedmar/comch@e38bb8a63e75eb6f41381d8a49d614148d117cdb"
cache/comch-venv/bin/python -I scripts/steenrod_chains.py --verify-only   # checks the install, lists the tables
cache/comch-venv/bin/python -I scripts/steenrod_chains.py                 # writes the tables and index.json
```

The script refuses to run unless both of these hold:

- pip's `direct_url.json` names commit `e38bb8a63e75eb6f41381d8a49d614148d117cdb`;
- every installed comch module matches that commit's SHA-256.

`--allow-unpinned` overrides this. The tables then say `"comch_pinned": false`,
and `--check` rejects them unless it is given the same flag.

Nothing is written until all 24 tables have been computed and have passed
every check above, the suspension identity included. The run that produced
these tables took 3,098 s. Almost all of it goes on `p2_k1_n8` and
`p3_k1_n5`: ComCH's accumulation is quadratic in the number of summands, and
the iterated diagonal of the 9-simplex has 24,310 summands.

## Verifying without ComCH

```sh
python3 -I scripts/steenrod_chains.py --check
```

This re-checks every table against `index.json`: the shapes, ranges and
order, both hashes, the canonical bytes, the known values above, and the
suspension identity on every consecutive pair. It never imports comch. Its
last line says how many suspension pairs and fixed vectors it verified:

```
OK: 24 tables listed, 1571 terms verified, 19 of 19 suspension pairs verified, 5 of 5 fixed vectors matched, 0 problems, 0 warnings (comch not imported)
```

## Provenance

- ComCH is by Anibal M. Medina-Mardones (MIT licence). The pinned commit is
  `e38bb8a63e75eb6f41381d8a49d614148d117cdb` (2026-07-24, "Prepare release
  0.2.0", the same code as PyPI 0.2.0).
- The representatives are the May–Steenrod maps of R. M. Kaufmann and
  A. M. Medina-Mardones, "Cochain level May–Steenrod operations", Forum Math.
  33 (2021), 1507–1526, acting through the surjection operad with the
  McClure–Smith signs (J. McClure and J. Smith, J. Amer. Math. Soc. 16 (2003)).
