#=
The May–Steenrod chains, built natively. Stage 3 fills this in; Stage 2 leaves
it empty.

Design (contract, Amendment 1, which supersedes the plan's ComCH-table design):
every computation is done by this package, and ComCH is not a computational
dependency. This file constructs the chain-level reduced powers (and, at p = 2,
the squares) itself, following the Kaufmann–Medina-Mardones May–Steenrod map
(Forum Math. 33 (2021) 1507–1526; Medina-Mardones, arXiv:2105.08025):

  * the minimal free resolution W of F_p over the cyclic group C_p, mapped into
    the surjection operad by the recursive contracting-homotopy construction;
  * the surjection action on the standard simplex, with McClure–Smith signs;
  * the homogeneous filter, and the normalising coefficient (plan, Stage 3:
    (−1)^(q//2 + s), times ((p−1)/2)! when q is odd, in ComCH's homological
    grading q = −n, s = −k; Python's // floors, so use `fld`, never `÷`).

The output for (p, k, n) is a list of terms (c, (F_1, ..., F_p)): c a residue
mod p, each F_j a sorted index tuple of a face of the standard N-simplex [0..N],
with N = n + 2k(p−1) at odd p and N = n + k at p = 2. powers.jl (and the p = 2
cross-check of sq.jl) evaluates these on a complex.

Nothing here reads a file at run time. The ComCH reference tables in
data/steenrod_chains/p{p}_k{k}_n{n}.json (written by scripts/steenrod_chains.py
at a pinned ComCH commit) are a test-only cross-check: the tests require the
chains built here to equal them exactly (the same term set, the same residues)
for p = 3, k = 1, n ∈ {2, 3, 4, 5} and for p = 2 up to N = 9, and skip loudly
only if the tables are absent.

Licensing: if the construction here follows ComCH's code closely, keep ComCH's
MIT notice (Copyright (c) 2020 Anibal M. Medina-Mardones) in this header and
flag the file for REUSE.toml.

Build on: `modp`, `inv_mod`, `SparseVec`/`sparse_mod` (linalg.jl).
=#
