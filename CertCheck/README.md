<!--
SPDX-FileCopyrightText: 2026 Wern Juin Gabriel Ong
SPDX-License-Identifier: GPL-3.0-or-later
-->

# CertCheck

CertCheck checks certificates for the catalogue's integral homology, its
integral and rational cohomology rings, and the π_1 verdicts of its homotopy
records. It is a small Julia package with three dependencies (JSON3, SHA,
Random). It shares no code with what produced the numbers: OSCAR and
Polymake, FpKernel, Teocalli.jl, or the certificate producer
`scripts/integral_certificates.jl`. It rebuilds the simplicial chain complex
from the canonical facet text itself, then accepts or refuses each
certificate.

The producer is untrusted. If it has a bug, CertCheck refuses the
certificate, so no wrong number gets through. A certificate that CertCheck
accepts proves its statement, whatever code made it.

## What a certificate proves

A **reduction certificate** for a complex K is a triple (f, g, h). It
connects the integral chain complex C = C_*(K; Z) to a small complex H, whose
differential is diagonal: each basis element of H_n goes to m times one basis
element of H_(n−1), with m ≥ 2, or to 0, and no basis element is hit twice.
CertCheck checks the seven identities

```
f g = 1_H        g f + ∂h + h∂ = 1_C        f∂ = ∂f        g∂ = ∂g
h h = 0          f h = 0                    h g = 0
```

in every degree. Then C and H have the same homology, which can be read off
H:

- H_n(K; Z) = Z^(free) ⊕ ⊕ Z/m, where the free part comes from the basis
  elements of H_n that are neither sources nor targets, and the m are the
  coefficients of the diagonal entries out of degree n + 1. From this follow
  H_n(K; Q) and H_n(K; F_p) as well.
- The ring records' cocycle representatives are pulled back along g. This
  checks that they are cocycles, that they form a basis of H^n(K; Z) or of
  H^n(K; Q), and that every stored structure constant is the class of the
  Alexander–Whitney product. When a record says it is complete, every product
  it leaves out is checked to be 0.

**The π_1 certificates** come from Teocalli.jl's gate. They are stored in
`records/<stem>.homotopy.json` under `pi1.certificate`, and CertCheck replays
them:

- It rebuilds the edge-path presentation of each component from the facets,
  using a breadth-first spanning tree from the smallest vertex, and compares
  its SHA-256 with the certificate's.
- A `tietze` component lists its moves (generator x, relator i). CertCheck
  replays each move and requires the empty presentation at the end, so that
  component has trivial π_1.
- A `perm` component gives a permutation for each generator. CertCheck
  requires every relator to act as the identity and some image not to be the
  identity, so that component has non-trivial π_1.
- The certificate's stored outcome must equal the outcome CertCheck verifies.

## Running it

The certificates are made from the facet cache (`cache/canonical/`; see the
main README's Prerequisites). Both commands only read the cache and
`records/`:

```sh
julia --project=CertCheck -e 'using Pkg; Pkg.instantiate()'
julia --project=FpKernel scripts/integral_certificates.jl [--only REGEX] [--cache cache/canonical] [--out cache/certificates]
julia --project=CertCheck CertCheck/check.jl --certs cache/certificates --cache cache/canonical --records records \
    [--only REGEX] [--mode auto|exact|random] [--trials N] [--out FILE]
```

- `--mode exact` checks each identity on every unit vector.
- `--mode random` checks each identity on `--trials` random integer vectors
  (default 4), with entries in [−2^20, 2^20] and a fixed seed. This is
  Freivalds's test. A false identity, that is a non-zero integer matrix,
  passes one trial with probability at most 1/(2^21 + 1), so it passes all
  four with probability at most about 2^−84.
- `--mode auto`, the default, is exact up to 1500 cells and random above
  that. Whatever the mode, fg = 1 and g∂ = ∂g are always checked exactly,
  since H is small.
- The arithmetic is checked Int128, and falls back to BigInt on overflow.
  Certificates whose entries exceed 64 bits (HMT_32's do) are read as BigInt.

The checker prints one line per space and a total. It exits with 0 if every
space passes, 1 if one fails or no space was checked, and 2 on a usage
error. `--out` writes the summary as JSON, with the schema
`cohomology-tables/certificate-check/1`. That summary carries the SHA-256 of
each certificate and of `CertCheck/src/CertCheck.jl`.

## The release run

[`data/certificates/integral-reductions.json`](../data/certificates/integral-reductions.json)
is the `--out` summary of the run over the whole catalogue. All 198 spaces
pass:

- 186 are checked in exact mode and 12 in random mode.
- Homology over Z, Q, F_2, F_3, F_5, F_7 and F_11 agrees with every homology
  record.
- Every Z and Q ring record is confirmed, completeness included.
- The π_1 certificates of all 198 homotopy records replay: 28 trivial and 170
  non-trivial.

The check takes about 2 minutes. The certificates themselves take 375 MiB and
are not committed; the largest is 201 MiB, for S^2 × the Poincaré sphere. The
producer is deterministic, so rerunning it gives certificates with the
SHA-256 values recorded in the summary.

## The certificate format

The format is `cohomology-tables/integral-reduction/1`. It is plain text, one
item per line, with a final newline:

```
schema cohomology-tables/integral-reduction/1
stem <stem>
facets_sha256 <SHA-256 of the canonical facet text>
cells <|C_0|> <|C_1|> … <|C_d|>
hcells <|H_0|> <|H_1|> … <|H_d|>
dH n i j m      the basis element i of H_n goes to m · (basis element j of H_(n−1)), m ≥ 2
f n i j v       entry (i, j) of f_n : C_n → H_n   (i indexes H_n, j indexes C_n)
g n i j v       entry (i, j) of g_n : H_n → C_n   (i indexes C_n, j indexes H_n)
h n i j v       entry (i, j) of h_n : C_n → C_(n+1) (i indexes C_(n+1), j indexes C_n)
…
end
```

Cells are numbered from 1, in lexicographic order of their sorted vertex
lists, in each degree. Each line carries one non-zero integer entry. Repeated
entries, zero entries, indices out of range, a stem or facet hash that does
not match, and anything after `end` are all refused.

## Tests

```sh
julia --project=CertCheck CertCheck/test/runtests.jl
```

The tests build S^2, the 7-vertex torus and the 6-vertex RP^2 in code (plus a
relabelled RP^2), and produce their certificates with the producer. Then they
forge them. Each of these must be refused:

- an h, f or g entry that is changed or dropped;
- a torsion order that is changed or removed;
- a repeated entry, or an index out of range;
- the certificate of another complex;
- a forged h on the torus checked in random mode;
- in ring records: wrong torsion, a wrong structure constant, twice a
  generator, a non-cocycle, or a non-zero product left out;
- forged π_1 certificates, both Tietze and permutation ones.

Genuine records pass. The tests run on CI on Julia 1.10, 1.12 and the latest
release.

## What it does not cover

- **Steenrod operations.** The odd-p and p = 2 oracles in `oracle/` cover
  those.
- **Homotopy groups π_n for n ≥ 2.** Only the π_1 certificates are replayed.
- **The facet text against its upstream source.** CertCheck binds everything
  to the SHA-256 of the canonical facet text; see `docs/PROVENANCE.md` and
  `docs/CANONICALIZATION.md` for how that text is made.
