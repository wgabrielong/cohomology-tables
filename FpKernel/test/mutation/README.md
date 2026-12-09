<!--
SPDX-FileCopyrightText: 2026 Wern Juin Gabriel Ong
SPDX-License-Identifier: GPL-3.0-or-later
-->

# Mutation tests of the record checks

The record checks in `FpKernel/src/checks.jl` decide whether each Steenrod
record passes the identities its operations must satisfy. That includes the
Adem relations, the Cartan formula, the Wu formula and the β derivation. If a
check were silently weakened, say a dropped term or a liveness rule that is
too generous, every record would still pass. The tests in
`FpKernel/test/test_checks.jl` are meant to catch such a change, and this
folder measures whether they do.

[Gremlins.jl](https://github.com/SuperSeriousLab/Gremlins.jl) makes **mutants**
of `checks.jl`: copies with one operator, literal or statement changed, such
as `>` to `>=`, `&&` to `||`, `n + 2` to `n + 1`, or a deleted line. A mutant
is **killed** if some test fails on it. One that **survives** is a change to
a check that the tests do not notice.

## Running it

The run is local only, and takes about three hours for all 1135 mutants. CI
does not run it.

```
sandbox-exec -D HOME="$HOME" -f FpKernel/test/mutation/sandbox.sb \
  homotopy/julia.sh --heap-size-hint=6G --project=FpKernel/test/mutation FpKernel/test/mutation/run.jl \
  [--max N] [--only FILE] [--catalogue] [--out DIR]
```

- `sandbox.sb` is optional and macOS only. It denies writes under `~/.julia`
  and all network access.
- The environment is kept apart from FpKernel's own, so the package gains no
  dependency. Its `Manifest.toml` is not committed.
- `--only FILE` runs the mutants whose ids `FILE` lists. A `results.tsv` or
  `survivors.tsv` from an earlier run works as `FILE`.
- `--max N` runs N mutants spread evenly through the file.
- `--catalogue` lets the tests read `cache/canonical/`, so their sweep over
  the 990 catalogue pairs runs too. By default they run without it: the tests
  promise to catch every weakened check on complexes they build themselves.

The output goes to `cache/mutation/` by default, or `cache/mutation-catalogue/`
with `--catalogue`:

- `results.tsv` has one line per mutant, appended as each finishes, so an
  interrupted run resumes where it stopped.
- `survivors.tsv` lists the mutants that survived.
- `summary.json` holds the counts.

`run.jl` rebuilds Gremlins' warm loop (version 0.4.0) from its parts, for
three reasons:

1. **Timeouts.** Gremlins does not restart a worker after a timeout, so every
   later mutant ran in a cold process, at about 40 s each instead of 12.
2. **Mutants that do not load.** Gremlins counts a mutant that does not even
   load as killed. `run.jl` counts it as `load_error` instead, and leaves it
   out of the score.
3. **Line coverage.** Gremlins skips mutants on lines it reports as not
   covered. But Julia credits a multi-line expression only to its first line,
   so the tests do run the mutants on its later lines, such as the second
   line of a `live = … &&` condition. 115 mutants were skipped this way, and
   the tests kill 82 of them. `run.jl` runs every mutant.

As a cross-check, ten warm results are rerun in a cold process at the end of
each run, and they must agree.

## Results (2026-12-08, Julia 1.12.7)

`checks.jl` has 1135 mutants. 14 of them do not load (for example
`(_skipped!(t); continue)` with its first statement deleted), which leaves
1121.

| Tests                                                         | Detected       | Survived |
|---------------------------------------------------------------|----------------|----------|
| `test_checks.jl` before this measurement                      | 945 (84.3%)    | 176      |
| with the tests added after it                                 | 1081 (96.4%)   | 40       |

Detected means killed, or in one case timed out: `k += 1` became `k += 0`,
which never ends. The second row adds to the first the kills of two reruns of
the survivors: 126 of the 176 against the first round of new tests, then 10 of
the remaining 50 against the second. The tests were only added to or
tightened, so a mutant the old file killed is still killed. No complete run
against the final file was made.

The 136 mutants killed by the new tests were real gaps. The new tests are:

- **Liveness rules.** These decide when an instance is substantive, which
  is what separates `pass` from `not_applicable`. Eighteen new built complexes
  each make one part of a rule false on every instance, or make an instance
  live through one term alone. Examples are `S^2 + S^5` for `adem_sq1_sq2`,
  `S^1 + S^1 + S^3` for `cartan` and `beta_derivation`, and
  `S^1 + S^2 + S^6 + S^7` for `cartan_p1`. Before, only the catalogue sweep
  pinned these rules.
- **Slots `not computed`.** One is now tested in every check that reads a
  slot.
- **P^2.** `S^4 + S^12` at p = 3 is the one instance of `p_top_equals_power`
  with k = 2.
- **D = 1.** The closed manifold `S^1` is the least dimension at which
  checks 8 and 9 apply.
- **Whole messages.** Failure messages and summaries are now compared whole,
  so that a wrong degree or count in them fails.
- **Refusals that did not fail on their own.** These are wrong coefficients
  alone, a ring record of another complex that the record cites, a `wu` list
  of the wrong length, and the messages that name a degree, a k or a count.

## The 40 survivors

Each of the 40 remaining mutants leaves every result and message unchanged
on every input the checks accept:

| Lines | Mutants | Why nothing changes |
|---|---|---|
| 308, 313–315, 322, 811 | 9 | Internal-error guards and their messages. No caller breaks them. |
| 286, 353 | 6 | The bounds of `_dimh` and `dimh`, for degrees no caller passes (below 0, above D). |
| 502, 552, 566, 643, 645 | 7 | Loops started at −1, and `continue`s on an empty group. They reach only groups of dimension 0. |
| 326, 327, 695, 739 | 8 | Skipping zero terms of a sum, and `.*` replaced by `*` where one factor is a scalar. |
| 668 | 1 | `cld(m, 3)` in place of `cld(m, 2)` adds only terms Sq^j v_i with j > i, which are 0 by instability. |
| 652 | 5 | `wu_definition`'s liveness. On a record said closed, Poincaré duality makes H^k ≅ H^(D−k), and the loop has already skipped H^n = 0, so it always holds. |
| 610, 612 | 2 | `sw_top_equals_euler_char`'s check that H^D = F_2, which `_record_manifold` makes first; and a term (−1)^d · dim H^d for d = −1, which is 0. |
| 310 | 1 | Reading products from the ring record's structure constants. Without the line they are computed by `cup`, which the gate has checked they equal. |
| 784 | 1 | Converting a record read as a `JSON3.Object`. The checks read it the same way unconverted. |

The guards stay in the code. Each one turns a future mistake into a refusal
instead of a wrong record.
