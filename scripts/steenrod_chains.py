#!/usr/bin/env python3
"""Reference chain tables for Steenrod operations, computed once with ComCH at a pinned commit.

For every (p, k, n) that release v1 needs, this writes
data/steenrod_chains/p{p}_k{k}_n{n}.json: the value on the top simplex of the
standard N-simplex of ComCH's chain-level representative of P^k (odd p) or
Sq^k (p = 2) on cochains of degree n, as a list of terms
[coefficient, [F_1, ..., F_p]]. It also writes data/steenrod_chains/index.json.
data/steenrod_chains/README.md describes the format and the evaluation formula.

The tables are an independent reference, not an input. FpKernel computes every
chain natively (FpKernel/src/maysteenrod.jl), and FpKernel's tests require its
native chains to equal these tables exactly (the same terms, the same
residues). Factor j of a term is fibre j of ComCH's surjection, as ComCH builds
it: an exact comparison depends on that order, evaluation does not. Nothing
reads the tables at run time.

Each table is Steenrod.chain_operations(p, -k, -n, bockstein=False,
shape='simplex', convention='McClure-Smith'). ComCH grades homologically, so
a cochain of degree n has q = -n and the upper index k is s = -k. The tables
are: p = 3, k = 1, n in {2, 3, 4, 5}; and p = 2 for 1 <= k <= n with
N = n + k <= 9 (20 tables).

Install ComCH at the pinned commit into a virtual environment inside the
gitignored cache/ directory, then run this script with that interpreter from
the repository root (installing needs network access to GitHub and PyPI):

    python3 -m venv cache/comch-venv
    cache/comch-venv/bin/pip install "comch @ git+https://github.com/ammedmar/comch@e38bb8a63e75eb6f41381d8a49d614148d117cdb"
    cache/comch-venv/bin/python -I scripts/steenrod_chains.py --verify-only
    cache/comch-venv/bin/python -I scripts/steenrod_chains.py

--verify-only checks the installation and lists the tables without importing
comch. The full run takes close to an hour: the run that produced the committed
tables took 3,098 s. Almost all of it goes on p2_k1_n8 and p3_k1_n5, because
each `+=` in ComCH re-normalises the whole element, so building the
24,310-summand iterated diagonal of the 9-simplex is quadratic. Nothing is
written until every table has been computed and has passed every check below,
the suspension identity included. Then the tables and index.json are written
atomically, and the directory is re-verified as --check does.

Re-verify the tables at any time, without ComCH:

    python3 -I scripts/steenrod_chains.py --check

Options:
    --dir PATH          read or write the tables in PATH instead of data/steenrod_chains
    --allow-unpinned    accept a comch that is not the pinned commit; every table then
                        records "comch_pinned": false, and --check rejects such tables
                        unless it is given the same flag
    --partial           (--check only) accept an index that lists a subset of the tables

Before comch is imported, the script checks the installed distribution. It must
be a git install of the pinned commit (pip's direct_url.json, PEP 610), and every
module it imports must match that commit byte for byte (SHA-256). The script
refuses otherwise, unless --allow-unpinned is given. Bytecode is compiled afresh
from the verified sources, so a stale or altered __pycache__ cannot be loaded.

Each table is checked before anything is written:
  - every face is a strictly increasing tuple of n + 1 vertices of [0..N];
  - the coefficients are residues 1..p-1; the terms are unique and sorted;
  - the five fixed vectors in FIXED_TABLES match exactly: (2, 1, 2), from
    ComCH's own docstring and unit test; (3, 1, 2), derived by hand from the
    pinned source; and (2, 1, 3), (2, 2, 5) and (3, 1, 3), ComCH's own printed
    output in its notebook notebooks/steenrod_operations.ipynb;
  - at p = 2, the table equals the Medina-Mardones cup-(n-k) formula
    (arXiv:2105.08025, Def. 7) term for term;
  - on the standard (N+1)-simplex, P(alpha) is a cocycle for seeded random
    coboundaries alpha. This catches a wrong term but not a wrong global sign.
Then every pair of consecutive tables (p, k, n), (p, k, n + 1) must satisfy the
suspension identity (see SUSPENSION_LAMBDA): the terms of the (n + 1)-table
whose faces all end at its last vertex, with that vertex deleted, are the terms
of the n-table times lambda_p, with lambda_2 = +1 and lambda_3 = -1. The release
has 19 such pairs: 16 at p = 2, and n = 2 -> 3 -> 4 -> 5 at p = 3. A wrong
global sign in a p = 3 table breaks the identity, and the fixed vector
p3_k1_n2 anchors the chain, so together they pin the sign of every p = 3 table.

Exit status: 0 on success, 1 when a check fails, 2 when the script refuses to
run (comch missing or not pinned, stray table files, bad arguments).
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.machinery
import importlib.metadata
import importlib.util
import json
import os
import random
import re
import sys
import tempfile
import time
import traceback
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path

PINNED_COMMIT = "e38bb8a63e75eb6f41381d8a49d614148d117cdb"
COMCH_REPO_URL = "https://github.com/ammedmar/comch"
COMCH_VERSION = "0.2.0"
CONVENTION = "McClure-Smith"
INDEX_SCHEMA = "cohomology-tables/steenrod-chains/1"
GENERATOR = "scripts/steenrod_chains.py"
CALL = ("Steenrod.chain_operations(p, -k, -n, bockstein=False, "
        "shape='simplex', convention='McClure-Smith')")

# SHA-256 of every module the pinned commit installs, read from its git objects.
# setup.py excludes the comch/*/tests packages from the distribution.
PINNED_SOURCES = {
    "comch/__init__.py": "0a89194d781ab48745779e4e3a34fd3dfc2f1bd71755a84fa16b43d7aebd5401",
    "comch/_version.py": "b4c3fbf3e106d54c438b99ce3edd5ff1a1f3b1c8eae1b0888e774a16ef1fc69e",
    "comch/barratt_eccles/__init__.py": "6cf9fc066f178fbe3c7aaca0d4e0ab1ec5b45b32978119ac3356f78508fd8be3",
    "comch/barratt_eccles/barratt_eccles.py": "51311cb7ba83a636fbddfe2726dc200970a3a8fb945ee0cc24e75baa018eea88",
    "comch/cubical/__init__.py": "e84b35eca8dda09c4310874a96dafe7e660e3fe9b480b1b327361ba5ba9ca1ad",
    "comch/cubical/cubical.py": "31ba82ca6a09b430061ad9403c5f9eb26cf7932707c99a3346891f744df1b360",
    "comch/free_module/__init__.py": "4f30340158c7e5e1fc8c24b15d266c77f16d06ddc93ab9576eda3bd2601653cb",
    "comch/free_module/free_module.py": "2bbc5ece4dab79e8b5c3dec4e780de16df7848e38da515064b164a2f4c55d90e",
    "comch/simplicial/__init__.py": "36b7ea9d63d902a1550fff3c8d7755dda825068e7fed571d96b607f14fa8f148",
    "comch/simplicial/simplicial.py": "d060b5f173ea1c231f44e6d2f4fcab1ab458bcaf3c279e76ae1b576e238a3001",
    "comch/steenrod/__init__.py": "daafcb912422f7e1ef1eed3ae3c7213d37c5a424efd39b484e221d470506134c",
    "comch/steenrod/steenrod.py": "c223bc68efe2aef912ca9453031b7a55112a4061b001784b4fe5771d6aaa9a16",
    "comch/surjection/__init__.py": "0f1f5a075d663bf172c47aef3ac89782dde2965d1fbd84252114e13ae6116ca2",
    "comch/surjection/surjection.py": "db387f8a843d2b6885587193fb8fd023d6934a1b91ef0e6891460eeca870d457",
    "comch/symmetric/__init__.py": "d85df38eb46233979ff71d5e34de2911b6ef4e848b6d94d536a66310c20f4709",
    "comch/symmetric/symmetric.py": "693483aec9b3efbe522b7388a39361e3899e5612df295e2bf0fc98fd0b93ed88",
    "comch/utils/__init__.py": "b1c83802a65572f43a7307a7e183cb407022f207b1e06b213cfa0ec5b6e3da50",
    "comch/utils/utils.py": "2326319aa9438bcec87aca8213fc42999f188feca8ec4201e9df9063f37c7118",
}

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DIR = REPO_ROOT / "data" / "steenrod_chains"
INDEX_NAME = "index.json"
TABLE_FILE = re.compile(r"p(\d+)_k(\d+)_n(\d+)\.json")

TABLE_KEYS = frozenset({"N", "comch_commit", "comch_pinned", "convention", "k", "n",
                        "p", "q", "s", "terms", "terms_sha256"})
INDEX_KEYS = frozenset({"call", "comch_commit", "comch_pinned", "comch_version",
                        "convention", "generator", "schema", "tables", "unpinned_reason"})
ENTRY_KEYS = frozenset({"N", "file", "file_sha256", "k", "n", "p", "term_count",
                        "terms_sha256"})

P2_MAX_N = 9               # the p = 2 tables go up to the standard 9-simplex
P3_DEGREES = (2, 3, 4, 5)  # P^1 at p = 3: n = 2, 4 for the catalogue; 3, 5 for the suspension tests

# Fixed vectors, checked whenever these tables are built or verified: a table
# listed here must equal "terms" exactly (the same terms, residues and factor
# order), and "terms" must hash to "terms_sha256", which guards the literals
# below against an accidental edit. "terms" is in table form, sorted.
#
# Three of them are ComCH's own printed output, stored in its notebook
# notebooks/steenrod_operations.ipynb at the pinned commit: cells[10] prints
# Steenrod.chain_operations(2, -1, -3), cells[12] (2, -2, -5) and cells[16]
# (3, -1, -3), each with the default convention None, which is McClure-Smith
# (Surjection.steenrod_operation_representative), the convention of CALL. The
# lists below are those outputs parsed exactly: a coefficient prefix, 1 when
# absent, then one tuple per tensor factor, factor j in printed position j.
# The notebook was last changed in commit 85ff216 (2026-06-06, "Improve module
# Steenrod"), so its outputs predate the pinned e38bb8a, but the code these
# calls run is the same at both commits. simplicial.py, free_module.py,
# symmetric.py and utils.py are untouched. In steenrod.py and surjection.py,
# every function on the path is byte-identical (Steenrod.chain_operations and
# _filter_homogeneous, Surjection.steenrod_operation_representative and
# may_steenrod_map, and SurjectionElement's compose, preferred_rep and the
# rest), except SurjectionElement.__call__. Its only changes add a
# Berger-Fresse sign branch (compute_sign_bf) and drop a NotImplementedError
# raised for other conventions; under McClure-Smith it still calls the
# unchanged compute_sign. The rest of `git diff 85ff216 e38bb8a -- comch` is
# code these calls never reach (the Barratt-Eccles operad's new action on
# chains and its table reduction, the Cartan and Adem code, deprecated aliases,
# the version string), comch's own tests, and docstrings.
FIXED_TABLES = {
    # ComCH's own docstring and unit test at the pinned commit
    # (Surjection.steenrod_chain(2, -1, -2); comch/steenrod/tests/test_steenrod.py):
    # Sq^1 on degree-2 cochains is the cup-1 square on the standard 3-simplex.
    (2, 1, 2): {
        "source": "ComCH docstring and unit test",
        "terms_sha256": "0d9e06d309a92f632840322884a7c1ca12f5d3fcf6c7a33171203c56919dce73",
        "terms": [
            [1, [[0, 1, 3], [1, 2, 3]]],
            [1, [[0, 2, 3], [0, 1, 2]]],
        ],
    },
    # Notebook cells[10]: Steenrod.chain_operations(2, -1, -3), Sq^1 on degree 3.
    (2, 1, 3): {
        "source": "ComCH notebook cells[10]",
        "terms_sha256": "4582fcb8943481b9cf74df260ec4bd32a602694000d7d2af2e27f8625e004e43",
        "terms": [
            [1, [[0, 1, 2, 3], [0, 1, 3, 4]]],
            [1, [[0, 1, 2, 3], [1, 2, 3, 4]]],
            [1, [[0, 1, 3, 4], [1, 2, 3, 4]]],
            [1, [[0, 2, 3, 4], [0, 1, 2, 4]]],
        ],
    },
    # Notebook cells[12]: Steenrod.chain_operations(2, -2, -5), Sq^2 on degree 5.
    (2, 2, 5): {
        "source": "ComCH notebook cells[12]",
        "terms_sha256": "22763a8f0137bea0b46af3a4c8902a1b3e9cccf68d9a61df8a2f74dc7f942fe1",
        "terms": [
            [1, [[0, 1, 2, 3, 4, 7], [0, 1, 4, 5, 6, 7]]],
            [1, [[0, 1, 2, 3, 4, 7], [1, 2, 4, 5, 6, 7]]],
            [1, [[0, 1, 2, 3, 4, 7], [2, 3, 4, 5, 6, 7]]],
            [1, [[0, 1, 2, 3, 6, 7], [0, 1, 3, 4, 5, 6]]],
            [1, [[0, 1, 2, 3, 6, 7], [1, 2, 3, 4, 5, 6]]],
            [1, [[0, 1, 2, 4, 5, 7], [2, 3, 4, 5, 6, 7]]],
            [1, [[0, 1, 2, 5, 6, 7], [0, 1, 2, 3, 4, 5]]],
            [1, [[0, 1, 2, 5, 6, 7], [2, 3, 4, 5, 6, 7]]],
            [1, [[0, 1, 3, 4, 5, 7], [1, 2, 3, 5, 6, 7]]],
            [1, [[0, 1, 3, 4, 6, 7], [1, 2, 3, 4, 5, 6]]],
            [1, [[0, 1, 4, 5, 6, 7], [1, 2, 3, 4, 5, 6]]],
            [1, [[0, 1, 4, 5, 6, 7], [1, 2, 3, 4, 6, 7]]],
            [1, [[0, 2, 3, 4, 5, 7], [0, 1, 2, 5, 6, 7]]],
            [1, [[0, 2, 3, 4, 6, 7], [0, 1, 2, 4, 5, 6]]],
            [1, [[0, 2, 3, 5, 6, 7], [0, 1, 2, 3, 4, 5]]],
            [1, [[0, 3, 4, 5, 6, 7], [0, 1, 2, 3, 4, 5]]],
            [1, [[0, 3, 4, 5, 6, 7], [0, 1, 2, 3, 5, 6]]],
            [1, [[0, 3, 4, 5, 6, 7], [0, 1, 2, 3, 6, 7]]],
        ],
    },
    # Derived by hand from the pinned source. At (p, k, n) = (3, 1, 2) the surjection
    # degree is (2s - q)(p - 1) = 0 and the normalising coefficient is (-1)^(-1 - 1) = 1,
    # so the representative is the identity surjection (1, 2, 3), the iterated
    # Alexander-Whitney diagonal. Its only homogeneous summand on the standard
    # 6-simplex is the triple cup product, so P^1 x = x^3 at cochain level.
    (3, 1, 2): {
        "source": "derived by hand from the pinned source",
        "terms_sha256": "29907dde4d61bc88a1cdce30cdb61637d1837c9a56d9094be6341dce9f5c43dc",
        "terms": [
            [1, [[0, 1, 2], [2, 3, 4], [4, 5, 6]]],
        ],
    },
    # Notebook cells[16]: Steenrod.chain_operations(3, -1, -3), P^1 on degree 3, the
    # table whose sign the suspension of CP^3 tests.
    (3, 1, 3): {
        "source": "ComCH notebook cells[16]",
        "terms_sha256": "173fc48cb6d89552e8b022c08602de417c8df9e47a56d685d499ec8de6b50b93",
        "terms": [
            [1, [[0, 1, 2, 3], [3, 4, 5, 6], [0, 1, 6, 7]]],
            [1, [[0, 1, 2, 3], [3, 4, 5, 6], [1, 2, 6, 7]]],
            [1, [[0, 1, 2, 3], [3, 4, 5, 6], [2, 3, 6, 7]]],
            [1, [[0, 1, 2, 3], [3, 4, 5, 6], [3, 4, 6, 7]]],
            [1, [[0, 1, 2, 3], [3, 4, 5, 6], [4, 5, 6, 7]]],
            [1, [[0, 1, 2, 3], [3, 4, 6, 7], [4, 5, 6, 7]]],
            [2, [[0, 1, 2, 3], [3, 5, 6, 7], [3, 4, 5, 7]]],
            [1, [[0, 1, 2, 4], [4, 5, 6, 7], [2, 3, 4, 7]]],
            [2, [[0, 1, 2, 5], [2, 5, 6, 7], [2, 3, 4, 5]]],
            [2, [[0, 1, 2, 6], [2, 3, 6, 7], [3, 4, 5, 6]]],
            [2, [[0, 1, 2, 7], [2, 3, 4, 7], [4, 5, 6, 7]]],
            [2, [[0, 1, 3, 4], [4, 5, 6, 7], [1, 2, 3, 7]]],
            [2, [[0, 1, 4, 5], [1, 5, 6, 7], [1, 2, 3, 4]]],
            [1, [[0, 1, 5, 6], [1, 2, 6, 7], [2, 3, 4, 5]]],
            [2, [[0, 1, 6, 7], [1, 2, 3, 7], [3, 4, 5, 6]]],
            [1, [[0, 2, 3, 4], [4, 5, 6, 7], [0, 1, 2, 7]]],
            [2, [[0, 3, 4, 5], [0, 5, 6, 7], [0, 1, 2, 3]]],
            [2, [[0, 4, 5, 6], [0, 1, 6, 7], [1, 2, 3, 4]]],
            [2, [[0, 5, 6, 7], [0, 1, 2, 7], [2, 3, 4, 5]]],
        ],
    },
}

# The suspension identity, checked whenever the tables are built or verified.
# For consecutive tables T_n = (p, k, n) and T_{n+1} = (p, k, n + 1), whose
# simplices are [0..N] and [0..N + 1], take the terms of T_{n+1} all of whose
# faces end at the last vertex N + 1, and delete that vertex from every face.
# The result must be exactly T_n, with every coefficient multiplied by
# SUSPENSION_LAMBDA[p] mod p.
#
# Why. Suspend K by two new vertices a and b, placed after every vertex of K,
# and let (sz)(t + a) = z(t) on the simplices t + a of the cone K*a, and 0
# elsewhere. Every simplex that contains a ends at a, and sz vanishes on faces
# without a. So if Op_n(z)(x) = e_n * sum_t c_t prod_j z(x|F_j), with e_n the
# evaluation sign, then evaluating T_{n+1} on sz keeps exactly the terms above,
# and the identity gives Op_{n+1}(sz) = e_{n+1} * e_n * lambda_p * s(Op_n(z))
# at cochain level. At p = 3, lambda = -1: the Koszul sign e_n = (-1)^n makes
# P^1 commute with suspension, as a stable operation must, while e_n = 1 would
# make it anticommute. The cocycle test is blind to a global sign, and this
# identity is not. The fixed vector p3_k1_n2 (P^1 x = x^3, coefficient +1)
# anchors the chain n = 2 -> 3 -> 4 -> 5. At p = 2 there are no signs, and the
# identity checks the term sets.
SUSPENSION_LAMBDA = {2: 1, 3: -1}

COCYCLE_TRIALS = 8


class Refusal(Exception):
    """The script will not run (exit status 2)."""


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------

def table_specs():
    """Every (p, k, n) the release needs, sorted."""
    specs = [(2, k, n) for n in range(1, P2_MAX_N) for k in range(1, n + 1)
             if n + k <= P2_MAX_N]
    specs += [(3, 1, n) for n in P3_DEGREES]
    return sorted(specs)


def simplex_dim(p, k, n):
    """N: the standard simplex the table lives on."""
    return n + k if p == 2 else n + 2 * k * (p - 1)


def surjection_degree(p, k, n):
    """Degree of ComCH's surjection: s - q at p = 2, (2s - q)(p - 1) at odd p (no Bockstein)."""
    return n - k if p == 2 else (n - 2 * k) * (p - 1)


def table_name(p, k, n):
    return f"p{p}_k{k}_n{n}.json"


def diagonal_size(p, k, n):
    """Summands of the iterated Alexander-Whitney diagonal ComCH builds (a cost hint)."""
    factors = p + surjection_degree(p, k, n)
    return comb(simplex_dim(p, k, n) + factors - 1, factors - 1)


def terms_sha256(terms):
    """SHA-256 of the compact JSON of the term list, exactly as stored."""
    text = json.dumps(terms, separators=(",", ":"))
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def sort_terms(terms):
    """Canonical order: lexicographic in (F_1, ..., F_p). Keys are unique, so no ties."""
    return sorted(terms, key=lambda t: t[1])


def table_document(p, k, n, terms, commit, pinned):
    terms = sort_terms(terms)
    return {
        "N": simplex_dim(p, k, n),
        "comch_commit": commit,
        "comch_pinned": pinned,
        "convention": CONVENTION,
        "k": k,
        "n": n,
        "p": p,
        "q": -n,
        "s": -k,
        "terms": terms,
        "terms_sha256": terms_sha256(terms),
    }


# ---------------------------------------------------------------------------
# JSON text, in the style of src/records.jl (sorted keys, 2-space indent,
# arrays inline). The one departure: a table's "terms" array has one term per
# line, so that a regenerated table diffs term by term.
# ---------------------------------------------------------------------------

def _json_string(s):
    out = ['"']
    for c in s:
        if c == '"':
            out.append('\\"')
        elif c == "\\":
            out.append("\\\\")
        elif c == "\n":
            out.append("\\n")
        elif c == "\r":
            out.append("\\r")
        elif c == "\t":
            out.append("\\t")
        elif c < " ":
            out.append("\\u%04x" % ord(c))
        else:
            out.append(c)
    out.append('"')
    return "".join(out)


def _json(x, indent=0):
    if x is None:
        return "null"
    if isinstance(x, bool):
        return "true" if x else "false"
    if isinstance(x, int):
        return str(x)
    if isinstance(x, str):
        return _json_string(x)
    if isinstance(x, (list, tuple)):
        if not x:
            return "[]"
        return "[" + ", ".join(_json(v, indent) for v in x) + "]"
    if isinstance(x, dict):
        if not x:
            return "{}"
        pad, inner = " " * indent, " " * (indent + 2)
        items = [inner + _json_string(key) + ": " + _json(x[key], indent + 2)
                 for key in sorted(x)]
        return "{\n" + ",\n".join(items) + "\n" + pad + "}"
    raise TypeError(f"cannot write {type(x).__name__} as JSON")


def json_text(d):
    """A whole document, as src/records.jl's json_string writes it."""
    return _json(d, 0) + "\n"


def table_text(doc):
    keys = sorted(doc)
    lines = ["{"]
    for i, key in enumerate(keys):
        comma = "," if i < len(keys) - 1 else ""
        value = doc[key]
        if key == "terms" and value:
            lines.append('  "terms": [')
            for j, term in enumerate(value):
                lines.append("    " + _json(term) + ("," if j < len(value) - 1 else ""))
            lines.append("  ]" + comma)
        else:
            lines.append("  " + _json_string(key) + ": " + _json(value, 2) + comma)
    lines.append("}")
    return "\n".join(lines) + "\n"


def write_atomic(path, text):
    """Write via a temporary file in the same directory, then rename (as _write_atomic)."""
    tmp = path.with_name("." + path.name + ".tmp")
    try:
        with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        os.replace(tmp, path)
    except BaseException:
        try:
            tmp.unlink()
        except FileNotFoundError:
            pass
        raise


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def sha256_file(path):
    return sha256_bytes(Path(path).read_bytes())


# ---------------------------------------------------------------------------
# Checks that need no ComCH
# ---------------------------------------------------------------------------

def _is_int(x):
    return isinstance(x, int) and not isinstance(x, bool)


def validate_terms(terms, p, k, n):
    """Shape, range, normalisation, uniqueness and order. Returns a list of problems."""
    N = simplex_dim(p, k, n)
    problems = []
    if not isinstance(terms, list):
        return ["terms is not a list"]
    if not terms:
        problems.append("terms is empty")
    for idx, term in enumerate(terms):
        where = f"term {idx}"
        if not (isinstance(term, list) and len(term) == 2):
            problems.append(f"{where}: not a [coefficient, faces] pair")
            continue
        c, faces = term
        if not _is_int(c) or not 1 <= c <= p - 1:
            problems.append(f"{where}: coefficient {c!r} is not a residue in 1..{p - 1}")
        if not (isinstance(faces, list) and len(faces) == p):
            problems.append(f"{where}: does not have exactly {p} faces")
            continue
        for j, face in enumerate(faces):
            if not (isinstance(face, list) and all(_is_int(v) for v in face)):
                problems.append(f"{where}, face {j}: not a list of integers")
                continue
            if len(face) != n + 1:
                problems.append(f"{where}, face {j}: {len(face)} vertices, expected n + 1 = {n + 1}")
            if any(v < 0 or v > N for v in face):
                problems.append(f"{where}, face {j}: vertex outside [0..{N}]")
            if any(face[t] >= face[t + 1] for t in range(len(face) - 1)):
                problems.append(f"{where}, face {j}: vertices not strictly increasing")
        if len(problems) > 50:
            problems.append("(further problems not listed)")
            return problems
    if not problems:
        for idx in range(len(terms) - 1):
            if not terms[idx][1] < terms[idx + 1][1]:
                problems.append(f"terms {idx} and {idx + 1} are out of order or repeat a key")
                break
    return problems


def medina_mardones_terms(k, n):
    """The homogeneous part of the cup-(n-k) coproduct of the standard (n+k)-simplex
    by Medina-Mardones' formula (arXiv:2105.08025, Def. 7), as sorted table terms.

    U = {u_1 < ... < u_{N-i}} runs over subsets of [0..N] (j is 1-based),
    U^0 = {u_j : u_j = j mod 2}, U^1 = U minus U^0, and the term is
    d_{U^0} sigma (x) d_{U^1} sigma. Both faces have n + 1 vertices exactly when
    |U^0| = |U^1| = k.
    """
    N, i = n + k, n - k
    parity = Counter()
    for U in combinations(range(N + 1), N - i):
        U0 = {u for j, u in enumerate(U, start=1) if (u - j) % 2 == 0}
        if len(U0) != k:
            continue
        U1 = set(U) - U0
        left = tuple(v for v in range(N + 1) if v not in U0)
        right = tuple(v for v in range(N + 1) if v not in U1)
        parity[(left, right)] += 1
    return sort_terms([1, [list(a), list(b)]] for (a, b), c in parity.items() if c % 2)


def f2_operation(terms):
    """The F_2 cochain operation a -> sum_t a(F)a(G) as its set of monomials
    (a(F)a(G) = a(G)a(F) and a(F)^2 = a(F) for 0/1 values). Diagnostic only."""
    parity = Counter()
    for c, faces in terms:
        if c % 2:
            parity[frozenset(tuple(f) for f in faces)] += 1
    return {m for m, c in parity.items() if c % 2}


def cocycle_test(terms, p, n, N, trials=COCYCLE_TRIALS):
    """On the standard (N+1)-simplex, take alpha = delta(beta) for seeded random
    beta in C^{n-1}(F_p) and check delta(P alpha) = 0 on the top simplex, where
    (P alpha)(sigma) = sum_t c_t prod_j alpha(sigma|F_j). A global sign does not
    matter. Returns (failed trials, whether P alpha was ever nonzero)."""
    rng = random.Random(1_000_003 * p + 1_009 * n + N)
    V = N + 2
    lower = list(combinations(range(V), n))
    faces = list(combinations(range(V), n + 1))
    sides = [tuple(v for v in range(V) if v != i) for i in range(V)]
    failures, nonzero = 0, False
    for _ in range(trials):
        beta = {f: rng.randrange(p) for f in lower}
        alpha = {}
        for g in faces:
            total = 0
            for m in range(n + 1):
                total += (-1) ** m * beta[g[:m] + g[m + 1:]]
            alpha[g] = total % p
        boundary = 0
        for i, sigma in enumerate(sides):
            value = 0
            for c, fs in terms:
                prod = c
                for f in fs:
                    prod = prod * alpha[tuple(sigma[x] for x in f)] % p
                    if not prod:
                        break
                value += prod
            value %= p
            nonzero = nonzero or value != 0
            boundary += (-1) ** i * value
        if boundary % p:
            failures += 1
    return failures, nonzero


def term_differences(actual, expected):
    """How two valid term lists differ: (terms missing from `actual`, terms
    `actual` has in excess, shared keys with another coefficient)."""
    a = {json.dumps(faces): c for c, faces in actual}
    e = {json.dumps(faces): c for c, faces in expected}
    recoefficient = sum(1 for key in a.keys() & e.keys() if a[key] != e[key])
    return len(e.keys() - a.keys()), len(a.keys() - e.keys()), recoefficient


def fixed_table_problems():
    """The pinned vectors themselves: each must be a valid, sorted table body for a
    table of the release, and hash to its pinned terms_sha256. Returns a list of problems."""
    problems = []
    specs = set(table_specs())
    for key, fixed in sorted(FIXED_TABLES.items()):
        name = table_name(*key)
        if key not in specs:
            problems.append(f"fixed vector {name} is not one of the release's tables")
            continue
        if not isinstance(fixed, dict) or set(fixed) != {"source", "terms", "terms_sha256"}:
            problems.append(f"fixed vector {name} is not a dict with fields source, terms "
                            f"and terms_sha256")
            continue
        shape = validate_terms(fixed["terms"], *key)
        problems += [f"fixed vector {name}: {message}" for message in shape]
        if not shape and terms_sha256(fixed["terms"]) != fixed["terms_sha256"]:
            problems.append(f"fixed vector {name}: its terms do not hash to its pinned "
                            f"terms_sha256 {fixed['terms_sha256']}")
    return problems


def suspension_pairs(specs):
    """The pairs ((p, k, n), (p, k, n + 1)) with both tables in `specs`, sorted."""
    specs = set(specs)
    return sorted((s, (s[0], s[1], s[2] + 1)) for s in specs
                  if (s[0], s[1], s[2] + 1) in specs)


def pair_label(lower, upper):
    return f"{table_name(*lower)[:-len('.json')]} -> {table_name(*upper)[:-len('.json')]}"


def suspension_problems(lower, upper):
    """The suspension identity (see SUSPENSION_LAMBDA) between the parsed tables
    T_n (`lower`) and T_{n+1} (`upper`), both of which passed check_table.
    Returns (problems, note)."""
    p, k, n = lower["p"], lower["k"], lower["n"]
    if (upper["p"], upper["k"], upper["n"]) != (p, k, n + 1) or upper["N"] != lower["N"] + 1:
        return [f"not a suspension pair: (p, k, n, N) = ({p}, {k}, {n}, {lower['N']}) and "
                f"({upper['p']}, {upper['k']}, {upper['n']}, {upper['N']})"], None
    lam = SUSPENSION_LAMBDA.get(p)
    if lam is None:
        return [f"no suspension sign lambda is known for p = {p}"], None
    last = upper["N"]
    restricted = sorted([c, [f[:-1] for f in faces]] for c, faces in upper["terms"]
                        if all(f[-1] == last for f in faces))
    scaled = sorted([(lam * c) % p, faces] for c, faces in lower["terms"])
    if restricted == scaled:
        return [], (f"{len(restricted)} of the {len(upper['terms'])} terms for n = {n + 1} "
                    f"have every face ending at {last}; without {last} they are {lam:+d} x "
                    f"the {len(scaled)} terms for n = {n}")
    missing, extra, recoefficient = term_differences(restricted, scaled)
    message = (f"{len(restricted)} of the {len(upper['terms'])} terms for n = {n + 1} have "
               f"every face ending at {last}; without {last} they are not {lam:+d} x the "
               f"{len(scaled)} terms for n = {n}: {missing} missing, {extra} extra, "
               f"{recoefficient} with another coefficient")
    if p != 2 and restricted == sorted([(-lam * c) % p, faces] for c, faces in lower["terms"]):
        message += (f"; it holds with {-lam:+d} instead, so one of the two tables has the "
                    f"wrong global sign")
    return [message], None


def math_checks(doc):
    """Checks against known values. Returns (problems, notes)."""
    p, k, n, N = doc["p"], doc["k"], doc["n"], doc["N"]
    terms = doc["terms"]
    problems, notes = [], []
    fixed = FIXED_TABLES.get((p, k, n))
    if fixed is not None:
        if terms != fixed["terms"]:
            missing, extra, recoefficient = term_differences(terms, fixed["terms"])
            if missing or extra or recoefficient:
                problems.append(
                    f"differs from the fixed vector ({fixed['source']}): {missing} of its "
                    f"{len(fixed['terms'])} terms missing, {extra} extra, {recoefficient} "
                    f"with another coefficient")
            else:
                problems.append(f"differs from the fixed vector ({fixed['source']}) in the "
                                f"order of its terms")
        else:
            notes.append(f"= fixed vector ({fixed['source']})")
    if p == 2:
        mm = medina_mardones_terms(k, n)
        if terms != mm:
            same_op = f2_operation(terms) == f2_operation(mm)
            problems.append(
                "differs term by term from the Medina-Mardones cup-%d formula (%d vs %d "
                "terms; as F_2 cochain operations they are %s)"
                % (n - k, len(terms), len(mm), "equal" if same_op else "different"))
        else:
            notes.append("= Medina-Mardones")
    failures, nonzero = cocycle_test(terms, p, n, N)
    if failures:
        problems.append(f"P(alpha) is not a cocycle in {failures}/{COCYCLE_TRIALS} trials")
    else:
        notes.append(f"cocycle {COCYCLE_TRIALS}/{COCYCLE_TRIALS}"
                     + ("" if nonzero else " (vacuous: P(alpha) was always 0)"))
    return problems, notes


def check_table(doc, name=None, allow_unpinned=False):
    """Every check on one parsed table. Returns (problems, warnings, notes)."""
    problems, warnings, notes = [], [], []
    if not isinstance(doc, dict):
        return ["not a JSON object"], warnings, notes
    keys = set(doc)
    if keys != TABLE_KEYS:
        missing, extra = sorted(TABLE_KEYS - keys), sorted(keys - TABLE_KEYS)
        return [f"fields differ: missing {missing}, unexpected {extra}"], warnings, notes
    for key in ("N", "k", "n", "p", "q", "s"):
        if not _is_int(doc[key]):
            problems.append(f"{key} is not an integer")
    if problems:
        return problems, warnings, notes
    p, k, n = doc["p"], doc["k"], doc["n"]
    if (p, k, n) not in set(table_specs()):
        return [f"(p, k, n) = ({p}, {k}, {n}) is not one of the release's tables"], warnings, notes
    if name is not None and name != table_name(p, k, n):
        problems.append(f"file name {name} does not match (p, k, n) = ({p}, {k}, {n})")
    if doc["N"] != simplex_dim(p, k, n):
        problems.append(f"N = {doc['N']}, expected {simplex_dim(p, k, n)}")
    if doc["s"] != -k or doc["q"] != -n:
        problems.append(f"(s, q) = ({doc['s']}, {doc['q']}), expected ({-k}, {-n})")
    if doc["convention"] != CONVENTION:
        problems.append(f"convention {doc['convention']!r}, expected {CONVENTION!r}")
    if not isinstance(doc["comch_pinned"], bool) or not isinstance(doc["comch_commit"], str):
        problems.append("comch_pinned must be a boolean and comch_commit a string")
    elif not (doc["comch_pinned"] and doc["comch_commit"] == PINNED_COMMIT):
        message = (f"not from the pinned ComCH (comch_commit {doc['comch_commit']!r}, "
                   f"comch_pinned {doc['comch_pinned']})")
        (warnings if allow_unpinned else problems).append(message)
    if not isinstance(doc["terms_sha256"], str):
        problems.append("terms_sha256 is not a string")
    shape = validate_terms(doc["terms"], p, k, n)
    problems += shape
    if shape:
        return problems, warnings, notes
    if doc["terms_sha256"] != terms_sha256(doc["terms"]):
        problems.append("terms_sha256 does not match the terms")
    try:
        more, notes = math_checks(doc)
        problems += more
    except Exception as exc:  # a check that crashes is a failed check
        problems.append(f"math checks crashed: {exc!r}")
    return problems, warnings, notes


def index_document(entries, commit, pinned, version, reason):
    return {
        "call": CALL,
        "comch_commit": commit,
        "comch_pinned": pinned,
        "comch_version": version,
        "convention": CONVENTION,
        "generator": GENERATOR,
        "schema": INDEX_SCHEMA,
        "tables": sorted(entries, key=lambda e: (e["p"], e["k"], e["n"])),
        "unpinned_reason": reason,
    }


def index_entry(doc, text):
    return {
        "N": doc["N"],
        "file": table_name(doc["p"], doc["k"], doc["n"]),
        "file_sha256": sha256_bytes(text.encode("utf-8")),
        "k": doc["k"],
        "n": doc["n"],
        "p": doc["p"],
        "term_count": len(doc["terms"]),
        "terms_sha256": doc["terms_sha256"],
    }


def stray_table_files(directory, wanted):
    """Table-shaped files in `directory` that are not in `wanted` (a set of names)."""
    if not directory.is_dir():
        return []
    return sorted(f.name for f in directory.iterdir()
                  if TABLE_FILE.fullmatch(f.name) and f.name not in wanted)


def check_directory(directory, partial=False, allow_unpinned=False, out=sys.stdout,
                    standalone=True):
    """Re-verify index.json, every table it lists, and the suspension identity on
    every consecutive pair of tables. Never imports comch; when `standalone` (the
    --check mode), also asserts that nothing else did."""
    directory = Path(directory)
    problems, warnings = [], []

    def fail(message):
        problems.append(message)
        print(f"FAIL {message}", file=out)

    for message in fixed_table_problems():
        fail(f"{GENERATOR} itself: {message}")

    index_path = directory / INDEX_NAME
    if not index_path.is_file():
        fail(f"no {INDEX_NAME} in {directory}: the tables have not been generated "
             f"(see the docstring of {GENERATOR})")
        return problems, warnings
    index_bytes = index_path.read_bytes()
    try:
        index = json.loads(index_bytes)
    except ValueError as exc:
        fail(f"{INDEX_NAME} is not valid JSON: {exc}")
        return problems, warnings
    if not isinstance(index, dict) or set(index) != INDEX_KEYS:
        got = sorted(index) if isinstance(index, dict) else type(index).__name__
        fail(f"{INDEX_NAME}: fields {got}, expected {sorted(INDEX_KEYS)}")
        return problems, warnings
    if index_bytes.decode("utf-8") != json_text(index):
        fail(f"{INDEX_NAME} is not in canonical form (re-rendering it changes its bytes)")
    for key, want in (("call", CALL), ("convention", CONVENTION), ("generator", GENERATOR),
                      ("schema", INDEX_SCHEMA)):
        if index[key] != want:
            fail(f"{INDEX_NAME}: {key} = {index[key]!r}, expected {want!r}")
    pinned_ok = (index["comch_pinned"] is True and index["comch_commit"] == PINNED_COMMIT
                 and index["unpinned_reason"] is None)
    if not pinned_ok:
        message = (f"{INDEX_NAME}: not generated with the pinned ComCH (comch_commit "
                   f"{index['comch_commit']!r}, comch_pinned {index['comch_pinned']!r}, "
                   f"unpinned_reason {index['unpinned_reason']!r})")
        if allow_unpinned:
            warnings.append(message)
            print(f"WARN {message}", file=out)
        else:
            fail(message)

    entries = index["tables"]
    if not isinstance(entries, list) or not entries:
        fail(f"{INDEX_NAME}: tables must be a non-empty list")
        return problems, warnings
    expected = {table_name(*s) for s in table_specs()}
    listed = []
    for entry in entries:
        if (not isinstance(entry, dict) or set(entry) != ENTRY_KEYS
                or not isinstance(entry["file"], str)):
            fail(f"{INDEX_NAME}: malformed table entry {entry!r}")
            continue
        listed.append(entry["file"])
    if len(listed) != len(set(listed)):
        fail(f"{INDEX_NAME}: a table is listed twice")
    unknown = sorted(set(listed) - expected)
    if unknown:
        fail(f"{INDEX_NAME}: lists tables the release does not use: {unknown}")
    missing = sorted(expected - set(listed))
    if missing and not partial:
        fail(f"{INDEX_NAME}: missing tables {missing}")
    stray = stray_table_files(directory, set(listed))
    if stray:
        fail(f"table files not listed in {INDEX_NAME}: {stray}")

    total_terms = 0
    verified = {}  # (p, k, n) -> table, for the tables that passed every check above
    for entry in entries:
        if (not isinstance(entry, dict) or set(entry) != ENTRY_KEYS
                or not isinstance(entry["file"], str) or entry["file"] not in expected):
            continue
        name = entry["file"]
        before = len(problems)
        path = directory / name
        if not path.is_file():
            fail(f"{name}: listed in {INDEX_NAME} but missing")
            continue
        raw = path.read_bytes()
        if sha256_bytes(raw) != entry["file_sha256"]:
            fail(f"{name}: file SHA-256 differs from {INDEX_NAME}")
        try:
            doc = json.loads(raw)
        except ValueError as exc:
            fail(f"{name}: not valid JSON: {exc}")
            continue
        found, warned, notes = check_table(doc, name=name, allow_unpinned=allow_unpinned)
        for message in found:
            fail(f"{name}: {message}")
        for message in warned:
            warnings.append(f"{name}: {message}")
            print(f"WARN {name}: {message}", file=out)
        if found:
            continue
        if raw.decode("utf-8") != table_text(doc):
            fail(f"{name}: not in canonical form (re-rendering it changes its bytes)")
        for key, value in (("N", doc["N"]), ("k", doc["k"]), ("n", doc["n"]), ("p", doc["p"]),
                           ("term_count", len(doc["terms"])),
                           ("terms_sha256", doc["terms_sha256"])):
            if entry[key] != value:
                fail(f"{name}: {INDEX_NAME} has {key} = {entry[key]!r}, the table has {value!r}")
        if doc["comch_commit"] != index["comch_commit"] or doc["comch_pinned"] != index["comch_pinned"]:
            fail(f"{name}: comch_commit / comch_pinned differ from {INDEX_NAME}")
        if len(problems) == before:
            total_terms += len(doc["terms"])
            verified[(doc["p"], doc["k"], doc["n"])] = doc
            print(f"ok   {name}: {len(doc['terms'])} terms; {', '.join(notes)}", file=out)

    # The suspension identity, on every consecutive pair of the release. A pair is
    # skipped only under --partial, and only when the index does not list its tables.
    pairs = suspension_pairs(table_specs())
    pairs_verified, pairs_skipped = 0, 0
    for lower, upper in pairs:
        label = pair_label(lower, upper)
        absent = [table_name(*s) for s in (lower, upper) if s not in verified]
        if absent:
            if partial and all(name not in listed for name in absent):
                pairs_skipped += 1
                print(f"skip suspension {label}: {', '.join(absent)} not listed (--partial)",
                      file=out)
            else:
                fail(f"suspension {label}: not verified, because "
                     + ", ".join(f"{name} {'failed its checks' if name in listed else 'is not listed'}"
                                 for name in absent))
            continue
        try:
            found, note = suspension_problems(verified[lower], verified[upper])
        except Exception as exc:  # a check that crashes is a failed check
            found, note = [f"the check crashed: {exc!r}"], None
        for message in found:
            fail(f"suspension {label}: {message}")
        if not found:
            pairs_verified += 1
            print(f"ok   suspension {label}: {note}", file=out)
    if not partial and pairs_verified != len(pairs):
        fail(f"suspension identity: only {pairs_verified} of {len(pairs)} pairs verified")
    by_p = Counter(lower[0] for lower, _ in pairs)
    print(f"suspension identity: {pairs_verified} of {len(pairs)} pairs verified"
          + (f", {pairs_skipped} skipped (--partial)" if pairs_skipped else "") + " ("
          + "; ".join(f"p = {p}: {by_p[p]} pairs, lambda = "
                      + (f"{SUSPENSION_LAMBDA[p]:+d}" if p in SUSPENSION_LAMBDA else "unknown")
                      for p in sorted(by_p)) + ")", file=out)

    matched = sorted(s for s in FIXED_TABLES if s in verified)
    if not partial and len(matched) != len(FIXED_TABLES):
        fail(f"fixed vectors: only {len(matched)} of {len(FIXED_TABLES)} matched")
    print(f"fixed vectors: {len(matched)} of {len(FIXED_TABLES)} matched"
          + "".join(f"\n     {table_name(*s)}: {FIXED_TABLES[s]['source']}, terms_sha256 "
                    f"{FIXED_TABLES[s]['terms_sha256']}" for s in matched), file=out)

    if standalone and "comch" in sys.modules:
        fail("comch was imported during the check")
    status = "FAILED" if problems else "OK"
    print(f"{status}: {len(entries)} tables listed, {total_terms} terms verified, "
          f"{pairs_verified} of {len(pairs)} suspension pairs verified, "
          f"{len(matched)} of {len(FIXED_TABLES)} fixed vectors matched, "
          f"{len(problems)} problems, {len(warnings)} warnings"
          + (" (comch not imported)" if standalone else ""), file=out)
    return problems, warnings


# ---------------------------------------------------------------------------
# The ComCH installation
# ---------------------------------------------------------------------------

def source_tree_problems(package_dir):
    """Compare the installed comch package with PINNED_SOURCES (read only, no import)."""
    package_dir = Path(package_dir)
    problems = []
    found = {}
    for path in sorted(package_dir.rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts:
            continue
        rel = "comch/" + path.relative_to(package_dir).as_posix()
        if "/tests/" in rel:
            continue  # comch's own unit tests: never imported by the library
        if any(rel.endswith(suffix) for suffix in importlib.machinery.EXTENSION_SUFFIXES):
            problems.append(f"unexpected extension module {rel} (it would shadow the sources)")
        elif rel.endswith(".py"):
            found[rel] = path
    for rel, digest in sorted(PINNED_SOURCES.items()):
        if rel not in found:
            problems.append(f"missing {rel}")
        elif sha256_file(found[rel]) != digest:
            problems.append(f"{rel} differs from the pinned commit")
    for rel in sorted(set(found) - set(PINNED_SOURCES)):
        problems.append(f"unexpected module {rel}")
    return problems


def direct_url_problems(text):
    """Read pip's direct_url.json (PEP 610). Returns (commit or None, url or None, problems)."""
    if text is None:
        return None, None, ["no direct_url.json: comch was not installed from a git URL, "
                            "so its commit cannot be verified"]
    try:
        data = json.loads(text)
    except ValueError as exc:
        return None, None, [f"direct_url.json is not valid JSON: {exc}"]
    if not isinstance(data, dict):
        return None, None, ["direct_url.json is not a JSON object"]
    url = data.get("url")
    vcs = data.get("vcs_info")
    if not isinstance(vcs, dict):
        return None, url, ["direct_url.json has no vcs_info: not a git install"]
    commit = vcs.get("commit_id")
    problems = []
    if vcs.get("vcs") != "git":
        problems.append(f"vcs_info.vcs is {vcs.get('vcs')!r}, not 'git'")
    if commit != PINNED_COMMIT:
        problems.append(f"installed commit {commit!r} is not the pinned {PINNED_COMMIT}")
    return commit, url, problems


def inspect_install():
    """Everything about the installed comch that can be learnt without importing it."""
    try:
        dist = importlib.metadata.distribution("comch")
    except importlib.metadata.PackageNotFoundError:
        raise Refusal(f"comch is not installed for {sys.executable}; see the install "
                      f"instructions at the top of {GENERATOR}")
    commit, url, problems = direct_url_problems(dist.read_text("direct_url.json"))
    if url is not None and url.rstrip("/").removesuffix(".git") != COMCH_REPO_URL:
        print(f"note: comch was installed from {url}, not {COMCH_REPO_URL}; "
              f"the commit and source hashes decide", file=sys.stderr)
    spec = importlib.util.find_spec("comch")  # locates the package without executing it
    if spec is None or not spec.origin or not spec.submodule_search_locations:
        raise Refusal("comch has distribution metadata but no importable package")
    origin = Path(spec.origin).resolve()
    described = Path(dist.locate_file("comch/__init__.py")).resolve()
    if origin != described:
        problems.append(f"the comch on sys.path ({origin}) is not the one pip's metadata "
                        f"describes ({described})")
    problems += source_tree_problems(origin.parent)
    if dist.version != COMCH_VERSION:
        problems.append(f"version {dist.version}, expected {COMCH_VERSION}")
    return {"commit": commit or "unknown", "version": dist.version, "origin": origin,
            "problems": problems}


def import_steenrod(install):
    """Import comch with bytecode compiled afresh from the verified sources."""
    with tempfile.TemporaryDirectory(prefix="comch-pycache-") as fresh:
        saved = sys.pycache_prefix
        sys.pycache_prefix = fresh
        try:
            import comch
            from comch.steenrod import Steenrod
        finally:
            sys.pycache_prefix = saved
    if Path(comch.__file__).resolve() != install["origin"]:
        raise Refusal(f"imported comch from {comch.__file__}, expected {install['origin']}")
    return comch, Steenrod


def terms_from_element(element, p, k, n):
    """Convert ComCH's SimplicialElement to table terms. Returns (terms, renormalised, problems)."""
    problems = []
    if type(element).__name__ != "SimplicialElement":
        problems.append(f"ComCH returned {type(element).__name__}, not SimplicialElement")
    if getattr(element, "torsion", None) != p:
        problems.append(f"ComCH returned torsion {getattr(element, 'torsion', None)!r}, not {p}")
    terms, renormalised = [], 0
    for key, value in element.items():
        if not (isinstance(key, tuple) and len(key) == p
                and all(isinstance(f, tuple) and all(_is_int(v) for v in f) for f in key)):
            problems.append(f"malformed key {key!r}")
            continue
        if not _is_int(value):
            problems.append(f"non-integer coefficient {value!r} on {key!r}")
            continue
        c = value % p
        if c != value:
            renormalised += 1
        if c:
            terms.append([c, [[int(v) for v in f] for f in key]])
    return sort_terms(terms), renormalised, problems


# ---------------------------------------------------------------------------
# Modes
# ---------------------------------------------------------------------------

def install_status(allow_unpinned):
    """Return (install, pinned, reason) or raise Refusal."""
    install = inspect_install()
    if install["problems"]:
        reason = "; ".join(install["problems"])
        if not allow_unpinned:
            raise Refusal("the installed comch is not the pinned commit:\n  - "
                          + "\n  - ".join(install["problems"])
                          + "\nInstall it as the docstring says, or pass --allow-unpinned "
                            "(recorded in every table).")
        print(f"WARNING: --allow-unpinned: {reason}", file=sys.stderr)
        return install, False, reason
    return install, True, None


def run_verify_only(directory, allow_unpinned):
    install, pinned, reason = install_status(allow_unpinned)
    print(f"comch {install['version']} at {install['origin'].parent}")
    print(f"commit {install['commit']} ({'pinned' if pinned else 'NOT pinned: ' + reason})")
    print(f"all {len(PINNED_SOURCES)} modules match the pinned commit" if pinned
          else "sources not verified")
    stray = stray_table_files(directory, {table_name(*s) for s in table_specs()})
    if stray:
        raise Refusal(f"stray table files in {directory}: {stray}")
    print(f"would write {len(table_specs())} tables and {INDEX_NAME} to {directory}:")
    for spec in table_specs():
        print(f"  {table_name(*spec)}  N = {simplex_dim(*spec)}, "
              f"surjection degree {surjection_degree(*spec)}, "
              f"iterated diagonal {diagonal_size(*spec)} summands")
    if "comch" in sys.modules:
        raise RuntimeError("comch was imported by --verify-only")
    print("comch was not imported")
    return 0


def run_generate(directory, allow_unpinned):
    broken = fixed_table_problems()
    if broken:
        for message in broken:
            print(f"FAIL {GENERATOR} itself: {message}", file=sys.stderr)
        print("FAILED before computing anything; nothing written", file=sys.stderr)
        return 1
    install, pinned, reason = install_status(allow_unpinned)
    wanted = {table_name(*s) for s in table_specs()}
    stray = stray_table_files(directory, wanted)
    if stray:
        raise Refusal(f"stray table files in {directory}: {stray}; remove them first")
    comch, Steenrod = import_steenrod(install)
    print(f"comch {getattr(comch, '__version__', '?')} from {Path(comch.__file__).parent}, commit "
          f"{install['commit']} ({'pinned' if pinned else 'NOT pinned'})", file=sys.stderr)

    specs = sorted(table_specs(), key=lambda s: (diagonal_size(*s), s))
    docs = []
    started = time.perf_counter()
    for i, (p, k, n) in enumerate(specs, start=1):
        name = table_name(p, k, n)
        slow = " (slow: expect tens of minutes)" if diagonal_size(p, k, n) > 10_000 else ""
        print(f"[{i}/{len(specs)}] {name}: N = {simplex_dim(p, k, n)}, iterated diagonal "
              f"{diagonal_size(p, k, n)} summands{slow} ...", file=sys.stderr, flush=True)
        t0 = time.perf_counter()
        try:
            element = Steenrod.chain_operations(p, -k, -n, bockstein=False,
                                                shape="simplex", convention=CONVENTION)
            seconds = time.perf_counter() - t0
            terms, renormalised, problems = terms_from_element(element, p, k, n)
            doc = table_document(p, k, n, terms, install["commit"], pinned)
            found, _, notes = check_table(doc, allow_unpinned=allow_unpinned)
        except Exception:
            print(traceback.format_exc(), file=sys.stderr)
            print(f"FAILED: exception while computing {name}; nothing written", file=sys.stderr)
            return 1
        problems += found
        if problems:
            for message in problems:
                print(f"FAIL {name}: {message}", file=sys.stderr)
            print(f"FAILED on {name}; nothing written", file=sys.stderr)
            return 1
        print(f"    {seconds:.1f} s, {len(terms)} terms, {renormalised} coefficients "
              f"re-normalised; {', '.join(notes)}", file=sys.stderr, flush=True)
        docs.append(doc)

    # The suspension identity on every consecutive pair, before anything is written.
    by_spec = {(doc["p"], doc["k"], doc["n"]): doc for doc in docs}
    pairs = suspension_pairs(table_specs())
    failed_pairs = 0
    for lower, upper in pairs:
        label = pair_label(lower, upper)
        try:
            found, note = suspension_problems(by_spec[lower], by_spec[upper])
        except Exception:
            print(traceback.format_exc(), file=sys.stderr)
            found, note = ["the check crashed"], None
        for message in found:
            print(f"FAIL suspension {label}: {message}", file=sys.stderr)
        if found:
            failed_pairs += 1
        else:
            print(f"    suspension {label}: {note}", file=sys.stderr)
    if failed_pairs:
        print(f"FAILED: the suspension identity fails on {failed_pairs} of {len(pairs)} pairs; "
              f"nothing written", file=sys.stderr)
        return 1
    print(f"suspension identity: all {len(pairs)} pairs hold", file=sys.stderr, flush=True)

    directory.mkdir(parents=True, exist_ok=True)
    entries = []
    for doc in docs:
        text = table_text(doc)
        write_atomic(directory / table_name(doc["p"], doc["k"], doc["n"]), text)
        entries.append(index_entry(doc, text))
    index = index_document(entries, install["commit"], pinned, install["version"], reason)
    write_atomic(directory / INDEX_NAME, json_text(index))
    print(f"wrote {len(docs)} tables and {INDEX_NAME} to {directory} in "
          f"{time.perf_counter() - started:.0f} s; re-verifying from disk", file=sys.stderr)
    problems, _ = check_directory(directory, allow_unpinned=allow_unpinned, standalone=False)
    return 1 if problems else 0


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog=GENERATOR,
        description="Compute the ComCH chain tables for Steenrod operations, or verify them.",
        epilog="See the module docstring for install and run instructions.")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true",
                      help="re-verify existing tables (never imports comch)")
    mode.add_argument("--verify-only", action="store_true",
                      help="check the comch installation and list the tables, without importing comch")
    parser.add_argument("--dir", type=Path, default=DEFAULT_DIR,
                        help=f"table directory (default: {DEFAULT_DIR.relative_to(REPO_ROOT)})")
    parser.add_argument("--allow-unpinned", action="store_true",
                        help="accept a comch other than the pinned commit; recorded in the output")
    parser.add_argument("--partial", action="store_true",
                        help="with --check: accept an index listing a subset of the tables")
    args = parser.parse_args(argv)
    if args.partial and not args.check:
        parser.error("--partial only applies to --check")
    try:
        if args.check:
            problems, _ = check_directory(args.dir, partial=args.partial,
                                          allow_unpinned=args.allow_unpinned)
            return 1 if problems else 0
        if args.verify_only:
            return run_verify_only(args.dir, args.allow_unpinned)
        return run_generate(args.dir, args.allow_unpinned)
    except Refusal as exc:
        print(f"REFUSED: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
