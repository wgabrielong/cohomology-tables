#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Wern Juin Gabriel Ong
# SPDX-License-Identifier: GPL-3.0-or-later
"""
sq_oracle -- an independent oracle for Steenrod squares over F_2.

This module recomputes Sq^k on the cohomology of a finite simplicial complex,
in the basis a ring record names, from nothing but the canonical facet text and
the record. It is the p = 2 cross-check of the Julia package FpKernel: it shares
no code with it, it uses only the Python standard library, and it evaluates the
cup-i products by a different enumeration (one simplex at a time, summing over
the subsets U of Medina-Mardones' formula, rather than pairing up faces of a
representative's support).

Mathematics
-----------
Complex. The canonical facet text (0-based labels, one facet per line, labels
ascending and comma-separated, facets in lexicographic order, no trailing
newline) is read, and every face of every facet is generated. Faces of one
dimension are indexed in a fixed order; the elimination below takes the pivot
of a vector to be its largest index. A cochain over F_2 is a Python int used as
a bitset over the face indices of its degree.

Coboundary. (delta a)(s) = sum_i a(d_i s); over F_2 the signs vanish. Column t
of delta^d is the bitset of the (d+1)-faces that contain the d-face t.

Coboundaries B^d. The columns of delta^(d-1) are reduced to echelon form (one
vector per pivot). Clearing: if a d-face s is the pivot of some vector of B^d,
then column s of delta^d is a combination of columns of smaller index (because
delta^d kills that vector), so it is skipped when B^(d+1) is computed. The set
of pivots of a subspace does not depend on the echelon basis chosen, so this is
valid whatever order the columns are reduced in. Then

    rank delta^d = |pivots of B^(d+1)|,
    dim H^d      = f_d - rank delta^d - rank delta^(d-1).

Coordinates. A cocycle z is first put in normal form modulo B^d (no set bit at a
pivot of B^d; unique, since the non-pivot positions span a complement of B^d).
The stored representatives are reduced the same way and then against each other,
each reduced vector carrying the combination of *stored* representatives it is.
Reducing the normal form of z against them gives the coordinates of [z] in the
stored basis.

Steenrod squares. Medina-Mardones, arXiv:2105.08025, Def. 7: for the standard
N-simplex and U = {u_1 < ... < u_(N-i)} in {0..N} (j is 1-based),

    U^0 = {u_j : u_j = j mod 2},   U^1 = U \\ U^0,
    Delta_i [0..N] = sum_U  d_(U^0)[0..N] (x) d_(U^1)[0..N],

where d_V deletes the vertices at the positions in V. Then
(a cup_i b)(s) = sum_U a(d_(U^0) s) . b(d_(U^1) s), and for |x| = n,
Sq^k x = x cup_(n-k) x, a cochain of degree n + k. On an (n+k)-simplex only the
U with |U| = 2k and |U^0| = |U^1| = k contribute. At i = 0 this is the
Alexander-Whitney diagonal, so Sq^n x = x cup x; at k = 0 it is the identity.

The oracle evaluates Sq^k x on every (n+k)-face of the complex, for every basis
class x in H^n and every k = 1..n with n + k <= dim, and separately computes
x cup x by the plain Alexander-Whitney formula
(x cup x)(v_0..v_2n) = x(v_0..v_n) . x(v_n..v_2n) to check Sq^n x = x cup x on
cochains.

Fail closed. Every check below must pass before any operation is reported;
otherwise the oracle reports which check failed and nothing else.

Usage
-----
    python3 -I oracle/sq_oracle.py --facets F --record R --out O
    python3 -I oracle/sq_oracle.py --facets F --out O          # own basis, no record
    python3 -I oracle/sq_oracle.py --all --cache cache/canonical --records records --out DIR
    python3 -I oracle/sq_oracle.py --compare DIR --steenrod records [--out FILE]

See oracle/README.md for the output format.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import operator
import os
import platform
import re
import sys
import time
import traceback

ORACLE_VERSION = "1.0.0"
OUTPUT_SCHEMA = "cohomology-tables/sq-oracle/1"

# Face order used for elimination. Every order gives the same ranks and the same
# coordinates (the unit tests check this); the order only changes how much
# fill-in the elimination suffers, hence its speed.
FACE_ORDERS = ("lex", "revlex", "colex", "revcolex")
DEFAULT_FACE_ORDER = "revlex"

METHOD = {
    "complex": "all faces of the canonical facet text, indexed per degree; "
               "F_2 cochains as bitsets over face indices",
    "coboundary": "(delta a)(s) = sum_i a(d_i s) over F_2",
    "linear_algebra": "column echelon form of delta^(d-1) over F_2 with the pivot at the "
                      "largest face index, clearing between consecutive degrees; "
                      "dim H^d = f_d - rank delta^d - rank delta^(d-1)",
    "coordinates": "normal form modulo B^d, then reduction against the stored "
                   "representatives, tracking each reduced vector as a combination "
                   "of the stored ones",
    "Sq": "Sq^k x = x cup_(n-k) x with the cup-i coproduct of Medina-Mardones, "
          "arXiv:2105.08025, Def. 7, evaluated simplex by simplex: (Sq^k x)(s) = "
          "sum over U in {0..n+k}, |U| = 2k, |U^0| = |U^1| = k, of "
          "x(d_(U^0) s) x(d_(U^1) s)",
    "square_check": "x cup x by the Alexander-Whitney formula "
                    "(a cup b)(v_0..v_(p+q)) = a(v_0..v_p) b(v_p..v_(p+q))",
}


class OracleError(Exception):
    """A failed check. The oracle fails closed: no operation is reported."""

    def __init__(self, check: str, message: str):
        super().__init__(f"{check}: {message}")
        self.check = check
        self.message = message


### -------------------------------------------------------------------------
### JSON in the style of src/records.jl (sorted keys, 2-space indent for
### objects, arrays inline, trailing newline)
### -------------------------------------------------------------------------

def _json_str(s: str) -> str:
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


def _json(v, indent: int, out: list) -> None:
    if v is None:
        out.append("null")
    elif v is True:
        out.append("true")
    elif v is False:
        out.append("false")
    elif isinstance(v, int):
        out.append(str(v))
    elif isinstance(v, float):
        if v != v or v in (float("inf"), float("-inf")):
            raise ValueError("non-finite float in JSON output")
        out.append(repr(round(v, 6)))
    elif isinstance(v, str):
        out.append(_json_str(v))
    elif isinstance(v, (list, tuple)):
        if not v:
            out.append("[]")
            return
        out.append("[")
        for i, x in enumerate(v):
            if i:
                out.append(", ")
            _json(x, indent, out)
        out.append("]")
    elif isinstance(v, dict):
        if not v:
            out.append("{}")
            return
        pad, inner = " " * indent, " " * (indent + 2)
        out.append("{\n")
        keys = sorted(v.keys(), key=str)
        for i, k in enumerate(keys):
            out.append(inner)
            out.append(_json_str(str(k)))
            out.append(": ")
            _json(v[k], indent + 2, out)
            if i < len(keys) - 1:
                out.append(",")
            out.append("\n")
        out.append(pad + "}")
    else:
        out.append(_json_str(str(v)))


def json_string(d: dict) -> str:
    """Serialise `d` like records.jl's `json_string`: deterministic, trailing newline."""
    out: list = []
    _json(d, 0, out)
    out.append("\n")
    return "".join(out)


def write_atomic(path: str, text: str) -> None:
    """Write via a temporary file in the same directory, then rename."""
    d = os.path.dirname(os.path.abspath(path))
    tmp = os.path.join(d, "." + os.path.basename(path) + ".tmp")
    try:
        with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise


### -------------------------------------------------------------------------
### Facet text
### -------------------------------------------------------------------------

_LABEL = re.compile(r"(?:0|[1-9][0-9]*)\Z", re.ASCII)


def parse_facet_text(text: str) -> list:
    """Parse canonical facet text into a list of strictly increasing int tuples.

    Strict: decimal labels without signs, spaces or leading zeros, strictly
    increasing within a facet, no empty line. A trailing newline is tolerated
    here and flagged by `canonical_problems`.
    """
    if text == "":
        raise OracleError("facet_text", "the facet text is empty")
    lines = text.split("\n")
    if lines[-1] == "":
        lines.pop()
    facets = []
    for no, line in enumerate(lines, start=1):
        if line == "":
            raise OracleError("facet_text", f"line {no} is empty")
        parts = line.split(",")
        for part in parts:
            if not _LABEL.match(part):
                raise OracleError("facet_text", f"line {no}: {part!r} is not a canonical decimal label")
        f = tuple(int(part) for part in parts)
        if any(f[i] >= f[i + 1] for i in range(len(f) - 1)):
            raise OracleError("facet_text", f"line {no}: labels are not strictly increasing")
        facets.append(f)
    return facets


def canonical_text(facets) -> str:
    """The canonical rendering of a facet list (docs/CANONICALIZATION.md)."""
    return "\n".join(",".join(str(v) for v in f) for f in sorted(tuple(sorted(f)) for f in facets))


def canonical_problems(text: str, facets: list, cx: "Complex") -> list:
    """Reasons why `text` is not the canonical form of the complex it lists ([] if it is)."""
    problems = []
    if text.endswith("\n"):
        problems.append("trailing newline")
    if any(facets[i] >= facets[i + 1] for i in range(len(facets) - 1)):
        problems.append("facets are not in strictly increasing lexicographic order")
    labels = {v for f in facets for v in f}
    if labels != set(range(len(labels))):
        problems.append("vertex labels are not exactly 0..n-1")
    # every listed facet must be maximal: no face one dimension up contains it
    for f in facets:
        d = len(f) - 1
        if d < cx.dim and cx.coboundary_columns(d)[cx.index[d][f]]:
            problems.append(f"listed facet {list(f)} is a face of a larger face")
            break
    return problems


### -------------------------------------------------------------------------
### The complex
### -------------------------------------------------------------------------

def _sort_faces(faces, order: str) -> list:
    if order == "lex":
        return sorted(faces)
    if order == "revlex":
        return sorted(faces, reverse=True)
    if order == "colex":
        return sorted(faces, key=lambda f: f[::-1])
    if order == "revcolex":
        return sorted(faces, key=lambda f: f[::-1], reverse=True)
    raise ValueError(f"unknown face order {order!r}; expected one of {FACE_ORDERS}")


def bits_from_indices(indices) -> int:
    v = 0
    for i in indices:
        v |= 1 << i
    return v


def indices_from_bits(v: int) -> list:
    out = []
    while v:
        low = v & -v
        out.append(low.bit_length() - 1)
        v ^= low
    return out


class Complex:
    """A finite simplicial complex: faces per degree as sorted vertex tuples, indexed."""

    def __init__(self, facets, order: str = DEFAULT_FACE_ORDER):
        facets = [tuple(f) for f in facets]
        if not facets:
            raise OracleError("complex", "no facets")
        for f in facets:
            if not f or any(f[i] >= f[i + 1] for i in range(len(f) - 1)):
                raise OracleError("complex", f"facet {list(f)} is not a strictly increasing vertex tuple")
        self.dim = max(len(f) for f in facets) - 1
        layers = [set() for _ in range(self.dim + 1)]
        for f in facets:
            for r in range(1, len(f) + 1):
                layers[r - 1].update(itertools.combinations(f, r))
        self.order = order
        self.faces = [_sort_faces(L, order) for L in layers]
        self.index = [{f: i for i, f in enumerate(F)} for F in self.faces]
        self.f_vector = [len(F) for F in self.faces]
        self._cols: dict = {}

    def coboundary_columns(self, d: int) -> list:
        """delta^d as columns: entry t is the bitset of (d+1)-faces containing d-face t."""
        cols = self._cols.get(d)
        if cols is not None:
            return cols
        if d < 0 or d > self.dim:
            raise ValueError(f"degree {d} outside 0..{self.dim}")
        n = self.f_vector[d]
        if d == self.dim:
            cols = [0] * n
        else:
            idx = self.index[d]
            lists = [[] for _ in range(n)]
            for j, s in enumerate(self.faces[d + 1]):
                for i in range(len(s)):
                    lists[idx[s[:i] + s[i + 1:]]].append(j)
            cols = [bits_from_indices(L) for L in lists]
        self._cols[d] = cols
        return cols

    def coboundary(self, d: int, z: int) -> int:
        """delta^d z for a d-cochain z given as a bitset."""
        cols = self.coboundary_columns(d)
        out = 0
        for t in indices_from_bits(z):
            out ^= cols[t]
        return out

    def bits(self, d: int, faces) -> int:
        """The bitset of a set of d-faces (each a sorted vertex tuple)."""
        idx = self.index[d]
        try:
            return bits_from_indices(idx[f] for f in faces)
        except KeyError as e:
            raise OracleError("face_lookup", f"{list(e.args[0])} is not a {d}-face of the complex") from None

    def faces_of(self, d: int, z: int) -> frozenset:
        F = self.faces[d]
        return frozenset(F[i] for i in indices_from_bits(z))


### -------------------------------------------------------------------------
### F_2 linear algebra on bitsets
### -------------------------------------------------------------------------

def eliminate(columns, skip=(), track: bool = False):
    """Column-reduce bitsets over F_2, pivot = highest set bit, in index order.

    Columns whose index is in `skip` are not reduced (clearing). Returns
    `(pivots, kernel)`: `pivots` maps each pivot bit to its echelon vector (to
    `(vector, tag)` when `track`), and when `track` is set `kernel` lists the
    tags (bitsets over column indices) of the columns that reduced to zero.
    """
    pivots: dict = {}
    kernel: list = []
    if track:
        for t, v in enumerate(columns):
            if t in skip:
                continue
            tag = 1 << t
            while v:
                p = v.bit_length() - 1
                e = pivots.get(p)
                if e is None:
                    pivots[p] = (v, tag)
                    break
                v ^= e[0]
                tag ^= e[1]
            else:
                kernel.append(tag)
    else:
        for t, v in enumerate(columns):
            if t in skip:
                continue
            while v:
                p = v.bit_length() - 1
                w = pivots.get(p)
                if w is None:
                    pivots[p] = v
                    break
                v ^= w
    return pivots, kernel


def reduce_mod(v: int, pivots: dict) -> int:
    """The normal form of v modulo the span of an echelon dict (pivot -> vector).

    The result has no set bit at any pivot position; it is unique, because the
    non-pivot positions span a complement of the span.
    """
    out = 0
    while v:
        p = v.bit_length() - 1
        w = pivots.get(p)
        if w is None:
            bit = 1 << p
            out |= bit
            v ^= bit
        else:
            v ^= w
    return out


class F2Cohomology:
    """Echelon forms of every B^d, the ranks of every delta^d and dim H^d(K; F_2).

    With `track`, also a basis of H^d: the columns of delta^d that reduce to
    zero carry, as their tags, cocycles whose top bits are distinct non-pivots
    of B^d, hence independent modulo B^d.
    """

    def __init__(self, cx: Complex, track: bool = False):
        self.cx = cx
        top = cx.dim
        self.B: list = [dict() for _ in range(top + 1)]    # B[d]: pivot -> vector
        self.own_cocycles: list = [[] for _ in range(top + 1)]
        self.seconds: list = []
        for d in range(top + 1):
            t0 = time.perf_counter()
            pivots, kernel = eliminate(cx.coboundary_columns(d), skip=self.B[d], track=track)
            if d < top:
                self.B[d + 1] = {p: e[0] for p, e in pivots.items()} if track else pivots
            elif pivots:
                raise AssertionError("top-degree coboundary is not zero")
            if track:
                self.own_cocycles[d] = kernel
            self.seconds.append(time.perf_counter() - t0)
        self.rank = [len(self.B[d + 1]) for d in range(top)] + [0]
        self.betti = [cx.f_vector[d] - self.rank[d] - len(self.B[d]) for d in range(top + 1)]


class DegreeBasis:
    """A basis of H^d given by cocycles, with coordinates of any cocycle in it."""

    def __init__(self, degree: int, B: dict, reps: list):
        self.degree = degree
        self.B = B
        self.size = len(reps)
        self.ech: dict = {}            # pivot -> (vector in normal form, combination bitset)
        for i, z in enumerate(reps):
            w = reduce_mod(z, B)
            c = 1 << i
            while w:
                p = w.bit_length() - 1
                e = self.ech.get(p)
                if e is None:
                    self.ech[p] = (w, c)
                    break
                w ^= e[0]
                c ^= e[1]
            else:
                raise OracleError(
                    "representatives_independent",
                    f"degree {degree}: representative {i + 1} is a combination of "
                    f"representatives {sorted(j + 1 for j in indices_from_bits(c ^ (1 << i)))} "
                    "modulo coboundaries")

    def coords(self, z: int) -> list:
        """Coordinates of the class of the cocycle z in this basis (list of 0/1)."""
        w = reduce_mod(z, self.B)
        c = 0
        while w:
            p = w.bit_length() - 1
            e = self.ech.get(p)
            if e is None:
                raise OracleError("coordinates",
                                  f"degree {self.degree}: cochain is not in the span of the "
                                  "basis and the coboundaries (not a cocycle?)")
            w ^= e[0]
            c ^= e[1]
        return [(c >> i) & 1 for i in range(self.size)]


### -------------------------------------------------------------------------
### Cup-i products (Medina-Mardones) and the Alexander-Whitney cup product
### -------------------------------------------------------------------------

def cup_i_coproduct(N: int, i: int) -> list:
    """Delta_i on the standard N-simplex, arXiv:2105.08025, Def. 7.

    One term per U = {u_1 < ... < u_(N-i)} in {0..N}: the pair
    (d_(U^0)[0..N], d_(U^1)[0..N]) of faces, each a tuple of vertex positions,
    where U^0 = {u_j : u_j = j mod 2} with j 1-based and U^1 = U \\ U^0.
    Empty when i < 0 or i > N.
    """
    if i < 0 or i > N:
        return []
    full = range(N + 1)
    out = []
    for U in itertools.combinations(full, N - i):
        U0 = {u for j, u in enumerate(U, start=1) if (u - j) % 2 == 0}
        U1 = set(U) - U0
        out.append((tuple(v for v in full if v not in U0), tuple(v for v in full if v not in U1)))
    return out


def cup_i_terms(p: int, q: int, i: int) -> list:
    """The terms of Delta_i[0..p+q-i] in bidegree (p, q): pairs of position tuples."""
    N = p + q - i
    return [(l, r) for (l, r) in cup_i_coproduct(N, i) if len(l) == p + 1 and len(r) == q + 1]


def sq_terms(n: int, k: int) -> list:
    """The U-terms of Sq^k on degree n: Delta_(n-k)[0..n+k] in bidegree (n, n)."""
    return cup_i_terms(n, n, n - k)


def _getter(positions: tuple):
    if len(positions) == 1:
        (p,) = positions
        return lambda s: (s[p],)
    return operator.itemgetter(*positions)


def evaluate_cup_i(cx: Complex, a: frozenset, p: int, b: frozenset, q: int, i: int) -> frozenset:
    """a cup_i b, simplex by simplex, for F_2 cochains given by their supports.

    `a` and `b` are sets of faces of degrees p and q. Returns the support of the
    (p+q-i)-cochain: the faces s where sum_U a(d_(U^0) s) b(d_(U^1) s) is odd.
    """
    N = p + q - i
    if N < 0 or N > cx.dim:
        return frozenset()
    getters = [(_getter(l), _getter(r)) for l, r in cup_i_terms(p, q, i)]
    if not getters or not a or not b:
        return frozenset()
    out = []
    for s in cx.faces[N]:
        c = 0
        for gl, gr in getters:
            if gl(s) in a and gr(s) in b:
                c ^= 1
        if c:
            out.append(s)
    return frozenset(out)


def steenrod_square(cx: Complex, x: frozenset, n: int, k: int) -> frozenset:
    """Sq^k x = x cup_(n-k) x for an F_2 n-cochain x (support), simplex by simplex."""
    return evaluate_cup_i(cx, x, n, x, n, n - k)


def aw_cup(cx: Complex, a: frozenset, p: int, b: frozenset, q: int) -> frozenset:
    """Alexander-Whitney: (a cup b)(v_0..v_(p+q)) = a(v_0..v_p) b(v_p..v_(p+q))."""
    N = p + q
    if N > cx.dim or not a or not b:
        return frozenset()
    return frozenset(s for s in cx.faces[N] if s[:p + 1] in a and s[p:] in b)


### -------------------------------------------------------------------------
### Spaces with a chosen basis: stored (from a ring record) or own
### -------------------------------------------------------------------------

class Checks:
    """Named checks; `fail` raises, so a result exists only if all passed."""

    def __init__(self):
        self.status: dict = {}
        self.notes: dict = {}

    def ok(self, name: str, note: str | None = None) -> None:
        self.status[name] = "pass"
        if note:
            self.notes[name] = note

    def na(self, name: str, note: str) -> None:
        self.status[name] = "not_applicable"
        self.notes[name] = note

    def fail(self, name: str, message: str):
        self.status[name] = "fail"
        self.notes[name] = message
        raise OracleError(name, message)

    def require(self, cond: bool, name: str, message: str) -> None:
        if not cond:
            self.fail(name, message)


class Space:
    """A complex together with a basis of H^d(K; F_2) in every degree."""

    def __init__(self, cx: Complex, coh: F2Cohomology, labels: list, reps: list):
        self.cx = cx
        self.coh = coh
        self.labels = labels                       # labels[d][j]
        self.reps = reps                           # reps[d][j]: bitset of d-faces
        self.supports = [[cx.faces_of(d, z) for z in reps[d]] for d in range(cx.dim + 1)]
        self.bases = [DegreeBasis(d, coh.B[d], reps[d]) for d in range(cx.dim + 1)]


def _labels(d: int, k: int) -> list:
    if d == 0 and k == 1:
        return ["1"]
    if k == 1:
        return [f"x{d}"]
    return [f"x{d}_{j}" for j in range(1, k + 1)]


def own_basis_space(cx: Complex) -> Space:
    """Own-basis mode: a basis of H^d from the tracked elimination (tests, no record)."""
    coh = F2Cohomology(cx, track=True)
    reps = coh.own_cocycles
    for d in range(cx.dim + 1):
        if len(reps[d]) != coh.betti[d]:
            raise OracleError("own_basis", f"degree {d}: found {len(reps[d])} classes, dim H^d = {coh.betti[d]}")
        for z in reps[d]:
            if cx.coboundary(d, z):
                raise OracleError("own_basis", f"degree {d}: a basis cocycle is not a cocycle")
    labels = [_labels(d, len(reps[d])) for d in range(cx.dim + 1)]
    return Space(cx, coh, labels, reps)


def _record_reps(rec: dict, cx: Complex, checks: Checks):
    """Parse cohomology[d] of a ring record into labels and bitsets, failing closed."""
    coh_blocks = rec.get("cohomology")
    checks.require(isinstance(coh_blocks, list) and len(coh_blocks) == cx.dim + 1,
                   "record_shape", f"cohomology must list degrees 0..{cx.dim}")
    labels, reps = [], []
    for d, blk in enumerate(coh_blocks):
        checks.require(isinstance(blk, dict) and blk.get("degree") == d, "record_shape",
                       f"cohomology[{d}] does not have degree {d}")
        lab = blk.get("basis_labels")
        rs = blk.get("cocycle_representatives")
        checks.require(isinstance(lab, list) and all(isinstance(s, str) for s in lab), "record_shape",
                       f"degree {d}: basis_labels is not a list of strings")
        checks.require(isinstance(rs, list) and len(rs) == len(lab), "record_shape",
                       f"degree {d}: {len(lab)} labels but "
                       f"{len(rs) if isinstance(rs, list) else 'no'} representatives")
        dreps = []
        for j, terms in enumerate(rs):
            checks.require(isinstance(terms, list), "record_shape", f"degree {d}, class {j + 1}: not a list")
            seen = set()
            for term in terms:
                checks.require(isinstance(term, dict) and set(term) >= {"face", "coefficient"},
                               "record_shape", f"degree {d}, class {j + 1}: malformed term {term!r}")
                face, coeff = term["face"], term["coefficient"]
                checks.require(coeff in ("0", "1"), "representative_coefficients",
                               f"degree {d}, class {j + 1}: coefficient {coeff!r} is not a residue mod 2")
                checks.require(isinstance(face, list) and len(face) == d + 1
                               and all(isinstance(v, int) and not isinstance(v, bool) for v in face)
                               and all(face[i] < face[i + 1] for i in range(d)),
                               "representative_faces",
                               f"degree {d}, class {j + 1}: {face!r} is not a sorted {d}-face")
                f = tuple(face)
                checks.require(f in cx.index[d], "representative_faces",
                               f"degree {d}, class {j + 1}: {face!r} is not a face of the complex")
                checks.require(f not in seen, "representative_faces",
                               f"degree {d}, class {j + 1}: face {face!r} is listed twice")
                seen.add(f)
            dreps.append(cx.bits(d, [tuple(t["face"]) for t in terms if t["coefficient"] == "1"]))
        labels.append(list(lab))
        reps.append(dreps)
    return labels, reps


def stored_basis_space(cx: Complex, rec: dict, checks: Checks, timings: dict) -> Space:
    """Stored-basis mode: the gate, then a Space in the record's basis."""
    t0 = time.perf_counter()
    coh = F2Cohomology(cx, track=False)
    timings["elimination"] = time.perf_counter() - t0
    timings["elimination_by_degree"] = coh.seconds
    t0 = time.perf_counter()
    labels, reps = _record_reps(rec, cx, checks)
    checks.ok("record_shape")
    checks.ok("representative_faces")
    checks.ok("representative_coefficients")

    for d in range(cx.dim + 1):
        for j, z in enumerate(reps[d]):
            if cx.coboundary(d, z):
                checks.fail("representatives_are_cocycles",
                            f"degree {d}, class {j + 1} ({labels[d][j]}): delta z != 0 over F_2")
    checks.ok("representatives_are_cocycles", f"{sum(len(r) for r in reps)} representatives")

    for d in range(cx.dim + 1):
        checks.require(len(reps[d]) == coh.betti[d], "representative_count",
                       f"degree {d}: {len(reps[d])} representatives but dim H^{d}(K; F_2) = {coh.betti[d]}")
    checks.ok("representative_count", f"dim H^d(K; F_2) = {coh.betti}")

    try:
        space = Space(cx, coh, labels, reps)
    except OracleError as e:
        checks.fail(e.check, e.message)
    checks.ok("representatives_independent")

    # the coordinates of each stored representative are its unit vector
    for d in range(cx.dim + 1):
        for j, z in enumerate(reps[d]):
            c = space.bases[d].coords(z)
            if c != [int(i == j) for i in range(len(reps[d]))]:
                checks.fail("stored_basis_coordinates", f"degree {d}, class {j + 1}: coords {c}")
    checks.ok("stored_basis_coordinates")
    timings["gate"] = time.perf_counter() - t0
    return space


### -------------------------------------------------------------------------
### The operations
### -------------------------------------------------------------------------

def sq_slots(dim: int):
    """(n, k) for k = 1..n with n + k <= dim, in the output order."""
    return [(n, k) for n in range(1, dim + 1) for k in range(1, n + 1) if n + k <= dim]


def compute_operations(space: Space, checks: Checks) -> list:
    """Sq^k of every basis class, in the space's basis; zero images included."""
    cx = space.cx
    ops = []
    n_aw = 0
    for n, k in sq_slots(cx.dim):
        for j, x in enumerate(space.supports[n]):
            sq = steenrod_square(cx, x, n, k)
            z = cx.bits(n + k, sq)
            if cx.coboundary(n + k, z):
                checks.fail("images_are_cocycles", f"Sq^{k} of degree-{n} class {j + 1} is not a cocycle")
            if k == n:
                if sq != aw_cup(cx, x, n, x, n):
                    checks.fail("sq_top_equals_aw_square",
                                f"Sq^{n} x != x cup x on cochains for degree-{n} class {j + 1}")
                n_aw += 1
            try:
                c = space.bases[n + k].coords(z)
            except OracleError as e:
                checks.fail(e.check, e.message)
            ops.append({
                "op": "Sq",
                "k": k,
                "a": {"degree": n, "index": j + 1, "label": space.labels[n][j]},
                "image_degree": n + k,
                "coefficients": [str(b) for b in c],
            })
    if ops:
        checks.ok("images_are_cocycles", f"{len(ops)} images")
    else:
        checks.na("images_are_cocycles", "no slot (n, k) with a source class")
    if n_aw:
        checks.ok("sq_top_equals_aw_square", f"{n_aw} classes, compared as cochains")
    else:
        checks.na("sq_top_equals_aw_square", "no class x with 2|x| <= dim")
    return ops


def _structure_table(rec: dict, space: Space, checks: Checks) -> dict:
    """(deg_a, idx_a, deg_b, idx_b) -> coefficient list, from structure_constants."""
    table = {}
    sc = rec.get("structure_constants")
    checks.require(isinstance(sc, list), "structure_constants_shape", "structure_constants is not a list")
    for e in sc:
        try:
            a, b = e["a"], e["b"]
            key = (a["degree"], a["index"], b["degree"], b["index"])
            # integer degrees in 0..dim (a negative degree would otherwise reach
            # labels[-1] and supports[-1] by Python's negative indexing)
            ok = (all(type(v) is int for v in key + (e["product_degree"],))
                  and a["degree"] >= 0 and b["degree"] >= 0
                  and e["product_degree"] == a["degree"] + b["degree"] <= space.cx.dim
                  and 1 <= a["index"] <= len(space.labels[a["degree"]])
                  and 1 <= b["index"] <= len(space.labels[b["degree"]])
                  and a["label"] == space.labels[a["degree"]][a["index"] - 1]
                  and b["label"] == space.labels[b["degree"]][b["index"] - 1]
                  and isinstance(e["coefficients"], list)
                  and len(e["coefficients"]) == len(space.labels[e["product_degree"]])
                  and all(c in ("0", "1") for c in e["coefficients"]))
        except (KeyError, TypeError, IndexError):
            ok = False
        checks.require(ok, "structure_constants_shape", f"malformed structure constant {e!r}")
        checks.require(key not in table, "structure_constants_shape", f"duplicate structure constant {key}")
        table[key] = list(e["coefficients"])
    checks.ok("structure_constants_shape", f"{len(table)} stored entries")
    return table


def check_squares_against_record(rec: dict, space: Space, ops: list, checks: Checks, table: dict) -> None:
    """Sq^n x must equal the stored square x^2 (structure_constants)."""
    complete = rec.get("structure_constants_complete")
    checks.require(isinstance(complete, bool), "structure_constants_shape",
                   "structure_constants_complete is not a boolean")
    compared = 0
    for op in ops:
        n, k, i = op["a"]["degree"], op["k"], op["a"]["index"]
        if k != n:
            continue
        stored = table.get((n, i, n, i))
        if stored is None:
            if not complete:
                continue
            stored = ["0"] * len(space.labels[2 * n])
        if op["coefficients"] != stored:
            checks.fail("sq_top_equals_stored_square",
                        f"Sq^{n} {op['a']['label']} = {op['coefficients']} but the record stores "
                        f"{op['a']['label']}^2 = {stored}")
        compared += 1
    if compared:
        checks.ok("sq_top_equals_stored_square", f"{compared} squares compared with structure_constants")
    elif not complete:
        checks.na("sq_top_equals_stored_square",
                  "structure_constants_complete is false and no square is stored")
    else:
        checks.na("sq_top_equals_stored_square", "no class x with 2|x| <= dim")


def check_products_against_record(rec: dict, space: Space, checks: Checks, table: dict) -> None:
    """Optional: every stored structure constant reproduced by AW cup products."""
    complete = rec.get("structure_constants_complete")
    cx = space.cx
    compared = 0
    if complete:
        pairs = [(p, i, q, j) for p in range(cx.dim + 1) for q in range(cx.dim + 1 - p)
                 for i in range(1, len(space.labels[p]) + 1) for j in range(1, len(space.labels[q]) + 1)]
    else:
        pairs = sorted(table)
    for (p, i, q, j) in pairs:
        prod = aw_cup(cx, space.supports[p][i - 1], p, space.supports[q][j - 1], q)
        c = [str(b) for b in space.bases[p + q].coords(cx.bits(p + q, prod))]
        stored = table.get((p, i, q, j), ["0"] * len(space.labels[p + q]))
        if c != stored:
            checks.fail("structure_constants_aw",
                        f"{space.labels[p][i - 1]} * {space.labels[q][j - 1]} = {c} by AW but the "
                        f"record stores {stored}")
        compared += 1
    if compared:
        checks.ok("structure_constants_aw", f"{compared} products recomputed")
    else:
        checks.na("structure_constants_aw", "no stored structure constants to compare")


### -------------------------------------------------------------------------
### Driving one space
### -------------------------------------------------------------------------

def _sha256(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def _source_sha() -> str:
    try:
        with open(os.path.abspath(__file__), "rb") as fh:
            return _sha256(fh.read())
    except OSError:
        return "unknown"


def _rounded(t):
    if isinstance(t, list):
        return [round(x, 4) for x in t]
    return round(t, 4)


def run_space(facets_path: str, record_path: str | None = None, stem: str | None = None,
              order: str = DEFAULT_FACE_ORDER, check_products: bool = True) -> dict:
    """Compute and check Sq for one space. Raises OracleError on any failed check.

    With `record_path`, stored-basis mode; without, own-basis mode. On failure
    the exception carries the checks so far as `checks` and the timings as
    `timings`. `check_products` also recomputes every stored structure constant
    by Alexander-Whitney (cheap; on by default).
    """
    timings: dict = {}
    checks = Checks()
    t_start = time.perf_counter()
    try:
        t0 = time.perf_counter()
        try:
            with open(facets_path, "rb") as fh:
                facet_bytes = fh.read()
        except OSError as e:
            checks.fail("facet_file", f"cannot read {facets_path}: {e}")
        facets_sha = _sha256(facet_bytes)
        rec, rec_sha = None, None
        if record_path is not None:
            try:
                with open(record_path, "rb") as fh:
                    rec_bytes = fh.read()
            except OSError as e:
                checks.fail("ring_record", f"cannot read {record_path}: {e}")
            rec_sha = _sha256(rec_bytes)
            try:
                rec = json.loads(rec_bytes.decode("utf-8"))
            except (UnicodeDecodeError, ValueError) as e:
                checks.fail("record_shape", f"{record_path} is not JSON: {e}")
            checks.require(isinstance(rec, dict), "record_shape", "record is not a JSON object")
            checks.require(rec.get("coefficients") == "F_2", "record_coefficients",
                           f"record coefficients are {rec.get('coefficients')!r}, expected 'F_2'")
            checks.ok("record_coefficients")
            stored_sha = (rec.get("complex") or {}).get("facets_sha256")
            checks.require(facets_sha == stored_sha, "facets_sha256",
                           f"sha256(facet file) = {facets_sha} but the record has {stored_sha}")
            checks.ok("facets_sha256", facets_sha)
        timings["read_and_hash"] = time.perf_counter() - t0

        t0 = time.perf_counter()
        try:
            text = facet_bytes.decode("ascii")
        except UnicodeDecodeError:
            checks.fail("facet_text", "facet file is not ASCII")
        try:
            facets = parse_facet_text(text)
        except OracleError as e:
            checks.fail(e.check, e.message)
        cx = Complex(facets, order=order)
        problems = canonical_problems(text, facets, cx)
        checks.require(not problems, "facet_text_canonical", "; ".join(problems))
        checks.ok("facet_text_canonical")
        timings["build_complex"] = time.perf_counter() - t0

        if rec is not None:
            cplx = rec.get("complex") or {}
            checks.require(cplx.get("dimension") == cx.dim, "complex_matches_record",
                           f"dimension {cx.dim} but the record has {cplx.get('dimension')}")
            checks.require(cplx.get("f_vector") == cx.f_vector, "complex_matches_record",
                           f"f-vector {cx.f_vector} but the record has {cplx.get('f_vector')}")
            checks.ok("complex_matches_record", f"dimension {cx.dim}, f-vector {cx.f_vector}")
            t0 = time.perf_counter()
            for d in range(cx.dim):
                cx.coboundary_columns(d)
            timings["coboundaries"] = time.perf_counter() - t0
            space = stored_basis_space(cx, rec, checks, timings)
        else:
            t0 = time.perf_counter()
            space = own_basis_space(cx)
            timings["own_basis"] = time.perf_counter() - t0
            checks.na("facets_sha256", "own-basis mode: no record")

        t0 = time.perf_counter()
        ops = compute_operations(space, checks)
        timings["operations"] = time.perf_counter() - t0

        if rec is not None:
            t0 = time.perf_counter()
            table = _structure_table(rec, space, checks)
            check_squares_against_record(rec, space, ops, checks, table)
            if check_products:
                check_products_against_record(rec, space, checks, table)
            else:
                checks.na("structure_constants_aw", "skipped (--no-check-products)")
            timings["record_checks"] = time.perf_counter() - t0
        timings["total"] = time.perf_counter() - t_start
    except OracleError as e:
        e.checks = checks
        e.timings = {k: _rounded(v) for k, v in timings.items()}
        raise

    if stem is None:
        stem = os.path.basename(facets_path)
        if stem.endswith(".txt"):
            stem = stem[:-4]
    nonzero = sum(1 for op in ops if "1" in op["coefficients"])
    out = {
        "schema": OUTPUT_SCHEMA,
        "stem": stem,
        "space": rec.get("space") if rec is not None else stem,
        "p": 2,
        "oracle_version": ORACLE_VERSION,
        "status": "pass",
        "basis": "stored" if rec is not None else "own",
        "facets": {"file": os.path.basename(facets_path), "sha256": facets_sha},
        "ring_record": ({"file": os.path.basename(record_path), "sha256": rec_sha}
                        if rec is not None else None),
        "dimension": cx.dim,
        "f_vector": cx.f_vector,
        "dim_H_F2": space.coh.betti,
        "operations": ops,
        "n_operations": len(ops),
        "n_nonzero_operations": nonzero,
        "validation": dict(checks.status),
        "validation_notes": dict(checks.notes),
        "method": dict(METHOD, face_order=order),
        "provenance": {
            "oracle_source_sha256": _source_sha(),
            "python": platform.python_version(),
        },
        "timings": {k: _rounded(v) for k, v in timings.items()},
    }
    if rec is None:
        out["basis_labels"] = space.labels
        out["representatives"] = [[sorted(list(f) for f in s) for s in space.supports[d]]
                                  for d in range(cx.dim + 1)]
    return out


def failure_record(stem: str, space: str | None, err: BaseException) -> dict:
    out = {
        "schema": OUTPUT_SCHEMA,
        "stem": stem,
        "space": space,
        "p": 2,
        "oracle_version": ORACLE_VERSION,
        "status": "failed",
        "failed_check": getattr(err, "check", "exception"),
        "error": str(err) if isinstance(err, OracleError) else
                 "".join(traceback.format_exception_only(type(err), err)).strip(),
        "validation": dict(getattr(getattr(err, "checks", None), "status", {}) or {}),
        "validation_notes": dict(getattr(getattr(err, "checks", None), "notes", {}) or {}),
        "timings": getattr(err, "timings", {}),
    }
    if not isinstance(err, OracleError):
        out["traceback"] = traceback.format_exception(type(err), err, err.__traceback__)
    return out


### -------------------------------------------------------------------------
### Batch mode
### -------------------------------------------------------------------------

_RING_RECORD = re.compile(r"(.+)\.F2\.json\Z")


def ring_record_stems(records_dir: str) -> list:
    stems = []
    for name in os.listdir(records_dir):
        m = _RING_RECORD.match(name)
        if m and not m.group(1).endswith(".homology"):
            stems.append(m.group(1))
    return sorted(stems)


def _space_name(record_path: str):
    try:
        with open(record_path, "rb") as fh:
            return json.loads(fh.read().decode("utf-8")).get("space")
    except Exception:
        return None


def _run_one(args):
    stem, facets_path, record_path, order, check_products = args
    try:
        if not os.path.isfile(facets_path):
            raise OracleError("facet_file", f"{facets_path} does not exist")
        if not os.path.isfile(record_path):
            raise OracleError("ring_record", f"{record_path} does not exist")
        return stem, run_space(facets_path, record_path, stem=stem, order=order,
                               check_products=check_products), None
    except BaseException as e:   # continue past failures; report every one
        if isinstance(e, KeyboardInterrupt):
            raise
        return stem, None, failure_record(stem, _space_name(record_path), e)


def run_batch(cache_dir: str, records_dir: str, out_dir: str, stems=None, order: str = DEFAULT_FACE_ORDER,
              check_products: bool = True, log=sys.stderr) -> dict:
    """Run every stem with a ring record; continue past failures; write summary.json.

    Writes `<stem>.json` for a space that passes and `<stem>.FAILED.json` (with
    no operations) for one that fails, removing a stale file of the other kind.
    """
    os.makedirs(out_dir, exist_ok=True)
    all_stems = ring_record_stems(records_dir)
    if stems:
        unknown = sorted(set(stems) - set(all_stems))
        if unknown:
            raise SystemExit(f"unknown stems (no {records_dir}/<stem>.F2.json): {unknown}")
        todo = [s for s in all_stems if s in set(stems)]
    else:
        todo = all_stems
    tasks = [(s, os.path.join(cache_dir, s + ".txt"), os.path.join(records_dir, s + ".F2.json"),
              order, check_products) for s in todo]
    t_start = time.perf_counter()
    rows = []

    def handle(stem, res, fail):
        ok_path = os.path.join(out_dir, stem + ".json")
        bad_path = os.path.join(out_dir, stem + ".FAILED.json")
        if res is not None:
            write_atomic(ok_path, json_string(res))
            if os.path.exists(bad_path):
                os.remove(bad_path)
            rows.append({"stem": stem, "space": res["space"], "status": "pass",
                         "n_operations": res["n_operations"],
                         "n_nonzero_operations": res["n_nonzero_operations"],
                         "seconds": res["timings"].get("total")})
            print(f"pass  {stem}  ops={res['n_operations']} nonzero={res['n_nonzero_operations']} "
                  f"t={res['timings'].get('total')}s", file=log, flush=True)
        else:
            write_atomic(bad_path, json_string(fail))
            if os.path.exists(ok_path):
                os.remove(ok_path)
            rows.append({"stem": stem, "space": fail["space"], "status": "failed",
                         "failed_check": fail["failed_check"], "error": fail["error"]})
            print(f"FAIL  {stem}  {fail['error']}", file=log, flush=True)

    for t in tasks:
        handle(*_run_one(t))

    rows.sort(key=lambda r: r["stem"])
    failed = [r for r in rows if r["status"] != "pass"]
    summary = {
        "schema": OUTPUT_SCHEMA + "/summary",
        "oracle_version": ORACLE_VERSION,
        "oracle_source_sha256": _source_sha(),
        "python": platform.python_version(),
        "p": 2,
        "face_order": order,
        "check_products": check_products,
        "cache_dir": cache_dir,
        "records_dir": records_dir,
        "n_spaces": len(rows),
        "n_pass": len(rows) - len(failed),
        "n_failed": len(failed),
        "n_operations": sum(r.get("n_operations", 0) for r in rows),
        "n_nonzero_operations": sum(r.get("n_nonzero_operations", 0) for r in rows),
        "failures": [{"stem": r["stem"], "failed_check": r["failed_check"], "error": r["error"]}
                     for r in failed],
        "spaces": rows,
        "wall_seconds": round(time.perf_counter() - t_start, 3),
    }
    write_atomic(os.path.join(out_dir, "summary.json"), json_string(summary))
    return summary


### -------------------------------------------------------------------------
### Comparison with the Julia Steenrod records
### -------------------------------------------------------------------------

def _sq_entries(ops, where: str) -> dict:
    """Sq entries keyed by (degree, k, index) -> (image_degree, label, coefficients)."""
    if not isinstance(ops, list):
        raise OracleError("compare", f"{where}: operations is not a list")
    out = {}
    for e in ops:
        if not isinstance(e, dict) or e.get("op") != "Sq":
            continue
        a = e.get("a") if isinstance(e.get("a"), dict) else {}
        key = (a.get("degree"), e.get("k"), a.get("index"))
        if key in out:
            raise OracleError("compare", f"{where}: duplicate Sq entry (degree, k, index) = {key}")
        out[key] = (e.get("image_degree"), a.get("label"), e.get("coefficients"))
    return out


def compare_with_steenrod_records(oracle_dir: str, steenrod_dir: str, stems=None) -> dict:
    """Require that every Sq matrix in `<steenrod_dir>/<stem>.F2.steenrod.json`
    equals the oracle's, entry for entry, in the same stored basis.

    Both sides must be bound to the same ring record bytes (ring_record.sha256).
    A stem is `agree` only if the two sets of Sq entries, keyed by (source degree,
    k, source index), are identical, including the image degree, the label and
    every coefficient.
    """
    with open(os.path.join(oracle_dir, "summary.json"), encoding="utf-8") as fh:
        summary = json.load(fh)
    rows = []
    n_entries = 0
    for row in summary["spaces"]:
        stem = row["stem"]
        if stems and stem not in stems:
            continue
        r = {"stem": stem, "space": row.get("space")}
        rows.append(r)
        if row["status"] != "pass":
            r["status"] = "oracle_failed"
            continue
        path = os.path.join(steenrod_dir, stem + ".F2.steenrod.json")
        if not os.path.isfile(path):
            r["status"] = "missing"
            continue
        with open(os.path.join(oracle_dir, stem + ".json"), encoding="utf-8") as fh:
            ours = json.load(fh)
        problems = []
        try:
            with open(path, encoding="utf-8") as fh:
                theirs = json.load(fh)
            rr = theirs.get("ring_record") or {}
            if rr.get("file") != ours["ring_record"]["file"] or rr.get("sha256") != ours["ring_record"]["sha256"]:
                problems.append(f"ring_record {rr} is not {ours['ring_record']}")
            if theirs.get("coefficients") != "F_2":
                problems.append(f"coefficients {theirs.get('coefficients')!r}")
            a = _sq_entries(ours["operations"], "oracle")
            b = _sq_entries(theirs.get("operations", []), path)
            missing = sorted(set(a) - set(b), key=str)
            extra = sorted(set(b) - set(a), key=str)
            if missing:
                problems.append(f"{len(missing)} Sq entries missing from the record, e.g. {missing[:5]}")
            if extra:
                problems.append(f"{len(extra)} Sq entries not computed by the oracle, e.g. {extra[:5]}")
            diff = [key for key in sorted(set(a) & set(b), key=str) if a[key] != b[key]]
            for key in diff[:5]:
                problems.append(f"(degree, k, index) = {key}: oracle {a[key]} vs record {b[key]}")
            if len(diff) > 5:
                problems.append(f"... {len(diff)} differing entries in all")
            r["n_entries"] = len(a)
            r["record_status"] = theirs.get("status")
            n_entries += len(a) if not problems else 0
        except (OSError, ValueError, OracleError, KeyError, TypeError) as e:
            problems.append(f"cannot compare: {e}")
        r["status"] = "agree" if not problems else "disagree"
        if problems:
            r["problems"] = problems
    counts = {s: sum(1 for r in rows if r["status"] == s)
              for s in ("agree", "disagree", "missing", "oracle_failed")}
    return {
        "schema": OUTPUT_SCHEMA + "/comparison",
        "oracle_version": ORACLE_VERSION,
        "oracle_dir": oracle_dir,
        "steenrod_dir": steenrod_dir,
        "n_stems": len(rows),
        "counts": counts,
        "n_sq_entries_agreeing": n_entries,
        "all_agree": bool(rows) and counts["agree"] == len(rows),
        "stems": rows,
    }


### -------------------------------------------------------------------------
### CLI
### -------------------------------------------------------------------------

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        prog="sq_oracle.py",
        description="Independent F_2 oracle for Steenrod squares on a simplicial complex.")
    ap.add_argument("--facets", help="canonical facet text (cache/canonical/<stem>.txt)")
    ap.add_argument("--record", help="ring record records/<stem>.F2.json (stored-basis mode); "
                                     "omit for own-basis mode")
    ap.add_argument("--out", help="output JSON file; a directory with --all; optional with --compare")
    ap.add_argument("--stem", help="stem to write in the output (default: facet file name)")
    ap.add_argument("--all", action="store_true", help="batch mode over every F2 ring record")
    ap.add_argument("--cache", default="cache/canonical", help="facet directory for --all")
    ap.add_argument("--records", default="records", help="record directory for --all")
    ap.add_argument("--stems", help="comma-separated subset of stems for --all / --compare")
    ap.add_argument("--face-order", default=DEFAULT_FACE_ORDER, choices=FACE_ORDERS,
                    help="face order used for elimination (results do not depend on it)")
    ap.add_argument("--no-check-products", dest="check_products", action="store_false",
                    help="skip recomputing the stored structure constants by Alexander-Whitney")
    ap.add_argument("--compare", metavar="ORACLE_DIR",
                    help="compare a batch output directory with the Julia Steenrod records")
    ap.add_argument("--steenrod", metavar="DIR", default="records",
                    help="directory holding <stem>.F2.steenrod.json, for --compare")
    a = ap.parse_args(argv)
    stems = [s for s in a.stems.split(",") if s] if a.stems else None

    if a.compare:
        if a.all or a.facets or a.record:
            ap.error("--compare does not take --all/--facets/--record")
        cmp = compare_with_steenrod_records(a.compare, a.steenrod, stems=stems)
        if a.out:
            write_atomic(a.out, json_string(cmp))
        for r in cmp["stems"]:
            if r["status"] != "agree":
                print(f"{r['status']:13s} {r['stem']}  {'; '.join(r.get('problems', []))}", file=sys.stderr)
        print(f"compare: {cmp['counts']}; {cmp['n_sq_entries_agreeing']} Sq entries agree"
              + (f"; written to {a.out}" if a.out else ""))
        return 0 if cmp["all_agree"] else 1

    if not a.out:
        ap.error("--out is required")
    if a.all:
        if a.facets or a.record:
            ap.error("--all does not take --facets/--record")
        summary = run_batch(a.cache, a.records, a.out, stems=stems, order=a.face_order,
                            check_products=a.check_products)
        print(f"{summary['n_pass']}/{summary['n_spaces']} spaces pass, {summary['n_failed']} failed; "
              f"{summary['n_operations']} operations ({summary['n_nonzero_operations']} non-zero); "
              f"{summary['wall_seconds']} s; summary in {os.path.join(a.out, 'summary.json')}")
        return 0 if summary["n_failed"] == 0 else 1

    if not a.facets:
        ap.error("--facets is required unless --all or --compare is given")
    try:
        res = run_space(a.facets, a.record, stem=a.stem, order=a.face_order,
                        check_products=a.check_products)
    except Exception as e:   # fail closed: report, write nothing
        stem = a.stem or os.path.basename(a.facets).removesuffix(".txt")
        sys.stderr.write(json_string(failure_record(stem, _space_name(a.record) if a.record else None, e)))
        print(f"FAILED ({getattr(e, 'check', type(e).__name__)}): {e}; no output written", file=sys.stderr)
        return 2
    write_atomic(a.out, json_string(res))
    print(f"pass: {res['n_operations']} operations ({res['n_nonzero_operations']} non-zero), "
          f"{res['timings']['total']} s -> {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
