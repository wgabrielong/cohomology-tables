#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Wern Juin Gabriel Ong
# SPDX-License-Identifier: GPL-3.0-or-later
"""
odd_oracle -- an independent oracle for the Bockstein and the reduced powers
over F_p, p odd.

This module recomputes the Bockstein beta and the reduced powers P^k on the
cohomology of a finite simplicial complex, in the basis a ring record names,
from nothing but the canonical facet text and the record. It is the odd-p
cross-check of the Julia package FpKernel: it shares no code with it, it uses
only the Python standard library, and it was written from the definitions and
the literature, not from FpKernel or its exporter.

Mathematics
-----------
Complex and linear algebra. As in sq_oracle.py, but over F_p: a cochain is a
sparse dict {face index: residue}; the coboundary is
(delta a)(s) = sum_i (-1)^i a(d_i s); B^d = im delta^(d-1) is put in echelon
form (pivot = largest face index, pivot coefficient 1) with clearing, and
dim H^d = f_d - rank delta^d - rank delta^(d-1). Coordinates in the stored
basis: normal form modulo B^d, then reduction against the stored
representatives, each reduced vector carrying its combination of them.

Bockstein. beta is the connecting map of 0 -> Z/p -> Z/p^2 -> Z/p -> 0. For a
stored representative x (residues 0..p-1) take the integer lift X, compute the
integer coboundary delta X with the sign above, require p | delta X, and take
the class of (delta X)/p mod p. The same is done with the symmetric lift
(residues in -(p-1)/2..(p-1)/2); the two must give the same coordinates.

Reduced powers. Kaufmann and Medina-Mardones, "Cochain level May-Steenrod
operations", Forum Math. 33 (2021) (arXiv:2010.02571), Def. 18: the
C_p-equivariant chain map psi : W(p) -> X(p) from the minimal resolution
(d e_(2m+1) = T e_(2m), d e_(2m) = N e_(2m-1), T = rho - 1,
N = 1 + rho + ... + rho^(p-1)) to the surjection operad,

    psi(e_0) = (1, 2, ..., p),
    psi(e_(2m+1)) = h T psi(e_(2m)),   psi(e_(2m)) = h N psi(e_(2m-1)),
    h = s + i s p_ + i^2 s p_^2 + ... + i^(p-1) s p_^(p-1),

with s = "prepend 1" (0 if the sequence starts with 1), i = "prepend 1 and
raise the other values by 1", p_ = "delete the only 1 and lower the others"
(0 unless 1 occurs once). rho relabels values a -> a + 1 (mod p). Signs in
X(p): a surjection u is the top generator of the tensor product, in value
order, of normalised chains on Delta^(|u^-1(a)| - 1); the boundary deletes the
i-th occurrence (0-based) of a with sign (-1)^(i + sum_(b<a)(|u^-1(b)| - 1)),
and a relabelling carries the Koszul sign of permuting those factors.

A surjection u of length L acts on the standard N-simplex by the interval cut:
for 0 = j_0 <= j_1 <= ... <= j_L = N, interval t is [j_(t-1)..j_t] and the
face of value a is the union of its intervals (zero if a vertex repeats). The
sign is (-1)^e, where e is the sum of
  * the Koszul sign of regrouping the intervals by value (interval degree
    l_t = j_t - j_(t-1)),
  * sum_(a<b) (m_b - 1) X_a, with m_a the number of intervals of value a and
    X_a the sum of their degrees,
  * for each value a, the partial sums l_(a,1) + ... + l_(a,i), i < m_a, of
    its interval degrees (the join x*y of simplices taken with sign (-1)^|x|).
That this makes X(p) act by chain maps (the action of d u equals
d o u -+ u o d) and C_p-equivariantly was checked when the oracle was written;
the repository's tests (oracle/test_odd_oracle.jl) check its outputs.

For a cochain x of degree n, D_d(x)(sigma) = <x^(tensor p), Delta_(psi(e_d))
sigma>, with the Koszul pairing <x_1 (x) ... (x) x_p, c_1 (x) ... (x) c_p> =
(-1)^(sum_(a<b) |x_b||c_a|) prod x_a(c_a). Then, with m = (p-1)/2,

    P^k x = (-1)^k nu(-n) D_((n-2k)(p-1))(x),
    nu(q) = (-1)^(q(q-1)m/2) (m!)^q                 (May 1970; KMM Def. 10)

(the cohomological indices k = -s, n = -q of KMM Section 6.4). At p = 3,
k = 1 the constant is +1, -1, -1, +1 for n = 2, 3, 4, 5. The tests check
P^k x = x^p on cochains for |x| = 2k and P^k(sigma z) = sigma(P^k z) on
cochains for the suspension (exact at p = 3), which fix the constant.

Fail closed. Every check must pass before any operation is reported.

Usage
-----
    python3 -I -B oracle/odd_oracle.py --facets F --record R --out O
    python3 -I -B oracle/odd_oracle.py --facets F --p 3 --out O        # own basis
    python3 -I -B oracle/odd_oracle.py --all --cache cache/canonical --records records --out DIR [--p 3,5]
    python3 -I -B oracle/odd_oracle.py --compare DIR --steenrod records [--out FILE]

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
from functools import lru_cache

ORACLE_VERSION = "1.0.0"
OUTPUT_SCHEMA = "cohomology-tables/odd-oracle/1"
ODD_PRIMES = (3, 5, 7, 11)

FACE_ORDERS = ("lex", "revlex", "colex", "revcolex")
DEFAULT_FACE_ORDER = "revlex"

METHOD = {
    "complex": "all faces of the canonical facet text, indexed per degree; "
               "F_p cochains as sparse dicts over face indices",
    "coboundary": "(delta a)(s) = sum_i (-1)^i a(d_i s)",
    "linear_algebra": "column echelon form of delta^(d-1) over F_p with the pivot at the "
                      "largest face index, clearing between consecutive degrees; "
                      "dim H^d = f_d - rank delta^d - rank delta^(d-1)",
    "coordinates": "normal form modulo B^d, then reduction against the stored "
                   "representatives, tracking each reduced vector as a combination "
                   "of the stored ones",
    "beta": "connecting map of 0 -> Z/p -> Z/p^2 -> Z/p -> 0: integer lift X of the "
            "stored representative (residues 0..p-1), integer coboundary delta X, "
            "p | delta X required, beta x = [(delta X)/p mod p]; the symmetric lift "
            "must give the same class",
    "P": "P^k x = (-1)^k nu(-n) D_((n-2k)(p-1))(x), nu(q) = (-1)^(q(q-1)m/2) (m!)^q, "
         "m = (p-1)/2 (May 1970; Kaufmann-Medina-Mardones arXiv:2010.02571 Def. 10, "
         "Sec. 6.4); D_d(x) = <x^(tensor p), Delta_(psi(e_d)) sigma>, psi the "
         "Kaufmann-Medina-Mardones chain map W(p) -> X(p) (Def. 18) into the surjection "
         "operad, acting by the interval cut, evaluated simplex by simplex",
    "top_check": "for |x| = 2k, P^k x = x^p on cochains, x^p the iterated "
                 "Alexander-Whitney product",
}


class OracleError(Exception):
    """A failed check. The oracle fails closed: no operation is reported."""

    def __init__(self, check: str, message: str):
        super().__init__(f"{check}: {message}")
        self.check = check
        self.message = message


### -------------------------------------------------------------------------
### JSON in the style of the records (sorted keys, 2-space indent for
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
    out: list = []
    _json(d, 0, out)
    out.append("\n")
    return "".join(out)


def write_atomic(path: str, text: str) -> None:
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
    """Parse canonical facet text into a list of strictly increasing int tuples."""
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
    return "\n".join(",".join(str(v) for v in f) for f in sorted(tuple(sorted(f)) for f in facets))


def canonical_problems(text: str, facets: list, cx: "Complex") -> list:
    problems = []
    if text.endswith("\n"):
        problems.append("trailing newline")
    if any(facets[i] >= facets[i + 1] for i in range(len(facets) - 1)):
        problems.append("facets are not in strictly increasing lexicographic order")
    labels = {v for f in facets for v in f}
    if labels != set(range(len(labels))):
        problems.append("vertex labels are not exactly 0..n-1")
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
        """delta^d as columns: entry t is {index of (d+1)-face s: (-1)^i} for t = d_i s."""
        cols = self._cols.get(d)
        if cols is not None:
            return cols
        if d < 0 or d > self.dim:
            raise ValueError(f"degree {d} outside 0..{self.dim}")
        n = self.f_vector[d]
        cols = [dict() for _ in range(n)]
        if d < self.dim:
            idx = self.index[d]
            for j, s in enumerate(self.faces[d + 1]):
                for i in range(len(s)):
                    cols[idx[s[:i] + s[i + 1:]]][j] = -1 if i & 1 else 1
        self._cols[d] = cols
        return cols

    def coboundary_int(self, d: int, z: dict) -> dict:
        """delta^d z over Z, for z = {face index: integer}."""
        out: dict = {}
        if d >= self.dim:
            return out
        cols = self.coboundary_columns(d)
        for t, c in z.items():
            if not c:
                continue
            for j, s in cols[t].items():
                v = out.get(j, 0) + s * c
                if v:
                    out[j] = v
                else:
                    out.pop(j, None)
        return out

    def coboundary(self, d: int, z: dict, p: int) -> dict:
        """delta^d z over F_p."""
        return {j: v % p for j, v in self.coboundary_int(d, z).items() if v % p}

    def vector(self, d: int, values: dict, p: int) -> dict:
        """{face tuple: value} -> {face index: residue}."""
        idx = self.index[d]
        out = {}
        try:
            for f, v in values.items():
                if v % p:
                    out[idx[f]] = v % p
        except KeyError as e:
            raise OracleError("face_lookup", f"{list(e.args[0])} is not a {d}-face of the complex") from None
        return out

    def by_face(self, d: int, z: dict) -> dict:
        F = self.faces[d]
        return {F[i]: v for i, v in z.items()}


### -------------------------------------------------------------------------
### F_p linear algebra on sparse vectors
### -------------------------------------------------------------------------

def _axpy(v: dict, c: int, w: dict, p: int) -> None:
    """v <- v - c w over F_p, in place."""
    for k, x in w.items():
        y = (v.get(k, 0) - c * x) % p
        if y:
            v[k] = y
        else:
            v.pop(k, None)


def eliminate(columns, p: int, skip=(), track: bool = False):
    """Column-reduce sparse vectors over F_p, pivot = largest index, in index order.

    Returns (pivots, kernel): pivots maps each pivot to its echelon vector with
    pivot coefficient 1 (to (vector, tag) when `track`); with `track`, kernel
    lists the tags ({column index: coefficient}) of the columns that reduce to 0.
    """
    pivots: dict = {}
    kernel: list = []
    for t, col in enumerate(columns):
        if t in skip:
            continue
        v = {k: x % p for k, x in col.items() if x % p}
        tag = {t: 1} if track else None
        while v:
            piv = max(v)
            e = pivots.get(piv)
            if e is None:
                inv = pow(v[piv], p - 2, p)
                v = {k: (x * inv) % p for k, x in v.items()}
                if track:
                    tag = {k: (x * inv) % p for k, x in tag.items()}
                    pivots[piv] = (v, tag)
                else:
                    pivots[piv] = v
                break
            c = v[piv]
            if track:
                _axpy(v, c, e[0], p)
                _axpy(tag, c, e[1], p)
            else:
                _axpy(v, c, e, p)
        else:
            if track:
                kernel.append(tag)
    return pivots, kernel


def reduce_mod(v: dict, pivots: dict, p: int) -> dict:
    """The normal form of v modulo the span of an echelon dict (no entry at a pivot)."""
    v = dict(v)
    out = {}
    while v:
        piv = max(v)
        w = pivots.get(piv)
        if w is None:
            out[piv] = v.pop(piv)
        else:
            _axpy(v, v[piv], w, p)
    return out


class FpCohomology:
    """Echelon forms of every B^d over F_p, the ranks of delta^d and dim H^d(K; F_p)."""

    def __init__(self, cx: Complex, p: int, track: bool = False):
        self.cx = cx
        self.p = p
        top = cx.dim
        self.B: list = [dict() for _ in range(top + 1)]
        self.own_cocycles: list = [[] for _ in range(top + 1)]
        self.seconds: list = []
        for d in range(top + 1):
            t0 = time.perf_counter()
            pivots, kernel = eliminate(cx.coboundary_columns(d), p, skip=self.B[d], track=track)
            if d < top:
                self.B[d + 1] = {q: e[0] for q, e in pivots.items()} if track else pivots
            elif pivots:
                raise AssertionError("top-degree coboundary is not zero")
            if track:
                self.own_cocycles[d] = kernel
            self.seconds.append(time.perf_counter() - t0)
        self.rank = [len(self.B[d + 1]) for d in range(top)] + [0]
        self.betti = [cx.f_vector[d] - self.rank[d] - len(self.B[d]) for d in range(top + 1)]


class DegreeBasis:
    """A basis of H^d(K; F_p) given by cocycles, with coordinates of any cocycle in it."""

    def __init__(self, degree: int, B: dict, reps: list, p: int):
        self.degree = degree
        self.B = B
        self.p = p
        self.size = len(reps)
        self.ech: dict = {}            # pivot -> (normal-form vector, pivot 1; combination)
        for i, z in enumerate(reps):
            w = reduce_mod(z, B, p)
            c = {i: 1}
            while w:
                piv = max(w)
                e = self.ech.get(piv)
                if e is None:
                    inv = pow(w[piv], p - 2, p)
                    self.ech[piv] = ({k: (x * inv) % p for k, x in w.items()},
                                     {k: (x * inv) % p for k, x in c.items()})
                    break
                f = w[piv]
                _axpy(w, f, e[0], p)
                _axpy(c, f, e[1], p)
            else:
                others = sorted(j + 1 for j in c if j != i)
                raise OracleError(
                    "representatives_independent",
                    f"degree {degree}: representative {i + 1} is a combination of "
                    f"representatives {others} modulo coboundaries")

    def coords(self, z: dict) -> list:
        """Coordinates (residues) of the class of the cocycle z in this basis."""
        p = self.p
        w = reduce_mod(z, self.B, p)
        c: dict = {}
        while w:
            piv = max(w)
            e = self.ech.get(piv)
            if e is None:
                raise OracleError("coordinates",
                                  f"degree {self.degree}: cochain is not in the span of the "
                                  "basis and the coboundaries (not a cocycle?)")
            f = w[piv]
            _axpy(w, f, e[0], p)
            for k, x in e[1].items():
                c[k] = (c.get(k, 0) + f * x) % p
        return [c.get(i, 0) for i in range(self.size)]


### -------------------------------------------------------------------------
### The surjection operad X(r) and the Kaufmann-Medina-Mardones map psi
### -------------------------------------------------------------------------
# An element of X(r) is a dict {surjection (tuple of values 1..r): integer}.

def _add(d: dict, k, c: int) -> None:
    v = d.get(k, 0) + c
    if v:
        d[k] = v
    else:
        d.pop(k, None)


def is_nondegenerate(u: tuple, r: int) -> bool:
    return len(set(u)) == r and all(u[t] != u[t + 1] for t in range(len(u) - 1))


def surj_degree(u: tuple, r: int) -> int:
    return len(u) - r


def surj_boundary(x: dict, r: int) -> dict:
    """The boundary of X(r): delete the i-th occurrence (0-based) of a value a with
    sign (-1)^(i + sum_(b<a)(occ(b) - 1)); degenerate results are 0."""
    out: dict = {}
    for u, c in x.items():
        occ = [0] * (r + 1)
        for a in u:
            occ[a] += 1
        before = [0] * (r + 2)
        for a in range(1, r + 1):
            before[a + 1] = before[a] + occ[a] - 1
        seen = [0] * (r + 1)
        for t, a in enumerate(u):
            i = seen[a]
            seen[a] += 1
            if occ[a] == 1:
                continue
            if 0 < t < len(u) - 1 and u[t - 1] == u[t + 1]:
                continue
            _add(out, u[:t] + u[t + 1:], -c if (i + before[a]) & 1 else c)
    return out


def surj_act(perm: dict, x: dict, r: int) -> dict:
    """Relabel values a -> perm[a], with the Koszul sign of permuting the factors
    (degrees occ(a) - 1) into the new value order."""
    out: dict = {}
    for u, c in x.items():
        occ = [0] * (r + 1)
        for a in u:
            occ[a] += 1
        e = 0
        for a in range(1, r + 1):
            for b in range(a + 1, r + 1):
                if perm[a] > perm[b]:
                    e += (occ[a] - 1) * (occ[b] - 1)
        _add(out, tuple(perm[a] for a in u), -c if e & 1 else c)
    return out


def cyclic(r: int, j: int = 1) -> dict:
    """rho^j, with rho the value relabelling a -> a + 1 (mod r)."""
    return {a: (a - 1 + j) % r + 1 for a in range(1, r + 1)}


def _op_s(x: dict) -> dict:
    out: dict = {}
    for u, c in x.items():
        if u[0] != 1:
            _add(out, (1,) + u, c)
    return out


def _op_i(x: dict) -> dict:
    out: dict = {}
    for u, c in x.items():
        _add(out, (1,) + tuple(a + 1 for a in u), c)
    return out


def _op_p(x: dict) -> dict:
    out: dict = {}
    for u, c in x.items():
        if u.count(1) != 1:
            continue
        v = tuple(a - 1 for a in u if a != 1)
        if all(v[t] != v[t + 1] for t in range(len(v) - 1)):
            _add(out, v, c)
    return out


def _op_h(x: dict, r: int) -> dict:
    """h = s + i s p + ... + i^(r-1) s p^(r-1) (KMM, Def. 18)."""
    out: dict = {}
    cur = x
    for j in range(r):
        y = _op_s(cur)
        for _ in range(j):
            y = _op_i(y)
        for u, c in y.items():
            _add(out, u, c)
        cur = _op_p(cur)
        if not cur:
            break
    return out


def apply_T(x: dict, r: int) -> dict:
    y = dict(surj_act(cyclic(r, 1), x, r))
    for u, c in x.items():
        _add(y, u, -c)
    return y


def apply_N(x: dict, r: int) -> dict:
    y: dict = {}
    for j in range(r):
        for u, c in surj_act(cyclic(r, j), x, r).items():
            _add(y, u, c)
    return y


@lru_cache(maxsize=None)
def _kmm_psi(r: int, d: int) -> tuple:
    if d == 0:
        return ((tuple(range(1, r + 1)), 1),)
    prev = dict(_kmm_psi(r, d - 1))
    y = apply_T(prev, r) if d % 2 == 1 else apply_N(prev, r)
    return tuple(sorted(_op_h(y, r).items()))


def kmm_psi(r: int, d: int) -> dict:
    """psi(e_d) in X(r), KMM Def. 18, with integer coefficients."""
    if d < 0:
        return {}
    return dict(_kmm_psi(r, d))


def interval_cut(u: tuple, r: int, N: int, dims=None) -> dict:
    """Delta_u on the standard N-simplex: {(F_1, ..., F_r): sign}, F_a the face of
    value a (vertex positions). With `dims`, only terms with dim F_a = dims[a-1]."""
    L = len(u)
    out: dict = {}
    faces: list = [[] for _ in range(r + 1)]
    cap = None if dims is None else [None] + [dims[a - 1] + 1 for a in range(1, r + 1)]
    js = [0] * (L + 1)
    js[L] = N
    order = sorted(range(L), key=lambda t: (u[t], t))
    inversions = [(order[x], order[y]) for x in range(L) for y in range(x + 1, L) if order[x] > order[y]]

    def emit():
        ls = [js[t + 1] - js[t] for t in range(L)]
        e = 0
        for s, t in inversions:
            e += ls[s] * ls[t]
        groups = [[ls[t] for t in order if u[t] == a] for a in range(1, r + 1)]
        X = [sum(g) for g in groups]
        M = [len(g) - 1 for g in groups]
        for a in range(r):
            for b in range(a + 1, r):
                e += M[b] * X[a]
        for g in groups:
            acc = 0
            for i in range(len(g) - 1):
                acc += g[i]
                e += acc
        _add(out, tuple(tuple(faces[a]) for a in range(1, r + 1)), -1 if e & 1 else 1)

    def rec(t: int, start: int):
        a = u[t]
        F = faces[a]
        if F and F[-1] >= start:
            return
        if t == L - 1:
            ends = (N,)
        else:
            hi = N if cap is None else min(N, start + cap[a] - len(F) - 1)
            ends = range(start, hi + 1)
        for e in ends:
            n_new = e - start + 1
            if cap is not None and len(F) + n_new > cap[a]:
                break
            js[t + 1] = e
            F.extend(range(start, e + 1))
            if t == L - 1:
                if cap is None or all(len(faces[b]) == cap[b] for b in range(1, r + 1)):
                    emit()
            else:
                rec(t + 1, e)
            del F[len(F) - n_new:]

    rec(0, 0)
    return out


def act_on_simplex(x: dict, r: int, N: int, dims=None) -> dict:
    """Delta_x on the standard N-simplex for an element x of X(r)."""
    out: dict = {}
    for u, c in x.items():
        for key, s in interval_cut(u, r, N, dims).items():
            _add(out, key, c * s)
    return out


### -------------------------------------------------------------------------
### The operations on cochains
### -------------------------------------------------------------------------

def nu(q: int, p: int) -> int:
    """May's nu(q) = (-1)^(q(q-1)m/2) (m!)^q mod p, m = (p-1)/2 (q may be negative)."""
    m = (p - 1) // 2
    f = 1
    for i in range(2, m + 1):
        f *= i
    sign = -1 if ((q * (q - 1) // 2) * m) % 2 else 1
    return (sign * pow(f % p, q % (p - 1), p)) % p


def power_constant(p: int, k: int, n: int) -> int:
    """c(n, k) with P^k x = c D_((n-2k)(p-1))(x) on degree-n cochains: (-1)^k nu(-n)."""
    return ((-1) ** k * nu(-n, p)) % p


@lru_cache(maxsize=None)
def _d_chain(p: int, d: int, n: int) -> tuple:
    N = p * n - d
    kappa = -1 if (n * n * (p * (p - 1) // 2)) & 1 else 1
    out: dict = {}
    for key, c in act_on_simplex(kmm_psi(p, d), p, N, [n] * p).items():
        _add(out, tuple(sorted(key)), kappa * c)     # the factors are all x: order is immaterial
    return tuple(sorted((k, v % p) for k, v in out.items() if v % p))


def d_chain(p: int, d: int, n: int) -> list:
    """D_d on degree-n cochains as terms (c mod p, (F_1, ..., F_p)) on [0..p n - d]."""
    return list(_d_chain(p, d, n))


def power_chain(p: int, k: int, n: int) -> list:
    """P^k on degree-n cochains as terms (c mod p, faces) on [0..n + 2k(p-1)]."""
    if 2 * k > n:
        return []
    c = power_constant(p, k, n)
    return [(faces, (c * v) % p) for faces, v in d_chain(p, (n - 2 * k) * (p - 1), n)]


def _getter(positions: tuple):
    if len(positions) == 1:
        (q,) = positions
        return lambda s: (s[q],)
    return operator.itemgetter(*positions)


def evaluate_chain(cx: Complex, terms: list, x: dict, N: int, p: int) -> dict:
    """(sum_t c_t prod_a x(sigma|F_a))(sigma) for every N-face sigma; x = {face: residue}.

    Returns {N-face tuple: residue} (non-zero values only)."""
    if N > cx.dim or not x or not terms:
        return {}
    compiled = [([_getter(F) for F in faces], c) for faces, c in terms]
    get = x.get
    out = {}
    for s in cx.faces[N]:
        tot = 0
        for gs, c in compiled:
            prod = c
            for g in gs:
                v = get(g(s))
                if v is None:
                    break
                prod *= v
            else:
                tot += prod
        tot %= p
        if tot:
            out[s] = tot
    return out


def reduced_power(cx: Complex, x: dict, n: int, k: int, p: int) -> dict:
    """P^k x for a degree-n F_p cochain x = {face: residue}; {face: residue} of degree n + 2k(p-1)."""
    return evaluate_chain(cx, power_chain(p, k, n), x, n + 2 * k * (p - 1), p)


def aw_cup(cx: Complex, a: dict, i: int, b: dict, j: int, p: int) -> dict:
    """Alexander-Whitney: (a cup b)(v_0..v_(i+j)) = a(v_0..v_i) b(v_i..v_(i+j))."""
    N = i + j
    if N > cx.dim or not a or not b:
        return {}
    out = {}
    for s in cx.faces[N]:
        u = a.get(s[:i + 1])
        if u is None:
            continue
        w = b.get(s[i:])
        if w is None:
            continue
        v = (u * w) % p
        if v:
            out[s] = v
    return out


def aw_power(cx: Complex, x: dict, n: int, e: int, p: int) -> dict:
    """x^e = x (x (... x)) by Alexander-Whitney (associative on cochains)."""
    w = x
    for i in range(1, e):
        w = aw_cup(cx, x, n, w, n * i, p)
    return w


def bockstein(cx: Complex, x: dict, n: int, p: int, symmetric: bool = False) -> dict:
    """beta x = [(delta X)/p] for the integer lift X of x = {face index: residue}.

    Returns the image as {face index: residue}; raises if p does not divide delta X."""
    if symmetric:
        X = {i: (v - p if v > p // 2 else v) for i, v in x.items()}
    else:
        X = dict(x)
    dX = cx.coboundary_int(n, X)
    bad = [i for i, v in dX.items() if v % p]
    if bad:
        raise OracleError("bockstein_lift_divisible",
                          f"degree {n}: delta of the integer lift is not divisible by {p} "
                          f"at {len(bad)} faces (not a cocycle mod {p})")
    return {i: (v // p) % p for i, v in dX.items() if (v // p) % p}


### -------------------------------------------------------------------------
### Spaces with a chosen basis: stored (from a ring record) or own
### -------------------------------------------------------------------------

class Checks:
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
    """A complex with a basis of H^d(K; F_p) in every degree."""

    def __init__(self, cx: Complex, coh: FpCohomology, labels: list, reps: list):
        self.cx = cx
        self.coh = coh
        self.p = coh.p
        self.labels = labels                       # labels[d][j]
        self.reps = reps                           # reps[d][j]: {face index: residue}
        self.values = [[cx.by_face(d, z) for z in reps[d]] for d in range(cx.dim + 1)]
        self.bases = [DegreeBasis(d, coh.B[d], reps[d], coh.p) for d in range(cx.dim + 1)]


def _labels(d: int, k: int) -> list:
    if d == 0 and k == 1:
        return ["1"]
    if k == 1:
        return [f"x{d}"]
    return [f"x{d}_{j}" for j in range(1, k + 1)]


def own_basis_space(cx: Complex, p: int) -> Space:
    coh = FpCohomology(cx, p, track=True)
    reps = coh.own_cocycles
    for d in range(cx.dim + 1):
        if len(reps[d]) != coh.betti[d]:
            raise OracleError("own_basis", f"degree {d}: found {len(reps[d])} classes, dim H^d = {coh.betti[d]}")
        for z in reps[d]:
            if cx.coboundary(d, z, p):
                raise OracleError("own_basis", f"degree {d}: a basis cocycle is not a cocycle")
    labels = [_labels(d, len(reps[d])) for d in range(cx.dim + 1)]
    return Space(cx, coh, labels, reps)


def _residues(p: int) -> dict:
    return {str(i): i for i in range(p)}


def _record_reps(rec: dict, cx: Complex, p: int, checks: Checks):
    coh_blocks = rec.get("cohomology")
    checks.require(isinstance(coh_blocks, list) and len(coh_blocks) == cx.dim + 1,
                   "record_shape", f"cohomology must list degrees 0..{cx.dim}")
    res = _residues(p)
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
            vals = {}
            for term in terms:
                checks.require(isinstance(term, dict) and set(term) >= {"face", "coefficient"},
                               "record_shape", f"degree {d}, class {j + 1}: malformed term {term!r}")
                face, coeff = term["face"], term["coefficient"]
                checks.require(isinstance(coeff, str) and coeff in res, "representative_coefficients",
                               f"degree {d}, class {j + 1}: coefficient {coeff!r} is not a residue mod {p}")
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
                vals[f] = res[coeff]
            dreps.append(cx.vector(d, vals, p))
        labels.append(list(lab))
        reps.append(dreps)
    return labels, reps


def stored_basis_space(cx: Complex, rec: dict, p: int, checks: Checks, timings: dict) -> Space:
    t0 = time.perf_counter()
    coh = FpCohomology(cx, p, track=False)
    timings["elimination"] = time.perf_counter() - t0
    timings["elimination_by_degree"] = coh.seconds
    t0 = time.perf_counter()
    labels, reps = _record_reps(rec, cx, p, checks)
    checks.ok("record_shape")
    checks.ok("representative_faces")
    checks.ok("representative_coefficients")

    for d in range(cx.dim + 1):
        for j, z in enumerate(reps[d]):
            if cx.coboundary(d, z, p):
                checks.fail("representatives_are_cocycles",
                            f"degree {d}, class {j + 1} ({labels[d][j]}): delta z != 0 over F_{p}")
    checks.ok("representatives_are_cocycles", f"{sum(len(r) for r in reps)} representatives")

    for d in range(cx.dim + 1):
        checks.require(len(reps[d]) == coh.betti[d], "representative_count",
                       f"degree {d}: {len(reps[d])} representatives but dim H^{d}(K; F_{p}) = {coh.betti[d]}")
    checks.ok("representative_count", f"dim H^d(K; F_{p}) = {coh.betti}")

    try:
        space = Space(cx, coh, labels, reps)
    except OracleError as e:
        checks.fail(e.check, e.message)
    checks.ok("representatives_independent")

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

def power_slots(p: int, dim: int, kmax: int | None = None):
    """(k, n) for k >= 1, 2k <= n, n + 2k(p-1) <= dim, in the output order (k, n)."""
    out = []
    k = 1
    while 2 * k + 2 * k * (p - 1) <= dim:
        if kmax is not None and k > kmax:
            break
        for n in range(2 * k, dim - 2 * k * (p - 1) + 1):
            out.append((k, n))
        k += 1
    return out


def _coords(space: Space, d: int, z: dict, checks: Checks) -> list:
    try:
        return space.bases[d].coords(z)
    except OracleError as e:
        checks.fail(e.check, e.message)


def compute_operations(space: Space, checks: Checks, kmax: int | None = None) -> list:
    """beta on every degree 0..dim-1, then P^k on every computed slot; zero images included."""
    cx, p = space.cx, space.p
    ops = []
    betas: dict = {}
    n_beta = 0
    for n in range(cx.dim):
        for j, x in enumerate(space.reps[n]):
            try:
                y = bockstein(cx, x, n, p)
                y2 = bockstein(cx, x, n, p, symmetric=True)
            except OracleError as e:
                checks.fail(e.check, e.message)
            if cx.coboundary(n + 1, y, p):
                checks.fail("images_are_cocycles", f"beta of degree-{n} class {j + 1} is not a cocycle")
            c = _coords(space, n + 1, y, checks)
            c2 = _coords(space, n + 1, y2, checks)
            if c != c2:
                checks.fail("bockstein_lift_independent",
                            f"beta of degree-{n} class {j + 1}: {c} with the 0..p-1 lift but "
                            f"{c2} with the symmetric lift")
            betas[(n, j)] = c
            n_beta += 1
            ops.append({"op": "beta", "k": None,
                        "a": {"degree": n, "index": j + 1, "label": space.labels[n][j]},
                        "image_degree": n + 1, "coefficients": [str(v) for v in c]})
    if n_beta:
        checks.ok("bockstein_lift_divisible", f"{n_beta} classes")
        checks.ok("bockstein_lift_independent", f"{n_beta} classes, two integer lifts")
    else:
        checks.na("bockstein_lift_divisible", "no class below the top degree")
        checks.na("bockstein_lift_independent", "no class below the top degree")

    # beta beta = 0 in the stored basis
    n_bb = 0
    for (n, j), c in betas.items():
        if n + 2 > cx.dim:
            continue
        tot = [0] * len(space.reps[n + 2])
        for i, ci in enumerate(c):
            if ci:
                for l, v in enumerate(betas[(n + 1, i)]):
                    tot[l] = (tot[l] + ci * v) % p
        if any(tot):
            checks.fail("beta_beta_zero", f"beta beta of degree-{n} class {j + 1} = {tot}")
        n_bb += 1
    if n_bb:
        checks.ok("beta_beta_zero", f"{n_bb} classes")
    else:
        checks.na("beta_beta_zero", "no class x with |x| + 2 <= dim")

    n_top, n_p = 0, 0
    for k, n in power_slots(p, cx.dim, kmax):
        m = n + 2 * k * (p - 1)
        for j, xv in enumerate(space.values[n]):
            img = reduced_power(cx, xv, n, k, p)
            z = cx.vector(m, img, p)
            if cx.coboundary(m, z, p):
                checks.fail("images_are_cocycles", f"P^{k} of degree-{n} class {j + 1} is not a cocycle")
            if n == 2 * k:
                if img != aw_power(cx, xv, n, p, p):
                    checks.fail("p_top_equals_aw_power",
                                f"P^{k} x != x^{p} on cochains for degree-{n} class {j + 1}")
                n_top += 1
            c = _coords(space, m, z, checks)
            n_p += 1
            ops.append({"op": "P", "k": k,
                        "a": {"degree": n, "index": j + 1, "label": space.labels[n][j]},
                        "image_degree": m, "coefficients": [str(v) for v in c]})
    if ops:
        checks.ok("images_are_cocycles", f"{len(ops)} images")
    else:
        checks.na("images_are_cocycles", "no source class")
    if n_top:
        checks.ok("p_top_equals_aw_power", f"{n_top} classes, compared as cochains")
    else:
        checks.na("p_top_equals_aw_power", f"no class x with |x| = 2k and {p}|x| <= dim")
    return ops


def _structure_table(rec: dict, space: Space, checks: Checks) -> dict:
    p = space.p
    res = _residues(p)
    table = {}
    sc = rec.get("structure_constants")
    checks.require(isinstance(sc, list), "structure_constants_shape", "structure_constants is not a list")
    for e in sc:
        try:
            a, b = e["a"], e["b"]
            key = (a["degree"], a["index"], b["degree"], b["index"])
            ok = (all(type(v) is int for v in key + (e["product_degree"],))
                  and a["degree"] >= 0 and b["degree"] >= 0
                  and e["product_degree"] == a["degree"] + b["degree"] <= space.cx.dim
                  and 1 <= a["index"] <= len(space.labels[a["degree"]])
                  and 1 <= b["index"] <= len(space.labels[b["degree"]])
                  and a["label"] == space.labels[a["degree"]][a["index"] - 1]
                  and b["label"] == space.labels[b["degree"]][b["index"] - 1]
                  and isinstance(e["coefficients"], list)
                  and len(e["coefficients"]) == len(space.labels[e["product_degree"]])
                  and all(isinstance(c, str) and c in res for c in e["coefficients"]))
        except (KeyError, TypeError, IndexError):
            ok = False
        checks.require(ok, "structure_constants_shape", f"malformed structure constant {e!r}")
        checks.require(key not in table, "structure_constants_shape", f"duplicate structure constant {key}")
        table[key] = [res[c] for c in e["coefficients"]]
    checks.ok("structure_constants_shape", f"{len(table)} stored entries")
    return table


def _stored_product(table: dict, complete: bool, space: Space, da: int, ca: list, db: int, ib: int):
    """Coordinates of (sum_i ca_i a_i) * b_ib from the table; None if an entry is unknown."""
    p = space.p
    out = [0] * len(space.labels[da + db])
    for i, c in enumerate(ca):
        if not c:
            continue
        v = table.get((da, i + 1, db, ib))
        if v is None:
            if not complete:
                return None
            continue
        for l, w in enumerate(v):
            out[l] = (out[l] + c * w) % p
    return out


def check_powers_against_record(rec: dict, space: Space, ops: list, checks: Checks, table: dict) -> None:
    """For |x| = 2k, P^k x must equal the stored x^p (structure_constants)."""
    complete = rec.get("structure_constants_complete")
    checks.require(isinstance(complete, bool), "structure_constants_shape",
                   "structure_constants_complete is not a boolean")
    p = space.p
    compared = 0
    for op in ops:
        if op["op"] != "P":
            continue
        n, k, i = op["a"]["degree"], op["k"], op["a"]["index"]
        if n != 2 * k:
            continue
        w = [int(j == i - 1) for j in range(len(space.labels[n]))]
        deg = n
        for _ in range(p - 1):
            w = _stored_product(table, complete, space, deg, w, n, i)
            if w is None:
                break
            deg += n
        if w is None:
            continue
        if op["coefficients"] != [str(v) for v in w]:
            checks.fail("p_top_equals_stored_power",
                        f"P^{k} {op['a']['label']} = {op['coefficients']} but the record's "
                        f"structure constants give {op['a']['label']}^{p} = {w}")
        compared += 1
    if compared:
        checks.ok("p_top_equals_stored_power", f"{compared} powers compared with structure_constants")
    else:
        checks.na("p_top_equals_stored_power", f"no class x with |x| = 2k and {p}|x| <= dim "
                                               "whose power the record determines")


def check_products_against_record(rec: dict, space: Space, checks: Checks, table: dict) -> None:
    complete = rec.get("structure_constants_complete")
    cx, p = space.cx, space.p
    compared = 0
    if complete:
        pairs = [(a, i, b, j) for a in range(cx.dim + 1) for b in range(cx.dim + 1 - a)
                 for i in range(1, len(space.labels[a]) + 1) for j in range(1, len(space.labels[b]) + 1)]
    else:
        pairs = sorted(table)
    for (a, i, b, j) in pairs:
        prod = aw_cup(cx, space.values[a][i - 1], a, space.values[b][j - 1], b, p)
        c = space.bases[a + b].coords(cx.vector(a + b, prod, p))
        stored = table.get((a, i, b, j), [0] * len(space.labels[a + b]))
        if c != stored:
            checks.fail("structure_constants_aw",
                        f"{space.labels[a][i - 1]} * {space.labels[b][j - 1]} = {c} by AW but the "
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


_COEFFS = re.compile(r"F_([0-9]+)\Z")


def run_space(facets_path: str, record_path: str | None = None, p: int | None = None,
              stem: str | None = None, order: str = DEFAULT_FACE_ORDER,
              check_products: bool = True, kmax: int | None = None) -> dict:
    """Compute and check beta and P^k for one space. Raises OracleError on any failed check.

    With `record_path`, stored-basis mode (p is read from the record and, if
    given, must match); without, own-basis mode (p required).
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
            coeffs = rec.get("coefficients")
            m = _COEFFS.match(coeffs) if isinstance(coeffs, str) else None
            checks.require(m is not None and int(m.group(1)) in ODD_PRIMES, "record_coefficients",
                           f"record coefficients are {coeffs!r}, expected one of "
                           f"{['F_%d' % q for q in ODD_PRIMES]}")
            rp = int(m.group(1))
            checks.require(p is None or p == rp, "record_coefficients",
                           f"record coefficients are {coeffs!r} but p = {p} was asked for")
            p = rp
            checks.ok("record_coefficients", coeffs)
            stored_sha = (rec.get("complex") or {}).get("facets_sha256")
            checks.require(facets_sha == stored_sha, "facets_sha256",
                           f"sha256(facet file) = {facets_sha} but the record has {stored_sha}")
            checks.ok("facets_sha256", facets_sha)
        elif p not in ODD_PRIMES:
            raise OracleError("prime", f"p = {p!r}: own-basis mode needs one of {ODD_PRIMES}")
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
            for d in range(cx.dim + 1):
                cx.coboundary_columns(d)
            timings["coboundaries"] = time.perf_counter() - t0
            space = stored_basis_space(cx, rec, p, checks, timings)
        else:
            t0 = time.perf_counter()
            space = own_basis_space(cx, p)
            timings["own_basis"] = time.perf_counter() - t0
            checks.na("facets_sha256", "own-basis mode: no record")

        t0 = time.perf_counter()
        ops = compute_operations(space, checks, kmax=kmax)
        timings["operations"] = time.perf_counter() - t0

        if rec is not None:
            t0 = time.perf_counter()
            table = _structure_table(rec, space, checks)
            check_powers_against_record(rec, space, ops, checks, table)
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
    nonzero = sum(1 for op in ops if any(c != "0" for c in op["coefficients"]))
    out = {
        "schema": OUTPUT_SCHEMA,
        "stem": stem,
        "space": rec.get("space") if rec is not None else stem,
        "p": p,
        "oracle_version": ORACLE_VERSION,
        "status": "pass",
        "basis": "stored" if rec is not None else "own",
        "facets": {"file": os.path.basename(facets_path), "sha256": facets_sha},
        "ring_record": ({"file": os.path.basename(record_path), "sha256": rec_sha}
                        if rec is not None else None),
        "dimension": cx.dim,
        "f_vector": cx.f_vector,
        "dim_H_Fp": space.coh.betti,
        "operations": ops,
        "n_operations": len(ops),
        "n_beta": sum(1 for op in ops if op["op"] == "beta"),
        "n_P": sum(1 for op in ops if op["op"] == "P"),
        "n_nonzero_operations": nonzero,
        "P_slots": [{"k": k, "degree": n, "image_degree": n + 2 * k * (p - 1),
                     "constant": power_constant(p, k, n)} for k, n in power_slots(p, cx.dim, kmax)],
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
        out["representatives"] = [[sorted([list(f), v] for f, v in space.values[d][j].items())
                                   for j in range(len(space.values[d]))] for d in range(cx.dim + 1)]
    return out


def failure_record(stem: str, p, space: str | None, err: BaseException) -> dict:
    out = {
        "schema": OUTPUT_SCHEMA,
        "stem": stem,
        "space": space,
        "p": p,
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

def ring_record_stems(records_dir: str, p: int) -> list:
    pat = re.compile(r"(.+)\.F%d\.json\Z" % p)
    stems = []
    for name in os.listdir(records_dir):
        m = pat.match(name)
        if m and not m.group(1).endswith(".homology"):
            stems.append(m.group(1))
    return sorted(stems)


def _space_name(record_path):
    try:
        with open(record_path, "rb") as fh:
            return json.loads(fh.read().decode("utf-8")).get("space")
    except Exception:
        return None


def _run_one(stem, p, facets_path, record_path, order, check_products, kmax):
    try:
        if not os.path.isfile(facets_path):
            raise OracleError("facet_file", f"{facets_path} does not exist")
        if not os.path.isfile(record_path):
            raise OracleError("ring_record", f"{record_path} does not exist")
        return run_space(facets_path, record_path, p=p, stem=stem, order=order,
                         check_products=check_products, kmax=kmax), None
    except BaseException as e:
        if isinstance(e, KeyboardInterrupt):
            raise
        return None, failure_record(stem, p, _space_name(record_path), e)


def run_batch(cache_dir: str, records_dir: str, out_dir: str, primes=ODD_PRIMES, stems=None,
              order: str = DEFAULT_FACE_ORDER, check_products: bool = True, kmax=None,
              log=sys.stderr) -> dict:
    """Run every (stem, p) with a ring record; continue past failures; write summary.json.

    Writes `<stem>.F<p>.json` for a space that passes and `<stem>.F<p>.FAILED.json`
    for one that fails, removing a stale file of the other kind."""
    os.makedirs(out_dir, exist_ok=True)
    tasks = []
    for p in primes:
        all_stems = ring_record_stems(records_dir, p)
        if stems:
            unknown = sorted(set(stems) - set(all_stems))
            if unknown:
                raise SystemExit(f"unknown stems (no {records_dir}/<stem>.F{p}.json): {unknown}")
            todo = [s for s in all_stems if s in set(stems)]
        else:
            todo = all_stems
        tasks += [(s, p) for s in todo]
    t_start = time.perf_counter()
    rows = []
    for stem, p in tasks:
        res, fail = _run_one(stem, p, os.path.join(cache_dir, stem + ".txt"),
                             os.path.join(records_dir, f"{stem}.F{p}.json"), order, check_products, kmax)
        ok_path = os.path.join(out_dir, f"{stem}.F{p}.json")
        bad_path = os.path.join(out_dir, f"{stem}.F{p}.FAILED.json")
        if res is not None:
            write_atomic(ok_path, json_string(res))
            if os.path.exists(bad_path):
                os.remove(bad_path)
            rows.append({"stem": stem, "p": p, "space": res["space"], "status": "pass",
                         "n_beta": res["n_beta"], "n_P": res["n_P"],
                         "n_nonzero_operations": res["n_nonzero_operations"],
                         "seconds": res["timings"].get("total")})
            print(f"pass  F{p} {stem}  beta={res['n_beta']} P={res['n_P']} "
                  f"nonzero={res['n_nonzero_operations']} t={res['timings'].get('total')}s",
                  file=log, flush=True)
        else:
            write_atomic(bad_path, json_string(fail))
            if os.path.exists(ok_path):
                os.remove(ok_path)
            rows.append({"stem": stem, "p": p, "space": fail["space"], "status": "failed",
                         "failed_check": fail["failed_check"], "error": fail["error"]})
            print(f"FAIL  F{p} {stem}  {fail['error']}", file=log, flush=True)

    rows.sort(key=lambda r: (r["p"], r["stem"]))
    failed = [r for r in rows if r["status"] != "pass"]
    per_prime = {}
    for p in primes:
        rp = [r for r in rows if r["p"] == p]
        per_prime[str(p)] = {"n_spaces": len(rp), "n_pass": sum(1 for r in rp if r["status"] == "pass"),
                             "n_beta": sum(r.get("n_beta", 0) for r in rp),
                             "n_P": sum(r.get("n_P", 0) for r in rp),
                             "n_nonzero_operations": sum(r.get("n_nonzero_operations", 0) for r in rp)}
    summary = {
        "schema": OUTPUT_SCHEMA + "/summary",
        "oracle_version": ORACLE_VERSION,
        "oracle_source_sha256": _source_sha(),
        "python": platform.python_version(),
        "primes": list(primes),
        "face_order": order,
        "check_products": check_products,
        "cache_dir": cache_dir,
        "records_dir": records_dir,
        "n_spaces": len(rows),
        "n_pass": len(rows) - len(failed),
        "n_failed": len(failed),
        "n_beta": sum(r.get("n_beta", 0) for r in rows),
        "n_P": sum(r.get("n_P", 0) for r in rows),
        "n_nonzero_operations": sum(r.get("n_nonzero_operations", 0) for r in rows),
        "per_prime": per_prime,
        "failures": [{"stem": r["stem"], "p": r["p"], "failed_check": r["failed_check"], "error": r["error"]}
                     for r in failed],
        "spaces": rows,
        "wall_seconds": round(time.perf_counter() - t_start, 3),
    }
    write_atomic(os.path.join(out_dir, "summary.json"), json_string(summary))
    return summary


### -------------------------------------------------------------------------
### Comparison with the Julia Steenrod records
### -------------------------------------------------------------------------

def _odd_entries(ops, where: str) -> dict:
    """beta and P entries keyed by (op, degree, k, index) -> (image_degree, label, coefficients)."""
    if not isinstance(ops, list):
        raise OracleError("compare", f"{where}: operations is not a list")
    out = {}
    for e in ops:
        if not isinstance(e, dict) or e.get("op") not in ("beta", "P"):
            continue
        a = e.get("a") if isinstance(e.get("a"), dict) else {}
        key = (e.get("op"), a.get("degree"), e.get("k"), a.get("index"))
        if key in out:
            raise OracleError("compare", f"{where}: duplicate entry (op, degree, k, index) = {key}")
        out[key] = (e.get("image_degree"), a.get("label"), e.get("coefficients"))
    return out


def compare_with_steenrod_records(oracle_dir: str, steenrod_dir: str, stems=None, primes=None) -> dict:
    """Require that every beta and P entry of `<steenrod_dir>/<stem>.F<p>.steenrod.json`
    equals the oracle's, in the same stored basis, and that none is missing or extra."""
    with open(os.path.join(oracle_dir, "summary.json"), encoding="utf-8") as fh:
        summary = json.load(fh)
    rows = []
    n_beta = n_P = 0
    for row in summary["spaces"]:
        stem, p = row["stem"], row["p"]
        if stems and stem not in stems:
            continue
        if primes and p not in primes:
            continue
        r = {"stem": stem, "p": p, "space": row.get("space")}
        rows.append(r)
        if row["status"] != "pass":
            r["status"] = "oracle_failed"
            continue
        path = os.path.join(steenrod_dir, f"{stem}.F{p}.steenrod.json")
        if not os.path.isfile(path):
            r["status"] = "missing"
            continue
        with open(os.path.join(oracle_dir, f"{stem}.F{p}.json"), encoding="utf-8") as fh:
            ours = json.load(fh)
        problems = []
        try:
            with open(path, encoding="utf-8") as fh:
                theirs = json.load(fh)
            rr = theirs.get("ring_record") or {}
            if rr.get("file") != ours["ring_record"]["file"] or rr.get("sha256") != ours["ring_record"]["sha256"]:
                problems.append(f"ring_record {rr} is not {ours['ring_record']}")
            if theirs.get("coefficients") != f"F_{p}":
                problems.append(f"coefficients {theirs.get('coefficients')!r}")
            a = _odd_entries(ours["operations"], "oracle")
            b = _odd_entries(theirs.get("operations", []), path)
            missing = sorted(set(a) - set(b), key=str)
            extra = sorted(set(b) - set(a), key=str)
            if missing:
                problems.append(f"{len(missing)} entries missing from the record, e.g. {missing[:5]}")
            if extra:
                problems.append(f"{len(extra)} entries not computed by the oracle, e.g. {extra[:5]}")
            diff = [key for key in sorted(set(a) & set(b), key=str) if a[key] != b[key]]
            r["differences"] = [{"op": key[0], "degree": key[1], "k": key[2], "index": key[3],
                                 "oracle": list(a[key]), "record": list(b[key])} for key in diff]
            for key in diff[:5]:
                problems.append(f"(op, degree, k, index) = {key}: oracle {a[key]} vs record {b[key]}")
            if len(diff) > 5:
                problems.append(f"... {len(diff)} differing entries in all")
            r["n_beta"] = sum(1 for k in a if k[0] == "beta")
            r["n_P"] = sum(1 for k in a if k[0] == "P")
            r["record_status"] = theirs.get("status")
            if not problems:
                n_beta += r["n_beta"]
                n_P += r["n_P"]
                del r["differences"]
        except (OSError, ValueError, OracleError, KeyError, TypeError) as e:
            problems.append(f"cannot compare: {e}")
        r["status"] = "agree" if not problems else "disagree"
        if problems:
            r["problems"] = problems
    counts = {s: sum(1 for r in rows if r["status"] == s)
              for s in ("agree", "disagree", "missing", "oracle_failed")}
    per_prime = {}
    for r in rows:
        d = per_prime.setdefault(str(r["p"]), {"agree": 0, "disagree": 0, "missing": 0, "oracle_failed": 0})
        d[r["status"]] += 1
    return {
        "schema": OUTPUT_SCHEMA + "/comparison",
        "oracle_version": ORACLE_VERSION,
        "oracle_dir": oracle_dir,
        "steenrod_dir": steenrod_dir,
        "n_stems": len(rows),
        "counts": counts,
        "per_prime": per_prime,
        "n_beta_entries_agreeing": n_beta,
        "n_P_entries_agreeing": n_P,
        "all_agree": bool(rows) and counts["agree"] == len(rows),
        "stems": rows,
    }


### -------------------------------------------------------------------------
### CLI
### -------------------------------------------------------------------------

def _primes(s: str) -> tuple:
    try:
        ps = tuple(int(x) for x in s.split(",") if x)
    except ValueError:
        raise argparse.ArgumentTypeError(f"--p {s!r}: expected comma-separated primes") from None
    if not ps or any(p not in ODD_PRIMES for p in ps):
        raise argparse.ArgumentTypeError(f"--p {s!r}: each prime must be one of {ODD_PRIMES}")
    return ps


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        prog="odd_oracle.py",
        description="Independent F_p oracle (p odd) for the Bockstein and the reduced powers.")
    ap.add_argument("--facets", help="canonical facet text (cache/canonical/<stem>.txt)")
    ap.add_argument("--record", help="ring record records/<stem>.F<p>.json (stored-basis mode); "
                                     "omit for own-basis mode")
    ap.add_argument("--p", type=_primes, help="prime(s): one for own-basis mode; a subset of "
                                             "3,5,7,11 for --all / --compare (default all)")
    ap.add_argument("--out", help="output JSON file; a directory with --all; optional with --compare")
    ap.add_argument("--stem", help="stem to write in the output (default: facet file name)")
    ap.add_argument("--all", action="store_true", help="batch mode over every odd-p ring record")
    ap.add_argument("--cache", default="cache/canonical", help="facet directory for --all")
    ap.add_argument("--records", default="records", help="record directory for --all")
    ap.add_argument("--stems", help="comma-separated subset of stems for --all / --compare")
    ap.add_argument("--kmax", type=int, default=None, help="compute P^k only for k <= KMAX (default: all)")
    ap.add_argument("--face-order", default=DEFAULT_FACE_ORDER, choices=FACE_ORDERS,
                    help="face order used for elimination (results do not depend on it)")
    ap.add_argument("--no-check-products", dest="check_products", action="store_false",
                    help="skip recomputing the stored structure constants by Alexander-Whitney")
    ap.add_argument("--compare", metavar="ORACLE_DIR",
                    help="compare a batch output directory with the Julia Steenrod records")
    ap.add_argument("--steenrod", metavar="DIR", default="records",
                    help="directory holding <stem>.F<p>.steenrod.json, for --compare")
    a = ap.parse_args(argv)
    stems = [s for s in a.stems.split(",") if s] if a.stems else None

    if a.compare:
        if a.all or a.facets or a.record:
            ap.error("--compare does not take --all/--facets/--record")
        cmp = compare_with_steenrod_records(a.compare, a.steenrod, stems=stems, primes=a.p)
        if a.out:
            write_atomic(a.out, json_string(cmp))
        for r in cmp["stems"]:
            if r["status"] != "agree":
                print(f"{r['status']:13s} F{r['p']} {r['stem']}  {'; '.join(r.get('problems', []))}",
                      file=sys.stderr)
        print(f"compare: {cmp['counts']}; {cmp['n_beta_entries_agreeing']} beta and "
              f"{cmp['n_P_entries_agreeing']} P entries agree"
              + (f"; written to {a.out}" if a.out else ""))
        return 0 if cmp["all_agree"] else 1

    if not a.out:
        ap.error("--out is required")
    if a.all:
        if a.facets or a.record:
            ap.error("--all does not take --facets/--record")
        summary = run_batch(a.cache, a.records, a.out, primes=a.p or ODD_PRIMES, stems=stems,
                            order=a.face_order, check_products=a.check_products, kmax=a.kmax)
        print(f"{summary['n_pass']}/{summary['n_spaces']} (space, p) pass, {summary['n_failed']} failed; "
              f"{summary['n_beta']} beta and {summary['n_P']} P entries "
              f"({summary['n_nonzero_operations']} non-zero); {summary['wall_seconds']} s; "
              f"summary in {os.path.join(a.out, 'summary.json')}")
        return 0 if summary["n_failed"] == 0 else 1

    if not a.facets:
        ap.error("--facets is required unless --all or --compare is given")
    if a.p is not None and len(a.p) != 1:
        ap.error("--p takes a single prime outside --all / --compare")
    p = a.p[0] if a.p else None
    if a.record is None and p is None:
        ap.error("own-basis mode (no --record) needs --p")
    try:
        res = run_space(a.facets, a.record, p=p, stem=a.stem, order=a.face_order,
                        check_products=a.check_products, kmax=a.kmax)
    except Exception as e:   # fail closed: report, write nothing
        stem = a.stem or os.path.basename(a.facets).removesuffix(".txt")
        sys.stderr.write(json_string(failure_record(stem, p, _space_name(a.record) if a.record else None, e)))
        print(f"FAILED ({getattr(e, 'check', type(e).__name__)}): {e}; no output written", file=sys.stderr)
        return 2
    write_atomic(a.out, json_string(res))
    print(f"pass: p = {res['p']}, {res['n_beta']} beta and {res['n_P']} P entries "
          f"({res['n_nonzero_operations']} non-zero), {res['timings']['total']} s -> {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
