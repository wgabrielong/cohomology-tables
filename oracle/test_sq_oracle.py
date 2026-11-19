#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Wern Juin Gabriel Ong
# SPDX-License-Identifier: GPL-3.0-or-later
"""
Unit tests for sq_oracle. Built-in complexes only: no record or cache file is
read. Run from the repository root with

    python3 -I oracle/test_sq_oracle.py

(`-I` keeps the script directory off sys.path, so it is added explicitly below.)
"""

import hashlib
import itertools
import json
import os
import random
import subprocess
import sys
import tempfile
import unittest
from math import comb

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import sq_oracle as O  # noqa: E402


### -------------------------------------------------------------------------
### Built-in complexes (constructed by code; no facet list is stored)
### -------------------------------------------------------------------------

def kuehnel_rp(n):
    """Kühnel's RP^n on 2^(n+1) - 1 vertices, ported from src/spaces.jl.

    The barycentric subdivision of the boundary of the simplex on V = {1..n+2}
    modulo complementation; vertex = orbit representative avoiding 1, labelled
    0, 1, 2, ... in order of first appearance, permutations in lexicographic order.
    """
    V = list(range(1, n + 3))
    ids = {}

    def label(F):
        rep = tuple(sorted(set(V) - set(F))) if 1 in F else F
        if rep not in ids:
            ids[rep] = len(ids)
        return ids[rep]

    facets = set()
    for order in itertools.permutations(V):
        facets.add(tuple(sorted(label(tuple(sorted(order[:k]))) for k in range(1, n + 2))))
    return sorted(facets)


def boundary_of_simplex(m):
    """S^(m-1) as the boundary of the m-simplex on 0..m."""
    return sorted(itertools.combinations(range(m + 1), m))


def n_vertices(facets):
    return max(v for f in facets for v in f) + 1


def suspension(facets):
    """K * {a, b}, with a and b new vertices ordered after all of K."""
    a = n_vertices(facets)
    b = a + 1
    return sorted([f + (a,) for f in facets] + [f + (b,) for f in facets])


def disjoint_union(f1, f2):
    shift = n_vertices(f1)
    return sorted(list(f1) + [tuple(v + shift for v in f) for f in f2])


def random_cochain(rng, cx, d, density=0.5):
    return frozenset(f for f in cx.faces[d] if rng.random() < density)


def coboundary_support(cx, d, a):
    """delta a, computed directly from the definition (independent of the bitsets)."""
    if d + 1 > cx.dim:
        return frozenset()
    out = []
    for s in cx.faces[d + 1]:
        c = sum(1 for i in range(len(s)) if s[:i] + s[i + 1:] in a) % 2
        if c:
            out.append(s)
    return frozenset(out)


def sym(a, b):
    return frozenset(a) ^ frozenset(b)


### -------------------------------------------------------------------------
### Synthetic ring records (for the stored-basis gate)
### -------------------------------------------------------------------------

def make_record(facets, name, reps_by_degree, labels_by_degree):
    """A ring record in the repository's shape, with the given representatives.

    Structure constants are the AW products in that basis, complete.
    """
    text = O.canonical_text(facets)
    cx = O.Complex(O.parse_facet_text(text))
    reps_bits = [[cx.bits(d, r) for r in reps_by_degree[d]] for d in range(cx.dim + 1)]
    coh = O.F2Cohomology(cx)
    space = O.Space(cx, coh, labels_by_degree, reps_bits)
    sc = []
    for p in range(cx.dim + 1):
        for q in range(cx.dim + 1 - p):
            for i, a in enumerate(space.supports[p]):
                for j, b in enumerate(space.supports[q]):
                    c = space.bases[p + q].coords(cx.bits(p + q, O.aw_cup(cx, a, p, b, q)))
                    if any(c):
                        sc.append({"a": {"degree": p, "index": i + 1, "label": labels_by_degree[p][i]},
                                   "b": {"degree": q, "index": j + 1, "label": labels_by_degree[q][j]},
                                   "product_degree": p + q, "coefficients": [str(x) for x in c]})
    rec = {
        "schema": "cohomology-tables/ring-record/1",
        "space": name,
        "coefficients": "F_2",
        "complex": {"dimension": cx.dim, "f_vector": cx.f_vector,
                    "facets_sha256": hashlib.sha256(text.encode()).hexdigest()},
        "cohomology": [{"degree": d, "basis_labels": labels_by_degree[d],
                        "cocycle_representatives": [[{"face": list(f), "coefficient": "1"}
                                                     for f in sorted(r)] for r in reps_by_degree[d]]}
                       for d in range(cx.dim + 1)],
        "structure_constants": sc,
        "structure_constants_complete": True,
    }
    return text, rec


def two_rp2():
    """RP^2 + RP^2 with a deliberately non-trivial stored basis.

    Returns (facets, reps, labels) where, with x_c in H^1 and w_c in H^2 the
    classes of component c, the stored basis is
      H^1: (x_2, x_1)       H^2: (w_1, w_1 + w_2).
    So Sq^1 of class 1 (x_2) is w_2 = (1, 1) and Sq^1 of class 2 (x_1) is (1, 0).
    """
    k = kuehnel_rp(2)
    facets = disjoint_union(k, k)
    cx = O.Complex(facets)
    own = O.own_basis_space(cx)
    nv = n_vertices(k)

    def comp(support):
        cs = {0 if max(f) < nv else 1 for f in support}
        assert len(cs) == 1, "own basis class spans both components"
        return cs.pop()

    by = {}
    for d in range(3):
        by[d] = {comp(s): set(s) for s in own.supports[d]}
        assert set(by[d]) == {0, 1}
    reps = [[by[0][0], by[0][1]],
            [by[1][1], by[1][0]],
            [by[2][0], by[2][0] ^ by[2][1]]]
    labels = [["1_a", "1_b"], ["x1_2", "x1_1"], ["w_1", "w_12"]]
    return facets, reps, labels


### -------------------------------------------------------------------------
### Tests
### -------------------------------------------------------------------------

class TestCupICoproduct(unittest.TestCase):

    def test_delta0_is_alexander_whitney(self):
        for N in range(0, 7):
            got = set(O.cup_i_coproduct(N, 0))
            aw = {(tuple(range(m + 1)), tuple(range(m, N + 1))) for m in range(N + 1)}
            self.assertEqual(got, aw, f"N = {N}")
            self.assertEqual(len(O.cup_i_coproduct(N, 0)), N + 1)

    def test_delta1_fixed_vector(self):
        # ComCH's docstring, Surjection.steenrod_chain(2, -1, -2): Sq^1 on degree-2
        # cochains on the standard 3-simplex.
        got = set(O.cup_i_terms(2, 2, 1))
        self.assertEqual(got, {((0, 2, 3), (0, 1, 2)), ((0, 1, 3), (1, 2, 3))})
        self.assertEqual(set(O.sq_terms(2, 1)), got)

    def test_term_counts_and_extremes(self):
        for N in range(0, 7):
            for i in range(0, N + 1):
                self.assertEqual(len(O.cup_i_coproduct(N, i)), comb(N + 1, N - i))
            self.assertEqual(O.cup_i_coproduct(N, N), [(tuple(range(N + 1)), tuple(range(N + 1)))])
            self.assertEqual(O.cup_i_coproduct(N, N + 1), [])
            self.assertEqual(O.cup_i_coproduct(N, -1), [])

    def test_sq_terms_are_balanced(self):
        for n in range(1, 6):
            for k in range(1, n + 1):
                for l, r in O.sq_terms(n, k):
                    self.assertEqual(len(l), n + 1)
                    self.assertEqual(len(r), n + 1)
                    full = set(range(n + k + 1))
                    self.assertEqual(len(full - set(l)), k)   # |U^0| = k
                    self.assertEqual(len(full - set(r)), k)   # |U^1| = k

    def test_cup_i_coboundary_formula(self):
        # Over F_2: delta(a cup_i b) = da cup_i b + a cup_i db + a cup_(i-1) b + b cup_(i-1) a,
        # the defining homotopy of the cup-i products. Random cochains on the
        # standard simplex and on RP^3; delta computed from the definition.
        rng = random.Random(20261118)
        for facets in ([tuple(range(5))], [tuple(range(6))], kuehnel_rp(3)):
            cx = O.Complex(facets)
            for p in range(0, cx.dim + 1):
                for q in range(0, cx.dim + 1):
                    for i in range(0, min(p, q) + 1):
                        if p + q - i + 1 > cx.dim:
                            continue
                        a = random_cochain(rng, cx, p)
                        b = random_cochain(rng, cx, q)
                        lhs = coboundary_support(cx, p + q - i, O.evaluate_cup_i(cx, a, p, b, q, i))
                        rhs = sym(O.evaluate_cup_i(cx, coboundary_support(cx, p, a), p + 1, b, q, i),
                                  O.evaluate_cup_i(cx, a, p, coboundary_support(cx, q, b), q + 1, i))
                        if i >= 1:
                            rhs = sym(rhs, sym(O.evaluate_cup_i(cx, a, p, b, q, i - 1),
                                               O.evaluate_cup_i(cx, b, q, a, p, i - 1)))
                        self.assertEqual(lhs, rhs, f"p={p} q={q} i={i} dim={cx.dim}")


class TestCochainLevel(unittest.TestCase):

    def test_sq0_is_identity_on_cochains(self):
        rng = random.Random(7)
        for facets in (kuehnel_rp(3), boundary_of_simplex(5), [tuple(range(5))]):
            cx = O.Complex(facets)
            for n in range(cx.dim + 1):
                for _ in range(3):
                    x = random_cochain(rng, cx, n)
                    self.assertEqual(O.steenrod_square(cx, x, n, 0), x)

    def test_sq_top_equals_aw_square_on_cochains(self):
        rng = random.Random(11)
        cx = O.Complex(kuehnel_rp(4))
        for n in range(0, 3):
            for _ in range(3):
                x = random_cochain(rng, cx, n)
                self.assertEqual(O.steenrod_square(cx, x, n, n), O.aw_cup(cx, x, n, x, n))


class TestLinearAlgebra(unittest.TestCase):

    def test_clearing_matches_plain_elimination(self):
        for facets in (kuehnel_rp(3), kuehnel_rp(4), boundary_of_simplex(5), suspension(kuehnel_rp(2)),
                       disjoint_union(kuehnel_rp(2), boundary_of_simplex(3))):
            for order in O.FACE_ORDERS:
                cx = O.Complex(facets, order=order)
                coh = O.F2Cohomology(cx)
                plain = [len(O.eliminate(cx.coboundary_columns(d))[0]) for d in range(cx.dim + 1)]
                self.assertEqual(coh.rank, plain)
                # Euler characteristic over F_2
                self.assertEqual(sum((-1) ** d * b for d, b in enumerate(coh.betti)),
                                 sum((-1) ** d * f for d, f in enumerate(cx.f_vector)))

    def test_normal_form_is_canonical(self):
        rng = random.Random(3)
        cx = O.Complex(kuehnel_rp(3))
        coh = O.F2Cohomology(cx)
        d = 2
        B = coh.B[d]
        for _ in range(20):
            v = rng.getrandbits(cx.f_vector[d])
            y = rng.getrandbits(cx.f_vector[d - 1])
            dv = cx.coboundary(d - 1, y)
            self.assertEqual(O.reduce_mod(v, B), O.reduce_mod(v ^ dv, B))
            self.assertEqual(O.reduce_mod(dv, B), 0)
            nf = O.reduce_mod(v, B)
            self.assertFalse(any((nf >> p) & 1 for p in B))


class TestKnownSpaces(unittest.TestCase):

    def test_kuehnel_rp_n(self):
        # H^*(RP^n; F_2) = F_2[x]/(x^(n+1)); Sq^j x^k = C(k, j) x^(k+j).
        for n in (2, 3, 4):
            cx = O.Complex(kuehnel_rp(n))
            self.assertEqual(cx.f_vector[0], 2 ** (n + 1) - 1)
            sp = O.own_basis_space(cx)
            self.assertEqual(sp.coh.betti, [1] * (n + 1))
            x = sp.supports[1][0]
            power = x
            for k in range(2, n + 1):                 # x^k is the generator of H^k
                power = O.aw_cup(cx, power, k - 1, x, 1)
                self.assertEqual(sp.bases[k].coords(cx.bits(k, power)), [1], f"x^{k} on RP^{n}")
            checks = O.Checks()
            ops = O.compute_operations(sp, checks)
            got = {(op["a"]["degree"], op["k"]): op["coefficients"] for op in ops}
            want = {(k, j): [str(comb(k, j) % 2)] for k in range(1, n + 1) for j in range(1, k + 1)
                    if k + j <= n}
            self.assertEqual(got, want, f"RP^{n}")
            self.assertEqual(checks.status["sq_top_equals_aw_square"], "pass")

    def test_spheres_have_no_nonzero_sq(self):
        rng = random.Random(5)
        for n in range(1, 7):
            cx = O.Complex(boundary_of_simplex(n + 1))
            sp = O.own_basis_space(cx)
            self.assertEqual(sp.coh.betti, [1] + [0] * (n - 1) + [1])
            ops = O.compute_operations(sp, O.Checks())
            self.assertTrue(all(set(op["coefficients"]) <= {"0"} for op in ops))
            # Sq^k of a coboundary is a coboundary (zero in H^(m+k))
            for m in range(1, n):
                for k in range(1, m + 1):
                    if m + k > n:
                        continue
                    z = coboundary_support(cx, m - 1, random_cochain(rng, cx, m - 1))
                    img = cx.bits(m + k, O.steenrod_square(cx, z, m, k))
                    self.assertEqual(cx.coboundary(m + k, img), 0)
                    self.assertEqual(set(sp.bases[m + k].coords(img)), set() if m + k < n else {0})

    def test_suspension_of_rp2(self):
        # Sigma K = K * {a, b}; (sigma z)(t + a) = z(t). Sq^1(sigma x) = sigma(x^2),
        # exactly on cochains here, and non-zero in H^3(Sigma RP^2) = F_2.
        k = kuehnel_rp(2)
        a = n_vertices(k)
        K = O.Complex(k)
        S = O.Complex(suspension(k))
        spK = O.own_basis_space(K)
        spS = O.own_basis_space(S)
        self.assertEqual(spS.coh.betti, [1, 0, 1, 1])
        x = spK.supports[1][0]

        def susp(z):
            return frozenset(t + (a,) for t in z)

        sx = susp(x)
        self.assertEqual(S.coboundary(2, S.bits(2, sx)), 0)
        self.assertEqual(spS.bases[2].coords(S.bits(2, sx)), [1])
        lhs = O.steenrod_square(S, sx, 2, 1)
        rhs = susp(O.aw_cup(K, x, 1, x, 1))
        self.assertEqual(lhs, rhs)
        self.assertEqual(spS.bases[3].coords(S.bits(3, lhs)), [1])
        self.assertEqual(spS.bases[3].coords(S.bits(3, rhs)), [1])


class TestStoredBasis(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.facets, self.reps, self.labels = two_rp2()
        self.text, self.rec = make_record(self.facets, "RP^2 + RP^2", self.reps, self.labels)

    def tearDown(self):
        self.tmp.cleanup()

    def write(self, text=None, rec=None, name="two_rp2"):
        fp = os.path.join(self.tmp.name, name + ".txt")
        rp = os.path.join(self.tmp.name, name + ".F2.json")
        with open(fp, "w", newline="") as fh:
            fh.write(self.text if text is None else text)
        with open(rp, "w") as fh:
            json.dump(self.rec if rec is None else rec, fh)
        return fp, rp

    def expect_fail(self, check, text=None, rec=None):
        fp, rp = self.write(text, rec)
        with self.assertRaises(O.OracleError) as cm:
            O.run_space(fp, rp)
        self.assertEqual(cm.exception.check, check, str(cm.exception))
        self.assertEqual(cm.exception.checks.status.get(check), "fail")

    def test_stored_basis_coordinates(self):
        fp, rp = self.write()
        res = O.run_space(fp, rp, check_products=True)
        self.assertEqual(res["status"], "pass")
        self.assertEqual(res["dim_H_F2"], [2, 2, 2])
        got = [(op["a"]["label"], op["a"]["index"], op["k"], op["coefficients"]) for op in res["operations"]]
        self.assertEqual(got, [("x1_2", 1, 1, ["1", "1"]), ("x1_1", 2, 1, ["1", "0"])])
        v = res["validation"]
        for name in ("facets_sha256", "facet_text_canonical", "representatives_are_cocycles",
                     "representative_count", "representatives_independent", "stored_basis_coordinates",
                     "images_are_cocycles", "sq_top_equals_aw_square", "sq_top_equals_stored_square",
                     "structure_constants_aw"):
            self.assertEqual(v[name], "pass", name)

    def test_results_do_not_depend_on_face_order(self):
        fp, rp = self.write()
        outs = [O.run_space(fp, rp, order=o)["operations"] for o in O.FACE_ORDERS]
        for o in outs[1:]:
            self.assertEqual(o, outs[0])

    def test_representative_shifted_by_coboundary(self):
        rec = json.loads(json.dumps(self.rec))
        cx = O.Complex(self.facets)
        v = (0,)
        shift = cx.faces_of(1, cx.coboundary(0, cx.bits(0, [v])))      # delta of a vertex
        rep = {tuple(t["face"]) for t in rec["cohomology"][1]["cocycle_representatives"][1]}
        rec["cohomology"][1]["cocycle_representatives"][1] = [
            {"face": list(f), "coefficient": "1"} for f in sorted(rep ^ shift)]
        fp, rp = self.write(rec=rec)
        res = O.run_space(fp, rp)
        self.assertEqual([op["coefficients"] for op in res["operations"]], [["1", "1"], ["1", "0"]])

    def test_fail_closed_wrong_hash(self):
        rec = json.loads(json.dumps(self.rec))
        rec["complex"]["facets_sha256"] = "0" * 64
        self.expect_fail("facets_sha256", rec=rec)

    def test_fail_closed_trailing_newline(self):
        self.expect_fail("facets_sha256", text=self.text + "\n")

    def test_fail_closed_not_a_cocycle(self):
        rec = json.loads(json.dumps(self.rec))
        terms = rec["cohomology"][1]["cocycle_representatives"][0]
        rec["cohomology"][1]["cocycle_representatives"][0] = terms[:1]
        self.expect_fail("representatives_are_cocycles", rec=rec)

    def test_fail_closed_dependent(self):
        rec = json.loads(json.dumps(self.rec))
        reps = rec["cohomology"][2]["cocycle_representatives"]
        reps[1] = reps[0]
        self.expect_fail("representatives_independent", rec=rec)

    def test_fail_closed_coboundary_representative(self):
        rec = json.loads(json.dumps(self.rec))
        cx = O.Complex(self.facets)
        b = cx.faces_of(1, cx.coboundary(0, cx.bits(0, [(3,)])))
        rec["cohomology"][1]["cocycle_representatives"][0] = [
            {"face": list(f), "coefficient": "1"} for f in sorted(b)]
        self.expect_fail("representatives_independent", rec=rec)

    def test_fail_closed_wrong_count(self):
        rec = json.loads(json.dumps(self.rec))
        blk = rec["cohomology"][1]
        blk["basis_labels"] = blk["basis_labels"][:1]
        blk["cocycle_representatives"] = blk["cocycle_representatives"][:1]
        rec["structure_constants"] = []
        rec["structure_constants_complete"] = False
        self.expect_fail("representative_count", rec=rec)

    def test_fail_closed_bad_coefficient(self):
        rec = json.loads(json.dumps(self.rec))
        rec["cohomology"][1]["cocycle_representatives"][0][0]["coefficient"] = "2"
        self.expect_fail("representative_coefficients", rec=rec)

    def test_fail_closed_unknown_face(self):
        rec = json.loads(json.dumps(self.rec))
        rec["cohomology"][1]["cocycle_representatives"][0][0]["face"] = [0, 13]
        self.expect_fail("representative_faces", rec=rec)

    def test_fail_closed_wrong_stored_square(self):
        rec = json.loads(json.dumps(self.rec))
        for e in rec["structure_constants"]:
            if e["a"]["degree"] == 1 and e["a"] == e["b"]:
                e["coefficients"] = ["0", "1"]
                break
        else:
            self.fail("no stored square to tamper with")
        self.expect_fail("sq_top_equals_stored_square", rec=rec)

    def test_fail_closed_structure_constant_degree_out_of_range(self):
        # Degree -1 plus degree 2 gives product degree 1 <= dim, and labels[-1] is the
        # top degree's labels, so without a range check this entry passed in both
        # modes (in the incomplete one structure_constants_aw even "recomputed" it).
        # A JSON true as a degree passed as degree 1. Each must fail closed.
        w1 = {"degree": 2, "index": 1, "label": "w_1"}
        x = {"degree": 1, "index": 1, "label": "x1_2"}
        cases = [
            (True, {"degree": -1, "index": 1, "label": "w_1"}, w1, 1, ["0", "0"]),
            (False, {"degree": -1, "index": 1, "label": "w_1"}, w1, 1, ["0", "0"]),
            (False, dict(x, degree=True), x, 2, ["1", "1"]),     # x1_2^2 = w_2 = (1, 1): correct value
        ]
        for complete, a, b, pd, coeffs in cases:
            rec = json.loads(json.dumps(self.rec))
            if not complete:
                rec["structure_constants"] = []
                rec["structure_constants_complete"] = False
            rec["structure_constants"].append({"a": a, "b": b, "product_degree": pd, "coefficients": coeffs})
            with self.subTest(complete=complete, degree=a["degree"]):
                self.expect_fail("structure_constants_shape", rec=rec)


class TestCommandLine(unittest.TestCase):

    def run_cli(self, *args):
        return subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "sq_oracle.py"), *args],
                              capture_output=True, text=True, timeout=120)

    def test_single_and_batch(self):
        facets, reps, labels = two_rp2()
        text, rec = make_record(facets, "RP^2 + RP^2", reps, labels)
        bad = json.loads(json.dumps(rec))
        bad["complex"]["facets_sha256"] = "f" * 64
        with tempfile.TemporaryDirectory() as tmp:
            cache = os.path.join(tmp, "cache")
            records = os.path.join(tmp, "records")
            out = os.path.join(tmp, "out")
            os.makedirs(cache)
            os.makedirs(records)
            for stem, r in (("good_00000000", rec), ("bad_11111111", bad)):
                with open(os.path.join(cache, stem + ".txt"), "w", newline="") as fh:
                    fh.write(text)
                with open(os.path.join(records, stem + ".F2.json"), "w") as fh:
                    json.dump(r, fh)
            # a homology record must not be mistaken for a ring record
            with open(os.path.join(records, "good_00000000.homology.F2.json"), "w") as fh:
                fh.write("{}")

            single = os.path.join(tmp, "single.json")
            p = self.run_cli("--facets", os.path.join(cache, "good_00000000.txt"),
                             "--record", os.path.join(records, "good_00000000.F2.json"), "--out", single)
            self.assertEqual(p.returncode, 0, p.stderr)
            with open(single) as fh:
                res = json.load(fh)
            self.assertEqual(res["p"], 2)
            self.assertEqual([op["coefficients"] for op in res["operations"]], [["1", "1"], ["1", "0"]])
            for key in ("stem", "space", "p", "oracle_version", "operations", "validation", "timings"):
                self.assertIn(key, res)

            p = self.run_cli("--facets", os.path.join(cache, "bad_11111111.txt"),
                             "--record", os.path.join(records, "bad_11111111.F2.json"),
                             "--out", os.path.join(tmp, "bad.json"))
            self.assertEqual(p.returncode, 2)
            self.assertFalse(os.path.exists(os.path.join(tmp, "bad.json")))

            p = self.run_cli("--all", "--cache", cache, "--records", records, "--out", out)
            self.assertEqual(p.returncode, 1, p.stderr)
            with open(os.path.join(out, "summary.json")) as fh:
                summary = json.load(fh)
            self.assertEqual((summary["n_spaces"], summary["n_pass"], summary["n_failed"]), (2, 1, 1))
            self.assertEqual(summary["failures"][0]["failed_check"], "facets_sha256")
            self.assertTrue(os.path.exists(os.path.join(out, "good_00000000.json")))
            self.assertTrue(os.path.exists(os.path.join(out, "bad_11111111.FAILED.json")))
            self.assertFalse(os.path.exists(os.path.join(out, "bad_11111111.json")))

            own = os.path.join(tmp, "own.json")
            p = self.run_cli("--facets", os.path.join(cache, "good_00000000.txt"), "--out", own)
            self.assertEqual(p.returncode, 0, p.stderr)
            with open(own) as fh:
                res = json.load(fh)
            self.assertEqual(res["basis"], "own")
            self.assertEqual(res["dim_H_F2"], [2, 2, 2])

    def test_compare_with_steenrod_records(self):
        # Synthetic Steenrod records in the shape the contract fixes
        # (records/<stem>.F2.steenrod.json): agree, disagree, wrong binding, missing.
        facets, reps, labels = two_rp2()
        text, rec = make_record(facets, "RP^2 + RP^2", reps, labels)
        with tempfile.TemporaryDirectory() as tmp:
            cache, records, out, st = (os.path.join(tmp, n) for n in ("cache", "records", "out", "steenrod"))
            for d in (cache, records, st):
                os.makedirs(d)
            stems = ["a_00000000", "b_00000000", "c_00000000", "d_00000000"]
            for stem in stems:
                with open(os.path.join(cache, stem + ".txt"), "w", newline="") as fh:
                    fh.write(text)
                with open(os.path.join(records, stem + ".F2.json"), "w") as fh:
                    json.dump(rec, fh)
            with open(os.devnull, "w") as quiet:
                summary = O.run_batch(cache, records, out, log=quiet)
            self.assertEqual(summary["n_pass"], 4)
            for stem in stems[:3]:
                with open(os.path.join(out, stem + ".json")) as fh:
                    ours = json.load(fh)
                ops = json.loads(json.dumps(ours["operations"]))
                binding = dict(ours["ring_record"])
                if stem == "b_00000000":
                    ops[1]["coefficients"] = ["0", "1"]
                if stem == "c_00000000":
                    binding["sha256"] = "0" * 64
                ops.append({"op": "beta", "k": None, "a": ops[0]["a"], "image_degree": 2,
                            "coefficients": ["1", "1"]})      # other ops are ignored
                with open(os.path.join(st, stem + ".F2.steenrod.json"), "w") as fh:
                    json.dump({"schema": "cohomology-tables/steenrod-record/1", "coefficients": "F_2",
                               "ring_record": binding, "status": "computed", "operations": ops}, fh)
            cmp = O.compare_with_steenrod_records(out, st)
            self.assertEqual(cmp["counts"], {"agree": 1, "disagree": 2, "missing": 1, "oracle_failed": 0})
            self.assertFalse(cmp["all_agree"])
            status = {r["stem"]: r["status"] for r in cmp["stems"]}
            self.assertEqual(status, {"a_00000000": "agree", "b_00000000": "disagree",
                                      "c_00000000": "disagree", "d_00000000": "missing"})
            p = self.run_cli("--compare", out, "--steenrod", st, "--stems", "a_00000000")
            self.assertEqual(p.returncode, 0, p.stderr)
            p = self.run_cli("--compare", out, "--steenrod", st, "--out", os.path.join(tmp, "cmp.json"))
            self.assertEqual(p.returncode, 1)
            with open(os.path.join(tmp, "cmp.json")) as fh:
                self.assertEqual(json.load(fh)["counts"]["agree"], 1)


if __name__ == "__main__":
    unittest.main(verbosity=2)
