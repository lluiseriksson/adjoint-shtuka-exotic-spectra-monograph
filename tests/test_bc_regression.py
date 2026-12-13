"""Regression tests for the B_r / C_r Cartan matrices of cert/core.py.

A blind review of the source package fable-shtuka-2 found that its core.py built C_r under the name 'B' and
B_r under the name 'C' (the entry -2 was on the wrong side of the diagonal), which exchanged the involution
class counts of B_3..B_12 and C_3..C_12 in its certificate.  These tests pin the convention
A[i][j] = <alpha_j, alpha_i^vee> of core.py against models that do not use the Cartan matrix:
the explicit roots in Z^r, and the classical lists of involutions (r classes in SO(2r+1), floor(r/2)+1 in
PSp(2r)), counted here both through Kac coordinates and through Weyl orbits on the 2-torsion of the torus.
"""
import json
import os
import sys
from fractions import Fraction as Fr
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "cert"))
import core               # noqa: E402
import part2 as certify  # noqa: E402

with open(os.path.join(HERE, "..", "cert", "certificates", "expected_part2.json")) as _fh:
    EXPECTED = json.load(_fh)

RANKS = range(3, 13)


def explicit_positive_roots(t, r):
    """Positive roots of B_r / C_r in Z^r (e_i +- e_j, and e_i for B, 2 e_i for C), written in the Bourbaki
    simple roots e_1-e_2, ..., e_{r-1}-e_r, and e_r (B) or 2 e_r (C).  Returns {coordinates: squared length}."""
    vecs = []
    for i in range(r):
        for j in range(i + 1, r):
            for sgn in (1, -1):
                v = [0] * r
                v[i], v[j] = 1, sgn
                vecs.append(v)
        v = [0] * r
        v[i] = 1 if t == 'B' else 2
        vecs.append(v)
    out = {}
    for v in vecs:
        # v = sum_k c_k alpha_k:  c_k = v_1 + ... + v_k for k < r, and the last coefficient closes the sum
        partial = [sum(v[:k + 1]) for k in range(r)]
        last = partial[r - 1] if t == 'B' else Fr(partial[r - 1], 2)
        assert Fr(last).denominator == 1
        out[tuple(partial[:r - 1]) + (int(last),)] = sum(a * a for a in v)
    return out


def weyl_orbits_of_involutions(A):
    """Number of Weyl orbits on the nonzero 2-torsion points of the adjoint torus (simple-root coordinates
    in {0, 1/2}; the reflection r_i acts by s_j -> s_j - A[i][j] s_i).  No Kac coordinates are used."""
    r = len(A)
    seen = set()
    orbits = 0
    for start in product((0, 1), repeat=r):
        if not any(start) or start in seen:
            continue
        orbits += 1
        seen.add(start)
        frontier = [start]
        while frontier:
            new = []
            for s in frontier:
                for i in range(r):
                    if s[i]:
                        u = tuple((s[j] - A[i][j] * s[i]) % 2 for j in range(r))
                        if u not in seen:
                            seen.add(u)
                            new.append(u)
            frontier = new
    return orbits


def test_bc_cartan_entries_follow_the_convention():
    for r in RANKS:
        B, C = core.cartan('B', r), core.cartan('C', r)
        # B_r: alpha_r short, so <alpha_{r-1}, alpha_r^vee> = A[r-1][r-2] = -2 and <alpha_r, alpha_{r-1}^vee> = -1
        assert (B[r - 1][r - 2], B[r - 2][r - 1]) == (-2, -1)
        # C_r: alpha_r long, so <alpha_r, alpha_{r-1}^vee> = A[r-2][r-1] = -2 and <alpha_{r-1}, alpha_r^vee> = -1
        assert (C[r - 1][r - 2], C[r - 2][r - 1]) == (-1, -2)
        assert B != C
        assert B == [list(row) for row in zip(*C)]          # dual root systems: transposed Cartan matrices


def test_bc_root_lengths_and_marks():
    for r in RANKS:
        for t, norms, marks, n_short in (('B', [4] * (r - 1) + [2], (1,) + (2,) * (r - 1), r),
                                         ('C', [2] * (r - 1) + [4], (2,) * (r - 1) + (1,), r * r - r)):
            A = core.cartan(t, r)
            G = core.gram(A)
            pr = core.positive_roots(A)
            assert [G[i][i] for i in range(r)] == norms
            assert core.marks_of(pr) == marks
            assert len(pr) == r * r
            lengths = [core.ip(G, b, b) for b in pr]
            assert sorted(set(lengths)) == [2, 4]
            assert lengths.count(2) == n_short and lengths.count(4) == r * r - n_short
            assert core.ip(G, pr[-1], pr[-1]) == 4            # the highest root is long


def test_bc_roots_agree_with_the_explicit_model():
    for r in RANKS:
        for t in 'BC':
            A = core.cartan(t, r)
            G = core.gram(A)
            model = explicit_positive_roots(t, r)
            pr = core.positive_roots(A)
            assert set(pr) == set(model)
            scale = 2 if t == 'B' else 1                      # gram() gives the short roots norm 2
            assert all(core.ip(G, b, b) == scale * model[b] for b in pr)


def test_b2_keeps_the_part_one_numbering():
    # alpha_1 short, alpha_2 long; B_2 = C_2 and core.py uses the same matrix for both names
    A = core.cartan('B', 2)
    assert A == [[2, -2], [-1, 2]] and core.cartan('C', 2) == A
    G = core.gram(A)
    assert [G[0][0], G[1][1]] == [2, 4]
    assert weyl_orbits_of_involutions(A) == 2 == EXPECTED["S3"]["involution_classes"]["B2"]


def test_bc_involution_counts_kac():
    # classical lists: SO(2r+1) has r classes of involutions, PSp(2r) has floor(r/2) + 1
    rmax = certify.RANK_MAX
    assert rmax['B'] == rmax['C'] == 12
    for r in RANKS:
        for t, want in (('B', r), ('C', r // 2 + 1)):
            _, _, _, classes, gal, exotic = certify.census_one((t, r, 2))
            assert classes == want
            assert (gal, exotic) == (0, [])
            assert EXPECTED["S3"]["involution_classes"][t + str(r)] == want
        if r != r // 2 + 1:                                   # the two counts differ for every r >= 3
            assert (EXPECTED["S3"]["involution_classes"]["B%d" % r]
                    > EXPECTED["S3"]["involution_classes"]["C%d" % r])
    assert (EXPECTED["S3"]["involution_classes"]["B12"], EXPECTED["S3"]["involution_classes"]["C12"]) == (12, 7)


def test_bc_involution_counts_weyl_orbits():
    # independent of Kac coordinates; Aut(G) is inner for B_r and C_r, so Weyl orbits are the Aut-classes
    for r in RANKS:
        assert weyl_orbits_of_involutions(core.cartan('B', r)) == r
        assert weyl_orbits_of_involutions(core.cartan('C', r)) == r // 2 + 1
