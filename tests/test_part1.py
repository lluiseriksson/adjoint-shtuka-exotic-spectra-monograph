"""pytest suite (run with -W error).  Fast independent checks of the mathematical statements; the full
exhaustive run is cert/verify_zero_float.py."""
import json
import os
import sys
from fractions import Fraction as Fr
from itertools import permutations, product

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "cert"))
import core            # noqa: E402
import part1 as certify  # noqa: E402
import verify_zero_float  # noqa: E402

with open(os.path.join(HERE, "..", "cert", "certificates", "expected_part1.json")) as _fh:
    EXPECTED = json.load(_fh)


def g2_spec(z, n):
    """Independent implementation in triple coordinates: z = (z1,z2,z3) mod n, sum 0."""
    z1, z2, z3 = z
    assert (z1 + z2 + z3) % n == 0
    vals = [z1, z2, z3, z1 - z2, z1 - z3, z2 - z3]
    return sorted(min(v % n, (-v) % n) for v in vals)


def g2_conj(z, w, n):
    zs = sorted(v % n for v in z)
    return zs == sorted(v % n for v in w) or zs == sorted((-v) % n for v in w)


def test_ast_audit_is_zero():
    tot, bad = verify_zero_float.audit_all()
    assert tot == (0, 0, 0) and bad == []


def test_root_counts():
    for name, cnt in (("A2", 3), ("B2", 4), ("G2", 6), ("F4", 24), ("E6", 36), ("E7", 63), ("E8", 120)):
        t, r = certify.TYPES[name]
        assert len(core.positive_roots(core.cartan(t, r))) == cnt
        assert EXPECTED["S1"][name]["positive_roots"] == cnt


def test_g2_family_all_moduli_up_to_60():
    for q in range(1, 16):
        n = 4 * q
        for a in range(n):
            x = (q, a, 3 * q - a)
            y = (q, a + 2 * q, q - a)
            assert g2_spec(x, n) == g2_spec(y, n)
            degenerate = (8 * a - n) % (4 * n) == 0          # a = 1/8 or 5/8
            assert g2_conj(x, y, n) == degenerate


def test_g2_sporadic_pairs():
    assert g2_spec((1, 2, 5), 8) == g2_spec((3, 4, 1), 8) and not g2_conj((1, 2, 5), (3, 4, 1), 8)
    assert g2_spec((1, 3, 9), 13) == g2_spec((2, 6, 5), 13) == [1, 2, 3, 4, 5, 6]
    assert not g2_conj((1, 3, 9), (2, 6, 5), 13)
    # the order-13 point is conjugate to its cube, and its square is the twin
    assert g2_conj((1, 3, 9), (3, 9, 27), 13)


def test_g2_classification_bruteforce_small_levels():
    for n in list(range(1, 15)) + [16, 26]:
        q = n // 4
        fam = set()
        if n % 4 == 0:
            for a in range(n):
                fam.add((tuple(sorted(v % n for v in (q, a, 3 * q - a))), tuple(sorted(v % n for v in (q, a + 2 * q, q - a)))))
        spor = []
        if n % 8 == 0:
            k = n // 8
            spor.append(((k, 2 * k, 5 * k), (3 * k, 4 * k, k)))
        if n % 13 == 0:
            k = n // 13
            spor.append(((k, 3 * k, 9 * k), (2 * k, 6 * k, 5 * k)))
        pts = [(a, b, (-a - b) % n) for a in range(n) for b in range(n)]
        by = {}
        for z in pts:
            by.setdefault(tuple(g2_spec(z, n)), []).append(z)
        for grp in by.values():
            for z in grp:
                for w in grp:
                    if g2_conj(z, w, n):
                        continue
                    forms = lambda t: [tuple(sorted(t)), tuple(sorted((-v) % n for v in t))]
                    onfam = any((a, b) in fam for a in forms(z) for b in forms(w))
                    onsp = any((g2_conj(z, s, n) and g2_conj(w, u, n)) or (g2_conj(z, u, n) and g2_conj(w, s, n)) for s, u in spor)
                    assert onfam or onsp, (n, z, w)


def test_b2_family_and_bruteforce():
    def spec(t, n):
        a, b = t
        return sorted(min(v % n, (-v) % n) for v in (a, b, a + b, a - b))

    def conj(t, u, n):
        f = lambda v: min(v % n, (-v) % n)
        return sorted(map(f, t)) == sorted(map(f, u))

    for n in range(1, 19):
        by = {}
        for a in range(n):
            for b in range(n):
                by.setdefault(tuple(spec((a, b), n)), []).append((a, b))
        for grp in by.values():
            for z in grp:
                for w in grp:
                    if conj(z, w, n):
                        continue
                    assert n % 3 == 0
                    q = n // 3
                    assert any(conj(z, (q, t), n) and conj(w, (q, t + q), n) for t in range(n)), (n, z, w)
    for q in range(1, 12):
        for t in range(3 * q):
            assert spec((q, t), 3 * q) == spec((q, t + q), 3 * q)


def test_exotic_pairs_and_expected_json():
    for name, (n, sx, sy) in certify.EXOTIC_PAIRS.items():
        t, r = certify.TYPES[name]
        pr = core.positive_roots(core.cartan(t, r))
        assert core.spectrum_mod(pr, sx[:-1], n) == core.spectrum_mod(pr, sy[:-1], n)
        e = EXPECTED["S6"][name]
        assert e["zero_subsystem_x"][0] == e["zero_subsystem_y"][0]
        assert e["zero_subsystem_x"][1:3] != e["zero_subsystem_y"][1:3]
    assert [EXPECTED["S5"][k]["min_exotic_order"] for k in ("G2", "F4", "E6", "E7", "E8")] == [4, 3, 4, 3, 24]
    assert EXPECTED["S5"]["E8"]["orders_with_exotic"] == [24]
    assert EXPECTED["S5"]["E8"]["orders_with_galois_only"][:4] == [5, 10, 15, 20]


def test_e8_cyclotomic_factorisation():
    n = 24
    spec = EXPECTED["S6"]["E8"]["spectrum"]
    mult = {}
    for j, m in enumerate(spec):
        d = n // core.gcd(j, n) if j else 1
        mult.setdefault(d, set()).add(m)
    assert all(len(v) == 1 for v in mult.values())          # the spectrum is Galois stable
    exps = {d: v.pop() for d, v in mult.items()}
    exps[1] += 8
    assert exps == {1: 22, 2: 16, 3: 15, 4: 8, 6: 12, 8: 8, 12: 3, 24: 12}
    phi = {1: 1, 2: 1, 3: 2, 4: 2, 6: 2, 8: 4, 12: 4, 24: 8}
    assert sum(exps[d] * phi[d] for d in exps) == 248


def test_duality_f4_order_3():
    A = core.cartan('F', 4)
    pr = core.positive_roots(A)
    F, good, short, long_ = certify.find_phi(A, pr, 2)
    assert good
    assert EXPECTED["S4"]["F4"]["dual_pairs_by_order"] == {"3": 1}
    assert EXPECTED["S4"]["G2"]["dual_pairs_by_order"] == {"4": 1, "8": 1, "13": 1}


def test_diagonalisation_random_like_matrices():
    mats = [[[2, -1, 0, 4], [0, 4, 6, 2], [6, 2, 2, 0]], [[1, 2], [3, 4], [5, 6]], [[0, 0], [0, 0]],
            [[4, 6, 10], [6, 9, 15]], [[3]], [[2, 0, 0, 0], [0, 6, 0, 0], [0, 0, 0, 5]]]
    for M in mats:
        U, D, V = core.diagonalise(M)
        core.check_diagonalisation(M, U, D, V)
    pts, dirs = core.solution_cosets([[2, 0], [0, 3]])
    assert len(pts) == 6 and dirs == []
    pts, dirs = core.solution_cosets([[2, 2]])
    assert len(pts) == 2 and len(dirs) == 1
