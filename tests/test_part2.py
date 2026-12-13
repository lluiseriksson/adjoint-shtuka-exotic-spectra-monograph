"""pytest suite (run with -W error): fast independent checks; the exhaustive run is cert/verify_zero_float.py."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "cert"))
import core               # noqa: E402
import part2 as certify  # noqa: E402
import verify_zero_float  # noqa: E402

with open(os.path.join(HERE, "..", "cert", "certificates", "expected_part2.json")) as _fh:
    EXPECTED = json.load(_fh)


def roots(t, r):
    return core.positive_roots(core.cartan(t, r))


def spec_frac(pr, kac, n):
    """Independent spectrum: sorted list of min(k, n-k) over positive roots."""
    out = []
    for b in pr:
        k = sum(x * y for x, y in zip(b, kac)) % n
        out.append(min(k, n - k))
    return sorted(out)


def test_ast_audit_is_zero():
    tot, bad = verify_zero_float.audit_all()
    assert tot == (0, 0, 0) and bad == []


def test_root_counts():
    assert [len(roots(*x)) for x in (('F', 4), ('E', 6), ('E', 7), ('D', 9))] == [24, 36, 63, 72]


def test_families_many_q():
    for name, (d, p, v, p2, v2) in certify.FAMILIES.items():
        pr = roots(*certify.TYPES[name])
        for q in range(2, 60):
            x = [q * a + b for a, b in zip(p, v)]
            y = [q * a + b for a, b in zip(p2, v2)]
            assert min(x) >= 0 and min(y) >= 0
            assert spec_frac(pr, x, d * q) == spec_frac(pr, y, d * q)
            assert sorted(i for i, c in enumerate(x) if c == 0) == EXPECTED["S4"][name]["generic_zero_x"]
            assert sorted(i for i, c in enumerate(y) if c == 0) == EXPECTED["S4"][name]["generic_zero_y"]


def test_family_off_lattice_parameters():
    # parameter a = k / (d N) for arbitrary k: x = p/d + a v
    for name, (d, p, v, p2, v2) in certify.FAMILIES.items():
        pr = roots(*certify.TYPES[name])
        N = 97
        for k in range(1, 40):
            x = [N * a + k * b for a, b in zip(p, v)]
            y = [N * a + k * b for a, b in zip(p2, v2)]
            assert spec_frac(pr, x, d * N) == spec_frac(pr, y, d * N)


def test_involution_dimension_formula():
    # D_n: dim of centraliser of the k-involution and of the GL_n-involution; equality iff (2k-n)^2 = n
    for n in range(4, 200):
        sols = [k for k in range(1, n) if k * (2 * k - 1) + (n - k) * (2 * (n - k) - 1) == n * n]
        assert bool(sols) == any(m * m == n for m in range(1, 15))
        for k in sols:
            assert (2 * k - n) ** 2 == n


def test_d9_pair():
    pr = roots('D', 9)
    e = EXPECTED["S5"]["D9_2"]
    assert spec_frac(pr, e["x"], 2) == spec_frac(pr, e["y"], 2)
    assert e["spectrum"] == [72, 72]


def test_small_census_matches_expected():
    for name, hi in (("F4", 9), ("E6", 8), ("E7", 6)):
        t, r = certify.TYPES[name]
        got = [n for n in range(2, hi + 1) if certify.census_one((t, r, n))[5]]
        assert got == [n for n in EXPECTED["S2"][name]["orders_with_exotic"] if n <= hi]


def test_minimal_orders():
    assert [EXPECTED["S2"][k]["orders_with_exotic"][0] for k in ("F4", "E6", "E7")] == [3, 4, 3]
