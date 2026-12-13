"""pytest suite (run with -W error): fast independent checks; the exhaustive run is cert/verify_zero_float.py."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "cert"))
import core               # noqa: E402
import part3 as certify  # noqa: E402
import verify_zero_float  # noqa: E402

with open(os.path.join(HERE, "..", "cert", "certificates", "expected_part3.json")) as _fh:
    EXPECTED = json.load(_fh)


def roots(name):
    return core.positive_roots(core.cartan(*certify.TYPES[name]))


def spec_frac(pr, kac, n):
    """Independent spectrum: sorted list of min(k, n-k) over positive roots."""
    out = []
    for b in pr:
        k = sum(x * y for x, y in zip(b, kac)) % n
        out.append(min(k, n - k))
    return sorted(out)


def simple_reflection(A, i, s):
    """Independent implementation of the simple reflection on simple-root coordinates."""
    return [s[j] - A[i][j] * s[i] for j in range(len(s))]


def test_ast_audit_is_zero():
    tot, bad = verify_zero_float.audit_all()
    assert tot == (0, 0, 0) and bad == []


def test_root_counts():
    assert [len(roots(k)) for k in ("G2", "F4", "E6", "E7", "E8")] == [6, 24, 36, 63, 120]


def test_minimal_table():
    assert [EXPECTED["S2"][k]["minimal_order"] for k in ("G2", "F4", "E6", "E7", "E8")] == [4, 3, 4, 3, 24]
    assert [EXPECTED["S2"][k]["orders_with_exotic"][0] for k in ("G2", "F4", "E6", "E7", "E8")] == [4, 3, 4, 3, 24]
    assert EXPECTED["S2"]["E8"]["orders_with_exotic"] == [24, 36, 48, 50, 54, 60]
    assert EXPECTED["S2"]["E8"]["max_order"] == 60
    assert [len(EXPECTED["S3"]["exotic_groups"][k]) for k in ("24", "36", "48", "50", "54", "60")] == [1, 5, 2, 4, 3, 8]


def test_small_census_recomputed():
    for name, hi in (("G2", 9), ("F4", 5), ("E6", 5), ("E7", 4), ("E8", 9)):
        t, r = certify.TYPES[name]
        got = [n for n in range(2, hi + 1) if certify.census_one((t, r, n))[5]]
        assert got == [n for n in EXPECTED["S2"][name]["orders_with_exotic"] if n <= hi]


def test_minimal_pairs_isospectral():
    for name in certify.TYPES:
        e = EXPECTED["S2"][name]
        x, y = e["minimal_pair"]
        assert spec_frac(roots(name), x, e["minimal_order"]) == spec_frac(roots(name), y, e["minimal_order"])


def test_line_many_parameters():
    pr = roots("E8")
    x, y, v, w = certify.X24, certify.Y24, certify.V24, certify.W24
    for q in range(1, 80):
        assert spec_frac(pr, [q * a + b for a, b in zip(x, v)], 24 * q) == \
            spec_frac(pr, [q * a + b for a, b in zip(y, w)], 24 * q)
    N = 97                                # parameter a = k / (24 N), arbitrary k
    for k in range(-30, 31):
        assert spec_frac(pr, [N * a + k * b for a, b in zip(x, v)], 24 * N) == \
            spec_frac(pr, [N * a + k * b for a, b in zip(y, w)], 24 * N)


def test_twist_words_give_power_relation():
    """g((12 q + 1) x_q) = y_q modulo 24 q for q = 1..60, with the stored words of simple reflections."""
    A = core.cartan('E', 8)
    x, y, v, w = [list(u[:-1]) for u in (certify.X24, certify.Y24, certify.V24, certify.W24)]
    for q in range(1, 61):
        word = EXPECTED["S4"]["word_even" if q % 2 == 0 else "word_odd"]
        assert len(word) <= 120 and all(0 <= i < 8 for i in word)
        s = [(12 * q + 1) * (q * a + b) for a, b in zip(x, v)]
        for i in word:
            s = simple_reflection(A, i, s)
        assert all((a - (q * b + c)) % (24 * q) == 0 for a, b, c in zip(s, y, w))


def test_twist_criterion_on_all_pairs():
    """Lemma (twist criterion): for every stored twist t of every pair, x t has the spectrum of x and of y."""
    pr = roots("E8")
    pairs = EXPECTED["S5"]["pairs"]
    assert len(pairs) == 23
    assert sorted(set(p["order"] for p in pairs)) == [24, 36, 48, 50, 54, 60]
    for p in pairs:
        n, x, y = p["order"], p["x"], p["y"]
        sx = spec_frac(pr, x, n)
        assert sx == spec_frac(pr, y, n) and p["twists"]
        for t in p["twists"]:
            assert any(t)
            xt = [a + (n // 2) * b for a, b in zip(x, t)]
            assert spec_frac(pr, xt, n) == sx
            odd = sorted(min(k, n - k) for k in
                         (sum(c * d for c, d in zip(b, x)) % n for b in pr if sum(c * d for c, d in zip(b, t)) % 2))
            shifted = sorted(min(k, n - k) for k in
                             ((sum(c * d for c, d in zip(b, x)) + n // 2) % n
                              for b in pr if sum(c * d for c, d in zip(b, t)) % 2))
            assert odd == shifted


def test_order24_pair_not_galois():
    A, pr, marks, E, Gam = certify.setup('E', 8)
    assert certify.Y24 not in certify.power_orbit(E, Gam, marks, certify.X24, 24)
