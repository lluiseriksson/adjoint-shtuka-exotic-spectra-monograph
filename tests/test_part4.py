"""pytest suite, Part IV (run with -W error): independent checks of the character identities behind Theorem E.

The certificate cert/part4.py verifies the identities in the group ring Z[P].  Here they are re-checked
numerically at points of the torus over a prime field, with an independent implementation: the Weyl group is
generated as a set of integer matrices, and characters are evaluated by Weyl's formula as quotients."""
import json
import os
import sys
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "cert"))
import core               # noqa: E402
import part4              # noqa: E402

with open(os.path.join(HERE, "..", "cert", "certificates", "expected_part4.json")) as _fh:
    EXPECTED = json.load(_fh)
P = 1000003
POINTS = [(2, 3, 5, 7), (11, 13, 17, 19), (123456, 654321, 4242, 999), (5, 6, 7, 11)]  # regular points (A_rho != 0)


def weyl_matrices(A):
    """W as matrices on fundamental-weight coordinates, with determinants."""
    r = len(A)
    gens = []
    for i in range(r):
        g = [[int(a == b) for b in range(r)] for a in range(r)]
        for j in range(r):
            g[j][i] -= A[j][i]                  # (s_i lam)_j = lam_j - lam_i <alpha_i, alpha_j^vee>
        gens.append(tuple(map(tuple, g)))
    ident = tuple(tuple(int(a == b) for b in range(r)) for a in range(r))
    seen = {ident: 1}
    frontier = [ident]
    while frontier:
        new = []
        for g in frontier:
            for h in gens:
                m = tuple(tuple(sum(h[a][c] * g[c][b] for c in range(r)) for b in range(r)) for a in range(r))
                if m not in seen:
                    seen[m] = -seen[g]
                    new.append(m)
        frontier = new
    return seen


def ev(lam, t):
    out = 1
    for c, x in zip(lam, t):
        out = out * pow(x, c % (P - 1), P) % P
    return out


def alt(W, mu, t):
    return sum(sg * ev(tuple(sum(g[a][b] * mu[b] for b in range(len(mu))) for a in range(len(mu))), t)
               for g, sg in W.items()) % P


def chi(W, lam, t):
    r = len(lam)
    den = alt(W, (1,) * r, t)
    assert den != 0
    return alt(W, tuple(c + 1 for c in lam), t) * pow(den, P - 2, P) % P


def weights(t, r):
    A = core.cartan(t, r)
    pr = core.positive_roots(A)
    G = core.gram(A)
    tw = lambda b: tuple(sum(b[i] * A[j][i] for i in range(r)) for j in range(r))
    short = [tw(b) for b in pr if core.ip(G, b, b) == 2]
    allw = [tw(b) for b in pr]
    neg = lambda ws: [tuple(-c for c in w) for w in ws]
    return A, short + neg(short), allw + neg(allw)


def esym(vals, k):
    s = 0
    for c in combinations(vals, k):
        p = 1
        for v in c:
            p = p * v % P
        s += p
    return s % P


def test_f4_weyl_group_and_dimensions():
    A, short, allw = weights('F', 4)
    W = weyl_matrices(A)
    assert len(W) == 1152 == EXPECTED['F4']['weyl_group_order']
    assert sum(W.values()) == 0
    assert EXPECTED['F4']['fundamental_dimensions'] == [26, 273, 1274, 52]


def test_f4_character_identities_mod_p():
    A, short, allw = weights('F', 4)
    W = weyl_matrices(A)
    o1, o2, o3, o4 = (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
    for t in POINTS:
        v26 = [1, 1] + [ev(w, t) for w in short]
        v52 = [1] * 4 + [ev(w, t) for w in allw]
        c26, c52 = sum(v26) % P, sum(v52) % P
        assert c26 == chi(W, o1, t) and c52 == chi(W, o4, t)
        c273, c1274, c1053 = chi(W, o2, t), chi(W, o3, t), chi(W, (1, 0, 0, 1), t)
        e2, e3 = esym(v26, 2), esym(v26, 3)
        assert e2 == (c52 + c273) % P                       # Lambda^2(26) = 52 + 273
        assert c26 * c52 % P == (c26 + c273 + c1053) % P    # 26 (x) 52 = 26 + 273 + 1053
        assert e3 == (c273 + c1053 + c1274) % P             # Lambda^3(26) = 273 + 1053 + 1274
        # the formulas of Theorem E
        assert c273 == (e2 - c52) % P
        assert c1274 == (e3 - c26 * c52 + c26) % P
        assert esym(v52, 2) == (c52 + c1274) % P            # Lambda^2(52) = 52 + 1274


def test_g2_identity_mod_p():
    A, short, allw = weights('G', 2)
    W = weyl_matrices(A)
    assert len(W) == 12
    for t in [(2, 3), (10, 77), (12345, 678)]:
        v7 = [1] + [ev(w, t) for w in short]
        assert sum(v7) % P == chi(W, (0, 1), t)
        assert esym(v7, 2) == (chi(W, (0, 1), t) + chi(W, (1, 0), t)) % P


def test_g2_seven_dimensional_rigidity_on_torsion():
    """Proposition (the 7 of G2 is rigid), brute force on n-torsion in the triple coordinates."""
    for n in range(1, 25):
        seen = {}
        for z1 in range(n):
            for z2 in range(n):
                z = (z1, z2, (-z1 - z2) % n)
                key = tuple(sorted(min(c, (n - c) % n) for c in z))
                cls = min(tuple(sorted(z)), tuple(sorted((-c) % n for c in z)))
                assert seen.setdefault(key, cls) == cls


def test_f4_joint_injectivity_and_order_three():
    E = EXPECTED['F4_classes']
    assert E['coincidences_joint'] == 0 and E['coincidences_26'] > 0 and E['coincidences_52'] > 0
    assert E['traces_order3'] == [-2, 7]
    # independent recount of the classes of order <= 12 of F4 (trivial diagram automorphism group)
    marks = (2, 4, 3, 2)
    total = 0
    for n in range(2, E['max_order'] + 1):
        for v in core.kac_vectors(marks, n):
            g = n
            for c in v:
                g = core.gcd(g, c)
            total += (g == 1)
    assert total == E['classes'] == 284


def test_cyclotomic_reduction():
    # 1 + zeta + ... + zeta^{n-1} = 0, and zeta_4^2 = -1
    for n in range(2, 30):
        assert not any(part4.cyclo_reduce([1] * n, n))
    assert part4.cyclo_reduce([0, 0, 1, 0], 4) == (-1, 0)
