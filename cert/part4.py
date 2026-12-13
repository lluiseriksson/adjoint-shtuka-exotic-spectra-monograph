"""Exact certificate run, Part IV: character identities in the representation rings of F4 and G2.

These identities turn the former "Conjecture 1.1" into a theorem (Theorem E of the paper): an element of the
compact group F4 is determined up to conjugacy by its characteristic polynomial on the 26-dimensional
representation together with the single number tr Ad(g).

Method.  A character is an element of the group ring Z[P] of the weight lattice, stored as a dictionary
{weight: multiplicity}; weights are written in fundamental-weight coordinates (Dynkin labels).  With
A_mu = sum_{w in W} det(w) e^{w mu} the Weyl character formula reads  chi_lambda * A_rho = A_{lambda + rho}.
An identity  X = sum_i chi_{lambda_i}  between a W-invariant X in Z[P] and irreducible characters is therefore
equivalent to the identity  X * A_rho = sum_i A_{lambda_i + rho}  in Z[P], and this is what is checked, term by
term, in exact integer arithmetic (1152 terms in A_rho for F4).

Sections
  S1  Weyl groups (orders 1152 and 12), alternating sums, the Weyl denominator identity
  S2  F4: weights of the 26 and of the adjoint 52; dimensions of the fundamental representations
  S3  F4: Lambda^2(26) = 52 + 273,  26 (x) 52 = 26 + 273 + 1053,  Lambda^3(26) = 273 + 1053 + 1274
  S4  F4: consequences on torsion classes (the pairs of order 3; injectivity of (P_26, tr Ad) up to order 12)
  S5  G2: Lambda^2(7) = 7 + 14
  S6  Lambda^2(52) = 52 + 1274 in F4 (remark of the paper)
  S7  rank two: the exotic orders of G2 and SO(5) (corollary of Theorems A and B), by brute force on torsion points
All arithmetic is exact integer arithmetic.  Results are compared with certificates/expected_part4.json.
"""
import json
import os
import sys

import core

HERE = os.path.dirname(os.path.abspath(__file__))
RESULT = {}
CHECKS = []


def ok(name, cond):
    CHECKS.append((name, bool(cond)))
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


# ----------------------------------------------------------------------------- group ring Z[P]
def simple_root_weights(A):
    """alpha_i in fundamental-weight coordinates: (alpha_i)_j = <alpha_i, alpha_j^vee> = A[j][i]."""
    r = len(A)
    return [tuple(A[j][i] for j in range(r)) for i in range(r)]


def reflect(sr, i, lam):
    """s_i(lam) = lam - <lam, alpha_i^vee> alpha_i."""
    c = lam[i]
    return tuple(a - c * b for a, b in zip(lam, sr[i]))


def alternating(sr, mu):
    """A_mu = sum_w det(w) e^{w mu} for a regular weight mu, by closing {mu} under the simple reflections.
    The sign attached to a point is checked to be independent of the path (it is det(w))."""
    r = len(sr)
    out = {tuple(mu): 1}
    frontier = [tuple(mu)]
    while frontier:
        new = []
        for lam in frontier:
            for i in range(r):
                assert lam[i] != 0, "weight is not regular"
                nu = reflect(sr, i, lam)
                if nu in out:
                    assert out[nu] == -out[lam]
                else:
                    out[nu] = -out[lam]
                    new.append(nu)
        frontier = new
    return out


def mul(X, Y):
    out = {}
    for a, m in X.items():
        for b, k in Y.items():
            c = tuple(u + w for u, w in zip(a, b))
            out[c] = out.get(c, 0) + m * k
    return {c: m for c, m in out.items() if m != 0}


def add(*Xs):
    out = {}
    for X in Xs:
        for a, m in X.items():
            out[a] = out.get(a, 0) + m
    return {c: m for c, m in out.items() if m != 0}


def from_list(ws):
    out = {}
    for w in ws:
        out[w] = out.get(w, 0) + 1
    return out


def elementary(ws, k):
    """Character of the k-th exterior power of a representation with weight list ws (k = 2, 3)."""
    n = len(ws)
    out = {}
    if k == 2:
        for i in range(n):
            for j in range(i + 1, n):
                c = tuple(u + w for u, w in zip(ws[i], ws[j]))
                out[c] = out.get(c, 0) + 1
    elif k == 3:
        for i in range(n):
            for j in range(i + 1, n):
                c2 = tuple(u + w for u, w in zip(ws[i], ws[j]))
                for l in range(j + 1, n):
                    c = tuple(u + w for u, w in zip(c2, ws[l]))
                    out[c] = out.get(c, 0) + 1
    else:
        raise ValueError(k)
    return out


def total(X):
    return sum(X.values())


def weyl_dimension(A, pr, lam):
    """Weyl's dimension formula prod_{beta > 0} <lam + rho, beta^vee> / <rho, beta^vee>, in integers.
    With G the Gram matrix, <mu, beta^vee> is proportional to sum_i mu_i b_i (alpha_i, alpha_i) / (beta, beta);
    the factor (beta, beta) cancels between numerator and denominator."""
    G = core.gram(A)
    r = len(A)
    num, den = 1, 1
    for b in pr:
        num *= sum((lam[i] + 1) * b[i] * G[i][i] for i in range(r))
        den *= sum(b[i] * G[i][i] for i in range(r))
    assert num % den == 0
    return num // den


def decompose(sr, X, Arho):
    """For W-invariant X: the multiset {lam: m} with X = sum m chi_lam, read off from the strictly dominant
    terms of X * A_rho; the full identity X * A_rho = sum m A_{lam + rho} is then verified term by term."""
    prod = mul(X, Arho)
    dom = {mu: m for mu, m in prod.items() if all(c > 0 for c in mu)}
    rhs = add(*[{w: m * s for w, s in alternating(sr, mu).items()} for mu, m in dom.items()])
    exact = (prod == rhs) and all(m > 0 for m in dom.values())
    return {tuple(c - 1 for c in mu): m for mu, m in dom.items()}, exact, len(prod)


def setup(t, r):
    A = core.cartan(t, r)
    pr = core.positive_roots(A)
    G = core.gram(A)
    sr = simple_root_weights(A)
    to_w = lambda b: tuple(sum(b[i] * A[j][i] for i in range(r)) for j in range(r))
    short = [to_w(b) for b in pr if core.ip(G, b, b) == 2]
    long_ = [to_w(b) for b in pr if core.ip(G, b, b) != 2]
    neg = lambda ws: [tuple(-c for c in w) for w in ws]
    zero = tuple(0 for _ in range(r))
    return A, pr, G, sr, short + neg(short), long_ + neg(long_), zero


def fmt(dec, dims):
    return " + ".join("%s%d[%s]" % ("" if m == 1 else "%d x " % m, dims[lam], ",".join(map(str, lam)))
                      for lam, m in sorted(dec.items(), key=lambda kv: (dims[kv[0]], kv[0])))


# ----------------------------------------------------------------------------- sections
def section_f4():
    A, pr, G, sr, short, long_, zero = setup('F', 4)
    rho = (1, 1, 1, 1)
    Arho = alternating(sr, rho)
    ok("S1 F4: the alternating sum A_rho has %d terms (= |W(F4)|), signs are path-independent, %d even and %d odd"
       % (len(Arho), sum(1 for s in Arho.values() if s == 1), sum(1 for s in Arho.values() if s == -1)),
       len(Arho) == 1152 and total(Arho) == 0)
    # Weyl denominator identity: A_rho = e^rho prod_{beta > 0} (1 - e^{-beta})
    D = {rho: 1}
    for b in pr:
        w = tuple(-sum(b[i] * A[j][i] for i in range(4)) for j in range(4))
        D = add(D, {tuple(u + v for u, v in zip(a, w)): -m for a, m in D.items()})
    ok("S1 F4: Weyl denominator identity A_rho = e^rho prod (1 - e^-beta) over the 24 positive roots", D == Arho)

    w26 = [zero] * 2 + short
    w52 = [zero] * 4 + short + long_
    ch26, ch52 = from_list(w26), from_list(w52)
    fund = [tuple(int(i == j) for j in range(4)) for i in range(4)]
    dims_f = [weyl_dimension(A, pr, f) for f in fund]
    ok("S2 F4: fundamental representations omega_1..omega_4 (alpha_1, alpha_2 short) have dimensions %s" % dims_f,
       dims_f == [26, 273, 1274, 52])
    dims = {}

    def dec(X):
        d, exact, nterms = decompose(sr, X, Arho)
        for lam in d:
            dims[lam] = weyl_dimension(A, pr, lam)
        return d, exact, nterms

    d26, e26, _ = dec(ch26)
    d52, e52, _ = dec(ch52)
    ok("S2 F4: {0, 0} + short roots is the character of omega_1 (dimension 26): ch * A_rho = A_{omega_1 + rho}",
       e26 and d26 == {fund[0]: 1} and len(w26) == 26)
    ok("S2 F4: {0, 0, 0, 0} + all roots is the character of omega_4 (dimension 52, the adjoint representation)",
       e52 and d52 == {fund[3]: 1} and len(w52) == 52)

    e2, e3 = elementary(w26, 2), elementary(w26, 3)
    d2, x2, n2 = dec(e2)
    ok("S3 F4: Lambda^2(26) = %s  (dimension %d; identity of %d terms after multiplication by A_rho)"
       % (fmt(d2, dims), total(e2), n2), x2 and total(e2) == 325 and d2 == {fund[3]: 1, fund[1]: 1})
    dt, xt, nt = dec(mul(ch26, ch52))
    w1053 = (1, 0, 0, 1)
    ok("S3 F4: 26 (x) 52 = %s  (dimension %d; %d terms)" % (fmt(dt, dims), 26 * 52, nt),
       xt and dt == {fund[0]: 1, fund[1]: 1, w1053: 1} and dims[w1053] == 1053)
    d3, x3, n3 = dec(e3)
    ok("S3 F4: Lambda^3(26) = %s  (dimension %d; %d terms)" % (fmt(d3, dims), total(e3), n3),
       x3 and total(e3) == 2600 and d3 == {fund[1]: 1, w1053: 1, fund[2]: 1})
    # the resulting polynomial formulas, as identities in Z[P] (no Weyl character formula needed once the
    # characters chi_273, chi_1053, chi_1274 are DEFINED by these formulas; here they are cross-checked)
    chi273 = add(e2, {w: -m for w, m in ch52.items()})
    chi1053 = add(mul(ch26, ch52), {w: -m for w, m in ch26.items()}, {w: -m for w, m in chi273.items()})
    chi1274 = add(e3, {w: -m for w, m in chi273.items()}, {w: -m for w, m in chi1053.items()})
    good = True
    for chi, lam, dim in ((chi273, fund[1], 273), (chi1053, w1053, 1053), (chi1274, fund[2], 1274)):
        good = good and all(m > 0 for m in chi.values()) and total(chi) == dim and \
            mul(chi, Arho) == alternating(sr, tuple(c + 1 for c in lam))
    ok("S3 F4: chi_273 = e_2(26) - chi_52,  chi_1053 = chi_26 chi_52 - chi_26 - chi_273,  "
       "chi_1274 = e_3(26) - chi_273 - chi_1053  have nonnegative multiplicities, dimensions 273, 1053, 1274 and "
       "satisfy the Weyl character formula for omega_2, omega_1 + omega_4, omega_3", good)
    d52_2, x52, n52 = dec(elementary(w52, 2))
    ok("S6 F4: Lambda^2(52) = %s  (dimension %d; %d terms)" % (fmt(d52_2, dims), 1326, n52),
       x52 and d52_2 == {fund[3]: 1, fund[2]: 1})
    RESULT['F4'] = {'weyl_group_order': len(Arho), 'fundamental_dimensions': dims_f,
                    'wedge2_26': sorted([list(k), v] for k, v in d2.items()),
                    'tensor_26_52': sorted([list(k), v] for k, v in dt.items()),
                    'wedge3_26': sorted([list(k), v] for k, v in d3.items()),
                    'wedge2_52': sorted([list(k), v] for k, v in d52_2.items()),
                    'product_terms': [n2, nt, n3, n52],
                    'distinct_weights': {'26': len(ch26), '52': len(ch52), 'wedge2_26': len(e2), 'wedge3_26': len(e3)}}
    return A, pr, G


def cyclo_reduce(m, n):
    """The algebraic integer sum_j m[j] zeta_n^j, as its vector of remainders modulo Phi_n (exact).  Phi_n is
    obtained from X^n - 1 by exact division by Phi_d, d | n, d < n."""
    def polydiv(num, den):
        num = list(num)
        q = [0] * (len(num) - len(den) + 1)
        for k in range(len(q) - 1, -1, -1):
            c = num[k + len(den) - 1]
            assert c % den[-1] == 0
            c //= den[-1]
            q[k] = c
            for i, dco in enumerate(den):
                num[k + i] -= c * dco
        return q, num[:len(den) - 1]

    phi = {}
    for d in range(1, n + 1):
        if n % d:
            continue
        p = [-1] + [0] * (d - 1) + [1]
        for e in range(1, d):
            if d % e == 0:
                p, rem = polydiv(p, phi[e])
                assert not any(rem)
        phi[d] = p
    return tuple(polydiv(list(m), phi[n])[1])


def section_f4_classes(A, pr, G):
    marks = core.marks_of(pr)
    short = [b for b in pr if core.ip(G, b, b) == 2]
    N = 12
    seen = {}
    classes = 0
    c26 = c52 = cjoint = 0
    d26, d52 = {}, {}
    for n in range(2, N + 1):
        for v in core.kac_vectors(marks, n):
            g = n
            for c in v:
                g = core.gcd(g, c)
            if g != 1:
                continue
            classes += 1
            S = core.spectrum_mod(short, v[:-1], n)
            T = core.spectrum_mod(pr, v[:-1], n)
            tr = list(T)
            tr[0] += 4                                    # tr Ad = 4 + sum over all roots
            key = (n, S, cyclo_reduce(tr, n))
            cjoint += key in seen
            seen[key] = v
            c26 += (n, S) in d26
            c52 += (n, T) in d52
            d26[(n, S)] = v
            d52[(n, T)] = v
    ok("S4 F4: among the %d classes of order 2..%d the pair (P_26, tr Ad) is injective (tr Ad compared exactly in "
       "Z[zeta_n]); P_26 alone has %d coincidences and P_52 alone has %d" % (classes, N, c26, c52),
       cjoint == 0 and c26 > 0 and c52 > 0)
    # the two pairs of order 3
    a, b = (0, 0, 1, 0, 0), (1, 0, 0, 0, 1)
    x, y = (0, 0, 0, 1, 1), (1, 0, 0, 0, 1)
    sm = lambda ps, v: core.spectrum_mod(ps, v[:-1], 3)
    tra = cyclo_reduce([sm(pr, a)[0] + 4] + list(sm(pr, a)[1:]), 3)
    trb = cyclo_reduce([sm(pr, b)[0] + 4] + list(sm(pr, b)[1:]), 3)
    ok("S4 F4: the classes %s, %s of order 3 have the same P_26 and different traces tr Ad = %d, %d"
       % (a, b, tra[0], trb[0]), sm(short, a) == sm(short, b) and tra != trb and tra[1] == 0 and trb[1] == 0)
    ok("S4 F4: the classes %s, %s of order 3 have the same P_52 and different P_26 (short-root spectra %s, %s)"
       % (x, y, list(sm(short, x)), list(sm(short, y))), sm(pr, x) == sm(pr, y) and sm(short, x) != sm(short, y))
    RESULT['F4_classes'] = {'max_order': N, 'classes': classes, 'coincidences_26': c26, 'coincidences_52': c52,
                            'coincidences_joint': cjoint, 'traces_order3': [tra[0], trb[0]]}


def section_g2():
    A, pr, G, sr, short, long_, zero = setup('G', 2)
    Arho = alternating(sr, (1, 1))
    ok("S1 G2: the alternating sum A_rho has %d terms (= |W(G2)|)" % len(Arho), len(Arho) == 12)
    w7 = [zero] + short
    w14 = [zero] * 2 + short + long_
    f7, f14 = (0, 1), (1, 0)                              # alpha_1 long, alpha_2 short
    dims = {f7: weyl_dimension(A, pr, f7), f14: weyl_dimension(A, pr, f14)}
    d7, e7, _ = decompose(sr, from_list(w7), Arho)
    d14, e14, _ = decompose(sr, from_list(w14), Arho)
    ok("S5 G2: {0} + short roots is the character of the 7-dimensional fundamental representation, and "
       "{0, 0} + all roots that of the 14-dimensional one", e7 and e14 and d7 == {f7: 1} and d14 == {f14: 1}
       and dims == {f7: 7, f14: 14})
    d2, x2, n2 = decompose(sr, elementary(w7, 2), Arho)
    ok("S5 G2: Lambda^2(7) = %s  (dimension 21; %d terms)" % (fmt(d2, dims), n2), x2 and d2 == {f7: 1, f14: 1})
    RESULT['G2'] = {'weyl_group_order': len(Arho), 'fundamental_dimensions': [dims[f14], dims[f7]],
                    'wedge2_7': sorted([list(k), v] for k, v in d2.items())}


# ----------------------------------------------------------------------------- S7: exotic orders in rank two
def rank_two_exotic_orders(kind, N):
    """Brute force on the n-torsion of the maximal torus, n <= N, in the coordinates of Theorems A and B
    (independent of the root-system code).  kind 'G2': triples (z1, z2, z3) of sum 0, W = S_3 x {+-1};
    kind 'B2': angles (t1, t2), W = signed permutations.  Returns (exotic orders, orders with a Galois group
    of non-conjugate classes)."""
    def cls(z, n):
        if kind == 'G2':
            return min(tuple(sorted(z)), tuple(sorted((n - c) % n for c in z)))
        return tuple(sorted(min(c, (n - c) % n) for c in z))

    def spec(z, n):
        if kind == 'G2':
            vals = [z[0], z[1], z[2], z[0] - z[1], z[0] - z[2], z[1] - z[2]]
        else:
            vals = [z[0], z[1], z[0] + z[1], z[0] - z[1]]
        return tuple(sorted(min(v % n, (-v) % n) for v in vals))

    exotic, galois = [], []
    for n in range(2, N + 1):
        groups = {}
        for a in range(n):
            for b in range(n):
                z = (a, b, (-a - b) % n) if kind == 'G2' else (a, b)
                g = n
                for c in z:
                    g = core.gcd(g, c)
                if g != 1:
                    continue                                  # order exactly n
                groups.setdefault(spec(z, n), {})[cls(z, n)] = z
        ex = ga = False
        for grp in groups.values():
            if len(grp) < 2:
                continue
            z = sorted(grp.values())[0]
            orb = {cls(tuple((k * c) % n for c in z), n) for k in range(1, n) if core.gcd(k, n) == 1}
            if set(grp) <= orb:
                ga = True
            else:
                ex = True
        if ex:
            exotic.append(n)
        if ga:
            galois.append(n)
    return exotic, galois


def section_rank_two():
    N = 48
    exg, gag = rank_two_exotic_orders('G2', N)
    ok("S7 G2: the exotic orders n <= %d are %s = {8} and n = 4 mod 8; orders with an isospectral group "
       "consisting of Galois twins: %s = 13 and the multiples of 8" % (N, exg, gag),
       exg == sorted([8] + [n for n in range(2, N + 1) if n % 8 == 4])
       and gag == sorted([13] + [n for n in range(2, N + 1) if n % 8 == 0]))
    exb, gab = rank_two_exotic_orders('B2', N)
    ok("S7 SO(5): the exotic orders n <= %d are %s = multiples of 3 that are not multiples of 9; orders with "
       "an isospectral group consisting of Galois twins: %s = multiples of 9" % (N, exb, gab),
       exb == [n for n in range(2, N + 1) if n % 3 == 0 and n % 9 != 0]
       and gab == [n for n in range(2, N + 1) if n % 9 == 0])
    RESULT['rank_two'] = {'max_order': N, 'G2_exotic': exg, 'G2_galois': gag, 'B2_exotic': exb, 'B2_galois': gab}


def main(write=False):
    A, pr, G = section_f4()
    section_f4_classes(A, pr, G)
    section_g2()
    section_rank_two()
    path = os.path.join(HERE, "certificates", "expected_part4.json")
    blob = json.dumps(RESULT, indent=1, sort_keys=True)
    if write:
        with open(path, "w") as fh:
            fh.write(blob + "\n")
        print("wrote", path)
    else:
        with open(path) as fh:
            ok("certificates/expected_part4.json reproduced exactly", fh.read() == blob + "\n")
    bad = [n for n, c in CHECKS if not c]
    print("%d checks, %d failed" % (len(CHECKS), len(bad)))
    print("ALL_PASS" if not bad else "SOME_FAIL")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main(write=("--write" in sys.argv)))
