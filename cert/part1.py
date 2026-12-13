"""Exact certificate run for the adjoint-isospectrality package.

Sections
  S1  root systems (counts, highest roots, Gram matrices)
  S2  complete classification of adjoint-isospectral pairs in rank two (A2, B2, G2)
  S3  brute-force cross-check of S2 on all n-torsion points, n <= N_BRUTE
  S4  short/long duality phi for B2, G2, F4 and the dual pairs
  S5  Kac-coordinate census for G2, F4, E6, E7, E8; minimal orders of exotic pairs
  S6  explicit exotic pairs with an independent Aut(Phi)-invariant non-conjugacy certificate
  S7  F4: spectra of the 26- and 52-dimensional representations
All arithmetic is exact (int / fractions.Fraction).  Results are compared with certificates/expected_part1.json.
"""
import json
import os
import sys
from fractions import Fraction as Fr
from itertools import permutations, product
from multiprocessing import Pool

import core
from core import act, frac1, mod1, root_values

HERE = os.path.dirname(os.path.abspath(__file__))
N_BRUTE = {'A2': 12, 'B2': 12, 'G2': 16}
CENSUS_MAX = {'G2': 30, 'F4': 24, 'E6': 9, 'E7': 9, 'E8': 30}
TYPES = {'A2': ('A', 2), 'B2': ('B', 2), 'G2': ('G', 2), 'F4': ('F', 4), 'E6': ('E', 6), 'E7': ('E', 7),
         'E8': ('E', 8)}
RESULT = {}
CHECKS = []


def ok(name, cond):
    CHECKS.append((name, bool(cond)))
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


def fs(v):
    return [str(c) for c in v]


# ----------------------------------------------------------------------------- S1
def section1():
    exp = {'A2': 3, 'B2': 4, 'G2': 6, 'F4': 24, 'E6': 36, 'E7': 63, 'E8': 120}
    marks = {'A2': (1, 1), 'B2': (2, 1), 'G2': (2, 3), 'F4': (2, 4, 3, 2), 'E6': (1, 2, 2, 3, 2, 1),
             'E7': (2, 2, 3, 4, 3, 2, 1), 'E8': (2, 3, 4, 6, 5, 4, 3, 2)}
    out = {}
    for name, (t, r) in TYPES.items():
        A = core.cartan(t, r)
        pr = core.positive_roots(A)
        G = core.gram(A)
        norms = sorted(set(core.ip(G, b, b) for b in pr))
        ok("S1 %s: %d positive roots, highest root %s, root norms %s" % (name, len(pr), pr[-1], norms),
           len(pr) == exp[name] and pr[-1] == marks[name] and len(set(pr)) == len(pr))
        out[name] = {'positive_roots': len(pr), 'highest_root': list(pr[-1]), 'norms': norms}
    RESULT['S1'] = out


# ----------------------------------------------------------------------------- S2
def on_line(p, c, d):
    """Is the rational point p (mod Z^n) on the coset c + R d (mod Z^n)?  d a nonzero integer vector."""
    z = [a - b for a, b in zip(p, c)]
    i = next(j for j in range(len(d)) if d[j] != 0)
    m = abs(d[i])
    sg = 1 if d[i] > 0 else -1
    for k in range(m):
        t = sg * (z[i] + k) * Fr(1, m)
        if all((zz - t * dd).denominator == 1 for zz, dd in zip(z, d)):
            return True
    return False


def same_line(c1, d1, c2, d2):
    return (tuple(d1) == tuple(d2) or tuple(d1) == tuple(-a for a in d2)) and on_line(c1, c2, d2)


def classify_rank2(name, with_minus_one):
    """Enumerate all signed matchings (sigma, eps) of the positive roots; for each one solve
    l_i(x) = eps_i l_sigma(i)(y) in T x T exactly.  Return the non-trivial cosets of dimension 0, 1."""
    t, r = TYPES[name]
    A = core.cartan(t, r)
    pr = core.positive_roots(A)
    P = len(pr)
    W = core.weyl_group(A, with_minus_one)
    n_sys = 0
    pts = set()
    lines = set()
    for sig in permutations(range(P)):
        for eps in product((1, -1), repeat=P):
            M = [list(pr[i]) + [-eps[i] * c for c in pr[sig[i]]] for i in range(P)]
            cs, dirs = core.solution_cosets(M)
            n_sys += 1
            for c in cs:
                x, y = c[:r], c[r:]
                triv = False
                for g in W:
                    if act(g, x) == y and all(
                            tuple(sum(g[a][b] * d[b] for b in range(r)) for a in range(r)) == tuple(d[r:])
                            for d in dirs):
                        triv = True
                        break
                if triv:
                    continue
                assert len(dirs) <= 1, "unexpected non-trivial 2-dimensional coset"
                if len(dirs) == 0:
                    pts.add(c)
                else:
                    d = dirs[0]
                    if d < tuple(-a for a in d):
                        d = tuple(-a for a in d)
                    lines.add((c, d))
    return A, pr, W, n_sys, pts, lines


def torus_images(W, r, c, d):
    """Images of the coset c + R d of T x T under W x W and the swap of the two factors."""
    out = []
    for g1 in W:
        for g2 in W:
            cx, cy = act(g1, c[:r]), act(g2, c[r:])
            dx = tuple(sum(g1[a][b] * d[b] for b in range(r)) for a in range(r))
            dy = tuple(sum(g2[a][b] * d[r + b] for b in range(r)) for a in range(r))
            out.append((cx + cy, dx + dy))
            out.append((cy + cx, dy + dx))
    return out


def degenerate_parameters(W, r, c, d):
    """Parameters a in Q/Z with y(a) in W x(a), where (x(a), y(a)) = c + a d."""
    sols = set()
    for g in W:
        gd = tuple(sum(g[a][b] * d[b] for b in range(r)) for a in range(r))
        gc = tuple(sum(g[a][b] * c[b] for b in range(r)) for a in range(r))
        m = [gd[j] - d[r + j] for j in range(r)]
        rhs = [c[r + j] - gc[j] for j in range(r)]
        if all(v == 0 for v in m):
            assert not all(frac1(v) == 0 for v in rhs), "family is trivial"
            continue
        j = next(i for i in range(r) if m[i] != 0)
        for k in range(abs(m[j])):
            a = frac1((rhs[j] + k) * Fr(1, m[j]))
            if all(frac1(m[i] * a - rhs[i]) == 0 for i in range(r)):
                sols.add(a)
    return sorted(sols)


DECLARED = {
    # simple-root coordinates (alpha_1(x), alpha_2(x), alpha_1(y), alpha_2(y)); see paper Section 3
    'A2': {'family': None, 'sporadic': []},
    # B2: alpha_1 = e_2 (short), alpha_2 = e_1 - e_2;  x(t) = (theta_1, theta_2) = (1/3, t), y(t) = x(t + 1/3)
    'B2': {'family': ((Fr(0), Fr(1, 3), Fr(1, 3), Fr(0)), (1, -1, 1, -1)), 'sporadic': []},
    # G2: z = (z1, z2, z3), alpha_2 = z1 (short), alpha_1 = z2 - z1;  x(a) = (1/4, a, 3/4 - a), y(a) = x(a + 1/2)
    'G2': {'family': ((Fr(-1, 4) % 1, Fr(1, 4), Fr(1, 4), Fr(1, 4)), (1, 0, 1, 0)),
           'sporadic': [((Fr(1, 8), Fr(1, 8)), (Fr(1, 8), Fr(3, 8))),          # z = (1,2,5)/8 , (3,4,1)/8
                        ((Fr(2, 13), Fr(1, 13)), (Fr(4, 13), Fr(2, 13)))]},    # z = (1,3,9)/13, (2,6,5)/13
}


def section2():
    out = {}
    store = {}
    for name in ('A2', 'B2', 'G2'):
        A, pr, W, n_sys, pts, lines = classify_rank2(name, with_minus_one=(name == 'A2'))
        r = 2
        can = lambda x: min(act(g, x) for g in W)
        dec = DECLARED[name]
        fam_images = []
        if dec['family'] is not None:
            c, d = dec['family']
            # the declared family consists of isospectral pairs
            good = all(root_values(pr, mod1(tuple(ci + Fr(k, 97) * di for ci, di in zip(c, d)))[:r]) ==
                       root_values(pr, mod1(tuple(ci + Fr(k, 97) * di for ci, di in zip(c, d)))[r:])
                       for k in range(97))
            ok("S2 %s: declared family is isospectral at 97 sample parameters (identity proved in paper/Lean)" % name, good)
            fam_images = torus_images(W, r, c, d)
        spor_keys = set()
        for (x, y) in dec['sporadic']:
            ok("S2 %s: sporadic pair %s %s isospectral and non-conjugate" % (name, fs(x), fs(y)),
               root_values(pr, x) == root_values(pr, y) and can(x) != can(y))
            spor_keys.add(tuple(sorted([can(x), can(y)])))
        # every non-trivial line is an image of the declared family
        cov_lines = all(any(same_line(c1, d1, c2, d2) for (c2, d2) in fam_images) for (c1, d1) in lines)
        ok("S2 %s: %d systems solved; all %d non-trivial 1-dim cosets are W x W x swap images of the declared family"
           % (name, n_sys, len(lines)), cov_lines)
        # every non-trivial isolated point is sporadic or lies on an image of the family
        n_spor = 0
        n_onfam = 0
        bad = 0
        seen_spor = set()
        for p in pts:
            key = tuple(sorted([can(p[:r]), can(p[r:])]))
            if key in spor_keys:
                n_spor += 1
                seen_spor.add(key)
            elif any(on_line(p, c2, d2) for (c2, d2) in fam_images):
                n_onfam += 1
            else:
                bad += 1
        ok("S2 %s: %d non-trivial isolated solutions: %d sporadic, %d on the family, %d unexplained"
           % (name, len(pts), n_spor, n_onfam, bad), bad == 0 and seen_spor == spor_keys)
        deg = []
        if dec['family'] is not None:
            deg = degenerate_parameters(W, r, *dec['family'])
            ok("S2 %s: family members are conjugate exactly for parameter in %s" % (name, fs(deg)), True)
        out[name] = {'systems': n_sys, 'group_order': len(W), 'nontrivial_lines': len(lines),
                     'nontrivial_points': len(pts), 'sporadic_points': n_spor, 'points_on_family': n_onfam,
                     'degenerate_parameters': fs(deg)}
        store[name] = (A, pr, W, fam_images, spor_keys)
    RESULT['S2'] = out
    return store


# ----------------------------------------------------------------------------- S3
def section3(store):
    out = {}
    for name in ('A2', 'B2', 'G2'):
        A, pr, W, fam_images, spor_keys = store[name]
        can = lambda x: min(act(g, x) for g in W)
        tot_pairs = 0
        bad = 0
        per_n = {}
        max_fibre = 1
        for n in range(1, N_BRUTE[name] + 1):
            groups = {}
            for a in range(n):
                for b in range(n):
                    x = (Fr(a, n), Fr(b, n))
                    groups.setdefault(root_values(pr, x), set()).add(can(x))
            cnt = 0
            for g in groups.values():
                g = sorted(g)
                max_fibre = max(max_fibre, len(g))
                for i in range(len(g)):
                    for j in range(i + 1, len(g)):
                        cnt += 1
                        key = (g[i], g[j])
                        if key in spor_keys:
                            continue
                        hit = False
                        for (c2, d2) in fam_images:
                            if on_line(g[i] + g[j], c2, d2):
                                hit = True
                                break
                        if not hit:
                            bad += 1
            per_n[str(n)] = cnt
            tot_pairs += cnt
        ok("S3 %s: brute force over all n-torsion points, n <= %d: %d non-conjugate isospectral class pairs, "
           "%d not predicted by the classification; largest number of classes with one spectrum: %d"
           % (name, N_BRUTE[name], tot_pairs, bad, max_fibre), bad == 0 and max_fibre == {'A2': 1, 'B2': 3, 'G2': 2}[name])
        per_n['max_fibre'] = max_fibre
        out[name] = per_n
    RESULT['S3'] = out


# ----------------------------------------------------------------------------- S4
def find_phi(A, pr, p):
    """Integer matrix F (columns = images of simple roots) with F(short) = long, F(long) = p * short."""
    r = len(A)
    G = core.gram(A)
    allr = pr + [tuple(-c for c in b) for b in pr]
    short = [b for b in allr if core.ip(G, b, b) == 2]
    long_ = [b for b in allr if core.ip(G, b, b) == 2 * p]
    simple = [tuple(int(a == i) for a in range(r)) for i in range(r)]
    cands = []
    for i in range(r):
        if core.ip(G, simple[i], simple[i]) == 2:
            cands.append(long_)
        else:
            cands.append([tuple(p * c for c in b) for b in short])

    def rec(img):
        i = len(img)
        if i == r:
            return img
        for v in cands[i]:
            if all(core.ip(G, v, img[j]) == p * G[i][j] for j in range(i)):
                res = rec(img + [v])
                if res:
                    return res
        return None

    img = rec([])
    F = tuple(tuple(img[j][i] for j in range(r)) for i in range(r))          # F[i][j] = coefficient
    app = lambda b: tuple(sum(F[i][j] * b[j] for j in range(r)) for i in range(r))
    good = (sorted(app(b) for b in short) == sorted(long_) and
            sorted(app(b) for b in long_) == sorted(tuple(p * c for c in b) for b in short))
    return F, good, short, long_


def section4():
    out = {}
    for name, p in (('B2', 2), ('G2', 3), ('F4', 2)):
        t, r = TYPES[name]
        A = core.cartan(t, r)
        pr = core.positive_roots(A)
        W = core.weyl_group(A)
        F, good, short, long_ = find_phi(A, pr, p)
        ok("S4 %s: phi maps short roots onto long roots and long roots onto %d * short roots; phi = %s"
           % (name, p, [list(row) for row in F]), good)
        # dual point: alpha_j(x') = (phi alpha_j)(x) = sum_i F[i][j] s_i
        dual = lambda x: mod1(tuple(sum(F[i][j] * x[i] for i in range(r)) for j in range(r)))
        can = lambda x: min(act(g, x) for g in W)
        sv = lambda x, rts: tuple(sorted(frac1(sum(b[i] * x[i] for i in range(r))) for b in rts))
        # check Spec(x') = L(x) + p*S(x) on a grid of torsion points, and list dual pairs of small order
        gridok = True
        pairs = {}
        N = 13 if r == 2 else 5
        for n in range(1, N + 1):
            for cs in product(range(n), repeat=r):
                x = tuple(Fr(c, n) for c in cs)
                if core.order(x) != n:
                    continue
                xd = dual(x)
                S, L = sv(x, short), sv(x, long_)
                pS = tuple(sorted(frac1(p * v) for v in S))
                if not (sv(xd, short) == L and sv(xd, long_) == pS):
                    gridok = False
                if pS == S and can(x) != can(xd):
                    if root_values(pr, x) != root_values(pr, xd):
                        gridok = False
                    pairs.setdefault(n, set()).add(tuple(sorted([can(x), can(xd)])))
        ok("S4 %s: S(x') = L(x) and L(x') = %d S(x) for all points of order <= %d" % (name, p, N), gridok)
        summary = {str(n): len(v) for n, v in sorted(pairs.items())}
        ok("S4 %s: non-conjugate dual pairs (x, x') with %d S(x) = S(x), by order: %s" % (name, p, summary), True)
        out[name] = {'p': p, 'phi': [list(row) for row in F], 'dual_pairs_by_order': summary}
    RESULT['S4'] = out


# ----------------------------------------------------------------------------- S5
def census_one(args):
    name, n = args
    t, r = TYPES[name]
    A = core.cartan(t, r)
    pr = core.positive_roots(A)
    marks = core.marks_of(pr)
    E = core.affine_cartan(A, pr)
    Gam = core.diagram_automorphisms(E)
    can = lambda v: min(tuple(v[p[i]] for i in range(r + 1)) for p in Gam)

    def power(v, k):
        s = [k * x for x in v[:-1]]
        return can(core.alcove_reduce(E, s + [n - sum(m * x for m, x in zip(marks, s))]))

    groups = {}
    for v in core.kac_vectors(marks, n):
        g = n
        for c in v:
            g = core.gcd(g, c)
        if g != 1:
            continue
        groups.setdefault(core.spectrum_mod(pr, v[:-1], n), set()).add(can(v))
    classes = sum(len(g) for g in groups.values())
    galois_groups = 0
    exotic = []
    for g in groups.values():
        if len(g) < 2:
            continue
        g = sorted(g)
        orb = {power(g[0], k) for k in range(1, n) if core.gcd(k, n) == 1}
        if set(g) <= orb:
            galois_groups += 1
        else:
            exotic.append([list(v) for v in g])
    return name, n, classes, galois_groups, sorted(exotic), len(Gam)


def section5():
    jobs = [(name, n) for name in ('G2', 'F4', 'E6', 'E7', 'E8') for n in range(2, CENSUS_MAX[name] + 1)]
    with Pool(min(16, os.cpu_count() or 1)) as pool:
        res = pool.map(census_one, jobs, chunksize=1)
    out = {}
    for name, n, classes, gg, exotic, ngam in res:
        out.setdefault(name, {})[str(n)] = {'classes': classes, 'galois_groups': gg, 'exotic_groups': exotic}
        out[name]['diagram_group_order'] = ngam
    expect_min = {'G2': 4, 'F4': 3, 'E6': 4, 'E7': 3, 'E8': 24}
    expect_gal = {'G2': 13, 'F4': 17, 'E6': None, 'E7': None, 'E8': 5}
    for name in ('G2', 'F4', 'E6', 'E7', 'E8'):
        ns = [n for n in range(2, CENSUS_MAX[name] + 1) if out[name][str(n)]['exotic_groups']]
        gs = [n for n in range(2, CENSUS_MAX[name] + 1) if out[name][str(n)]['galois_groups']]
        tot = sum(out[name][str(n)]['classes'] for n in range(2, CENSUS_MAX[name] + 1))
        ok("S5 %s: %d classes of order 2..%d; smallest order with an exotic isospectral group: %d "
           "(orders with exotic groups: %s); orders with Galois-only groups: %s"
           % (name, tot, CENSUS_MAX[name], ns[0], ns, gs), ns[0] == expect_min[name])
        out[name]['min_exotic_order'] = ns[0]
        out[name]['orders_with_exotic'] = ns
        out[name]['orders_with_galois_only'] = gs
    e8 = out['E8']['24']['exotic_groups']
    ok("S5 E8: exactly one exotic group at order 24, and it is a pair: %s" % e8, len(e8) == 1 and len(e8[0]) == 2)
    RESULT['S5'] = out


# ----------------------------------------------------------------------------- S6
EXOTIC_PAIRS = {
    # Kac coordinates (s_1..s_r ; s_0), alpha_i(x) = s_i / n
    'G2': (4, (0, 1, 1), (1, 0, 2)),
    'F4': (3, (0, 0, 0, 1, 1), (1, 0, 0, 0, 1)),
    'E6': (4, (0, 0, 0, 1, 0, 0, 1), (0, 0, 1, 0, 0, 1, 1)),
    'E7': (3, (0, 0, 0, 0, 0, 1, 0, 1), (0, 1, 0, 0, 0, 0, 0, 1)),
    'E8': (24, (0, 0, 0, 1, 0, 3, 0, 3, 0), (2, 3, 1, 0, 0, 0, 1, 0, 4)),
}


def pair_invariant(allr, G, s, n, c):
    """Multiplicity vector of (alpha + beta)(x) over ordered pairs of roots with (alpha, beta) = c.
    The index set is Aut(Phi)-stable, so this vector is constant on Aut(G)-conjugacy classes."""
    r = len(s)
    Gb = [tuple(sum(G[i][j] * b[j] for j in range(r)) for i in range(r)) for b in allr]
    val = [sum(b[i] * s[i] for i in range(r)) % n for b in allr]
    m = [0] * n
    for ia, a in enumerate(allr):
        va = val[ia]
        for ib in range(len(allr)):
            gb = Gb[ib]
            d = 0
            for i in range(r):
                d += a[i] * gb[i]
            if d == c:
                m[(va + val[ib]) % n] += 1
    return tuple(m)


def zero_subsystem(allr, G, s, n):
    """Phi_x = {alpha : alpha(x) = 0} (the root system of the centraliser of x; Phi_x = Phi_{x^k} for
    gcd(k, n) = 1).  Returns (|Phi_x|, I2, I3, components) with
      I2 = #{(b, c) in Phi_x^2 : b + c in Phi},  I3 = #{(b, c) in Phi_x x Phi : b + c in Phi},
    and components = sorted list of (size, root norms) of the irreducible components."""
    S = set(allr)
    Z = [b for b in allr if sum(x * y for x, y in zip(b, s)) % n == 0]
    I2 = sum(1 for b in Z for c in Z if tuple(u + v for u, v in zip(b, c)) in S)
    I3 = sum(1 for b in Z for c in allr if tuple(u + v for u, v in zip(b, c)) in S)
    comps = []
    seen = set()
    for b in Z:
        if b in seen:
            continue
        comp = {b}
        frontier = [b]
        while frontier:
            new = []
            for u in frontier:
                for v in Z:
                    if v not in comp and core.ip(G, u, v) != 0:
                        comp.add(v)
                        new.append(v)
            frontier = new
        seen |= comp
        comps.append([len(comp), sorted(set(core.ip(G, u, u) for u in comp))])
    return len(Z), I2, I3, sorted(comps)


def section6():
    out = {}
    for name, (n, sx, sy) in EXOTIC_PAIRS.items():
        t, r = TYPES[name]
        A = core.cartan(t, r)
        pr = core.positive_roots(A)
        G = core.gram(A)
        marks = core.marks_of(pr)
        allr = pr + [tuple(-c for c in b) for b in pr]
        okk = (sx[-1] + sum(m * s for m, s in zip(marks, sx)) == n and sy[-1] + sum(m * s for m, s in zip(marks, sy)) == n)
        spx, spy = core.spectrum_mod(pr, sx[:-1], n), core.spectrum_mod(pr, sy[:-1], n)
        units = [k for k in range(1, n) if core.gcd(k, n) == 1]
        sep = None
        for c in (0, 1, 2, -1):
            ix = pair_invariant(allr, G, sx[:-1], n, c)
            iy = pair_invariant(allr, G, sy[:-1], n, c)
            if all(tuple(ix[(kinv * j) % n] for j in range(n)) != iy
                   for kinv in units):          # the invariant of x^k is j -> ix[k^{-1} j]; kinv ranges over all units
                sep = (c, ix, iy)
                break
        ok("S6 %s: order-%d pair %s, %s has equal adjoint spectra %s" % (name, n, sx, sy, list(spx)),
           okk and spx == spy)
        ok("S6 %s: pair invariant with (alpha,beta) = %s separates y from every x^k, gcd(k,%d) = 1"
           % (name, None if sep is None else sep[0], n), sep is not None)
        zx = zero_subsystem(allr, G, sx[:-1], n)
        zy = zero_subsystem(allr, G, sy[:-1], n)
        ok("S6 %s: zero subsystems (|Phi_x|, I2, I3, components): x %s, y %s are not isomorphic inside Phi"
           % (name, zx, zy), zx[0] == zy[0] and (zx[1], zx[2]) != (zy[1], zy[2]))
        out[name] = {'order': n, 'x': list(sx), 'y': list(sy), 'spectrum': list(spx),
                     'separating_c': sep[0], 'invariant_x': list(sep[1]), 'invariant_y': list(sep[2]),
                     'zero_subsystem_x': list(zx), 'zero_subsystem_y': list(zy)}
    # Galois twins in E8 at order 5: x and x^2 are isospectral and not conjugate
    t, r = TYPES['E8']
    A = core.cartan(t, r)
    pr = core.positive_roots(A)
    G = core.gram(A)
    E = core.affine_cartan(A, pr)
    marks = core.marks_of(pr)
    allr = pr + [tuple(-c for c in b) for b in pr]
    x5 = (0, 0, 1, 0, 0, 0, 0, 0, 1)
    s2 = [2 * c for c in x5[:-1]]
    y5 = core.alcove_reduce(E, s2 + [5 - sum(m * c for m, c in zip(marks, s2))])
    sp5 = core.spectrum_mod(pr, x5[:-1], 5)
    inv = pair_invariant(allr, G, x5[:-1], 5, 0)
    twisted = tuple(inv[(3 * j) % 5] for j in range(5))        # invariant of x^2 (3 = 2^{-1} mod 5)
    ok("S6 E8: Galois twins of order 5: x = %s, x^2 ~ %s, common spectrum %s, invariant %s is not stable under "
       "squaring" % (x5, y5, list(sp5), list(inv)),
       y5 == (0, 1, 0, 0, 0, 0, 0, 1, 0) and sp5 == core.spectrum_mod(pr, y5[:-1], 5) == (44, 49, 49, 49, 49)
       and twisted != inv and pair_invariant(allr, G, y5[:-1], 5, 0) == twisted)
    out['E8_galois_5'] = {'x': list(x5), 'x_squared': list(y5), 'spectrum': list(sp5), 'invariant_x': list(inv)}
    RESULT['S6'] = out


# ----------------------------------------------------------------------------- S7
def f4_one(n):
    A = core.cartan('F', 4)
    pr = core.positive_roots(A)
    G = core.gram(A)
    marks = core.marks_of(pr)
    short = [b for b in pr if core.ip(G, b, b) == 2]
    long_ = [b for b in pr if core.ip(G, b, b) == 4]
    d26, d52, dj = {}, {}, {}
    for v in core.kac_vectors(marks, n):
        g = n
        for c in v:
            g = core.gcd(g, c)
        if g != 1:
            continue
        S = core.spectrum_mod(short, v[:-1], n)
        L = core.spectrum_mod(long_, v[:-1], n)
        d26.setdefault(S, []).append(v)
        d52.setdefault(tuple(a + b for a, b in zip(S, L)), []).append(v)
        dj.setdefault((S, L), []).append(v)
    f = lambda d: sum(1 for g in d.values() if len(g) > 1)
    ex26 = sorted([list(v) for v in g] for g in d26.values() if len(g) > 1)[:1]
    return n, sum(len(g) for g in dj.values()), f(d26), f(d52), f(dj), ex26


def section7():
    N = CENSUS_MAX['F4']
    with Pool(min(16, os.cpu_count() or 1)) as pool:
        res = pool.map(f4_one, range(2, N + 1), chunksize=1)
    out = {}
    for n, classes, c26, c52, cj, ex in res:
        out[str(n)] = {'classes': classes, 'coincidences_26': c26, 'coincidences_52': c52, 'coincidences_joint': cj,
                       'example_26': ex}
    ok("S7 F4: order 3 has two classes with the same spectrum on the 26: %s" % out['3']['example_26'],
       out['3']['coincidences_26'] == 1)
    ok("S7 F4: no two classes of order <= %d share both the 26- and the 52-spectrum (total coincidences: 26 alone %d, "
       "52 alone %d)" % (N, sum(v['coincidences_26'] for v in out.values()), sum(v['coincidences_52'] for v in out.values())),
       all(v['coincidences_joint'] == 0 for v in out.values()))
    RESULT['S7'] = out


def main(write=False):
    section1()
    store = section2()
    section3(store)
    section4()
    section5()
    section6()
    section7()
    path = os.path.join(HERE, "certificates", "expected_part1.json")
    blob = json.dumps(RESULT, indent=1, sort_keys=True)
    if write:
        with open(path, "w") as fh:
            fh.write(blob + "\n")
        print("wrote", path)
    else:
        with open(path) as fh:
            ok("certificates/expected_part1.json reproduced exactly", fh.read() == blob + "\n")
    bad = [n for n, c in CHECKS if not c]
    print("%d checks, %d failed" % (len(CHECKS), len(bad)))
    print("ALL_PASS" if not bad else "SOME_FAIL")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main(write=("--write" in sys.argv)))
