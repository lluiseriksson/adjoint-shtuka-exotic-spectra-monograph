"""Exact certificate run: adjoint-isospectral classes in F4, E6, E7 and involutions in all simple types.

Sections
  S1  root systems (counts, highest roots)
  S2  Kac-coordinate census of F4, E6, E7 (adjoint groups): all exotic isospectral groups up to CENSUS_MAX
  S3  involutions: exotic pairs of order 2 exist exactly in type D_{m^2}, m >= 3 (ranks up to RANK_MAX)
  S4  one-parameter families: E6 (orders 4q) and F4 (orders 7q); identity for all parameters, non-conjugacy
  S5  explicit pairs used in the Lean development
All arithmetic is exact integer arithmetic.  Results are compared with certificates/expected_part2.json.
"""
import json
import os
import sys
from multiprocessing import Pool

import core

HERE = os.path.dirname(os.path.abspath(__file__))
CENSUS_MAX = {'F4': 42, 'E6': 30, 'E7': 24}
TYPES = {'F4': ('F', 4), 'E6': ('E', 6), 'E7': ('E', 7)}
RANK_MAX = {'A': 12, 'B': 12, 'C': 12, 'D': 26}
# families: type -> (d, p, v, p', v');  x_q = (q p + v) / (d q),  y_q = (q p' + v') / (d q)  (Kac coordinates, s_0 last)
FAMILIES = {
    'E6': (4, (0, 0, 0, 1, 0, 0, 1), (0, 0, 1, -1, 0, 1, 0), (0, 0, 1, 0, 0, 1, 1), (1, 0, -1, 0, 1, -1, 0)),
    'F4': (7, (0, 0, 1, 1, 2), (0, 1, -1, 0, -1), (1, 1, 0, 0, 1), (-1, 0, 0, 1, 0)),
}
Q_DIRECT = 12
RESULT = {}
CHECKS = []


def ok(name, cond):
    CHECKS.append((name, bool(cond)))
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


def setup(t, r):
    A = core.cartan(t, r)
    pr = core.positive_roots(A)
    marks = core.marks_of(pr)
    E = core.affine_cartan(A, pr)
    Gam = core.diagram_automorphisms(E)
    return A, pr, marks, E, Gam


def canon(Gam, v):
    return min(tuple(v[p[i]] for i in range(len(v))) for p in Gam)


def power_orbit(E, Gam, marks, v, n):
    """Aut(G)-classes (canonical Kac vectors) of the powers x^k, gcd(k, n) = 1."""
    out = set()
    for k in range(1, n):
        if core.gcd(k, n) == 1:
            s = [k * x for x in v[:-1]]
            out.add(canon(Gam, core.alcove_reduce(E, s + [n - sum(m * x for m, x in zip(marks, s))])))
    return out


def primitive(v, n):
    g = n
    for c in v:
        g = core.gcd(g, c)
    return g == 1


# ----------------------------------------------------------------------------- S1
def section1():
    exp = {'F4': (24, (2, 4, 3, 2), 1), 'E6': (36, (1, 2, 2, 3, 2, 1), 6), 'E7': (63, (2, 2, 3, 4, 3, 2, 1), 2)}
    out = {}
    for name, (t, r) in TYPES.items():
        A, pr, marks, E, Gam = setup(t, r)
        ok("S1 %s: %d positive roots, marks %s, %d extended-diagram automorphisms"
           % (name, len(pr), marks, len(Gam)), (len(pr), marks, len(Gam)) == exp[name])
        out[name] = {'positive_roots': len(pr), 'marks': list(marks), 'diagram_automorphisms': len(Gam)}
    RESULT['S1'] = out


# ----------------------------------------------------------------------------- S2
def census_one(args):
    """All classes of elements of exact order n of the adjoint group, grouped by adjoint spectrum.  A group
    is 'Galois' if it lies in one orbit of x -> x^k (gcd(k,n)=1) up to Aut(G), and 'exotic' otherwise."""
    t, r, n = args
    A, pr, marks, E, Gam = setup(t, r)
    groups = {}
    for v in core.kac_vectors(marks, n):
        if primitive(v, n):
            groups.setdefault(core.spectrum_mod(pr, v[:-1], n), set()).add(canon(Gam, v))
    classes = sum(len(g) for g in groups.values())
    gal = 0
    exotic = []
    for g in groups.values():
        if len(g) < 2:
            continue
        g = sorted(g)
        if set(g) <= power_orbit(E, Gam, marks, g[0], n):
            gal += 1
        else:
            exotic.append([list(v) for v in g])
    return t, r, n, classes, gal, sorted(exotic)


def section2():
    jobs = [TYPES[name] + (n,) for name in TYPES for n in range(2, CENSUS_MAX[name] + 1)]
    jobs.sort(key=lambda j: -j[2])
    with Pool(min(16, os.cpu_count() or 1)) as pool:
        res = pool.map(census_one, jobs, chunksize=1)
    by = {}
    for t, r, n, classes, gal, exotic in res:
        by.setdefault(t + str(r), {})[n] = (classes, gal, exotic)
    expect = {
        'F4': [n for n in range(2, 43) if n % 3 == 0 or n % 7 == 0],
        'E6': [4, 8, 12, 16, 18, 20, 22, 24, 28, 30],
        'E7': [3, 6, 9, 12, 15, 18, 20, 21, 24],
    }
    out = {}
    for name in TYPES:
        d = by[name]
        N = CENSUS_MAX[name]
        ex = [n for n in range(2, N + 1) if d[n][2]]
        ga = [n for n in range(2, N + 1) if d[n][1]]
        tot = sum(d[n][0] for n in d)
        ok("S2 %s: %d classes of order 2..%d; orders with exotic groups: %s; orders with Galois-only groups: %s"
           % (name, tot, N, ex, ga), ex == expect[name])
        out[name] = {'max_order': N, 'classes': tot, 'orders_with_exotic': ex, 'orders_with_galois_only': ga,
                     'exotic_group_counts': {str(n): len(d[n][2]) for n in ex},
                     'max_group_size': max([len(g) for n in ex for g in d[n][2]]),
                     'first_groups': {str(n): d[n][2][0] for n in ex}}
        ok("S2 %s: smallest exotic order %d, with exactly %d exotic group(s): %s"
           % (name, ex[0], len(d[ex[0]][2]), d[ex[0]][2]), len(d[ex[0]][2]) == 1 and len(d[ex[0]][2][0]) == 2)
    ok("S2 F4: exotic orders up to 42 are exactly the multiples of 3 or 7", out['F4']['orders_with_exotic'] == expect['F4'])
    ok("S2 E6: every multiple of 4 up to 30 is exotic; the other exotic orders are [18, 22, 30]",
       [n for n in out['E6']['orders_with_exotic'] if n % 4] == [18, 22, 30]
       and all(n in out['E6']['orders_with_exotic'] for n in range(4, 31, 4)))
    ok("S2 E7: every multiple of 3 up to 24 is exotic; the only other exotic order is 20",
       [n for n in out['E7']['orders_with_exotic'] if n % 3] == [20]
       and all(n in out['E7']['orders_with_exotic'] for n in range(3, 25, 3)))
    RESULT['S2'] = out


# ----------------------------------------------------------------------------- S3
def section3():
    jobs = [(t, r, 2) for t in 'ABCD' for r in range({'A': 1, 'B': 2, 'C': 3, 'D': 4}[t], RANK_MAX[t] + 1)]
    jobs += [('G', 2, 2), ('F', 4, 2), ('E', 6, 2), ('E', 7, 2), ('E', 8, 2)]
    with Pool(min(16, os.cpu_count() or 1)) as pool:
        res = pool.map(census_one, jobs, chunksize=1)
    hits = {}
    ncls = {}
    for t, r, n, classes, gal, exotic in res:
        ncls[t + str(r)] = classes
        if exotic or gal:
            hits[t + str(r)] = exotic
    ok("S3: among A1..A12, B2..B12, C3..C12, D4..D26, G2, F4, E6, E7, E8 two Aut-classes of involutions of the "
       "adjoint group share an adjoint spectrum exactly in types %s" % sorted(hits),
       sorted(hits) == ['D16', 'D25', 'D9'] and all(len(v) == 1 and len(v[0]) == 2 for v in hits.values()))
    for name in ('D9', 'D16', 'D25'):
        r = int(name[1:])
        m = 3 if r == 9 else 4 if r == 16 else 5
        A, pr, marks, E, Gam = setup('D', r)
        x, y = [tuple(v) for v in hits[name][0]]
        sx = core.spectrum_mod(pr, x[:-1], 2)
        zx = sorted(i for i in range(r + 1) if x[i])
        zy = sorted(i for i in range(r + 1) if y[i])
        ok("S3 %s: the pair has nonzero Kac labels at nodes %s and %s (node %d = affine node), common spectrum %s, "
           "centraliser dimension %d = %d^4" % (name, zx, zy, r, list(sx), sx[0] + r, m),
           sx == core.spectrum_mod(pr, y[:-1], 2) and sx[0] + r == m ** 4)
    RESULT['S3'] = {'involution_classes': ncls, 'exotic': hits}


# ----------------------------------------------------------------------------- S4
def affine_key(pr, p, v, d):
    """Sorted list, over the positive roots b, of the pair (d * b(p/d) mod d, b(v)) up to simultaneous sign.
    Equal keys for (p, v) and (p', v') imply equal adjoint spectra of p/d + a v and p'/d + a v' for all a."""
    key = []
    for b in pr:
        c = sum(x * y for x, y in zip(b, p)) % d
        k = sum(x * y for x, y in zip(b, v))
        key.append(min((c, k), ((-c) % d, -k)))
    return sorted(key)


def subdiagram(E, norms, nodes):
    """Components of the extended diagram induced on `nodes`: sorted list of (size, sorted node norms)."""
    seen = set()
    out = []
    for a in nodes:
        if a in seen:
            continue
        comp = {a}
        frontier = [a]
        while frontier:
            new = []
            for u in frontier:
                for w in nodes:
                    if w not in comp and E[u][w] != 0:
                        comp.add(w)
                        new.append(w)
            frontier = new
        seen |= comp
        out.append([len(comp), sorted(norms[i] for i in comp)])
    return sorted(out)


def section4():
    out = {}
    for name, (d, p, v, p2, v2) in FAMILIES.items():
        t, r = TYPES[name]
        A, pr, marks, E, Gam = setup(t, r)
        G = core.gram(A)
        th = marks
        norms = [G[i][i] for i in range(r)] + [core.ip(G, th, th)]
        mk = list(marks) + [1]
        lin = lambda w: sum(m * c for m, c in zip(mk, w))
        ok("S4 %s: p, p' are Kac vectors of level %d and v, v' have level 0" % (name, d),
           lin(p) == d and lin(p2) == d and lin(v) == 0 and lin(v2) == 0)
        kx, ky = affine_key(pr, p, v, d), affine_key(pr, p2, v2, d)
        ok("S4 %s: affine keys of (p, v) and (p', v') coincide (%d positive roots): isospectral for every parameter"
           % (name, len(kx)), kx == ky)
        gen_x = [i for i in range(r + 1) if p[i] == 0 and v[i] == 0]
        gen_y = [i for i in range(r + 1) if p2[i] == 0 and v2[i] == 0]
        tx, ty = subdiagram(E, norms, gen_x), subdiagram(E, norms, gen_y)
        ok("S4 %s: |v_i| <= p_i or (p_i = 0 and v_i >= 0) at every node, some label of q p + v equals 1 or q p + v is "
           "primitive for all q" % name,
           all((abs(a) <= b) or (b == 0 and a >= 0) for a, b in zip(v, p))
           and all((abs(a) <= b) or (b == 0 and a >= 0) for a, b in zip(v2, p2))
           and any(b == 0 and a == 1 for a, b in zip(v, p)) and any(b == 0 and a == 1 for a, b in zip(v2, p2)))
        ok("S4 %s: generic zero nodes %s (type %s) and %s (type %s) span non-isomorphic root systems"
           % (name, gen_x, tx, gen_y, ty), tx != ty)
        direct = []
        for q in range(2, Q_DIRECT + 1):
            n = d * q
            x = tuple(q * a + b for a, b in zip(p, v))
            y = tuple(q * a + b for a, b in zip(p2, v2))
            good = (min(x) >= 0 and min(y) >= 0 and lin(x) == n and lin(y) == n and primitive(x, n) and primitive(y, n)
                    and [i for i in range(r + 1) if x[i] == 0] == gen_x and [i for i in range(r + 1) if y[i] == 0] == gen_y
                    and core.spectrum_mod(pr, x[:-1], n) == core.spectrum_mod(pr, y[:-1], n)
                    and canon(Gam, y) not in power_orbit(E, Gam, marks, x, n))
            direct.append(good)
        ok("S4 %s: for q = 2..%d the points x_q, y_q have order %d q, equal spectra, the generic zero sets, and y_q "
           "is not Aut-conjugate to any x_q^k, gcd(k, %d q) = 1" % (name, Q_DIRECT, d, d), all(direct))
        out[name] = {'d': d, 'p': list(p), 'v': list(v), 'p2': list(p2), 'v2': list(v2), 'generic_zero_x': gen_x,
                     'generic_zero_y': gen_y, 'type_x': tx, 'type_y': ty,
                     'affine_key': [list(c) for c in kx]}
    RESULT['S4'] = out


# ----------------------------------------------------------------------------- S5
LEAN_PAIRS = {
    # name: (type, rank, order, x, y) in Kac coordinates (s_1..s_r ; s_0)
    'F4_3': ('F', 4, 3, (0, 0, 0, 1, 1), (1, 0, 0, 0, 1)),
    'E6_4': ('E', 6, 4, (0, 0, 0, 1, 0, 0, 1), (0, 0, 1, 0, 0, 1, 1)),
    'E7_3': ('E', 7, 3, (0, 0, 0, 0, 0, 1, 0, 1), (0, 1, 0, 0, 0, 0, 0, 1)),
    'D9_2': ('D', 9, 2, None, None),
    'E6_18': ('E', 6, 18, None, None),
    'E7_20': ('E', 7, 20, None, None),
}


def lean_pairs():
    """Fill the None entries from the census (first exotic group, first two classes not related by powers)."""
    res = {}
    for key, (t, r, n, x, y) in LEAN_PAIRS.items():
        A, pr, marks, E, Gam = setup(t, r)
        if x is None:
            groups = census_one((t, r, n))[5]
            g = [tuple(w) for w in groups[0]]
            x = g[0]
            orb = power_orbit(E, Gam, marks, x, n)
            y = [w for w in g if w not in orb][0]
        res[key] = (t, r, n, tuple(x), tuple(y))
    return res


def section5():
    out = {}
    for key, (t, r, n, x, y) in sorted(lean_pairs().items()):
        A, pr, marks, E, Gam = setup(t, r)
        mk = list(marks) + [1]
        sx, sy = core.spectrum_mod(pr, x[:-1], n), core.spectrum_mod(pr, y[:-1], n)
        ok("S5 %s: x = %s, y = %s of order %d: equal spectra %s; y not Aut-conjugate to a power x^k, gcd(k,%d)=1"
           % (key, x, y, n, list(sx), n),
           sx == sy and primitive(x, n) and primitive(y, n) and sum(a * b for a, b in zip(mk, x)) == n
           and sum(a * b for a, b in zip(mk, y)) == n and canon(Gam, y) not in power_orbit(E, Gam, marks, x, n))
        out[key] = {'order': n, 'x': list(x), 'y': list(y), 'spectrum': list(sx)}
    RESULT['S5'] = out


def main(write=False):
    section1()
    section2()
    section3()
    section4()
    section5()
    path = os.path.join(HERE, "certificates", "expected_part2.json")
    blob = json.dumps(RESULT, indent=1, sort_keys=True)
    if write:
        with open(path, "w") as fh:
            fh.write(blob + "\n")
        print("wrote", path)
    else:
        with open(path) as fh:
            ok("certificates/expected_part2.json reproduced exactly", fh.read() == blob + "\n")
    bad = [n for n, c in CHECKS if not c]
    print("%d checks, %d failed" % (len(CHECKS), len(bad)))
    print("ALL_PASS" if not bad else "SOME_FAIL")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main(write=("--write" in sys.argv)))
