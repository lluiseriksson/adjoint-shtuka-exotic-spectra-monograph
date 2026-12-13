"""Exact certificate run: exotic adjoint-isospectral pairs in the five exceptional groups, with emphasis on E8.

Sections
  S1  root systems of G2, F4, E6, E7, E8 (counts, marks, diagram automorphisms)
  S2  Kac-coordinate census up to CENSUS_MAX: smallest exotic order and uniqueness of the exotic pair there
  S3  E8: complete list of exotic groups of order <= 60 (orders 24, 36, 48, 50, 54, 60), centraliser data
  S4  E8: the isospectral line through the pair of order 24 and the involution-twist identity
  S5  involution twists: all 23 exotic pairs of E8 of order <= 60, and the pairs of order 4 of G2 and E6
All arithmetic is exact integer arithmetic.  Results are compared with certificates/expected_part3.json.
"""
import json
import os
import sys
from itertools import product
from multiprocessing import Pool

import core

HERE = os.path.dirname(os.path.abspath(__file__))
TYPES = {'G2': ('G', 2), 'F4': ('F', 4), 'E6': ('E', 6), 'E7': ('E', 7), 'E8': ('E', 8)}
CENSUS_MAX = {'G2': 30, 'F4': 12, 'E6': 9, 'E7': 9, 'E8': 60}
MIN_ORDER = {'G2': 4, 'F4': 3, 'E6': 4, 'E7': 3, 'E8': 24}
# E8 pair of order 24 and the direction vectors of the isospectral line (Kac coordinates, s_0 last)
X24 = (0, 0, 0, 1, 0, 3, 0, 3, 0)
Y24 = (2, 3, 1, 0, 0, 0, 1, 0, 4)
V24 = (1, 1, 0, -1, 0, 0, 1, -1, 0)
W24 = (-1, 0, 0, 0, 1, 0, -1, 0, 0)
Q_DIRECT = 12
# the exotic pairs of E8 of orders 48..60 (first found by an unaudited search; S3 checks that the exact
# census reproduces exactly this list)
LARGE_PAIRS = [
    (48, (1, 1, 1, 1, 3, 0, 5, 1, 1), (1, 5, 1, 0, 1, 3, 1, 2, 3)),
    (48, (3, 1, 1, 0, 1, 3, 2, 5, 2), (5, 3, 1, 1, 0, 1, 1, 3, 6)),
    (50, (1, 3, 2, 1, 2, 1, 1, 2, 4), (2, 2, 1, 1, 2, 1, 3, 3, 1)),
    (50, (1, 4, 1, 1, 1, 1, 1, 6, 2), (2, 1, 4, 1, 1, 1, 1, 1, 7)),
    (50, (3, 0, 1, 2, 1, 1, 2, 6, 1), (4, 2, 2, 1, 0, 1, 2, 4, 4)),
    (50, (3, 2, 4, 1, 1, 0, 1, 1, 6), (6, 1, 1, 0, 1, 2, 4, 2, 2)),
    (54, (1, 2, 3, 1, 1, 2, 0, 7, 1), (2, 2, 4, 1, 0, 1, 2, 4, 4)),
    (54, (1, 4, 2, 2, 0, 2, 1, 2, 5), (2, 0, 2, 1, 2, 2, 4, 2, 2)),
    (54, (2, 1, 1, 0, 1, 2, 6, 4, 4), (8, 2, 1, 1, 0, 1, 2, 1, 10)),
    (60, (0, 2, 1, 1, 2, 4, 3, 3, 3), (2, 6, 1, 1, 2, 0, 3, 1, 7)),
    (60, (1, 2, 1, 2, 2, 2, 4, 3, 0), (1, 4, 1, 2, 0, 4, 2, 3, 2)),
    (60, (2, 1, 0, 1, 1, 6, 1, 7, 1), (6, 6, 1, 1, 0, 1, 1, 2, 9)),
    (60, (2, 1, 0, 1, 1, 6, 3, 4, 1), (2, 7, 2, 1, 1, 1, 1, 0, 9)),
    (60, (2, 2, 1, 1, 0, 4, 3, 7, 1), (7, 4, 1, 0, 2, 1, 1, 2, 9)),
    (60, (2, 4, 1, 1, 2, 0, 7, 1, 1), (2, 6, 1, 1, 0, 2, 5, 1, 3)),
    (60, (4, 1, 0, 1, 1, 5, 1, 6, 3), (6, 5, 0, 1, 1, 1, 1, 4, 7)),
    (60, (4, 1, 2, 0, 1, 3, 3, 6, 3), (6, 3, 2, 1, 0, 1, 2, 4, 7)),
]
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


def close(marks, s, n):
    """Append the affine label to simple-root coordinates s of a point of order dividing n."""
    return list(s) + [n - sum(m * x for m, x in zip(marks, s))]


def power_orbit(E, Gam, marks, v, n):
    """Aut(G)-classes (canonical Kac vectors) of the powers x^k, gcd(k, n) = 1."""
    out = set()
    for k in range(1, n):
        if core.gcd(k, n) == 1:
            out.add(canon(Gam, core.alcove_reduce(E, close(marks, [k * x for x in v[:-1]], n))))
    return out


def primitive(v, n):
    g = n
    for c in v:
        g = core.gcd(g, c)
    return g == 1


def level(marks, v):
    return v[-1] + sum(m * c for m, c in zip(marks, v))


# ----------------------------------------------------------------------------- S1
def section1():
    exp = {'G2': (6, (2, 3), 1), 'F4': (24, (2, 4, 3, 2), 1), 'E6': (36, (1, 2, 2, 3, 2, 1), 6),
           'E7': (63, (2, 2, 3, 4, 3, 2, 1), 2), 'E8': (120, (2, 3, 4, 6, 5, 4, 3, 2), 1)}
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
            groups.setdefault(bytes(core.spectrum_mod(pr, v[:-1], n)), set()).add(canon(Gam, v))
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


CENSUS = {}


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


def zero_type(name, v):
    t, r = TYPES[name]
    A, pr, marks, E, Gam = setup(t, r)
    G = core.gram(A)
    norms = [G[i][i] for i in range(r)] + [core.ip(G, marks, marks)]
    return subdiagram(E, norms, [i for i in range(r + 1) if v[i] == 0])


def section2():
    jobs = [TYPES[name] + (n,) for name in TYPES for n in range(2, CENSUS_MAX[name] + 1)]
    jobs.sort(key=lambda j: -j[2] * (100 if j[1] == 8 else 1))
    with Pool(min(16, os.cpu_count() or 1)) as pool:
        res = pool.map(census_one, jobs, chunksize=1)
    for t, r, n, classes, gal, exotic in res:
        CENSUS.setdefault(t + str(r), {})[n] = (classes, gal, exotic)
    out = {}
    for name in TYPES:
        d = CENSUS[name]
        N = CENSUS_MAX[name]
        ex = [n for n in range(2, N + 1) if d[n][2]]
        ga = [n for n in range(2, N + 1) if d[n][1]]
        tot = sum(d[n][0] for n in d)
        m = MIN_ORDER[name]
        below = sum(d[n][0] for n in d if n < m)
        ok("S2 %s: %d classes of order 2..%d; orders with exotic groups: %s; orders with Galois-only groups: %s"
           % (name, tot, N, ex, ga), ex[0] == m)
        g = d[m][2]
        ok("S2 %s: no exotic group among the %d classes of order < %d; at order %d exactly one exotic group, a "
           "pair: %s, zero-label subdiagrams (size, norms) %s and %s"
           % (name, below, m, m, g, zero_type(name, g[0][0]), zero_type(name, g[0][1])),
           all(not d[n][2] for n in d if n < m) and len(g) == 1 and len(g[0]) == 2)
        out[name] = {'max_order': N, 'classes': tot, 'classes_below_minimum': below, 'orders_with_exotic': ex,
                     'orders_with_galois_only': ga, 'minimal_order': m, 'minimal_pair': g[0],
                     'minimal_pair_zero_types': [zero_type(name, g[0][0]), zero_type(name, g[0][1])]}
    ok("S2: table of minimal exotic orders (G2, F4, E6, E7, E8) = (4, 3, 4, 3, 24)",
       [out[k]['minimal_order'] for k in ('G2', 'F4', 'E6', 'E7', 'E8')] == [4, 3, 4, 3, 24])
    RESULT['S2'] = out


# ----------------------------------------------------------------------------- S3
def section3():
    d = CENSUS['E8']
    ex = {n: d[n][2] for n in d if d[n][2]}
    ok("S3 E8: exotic orders up to %d are exactly [24, 36, 48, 50, 54, 60], with 1, 5, 2, 4, 3, 8 exotic groups, "
       "all of size 2" % CENSUS_MAX['E8'],
       sorted(ex) == [24, 36, 48, 50, 54, 60] and [len(ex[n]) for n in sorted(ex)] == [1, 5, 2, 4, 3, 8]
       and all(len(g) == 2 for n in ex for g in ex[n]))
    ok("S3 E8: the exotic groups of orders 48..60 are exactly the 17 listed pairs",
       [(n, tuple(g[0]), tuple(g[1])) for n in (48, 50, 54, 60) for g in ex[n]] == LARGE_PAIRS)
    ok("S3 E8: the exotic pair of order 24 is %s, %s" % (X24, Y24), ex[24] == [[list(X24), list(Y24)]])
    types = {str(n): [[zero_type('E8', g[0]), zero_type('E8', g[1])] for g in ex[n]] for n in ex}
    ok("S3 E8: zero-label subdiagrams of the order-24 pair: %s" % types['24'],
       types['24'] == [[[[1, [2]], [1, [2]], [1, [2]], [1, [2]], [2, [2, 2]]], [[1, [2]], [3, [2, 2, 2]]]]])
    RESULT['S3'] = {'exotic_groups': {str(n): ex[n] for n in ex}, 'zero_types': types,
                    'classes_per_order': {str(n): d[n][0] for n in sorted(d)},
                    'galois_groups_per_order': {str(n): d[n][1] for n in sorted(d) if d[n][1]}}


# ----------------------------------------------------------------------------- S4
def affine_key(pr, p, v, d):
    """Sorted list, over the positive roots b, of the pair (b(p) mod d, b(v)) up to simultaneous sign.
    Equal keys for (p, v) and (p', v') imply equal adjoint spectra of p/d + a v and p'/d + a v' for all a."""
    key = []
    for b in pr:
        c = sum(x * y for x, y in zip(b, p)) % d
        k = sum(x * y for x, y in zip(b, v))
        key.append(min((c, k), ((-c) % d, -k)))
    return sorted(key)


def reflections(A, E, marks):
    """Linear reflections on simple-root coordinates of torus points, as pairs (f, c): s -> s - f(s) c.
    Node i < r: the simple reflection (f = e_i, c_j = A[i][j]).  Node r: the reflection in the highest
    root, the linear part of the affine reflection used by core.alcove_reduce (f = marks, c_j = -E[r][j])."""
    r = len(A)
    R = [(tuple(int(a == i) for a in range(r)), tuple(A[i][j] for j in range(r))) for i in range(r)]
    R.append((tuple(marks), tuple(-E[r][j] for j in range(r))))
    return R


def apply_word(R, word, s):
    s = list(s)
    for i in word:
        f, c = R[i]
        k = sum(a * b for a, b in zip(f, s))
        s = [a - k * b for a, b in zip(s, c)]
    return tuple(s)


def reduce_trace(E, s):
    """core.alcove_reduce, recording the sequence of reflections."""
    s = list(s)
    word = []
    m = len(s)
    while True:
        for i in range(m):
            if s[i] < 0:
                si = s[i]
                for j in range(m):
                    s[j] -= E[i][j] * si
                word.append(i)
                break
        else:
            return tuple(s), word


def twist_words():
    """The two words of simple reflections of S4.  A long word is found by reducing a power of a member of
    the line to the alcove; its linear part g is then rewritten as a short word in the simple reflections
    0..7 by sorting g(u), u = (1,...,1), back to the dominant chamber (W acts simply transitively on the
    chambers).  The checks of section4 use only the short word."""
    A, pr, marks, E, Gam = setup('E', 8)
    R = reflections(A, E, marks)
    out = {}
    for label, q0 in (('even', 2), ('odd', 3)):
        n = 24 * q0
        s = [(12 * q0 + 1) * (q0 * a + b) for a, b in zip(X24[:-1], V24[:-1])]
        red, word = reduce_trace(E, close(marks, s, n))
        z = list(apply_word(R, word, (1,) * 8))
        short = []
        while min(z) < 0:
            i = [j for j in range(8) if z[j] < 0][0]
            z = list(apply_word(R, [i], z))
            short.append(i)
        out[label] = (red, short[::-1])
    return out


def section4():
    A, pr, marks, E, Gam = setup('E', 8)
    R = reflections(A, E, marks)
    x, y, v, w = X24, Y24, V24, W24
    ok("S4: x, y have level 24 and v, v' have level 0", level(marks, x) == 24 and level(marks, y) == 24
       and level(marks, v) == 0 and level(marks, w) == 0)
    kx, ky = affine_key(pr, x, v, 24), affine_key(pr, y, w, 24)
    ok("S4: affine keys of (x, v) and (y, v') coincide (120 positive roots): x/24 + a v and y/24 + a v' are "
       "isospectral for every real a", kx == ky)
    tests = [(1, 2, 3, 4, 5, 6, 7, 8), (0, 1, 0, 0, 5, 0, 0, 2), (3, 0, 0, 1, 0, 3, 0, 3)]
    ok("S4: each of the 9 linear reflections preserves the adjoint spectrum of 3 test points modulo 97",
       all(core.spectrum_mod(pr, apply_word(R, [i], s), 97) == core.spectrum_mod(pr, s, 97)
           for i in range(9) for s in tests))
    x8, y8, v8, w8 = x[:-1], y[:-1], v[:-1], w[:-1]
    out = {'x': list(x), 'y': list(y), 'v': list(v), 'v2': list(w)}
    words = twist_words()
    for label, q0, base in (('even', 2, tuple(a + 12 * b for a, b in zip(x8, v8))),
                            ('odd', 3, tuple(13 * a + 12 * b for a, b in zip(x8, v8)))):
        red, word = words[label]
        img = apply_word(R, word, base)
        ok("S4 (%s): a word of %d simple reflections g with g(v) = v' and g(%s) = y modulo 24; hence y(a) is conjugate "
           "to x(a) t for every a, with the involution t = %s"
           % (label, len(word), "x + 12 v" if label == 'even' else "13 x + 12 v",
              "t1 = v/2" if label == 'even' else "t2 = (x + v)/2"),
           red == tuple(q0 * a + b for a, b in zip(y, w)) and len(word) <= 120 and max(word) <= 7
           and apply_word(R, word, v8) == w8
           and all((a - b) % 24 == 0 for a, b in zip(img, y8)))
        out['word_' + label] = word
    t1 = [(12 * b) % 24 for b in v8]
    t2 = [(12 * (a + b)) % 24 for a, b in zip(x8, v8)]
    x12 = [(12 * a) % 24 for a in x8]
    ok("S4: t1 = %s/24 and t2 = %s/24 are involutions different from x^12 = %s/24 and from 1; t2 = t1 x^12"
       % (t1, t2, x12), any(t1) and any(t2) and t1 != x12 and t2 != x12
       and all((a + b - c) % 24 == 0 for a, b, c in zip(t1, x12, t2)))
    direct = []
    for q in range(1, Q_DIRECT + 1):
        n = 24 * q
        xq = tuple(q * a + b for a, b in zip(x, v))
        yq = tuple(q * a + b for a, b in zip(y, w))
        pw = core.alcove_reduce(E, close(marks, [(12 * q + 1) * c for c in xq[:-1]], n))
        direct.append(min(xq) >= 0 and min(yq) >= 0 and level(marks, xq) == n and level(marks, yq) == n
                      and primitive(xq, n) and primitive(yq, n) and xq != yq
                      and core.spectrum_mod(pr, xq[:-1], n) == core.spectrum_mod(pr, yq[:-1], n) and pw == yq)
    ok("S4: for q = 1..%d the points x_q = q x + v, y_q = q y + v' are distinct classes of order 24 q with equal "
       "spectra and y_q = x_q^(12 q + 1) up to conjugacy (Galois pairs)" % Q_DIRECT, all(direct))
    orb = power_orbit(E, Gam, marks, x, 24)
    ok("S4: at a = 0 the pair is exotic: y is not conjugate to x^k for any k prime to 24 (in particular not to "
       "x^13)", y not in orb)
    out['affine_key'] = [list(c) for c in kx]
    RESULT['S4'] = out


# ----------------------------------------------------------------------------- S5
def find_twists(E, marks, x, y, n):
    """All 2-torsion points t (coordinates in {0,1}, times n/2) with x t conjugate to y."""
    h = n // 2
    hits = []
    for t in product((0, 1), repeat=len(marks)):
        s = [c + h * u for c, u in zip(x[:-1], t)]
        if core.alcove_reduce(E, close(marks, s, n)) == tuple(y):
            hits.append(list(t))
    return hits


def twist_job(args):
    n, x, y = args
    A, pr, marks, E, Gam = setup('E', 8)
    good = (level(marks, x) == n and level(marks, y) == n and primitive(x, n) and primitive(y, n)
            and min(x) >= 0 and min(y) >= 0
            and core.spectrum_mod(pr, x[:-1], n) == core.spectrum_mod(pr, y[:-1], n)
            and canon(Gam, tuple(y)) not in power_orbit(E, Gam, marks, x, n))
    hits = find_twists(E, marks, x, y, n)
    h = n // 2
    inside = [t for t in hits if all((h * a - h * b) % n == 0 for a, b in zip(x[:-1], t))]
    return n, list(x), list(y), good, hits, inside


def section5():
    d = CENSUS['E8']
    jobs = [(n, tuple(g[0]), tuple(g[1])) for n in sorted(d) for g in d[n][2]]
    with Pool(min(16, os.cpu_count() or 1)) as pool:
        res = pool.map(twist_job, jobs, chunksize=1)
    ok("S5 E8: direct recheck of the %d exotic pairs (levels, primitivity, equal spectra, y not conjugate to a "
       "power of x)" % len(res), all(r[3] for r in res) and len(res) == 23)
    ok("S5 E8: every one of the %d exotic pairs (x, y) of order <= 60 is an involution twist: y is conjugate "
       "to x t for some t with t^2 = 1; numbers of such t per pair: %s"
       % (len(res), [len(r[4]) for r in res]), all(r[4] for r in res))
    ok("S5 E8: in no case is the involution x^(n/2) among the twisting involutions",
       all(not r[5] for r in res))
    small = {}
    for name in ('G2', 'E6'):
        t, r = TYPES[name]
        A, pr, marks, E, Gam = setup(t, r)
        x, y = RESULT['S2'][name]['minimal_pair']
        hits = [list(u) for u in product((0, 1), repeat=r)
                if canon(Gam, core.alcove_reduce(E, close(marks, [c + 2 * e for c, e in zip(x[:-1], u)], 4)))
                == canon(Gam, tuple(y))]
        ok("S5 %s: the minimal pair of order 4 is also an involution twist (%d involutions t)" % (name, len(hits)),
           len(hits) > 0)
        small[name] = hits
    RESULT['S5'] = {'pairs': [{'order': r[0], 'x': r[1], 'y': r[2], 'twists': r[4]} for r in res],
                    'order4_twists': small}


def main(write=False):
    section1()
    section2()
    section3()
    section4()
    section5()
    path = os.path.join(HERE, "certificates", "expected_part3.json")
    blob = json.dumps(RESULT, indent=1, sort_keys=True)
    if write:
        with open(path, "w") as fh:
            fh.write(blob + "\n")
        print("wrote", path)
    else:
        with open(path) as fh:
            ok("certificates/expected_part3.json reproduced exactly", fh.read() == blob + "\n")
    bad = [n for n, c in CHECKS if not c]
    print("%d checks, %d failed" % (len(CHECKS), len(bad)))
    print("ALL_PASS" if not bad else "SOME_FAIL")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main(write=("--write" in sys.argv)))
