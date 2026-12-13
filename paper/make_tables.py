"""Generate the tables of the paper from the certificates (cert/certificates/expected_part*.json).

  tab_e8.tex      all exotic pairs of E8 of order <= 60 (Table 4)
  tab_census.tex  census summary for the five exceptional groups (Table 2)
  tab_counts.tex  number of exotic groups per order (Table 3)
"""
import json
import os
HERE = os.path.dirname(os.path.abspath(__file__))
E = {i: json.load(open(os.path.join(HERE, "..", "cert", "certificates", "expected_part%d.json" % i))) for i in (1, 2, 3)}


def typ(comps):
    cnt = {}
    for size, norms in comps:
        cnt[size] = cnt.get(size, 0) + 1
    if not cnt:
        return "$\\emptyset$"
    return "$" + "+".join(("%d" % c if c > 1 else "") + "A_%d" % s for s, c in sorted(cnt.items(), reverse=True)) + "$"


def kac(v):
    return "$(" + ",".join(str(c) for c in v[:-1]) + ";" + str(v[-1]) + ")$"


def num(n):
    s = str(n)
    out = ""
    while len(s) > 3:
        out = "\\," + s[-3:] + out
        s = s[:-3]
    return s + out


def ints(v):
    return "$" + ",\\allowbreak ".join(str(c) for c in v) + "$" if v else "none"


# ---- Table 4: E8 pairs
rows = []
idx = {}
for p in E[3]["S5"]["pairs"]:
    n = str(p["order"])
    i = idx.get(n, 0)
    idx[n] = i + 1
    zt = E[3]["S3"]["zero_types"][n][i]
    assert E[3]["S3"]["exotic_groups"][n][i] == [p["x"], p["y"]]
    rows.append("$%s$ & %s & %s & %s & %s & $%d$\\\\" % (n, kac(p["x"]), kac(p["y"]), typ(zt[0]), typ(zt[1]), len(p["twists"])))
assert len(rows) == 23
open(os.path.join(HERE, "tab_e8.tex"), "w").write("\n".join(rows) + "\n\\bottomrule\n")

# ---- Table 2: census summary
S2, S3 = E[2]["S2"], E[3]["S2"]
data = {
    "G_2": (30, S3["G2"]["classes"], S3["G2"]["orders_with_exotic"], S3["G2"]["orders_with_galois_only"]),
    "F_4": (42, S2["F4"]["classes"], S2["F4"]["orders_with_exotic"], S2["F4"]["orders_with_galois_only"]),
    "E_6": (30, S2["E6"]["classes"], S2["E6"]["orders_with_exotic"], S2["E6"]["orders_with_galois_only"]),
    "E_7": (24, S2["E7"]["classes"], S2["E7"]["orders_with_exotic"], S2["E7"]["orders_with_galois_only"]),
    "E_8": (60, S3["E8"]["classes"], S3["E8"]["orders_with_exotic"], S3["E8"]["orders_with_galois_only"]),
}
assert S3["G2"]["max_order"] == 30 and S2["F4"]["max_order"] == 42 and S2["E6"]["max_order"] == 30
assert S2["E7"]["max_order"] == 24 and S3["E8"]["max_order"] == 60
rows = ["$%s$ & $%d$ & $%s$ & %s & %s\\\\" % (g, N, num(c), ints(ex), ints(ga)) for g, (N, c, ex, ga) in data.items()]
open(os.path.join(HERE, "tab_census.tex"), "w").write("\n".join(rows) + "\n\\bottomrule\n")

# ---- Table 3: exotic groups per order
g2 = E[1]["S5"]["G2"]
counts = {
    "G_2": {int(n): len(g2[str(n)]["exotic_groups"]) for n in g2["orders_with_exotic"]},
    "F_4": {int(k): v for k, v in S2["F4"]["exotic_group_counts"].items()},
    "E_6": {int(k): v for k, v in S2["E6"]["exotic_group_counts"].items()},
    "E_7": {int(k): v for k, v in S2["E7"]["exotic_group_counts"].items()},
    "E_8": {int(k): len(v) for k, v in E[3]["S3"]["exotic_groups"].items()},
}
assert sorted(counts["G_2"]) == S3["G2"]["orders_with_exotic"]
rows = []
for g, d in counts.items():
    rows.append("$%s$ & $%s$\\\\" % (g, ",\\allowbreak\\ ".join("%d{:}%d" % (n, d[n]) for n in sorted(d))))
open(os.path.join(HERE, "tab_counts.tex"), "w").write("\n".join(rows) + "\n\\bottomrule\n")
print("tables: 23 E8 pairs; classes", {g: v[1] for g, v in data.items()}, "exotic groups", {g: sum(d.values()) for g, d in counts.items()})
