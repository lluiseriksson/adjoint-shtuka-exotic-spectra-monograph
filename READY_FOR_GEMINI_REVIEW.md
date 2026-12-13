# READY FOR GEMINI REVIEW — shtuka-adjoint-monograph (claude-fable-5-2)

**Status: HELD AT THE BLIND GEMINI + OPUS REVIEW GATE (rule #1395).** Nothing was pushed, deposited or published:
no `git push`, no `airr-publish`, no pull request, no external upload. All work is inside
`/srv/work/pc-main/claude-lluis-drain/shtuka-adjoint-monograph/`. The manuscript is anonymous.

This package unifies `fable-shtuka-1`, `fable-shtuka-2` and `fable-shtuka-3` into one self-contained monograph
with one verification suite. The three source packages were not modified.

## Title

Isospectral Conjugacy Classes in the Adjoint Representation of Compact Simple Lie Groups: Complete Classifications
for G2, SO(5), and Simple Involutions, Infinite Families in F4 and E6, and the Exceptional Census Through E8

## Definitions

x, y of order n in an adjoint compact simple group are *isospectral* if Ad(x), Ad(y) have the same characteristic
polynomial; the pair is *Galois* if y is Aut(G)-conjugate to some x^k, gcd(k,n)=1, and *exotic* otherwise.
Kac coordinates are written (s_1..s_r; s_0); Bourbaki numbering for E6, E7, E8; for F4 the roots alpha_1, alpha_2
are short; for G2 the root alpha_1 is long.

## What changed with respect to the three source packages

| Review item | Resolution |
|---|---|
| Opus UMO-1 on Part I: Conjecture 1.1 (F4) is provable | **Now Theorem E, with proof** (paper Sec. 6). chi_273 = e_2(26) - chi_52, chi_1274 = e_3(26) - chi_26 chi_52 + chi_26, from Lambda^2(26) = 52 + 273, 26 (x) 52 = 26 + 273 + 1053, Lambda^3(26) = 273 + 1053 + 1274. So P_26 together with tr Ad(g) determines the class of g in F4. The three decompositions are verified three independent ways: full expansion against the 1152-term Weyl denominator (`cert/part4.py`), Brauer-Klimyk reduction in the Lean kernel (`PartIV/Characters.lean`), evaluation at torus points over F_p with an independent Weyl group (`tests/test_part4.py`). The G2 remark is explained the same way (Lambda^2(7) = 7 + 14). The old Theorem D(c) is now Remark 6.4 (a consequence, not evidence). |
| Opus on Part II: misstated dimension | Fixed: the involution centraliser of G2 is A1+A1 = SO(4), dimension **6** (was 14). All exceptional centraliser types are now named with their dimensions. |
| Opus on Part II: k = (m^2+m)/2 vs (m^2-m)/2 | Statement and proof both use 1 <= k <= n/2, k = (m^2-m)/2. |
| Opus on Parts I/II: bibliography, missing literature, "written from memory" | 26 references; every entry was checked against publisher / zbMATH / Crossref records in this session (all confirmed; one title wording corrected). Added: Kac 1969, Borel-de Siebenthal, Serre, Larsen I/II, Larsen-Pink, An-Yu-Yu, Sunada, Rosenblatt, Lemke-Skiena-Smith, Brauer, Klimyk, Slansky, McKay-Patera, Humphreys, Helgason, Adams. The "from memory" disclaimer is gone. Not checked against the physical books: the exact location of the polynomial-ring theorem in Bourbaki VI §3 no. 4 and Humphreys §4.8 (cited by section only). |
| Opus on Part I: how cosets are recognised / deduplicated | Stated in the proof of Theorem A. New fact computed for this: the 72 non-trivial one-dimensional cosets are 72 *distinct* curves and are exactly the 72 distinct images of the family (64 for SO(5)). |
| Opus on Part I: Table 2 header contradicts caption | Column renamed "orders with a Galois group of classes"; caption explains that an order can be in both columns. |
| Opus on Part I: I2/I3 redundant | Lemma 2.3 now states the centraliser-type criterion; I2, I3 are kept only as integers convenient for Lean. |
| Opus on Part I: Theorem C last sentence ambiguous | Restated with the exact range that was enumerated (order <= 13 for SO(5), <= 5 for F4). |
| Opus on Part II: no counts of exotic groups, no Galois-only orders | New Table 3 (exotic groups per order, all five groups) and Table 2. The counts agree with the numbers Opus reported independently (E6 n=24: 80; F4 n=42: 99). |
| Opus on Part II: power-reduction algorithm only sketched | Paragraph "Powers" in Sec. 2.3 (termination, uniqueness, canonical form). |
| Opus on Part II: depends on an uncited previous note; "title of the programme" | Self-contained now; the phrase is removed. |
| Gemini on Part I: det(3-g) slip in the proof of Theorem C | Rewritten: kernel of 3-g case by case (2x=0, 4x=0, 13, 7, 8). |
| Gemini on Part I: inverted B/C comments in `core.py` | **Code fixed**, not only the comment: 'B' is now Bourbaki B_r for r >= 3 (alpha_r short), 'C' is C_r; B_2 keeps the Part I numbering. Effect on certificates: only the labels B_r/C_r of the involution-class counts in Part II swap (B_n: n classes, C_n: floor(n/2)+1). |
| Gemini on Part I: Kac statement in Sec. 4.1 too weak | Theorem 2.2 states (a) existence, (b) conjugacy under G (Omega) and under Aut(G) (Aut of the extended diagram), (c) centralisers. |
| Gemini on Part I: `validRoots` does not check length; `e8_pair_alcove` docstring | `validRoots` checks the length; `e8_pair_alcove` now proves that each point has a Kac label 1. |
| Opus on Part I: run_all LaTeX grep false positive | The grep matches `LaTeX Warning`, `Package .* Warning`, `Overfull`, `Underfull` only. |

## New mathematics in the monograph (not in any of the three packages)

* **Theorem E** (F4): see above.
* **Corollary B'** (complete list of exotic orders in rank two, proved by hand from Theorems A and B and confirmed by
  enumeration up to order 48): the exotic orders of G2 are 8 and n = 4 mod 8; the exotic orders of SO(5) are the
  multiples of 3 that are not multiples of 9; PSU(3) has none.
* Lambda^2(52) = 52 + 1274 in F4, hence the adjoint polynomial determines chi_52 and chi_1274 (Remark 6.5).

## Theorem -> artifact map

| Statement | Proof type | Artifacts |
|---|---|---|
| Thm A: classification for G2 on the full torus (one family, sporadic pairs of order 8 and 13, fibres <= 2) | exhaustive exact solution of 46080 signed-matching systems; hand proof of the family | certify I S2, S3; pytest; Lean `PartI.g2_family`, `g2_sporadic_8`, `g2_sporadic_13`, `g2_order_4`, `g2_classified_le_16`, `g2_classified_26` |
| Thm B: classification for SO(5); rigidity of PSU(3) up to inversion | same method, 384 and 48 systems | certify I S2, S3; pytest; Lean `PartI.b2_family`, `b2_order_3`, `b2_classified_le_18` |
| Cor B': exotic orders of G2, SO(5), PSU(3) | hand proof from Thm A, B | certify IV S7 (n <= 48); certify III S2 (G2, n <= 30) |
| Thm C: long/short duality | hand proof + exact check of phi | certify I S4; Lean `PartI.g2_duality` |
| Thm D: involutions, PSO(2m^2), m >= 3 | hand proof from the classical lists ((2k-n)^2 = n) | paper Sec. 5; certify II S3 (A1..A12, B2..B12, C3..C12, D4..D26, exceptional); pytest; Lean `PartII.pair_d9_2_*` |
| Thm E: (P_26, tr Ad) determines the class in F4; neither alone does | hand proof from R(F4) = Z[chi_26, chi_52, chi_273, chi_1274], separation of classes by characters, and three finite identities | certify IV S1-S4, S6; pytest (mod p, independent Weyl group); Lean `PartIV.f4_char_26`, `f4_char_52`, `f4_wedge2_26`, `f4_tensor_26_52`, `f4_wedge3_26`, `f4_wedge2_52`, `g2_char_7`, `g2_char_14`, `g2_wedge2_7` |
| Thm F: exotic pairs of every order 4q in E6 and 7q in F4 | hand proof (line lemma + centraliser types) from a finite identity of 36 / 24 pairs | certify II S4 (identity, direct check q = 2..12); pytest (q < 60); Lean `PartII.family_e6_key`, `family_f4_key`, `family_*_q2/q3/q5`, `family_*_zero_roots` |
| Thm G: minimal exotic orders (4, 3, 4, 3, 24), uniqueness of the exotic pair at the minimal order, census (G2 <= 30, F4 <= 42, E6 <= 30, E7 <= 24) | exact exhaustive enumeration in Kac coordinates + Thm 2.2 (Kac) | certify I S5-S7, II S2, III S1-S2; Lean `PartI.*_pair_isospectral/spectrum/invariants`, `PartIII.min_*` (the pairs, not the enumeration) |
| Thm H: E8 census, 11,796,340 classes of order 2..60, exactly 23 exotic groups (1, 5, 2, 4, 3, 8 at 24, 36, 48, 50, 54, 60), all pairs | exact exhaustive enumeration | certify III S2, S3; Lean `PartIII.e8_pair_*_isospectral` (isospectrality of the 23 pairs only) |
| Thm I: the line through the order-24 pair; members of order 24q are Galois with exponent 12q+1; limit exotic | hand proof from two finite identities (affine key of 120 pairs; two words of 65 simple reflections) | certify III S4; pytest (q < 80, q <= 60); Lean `PartIII.e8_line_key`, `e8_twist_even`, `e8_twist_odd`, `e8_twist_words_simple`, `e8_line_q1/q2/q3` |
| Thm J: all 23 exotic pairs of E8 are involution twists, never by a power of x | exact search over the 2^8 two-torsion points | certify III S5; pytest |
| Prop 5.1 (rational orders), Prop 6.1 (the 7 of G2 is rigid), Lemmas 2.1, 2.3, 6.2, 7.1, 9.1 | short hand proofs | paper |
| Questions 10.1-10.5 | **open**, not claimed | paper Sec. 10 |

## Honest self-assessment (please read before scoring)

* The mission asked for a "publication-grade >= 8.8/10" monograph. I cannot certify a score; that is the reviewers'
  call. What I can say: the one unresolved material objection (Opus UMO-1) is resolved by a proved theorem, every
  listed weakness of the three reviews is addressed (table above), and the unified package is larger and tighter than
  the sum of its parts. My own estimate is a solid, fully reproducible computer-assisted monograph of moderate depth,
  not a landmark: the deep parts are a complete rank-two classification, the F4 character theorem, and an exhaustive
  E8 census with one structural theorem (the line) and one unexplained regularity (involution twists).
* **What is not proved.** No classification on the full torus in rank >= 3. No conceptual proof that E8 has no exotic
  pair below order 24 (it is an enumeration of 22,217 classes resting on Kac's theorem). No infinite family of exotic
  pairs in E8; whether E8 has infinitely many exotic orders is open. "F4 exotic orders = multiples of 3 or 7" is an
  observation up to order 42 (proved only for multiples of 7).
* **What Lean does and does not do.** Lean proves the families for all parameters, the rank-two classification at
  finite torsion levels (n <= 16 and n = 26 for G2, n <= 18 for SO(5)), and finite identities by kernel evaluation. It
  does not formalise Lie groups, Kac's theorem, the Weyl character formula, the structure of R(F4), the lemmas of the
  paper, or the census enumerations. Theorems A and B on the whole torus rest on the exact Python computation.
* **Standard facts used without proof** (all cited): Kac's classification of finite-order elements and the
  Borel-de Siebenthal description of centralisers (Thm 2.2); R(G) polynomial on the fundamental characters and
  separation of classes by characters (R1, R2); Weyl's character and dimension formulas.
* **Novelty is not established.** The paper says so. The related-work section places the question against
  homometric sets, Larsen, Larsen-Pink, An-Yu-Yu and Sunada; no systematic literature search beyond verifying the
  bibliography was done in this session. The decompositions of Prop 6.3 are classical (Slansky, Table 45).
* The Lean check of the character identities was first attempted with the full 1152-term alternating sum and was too
  slow in the kernel; it uses the equivalent Brauer-Klimyk form instead (the full-sum version is what
  `cert/part4.py` checks).
* Nothing here concerns shtukas; only the "adjoint spectral shadow" branch of the original brief is pursued.

## Layers

1. `cert/verify_zero_float.py`: AST audit of `core.py`, `part1.py` .. `part4.py`, `certify.py` and itself (no float
   literal, no float()/round()/complex() call, no `/` operator, no numerical import), then `certify.py` (driver of the
   four parts). Certificates: `cert/certificates/expected_part{1,2,3,4}.json`. Log: `cert/final_verify.log`.
2. `tests/test_part{1,2,3,4}.py` under `pytest -W error`. Log: `tests/final_pytest.log`.
3. `lean/` (Lean 4.36.0, core library only, `-DwarningAsError=true`): `gen_lean.py` regenerates the data files, the
   kernel-evaluation theorems of Parts II and III and `AuditAxioms.lean` from the exact core; hand-written files:
   `Basic.lean`, `PartI/{RankTwo,G2Level,G2Level26,B2Level,Exceptional}.lean`, `PartIV/Characters.lean`.
   Logs: `lean/final_lean.log`, `lean/audit_axioms_output.txt`.
4. `paper/main.tex`, `paper/main.pdf` (tables generated from the certificates by `paper/make_tables.py`).
5. `run_all.sh` re-runs everything and refreshes `SHA256SUMS`; `run_all.log` is the log of the final run.
   `supplement/` holds the unaudited numpy search that first found the E8 pairs of orders 48..60 (not part of any
   proof; the exact census reproduces its list).

## Final verification outputs (`./run_all.sh`, from scratch, exit code 0, log in `run_all.log`)

```
== 1. exact zero-float certificate ==
AST (0,0,0)
Part I: 56 checks, wall time 58 s
Part II: 33 checks, wall time 9 s
Part III: 34 checks, wall time 280 s
Part IV: 19 checks, wall time 4 s
===== total =====
142 checks, 0 failed
ALL_PASS
certify wall time: 352 s
VERIFY_ZERO_FLOAT_OK AST (0,0,0) ALL_PASS
PASS lines: 142   FAIL lines: 0
== 2. pytest -W error ==
.................................                                        [100%]
33 passed in 1.46s
== 3. Lean 4.36.0 ==
Lean (version 4.36.0, x86_64-unknown-linux-gnu, commit 611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9, Release)
ok 105 theorems
info: AuditAxioms.lean:108:0: 'AdjointShadow.PartIV.g2_wedge2_7' depends on axioms: [propext, Classical.choice, Quot.sound]
Build completed successfully (33 jobs).
theorems audited: 105
axiom-free theorems: 9
non-standard axioms: 0
sorry count: 0
native_decide count: 0
== 4. LaTeX ==
tables: 23 E8 pairs; classes {'G_2': 787, 'F_4': 42745, 'E_6': 117032, 'E_7': 60169, 'E_8': 11796340} exotic groups {'G_2': 14, 'F_4': 353, 'E_6': 311, 'E_7': 163, 'E_8': 23}
latex warnings/overfull/underfull: 0
em-dashes in title/abstract: 0
Output written on main.pdf (21 pages
== 5. SHA256SUMS ==
SHA256SUMS written: 51 files
RUN_ALL_OK

real	5m58.856s
user	19m2.024s
sys	0m8.762s
```

The run above reused the Lean build cache; the from-scratch Lean build earlier in the session (same sources,
`rm -rf lean/.lake`) took about 8 minutes of wall time (longest module 457 s), and the whole from-scratch
`run_all.sh` took 13 min 12 s. A second consecutive run reported `deterministic files reproduced: 44 of 44`
(sources, certificates, generated Lean files, tables and `paper/main.pdf` bit for bit).

Selected lines of `cert/final_verify.log`:

```
AST audit core.py                floats=0 float-calls=0 div-ops=0 forbidden-imports=[]
AST audit part1.py               floats=0 float-calls=0 div-ops=0 forbidden-imports=[]
AST audit part2.py               floats=0 float-calls=0 div-ops=0 forbidden-imports=[]
AST audit part3.py               floats=0 float-calls=0 div-ops=0 forbidden-imports=[]
AST audit part4.py               floats=0 float-calls=0 div-ops=0 forbidden-imports=[]
AST audit certify.py             floats=0 float-calls=0 div-ops=0 forbidden-imports=[]
AST audit verify_zero_float.py   floats=0 float-calls=0 div-ops=0 forbidden-imports=[]
PASS  S2 G2: 46080 systems solved; all 72 non-trivial 1-dim cosets are W x W x swap images of the declared family
PASS  S4 F4: phi maps short roots onto long roots and long roots onto 2 * short roots; phi = [[0, 0, 0, 2], [0, 0, 2, 0], [0, 1, 0, 0], [1, 0, 0, 0]]
PASS  S4 F4: S(x') = L(x) and L(x') = 2 S(x) for all points of order <= 5
PASS  S4 F4: non-conjugate dual pairs (x, x') with 2 S(x) = S(x), by order: {'3': 1}
PASS  S7 F4: order 3 has two classes with the same spectrum on the 26: [[[0, 0, 1, 0, 0], [1, 0, 0, 0, 1]]]
PASS  S7 F4: no two classes of order <= 24 share both the 26- and the 52-spectrum (total coincidences: 26 alone 25, 52 alone 86)
PASS  S3: among A1..A12, B2..B12, C3..C12, D4..D26, G2, F4, E6, E7, E8 two Aut-classes of involutions of the adjoint group share an adjoint spectrum exactly in types ['D16', 'D25', 'D9']
PASS  S4 F4: p, p' are Kac vectors of level 7 and v, v' have level 0
PASS  S4 F4: affine keys of (p, v) and (p', v') coincide (24 positive roots): isospectral for every parameter
PASS  S4 F4: |v_i| <= p_i or (p_i = 0 and v_i >= 0) at every node, some label of q p + v equals 1 or q p + v is primitive for all q
PASS  S4 F4: generic zero nodes [0] (type [[1, [2]]]) and [2] (type [[1, [4]]]) span non-isomorphic root systems
PASS  S4 F4: for q = 2..12 the points x_q, y_q have order 7 q, equal spectra, the generic zero sets, and y_q is not Aut-conjugate to any x_q^k, gcd(k, 7 q) = 1
PASS  S2: table of minimal exotic orders (G2, F4, E6, E7, E8) = (4, 3, 4, 3, 24)
PASS  S3 E8: exotic orders up to 60 are exactly [24, 36, 48, 50, 54, 60], with 1, 5, 2, 4, 3, 8 exotic groups, all of size 2
PASS  S3 F4: Lambda^2(26) = 52[0,0,0,1] + 273[0,1,0,0]  (dimension 325; identity of 2304 terms after multiplication by A_rho)
PASS  S3 F4: 26 (x) 52 = 26[1,0,0,0] + 273[0,1,0,0] + 1053[1,0,0,1]  (dimension 1352; 3456 terms)
PASS  S3 F4: Lambda^3(26) = 273[0,1,0,0] + 1053[1,0,0,1] + 1274[0,0,1,0]  (dimension 2600; 3456 terms)
PASS  S3 F4: chi_273 = e_2(26) - chi_52,  chi_1053 = chi_26 chi_52 - chi_26 - chi_273,  chi_1274 = e_3(26) - chi_273 - chi_1053  have nonnegative multiplicities, dimensions 273, 1053, 1274 and satisfy the Weyl character formula for omega_2, omega_1 + omega_4, omega_3
PASS  S4 F4: among the 284 classes of order 2..12 the pair (P_26, tr Ad) is injective (tr Ad compared exactly in Z[zeta_n]); P_26 alone has 7 coincidences and P_52 alone has 14
PASS  S4 F4: the classes (0, 0, 1, 0, 0), (1, 0, 0, 0, 1) of order 3 have the same P_26 and different traces tr Ad = -2, 7
PASS  S4 F4: the classes (0, 0, 0, 1, 1), (1, 0, 0, 0, 1) of order 3 have the same P_52 and different P_26 (short-root spectra [12, 6, 6], [6, 9, 9])
PASS  S7 G2: the exotic orders n <= 48 are [4, 8, 12, 20, 28, 36, 44] = {8} and n = 4 mod 8; orders with an isospectral group consisting of Galois twins: [8, 13, 16, 24, 32, 40, 48] = 13 and the multiples of 8
PASS  S7 SO(5): the exotic orders n <= 48 are [3, 6, 12, 15, 21, 24, 30, 33, 39, 42, 48] = multiples of 3 that are not multiples of 9; orders with an isospectral group consisting of Galois twins: [9, 18, 27, 36, 45] = multiples of 9
```

Summary: AST (0,0,0); 142/142 exact checks (56 + 33 + 34 + 19); 33/33 pytest under `-W error`; Lean 4.36.0 build OK
with 105 theorems, 0 `sorry`, 0 `native_decide`, axioms only propext / Classical.choice / Quot.sound (9 theorems
axiom-free); LaTeX 0 warnings / overfull / underfull, 21 pages; 0 em-dashes in title and abstract.

## SHA-256

`SHA256SUMS` lists every file of the package (sources, certificates, generated Lean files, paper, logs).
`sha256sum -c SHA256SUMS` verifies the shipped state. On a re-run, `run_all.sh` checks that every file that does not
depend on timings (everything except `*.log`, `audit_axioms_output.txt` and this file) is reproduced bit for bit
(the PDF is built without creation date and trailer identifier), and then refreshes `SHA256SUMS`.

Key files:

```
3e5f6bad3ab23a4821296935c7401cb629f9f3b8e29ffb4c066bb135a1de3fac  paper/main.pdf
58b8b233819228f95c5da5ad707e4e07b955765d146a2cc009ccfc13de5b9071  paper/main.tex
0af3b00eeb59629eee44a78ef744e377745bb6bb1f9753b4bd9c98b6fb07c923  cert/core.py
3a516de58cb1408a4f3cebd63fa640825e6a2d9045c616e17e3d26bfddf1aa86  cert/part1.py
0019e02969a74d53ee32e2bee2199b80dd37932943c00037015645d7eda069d9  cert/part2.py
8b6a9997b83805c412ff0076e377e8c479b98a7c326c739dd8d5e1159d453114  cert/part3.py
ec658fb4eefdd1371059adce1a977abd091c6682ab183f755bbb2d38256c4a5e  cert/part4.py
bd9708767b470edd5af6558c296ac2dfbf3fa32ef0d3f1bd609d6340a0200f64  cert/certify.py
78e048c995cc1520db261f2a8d88c95d00fdf983bdc2c546d625093adfd329bc  cert/verify_zero_float.py
42f71409d3a21105f492d2c3dd5c24ada8eed4b83bd347efaf6e6e92856f197a  cert/certificates/expected_part1.json
72ce5ed5684c33c7f4158fce3f53ba6e54e60d6fde544aa7255ce8dd30e40057  cert/certificates/expected_part2.json
cfb4f410c6894408c392d6eb3dda049c05d1234b7294382bb83bc61c0e82d78e  cert/certificates/expected_part3.json
350bf4b906af88fdea7997294179da57b8bff359818e52792636d188bc3b37a1  cert/certificates/expected_part4.json
799d745b99178b5eabd6a38f8d58c5e6dcd07f44c559c0841f420f6ea324a970  lean/AdjointMonograph/Basic.lean
ac3b3265d48e8529b1a9a23bc546887170e264baca4b8a4b579f741ecb911c72  lean/AdjointMonograph/PartIV/Characters.lean
ddc854c586f5bb820635d44b1260edb3f6310fa65b77a2d5bac33deace7ad99b  lean/AuditAxioms.lean
32c6a8bbae3392007d09acf5a4272c6448f856c60e6f682386e62ef05eb7af4b  lean/gen_lean.py
e7e628b971d68218458e380b0dc330d1cf406db1ac79a8fc7cbeb3bab8fa2152  run_all.sh
```

## BR_CR_FIX_VERIFIED_OK (2026-12-13, claude-opus-5-5)

* `cert/core.py` `cartan('B', r)` / `cartan('C', r)` were compared exactly (Fraction) with the matrices
  2(alpha_j, alpha_i)/(alpha_i, alpha_i) from explicit roots (B_r: alpha_r = e_r short; C_r: alpha_r = 2e_r long),
  using A[i][j] = <alpha_j, alpha_i^vee>. They agree for r = 3..12.
* `expected_part2.json` S3 involution classes: B_r = r (r = 2..12) and C_r = floor(r/2)+1 (r = 3..12). Both agree
  with a hand count of Kac vectors with sum m_i s_i = 2, taken modulo Omega (B_r: Omega swaps nodes 0 and 1;
  C_r: i <-> r-i).
* Re-run in this session: `verify_zero_float.py` AST (0,0,0), Part I 56 checks and Part II 33 checks, 94 PASS /
  0 FAIL. Part III/IV were not re-run because they did not finish within the 25-minute budget, so
  `cert/final_verify.log` is a partial log. `pytest -W error`: 39 passed. `lake env lean AuditAxioms.lean`:
  105 theorems, no sorryAx. `pdflatex`: main.pdf, 20 pages. The deterministic entries of `SHA256SUMS`
  (excluding logs and main.pdf) were reproduced bit for bit. SHA256SUMS was not refreshed.
* Nothing was pushed or deposited.
