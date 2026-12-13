# Isospectral Conjugacy Classes in the Adjoint Representation of Compact Simple Lie Groups

**Complete classifications for G2, SO(5), and simple involutions, infinite families in F4 and E6, and the exceptional census through E8**

Lluís Eriksson (Independent Researcher, Östersund, Sweden; `editor@airr.science`)

Manuscript: [`paper/main.pdf`](paper/main.pdf) (21 pages, A4). Code, tests and Lean sources: MIT (see `LICENSE`).

## Question

When does the characteristic polynomial of Ad(g) fail to determine the conjugacy class of a finite-order element g
of a compact simple group of adjoint type? Two isospectral elements form an *exotic* pair if neither is conjugate,
even under outer automorphisms, to a power of the other.

## Main results

* **A, B, B′.** All isospectral pairs on the whole maximal torus of G2, SO(5) and PSU(3). The exotic orders are 8
  and n ≡ 4 (mod 8) for G2, and the multiples of 3 not divisible by 9 for SO(5).
* **C.** A long/short root duality explains the sporadic G2 pairs (orders 8 and 13).
* **D.** Isospectral involutions that are not Aut-conjugate exist in exactly one family of simple groups,
  PSO(2m²) with m ≥ 3.
* **E.** In F4, (P²⁶_g, tr Ad(g)) determines the conjugacy class, although neither invariant does alone.
* **F.** Exotic pairs of every order 4q in E6 and every order 7q in F4.
* **G, H, I, J.** Exact Kac-coordinate census: the minimal exotic orders are 4, 3, 4, 3, 24 for G2, F4, E6, E7, E8.
  E8 has 23 exotic pairs of order ≤ 60 among 11,796,340 classes, all of them involution twists. The order-24 pair
  is the limit of a line of Galois pairs with unbounded exponent.

## Verification

| Layer | Where | Result |
| --- | --- | --- |
| Exact zero-float certificate | `cert/verify_zero_float.py` | AST audit (0,0,0): no float operations; 142/142 exact checks pass (`cert/final_verify.log`) |
| Independent tests | `tests/` | 39/39 `pytest -W error` (`tests/final_pytest.log`) |
| Lean 4.36.0 | `lean/` | 105 theorems; 0 `sorry`, 0 `native_decide`; standard axioms only (`lean/audit_axioms_output.txt`) |
| LaTeX | `paper/` | 21 pages, 0 warnings, 0 overfull/underfull boxes, byte-reproducible PDF |
| Manifest | `SHA256SUMS` | 53 files, `sha256sum --strict -c SHA256SUMS` passes |

`./run_all.sh` re-runs every layer. The full E8 census in the certificate takes about 25 minutes of wall time on
16 cores; Part III dominates. `supplement/` holds the unaudited 64-bit search that first found the E8 pairs of
orders 48 to 60. It is not used in any proof.

## Blind review (ARR-ASSESS-2.0)

| Reviewer | Verdict | Score | Unresolved material objections |
| --- | --- | --- | --- |
| Google / gemini-4-neon | accept | 9.00/10 | 0 |
| Anthropic / claude-opus-5-5 | accept with minor revisions | 7.50/10 | 0 |

Both reviews are in `audits/`. The reviewers worked from an anonymous manuscript. Post-review edits added the
author line and an availability paragraph, replaced math-italic SO(5)/PSO by upright macros in the title,
abstract and the heading of Theorem B, and tightened one sentence in Section 1.6. No statement, proof, table or
computation changed. Only the three `paper/` entries of `SHA256SUMS` were updated.

## Archive

Archived on the AIRR sovereign registry at <https://airr.science>.
