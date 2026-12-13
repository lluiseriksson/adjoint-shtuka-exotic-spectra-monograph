"""Unified exact certificate driver for the monograph.

Runs the four certificate modules in order and requires every one of them to end with ALL_PASS:
  part1  rank two (G2, SO(5), PSU(3)) on the full torus, duality, first census, invariants of the minimal pairs
  part2  involutions in all simple types, infinite families in E6 and F4, census of F4, E6, E7
  part3  minimal exotic orders with uniqueness, census of E8 through order 60, the line and the involution twists
  part4  character identities in R(F4) and R(G2) (Theorem E: former Conjecture 1.1)
Each module compares its results with its own certificates/expected_partN.json.
"""
import sys
import time

import part1
import part2
import part3
import part4

PARTS = (("I", part1), ("II", part2), ("III", part3), ("IV", part4))


def main(write=False):
    total, failed, rc = 0, 0, 0
    for label, mod in PARTS:
        print("===== Part %s (%s) =====" % (label, mod.__name__), flush=True)
        t0 = time.time()
        rc |= mod.main(write=write)
        total += len(mod.CHECKS)
        failed += sum(1 for _, c in mod.CHECKS if not c)
        print("Part %s: %d checks, wall time %d s" % (label, len(mod.CHECKS), int(time.time() - t0)), flush=True)
    print("===== total =====")
    print("%d checks, %d failed" % (total, failed))
    print("ALL_PASS" if (rc == 0 and failed == 0) else "SOME_FAIL")
    return 0 if (rc == 0 and failed == 0) else 1


if __name__ == "__main__":
    sys.exit(main(write=("--write" in sys.argv)))
