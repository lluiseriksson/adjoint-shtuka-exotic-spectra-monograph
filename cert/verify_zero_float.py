"""Zero-float verifier: (1) AST audit of the trusted files, (2) full exact certificate run.

AST audit counts, in core.py, part1.py .. part4.py, certify.py and this file:
  float/complex literals, calls to float()/round()/complex() (as a name or as an attribute), uses of the '/' operator
  (BinOp Div / AugAssign Div); imports of float libraries are forbidden.
Required: AST = (0, 0, 0), no forbidden imports, and certify.main() must end with ALL_PASS.
"""
import ast
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
TRUSTED = ["core.py", "part1.py", "part2.py", "part3.py", "part4.py", "certify.py", "verify_zero_float.py"]
FORBIDDEN = {"math", "cmath", "numpy", "mpmath", "decimal", "scipy", "sympy", "statistics", "random"}


def audit(path):
    with open(path, encoding="utf-8") as fh:
        tree = ast.parse(fh.read(), filename=path)
    n_float, n_calls, n_div, bad_imports = 0, 0, 0, []
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            n_float += 1
        elif isinstance(node, ast.Call) and (
                (isinstance(node.func, ast.Name) and node.func.id in ("float", "round", "complex"))
                or (isinstance(node.func, ast.Attribute) and node.func.attr in ("float", "round", "complex", "sqrt"))):
            n_calls += 1
        elif isinstance(node, (ast.BinOp, ast.AugAssign)) and isinstance(node.op, ast.Div):
            n_div += 1
        elif isinstance(node, ast.Import):
            for a in node.names:
                if a.name.split(".")[0] in FORBIDDEN:
                    bad_imports.append(a.name)
        elif isinstance(node, ast.ImportFrom):
            if node.module and node.module.split(".")[0] in FORBIDDEN:
                bad_imports.append(node.module)
    return n_float, n_calls, n_div, bad_imports


def audit_all():
    tot = [0, 0, 0]
    bad = []
    for f in TRUSTED:
        a = audit(os.path.join(HERE, f))
        print("AST audit %-22s floats=%d float-calls=%d div-ops=%d forbidden-imports=%s" % (f, a[0], a[1], a[2], a[3]))
        tot = [tot[i] + a[i] for i in range(3)]
        bad += a[3]
    return tuple(tot), bad


def main():
    tot, bad = audit_all()
    print("AST (%d,%d,%d)" % tot)
    if tot != (0, 0, 0) or bad:
        print("FAIL: AST audit")
        return 1
    sys.path.insert(0, HERE)
    import certify
    t0 = time.time()
    rc = certify.main()
    print("certify wall time: %d s" % int(time.time() - t0))
    if rc != 0:
        print("FAIL: certify")
        return 1
    print("VERIFY_ZERO_FLOAT_OK AST (0,0,0) ALL_PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
