#!/usr/bin/env bash
# Re-run every verification layer of the monograph.  Usage: ./run_all.sh
#   1. exact zero-float certificate (AST audit + 142 exact checks)     cert/
#   2. pytest -W error (39 independent tests)                          tests/
#   3. Lean 4.36.0: lake build + axiom audit (105 theorems)            lean/
#   4. LaTeX: tables from the certificates, paper/main.pdf             paper/
#   5. SHA256SUMS: drift check of the deterministic files, then refresh
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1

echo "== 1. exact zero-float certificate =="
python3 cert/verify_zero_float.py > cert/final_verify.log
grep "^AST (" cert/final_verify.log
grep "^Part .* checks" cert/final_verify.log
tail -5 cert/final_verify.log
echo "PASS lines: $(grep -c '^PASS' cert/final_verify.log)   FAIL lines: $(grep -c '^FAIL' cert/final_verify.log || true)"

echo "== 2. pytest -W error =="
python3 -m pytest -W error -q -p no:cacheprovider tests | tee tests/final_pytest.log | tail -2

echo "== 3. Lean 4.36.0 =="
(cd lean
 lean --version
 python3 gen_lean.py
 lake build 2>&1 | tee final_lean.log | tail -2
 lake env lean AuditAxioms.lean > audit_axioms_output.txt
 echo "theorems audited: $(grep -c 'depends on axioms\|does not depend' audit_axioms_output.txt)"
 echo "axiom-free theorems: $(grep -c 'does not depend' audit_axioms_output.txt)"
 echo "non-standard axioms: $(grep 'depends on axioms' audit_axioms_output.txt | sed 's/.*axioms: \[//; s/\]//; s/propext//g; s/Classical.choice//g; s/Quot.sound//g; s/[ ,]//g' | grep -c . || true)"
 echo "sorry count: $(cat AdjointMonograph.lean AuditAxioms.lean $(find AdjointMonograph -name '*.lean') | grep -c 'sorry' || true)"
 echo "native_decide count: $(cat AdjointMonograph.lean AuditAxioms.lean $(find AdjointMonograph -name '*.lean') | grep -c 'native_decide' || true)")

echo "== 4. LaTeX =="
(cd paper
 python3 make_tables.py
 for i in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error main.tex > final_latex.log; done
 echo "latex warnings/overfull/underfull: $(grep -c 'LaTeX Warning\|Package .* Warning\|Overfull\|Underfull' main.log || true)"
 echo "em-dashes in title/abstract: $(sed -n '/\\title{/,/\\end{abstract}/p' main.tex | grep -c -e '---' -e '—' || true)"
 grep -o 'Output written on main.pdf ([0-9]* pages' main.log)

echo "== 5. SHA256SUMS =="
FILES=$( { echo run_all.sh; echo READY_FOR_GEMINI_REVIEW.md
  find cert tests supplement -type f ! -name '*.pyc' ! -path '*/__pycache__/*'
  find lean -type f ! -path 'lean/.lake/*'
  find paper -type f \( -name '*.tex' -o -name '*.py' -o -name 'main.pdf' -o -name 'final_latex.log' \)
  find audits -type f 2>/dev/null; } | sort -u)
if [ -f SHA256SUMS ]; then
  # files that do not depend on timings must be reproduced bit for bit
  grep -v '\.log$\|audit_axioms_output.txt$\|READY_FOR_GEMINI_REVIEW.md$' SHA256SUMS > .sha_det.tmp || true
  if sha256sum -c --quiet .sha_det.tmp; then echo "deterministic files reproduced: $(wc -l < .sha_det.tmp) of $(wc -l < .sha_det.tmp)"; else echo "SHA256 DRIFT"; rm -f .sha_det.tmp; exit 1; fi
  rm -f .sha_det.tmp
fi
sha256sum $FILES > SHA256SUMS
echo "SHA256SUMS written: $(wc -l < SHA256SUMS) files"
echo "RUN_ALL_OK"
