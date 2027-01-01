#!/bin/sh
# Checks of formulas and the exact tables used in the proof of Theorem 1.4. About one minute.
set -e
cd "$(dirname "$0")"
mkdir -p outputs
for f in check_identities check_sextic; do
  python3 checks/$f.py > outputs/$f.txt || { cat outputs/$f.txt; exit 1; }
  cat outputs/$f.txt
done
