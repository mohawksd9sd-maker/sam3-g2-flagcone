#!/bin/bash
# Runs checks/kcheck.py for k = $@ in order and appends each result to note 169.
# Stops if a k exceeds KTIMEOUT seconds (default 40 min). Run from anywhere; paths are relative to the repository root.
cd "$(dirname "$0")/.."
for k in "$@"; do
  echo "=== k=$k start $(date)"
  if ! timeout ${KTIMEOUT:-2400} .venv/bin/python checks/kcheck.py $k > results/log_k$k.txt 2>&1; then echo "k=$k FAILED or TIMED OUT $(date)"; tail -5 results/log_k$k.txt; exit 1; fi
  .venv/bin/python checks/append169.py $k
  echo "=== k=$k done $(date) $(tail -1 results/log_k$k.txt)"
done
