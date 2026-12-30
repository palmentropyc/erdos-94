#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p logs

python3 verify_all.py > logs/verify_all.log 2>&1
cat logs/verify_all.log

python3 verify_independent.py > logs/verify_independent.log 2>&1
cat logs/verify_independent.log

echo "run_all.sh: ALL VERIFICATIONS PASSED."
