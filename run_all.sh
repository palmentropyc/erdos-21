#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p logs

echo "Running primary verification..."
python3 verify_primary.py > logs/verify_primary.log
cat logs/verify_primary.log

echo "Running independent exact-rational verification..."
python3 verify_independent.py > logs/verify_independent.log
cat logs/verify_independent.log

echo "All checks passed."
