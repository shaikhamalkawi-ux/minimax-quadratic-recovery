#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
sha256sum -c SHA256SUMS.txt
out=$(mktemp -d "${TMPDIR:-/tmp}/neclos-review.XXXXXXXX")
printf 'New results: %s\n' "$out"
python code/exact_fiber_oracle.py --out "$out/exact_fiber_oracle.json"
cmp results/exact_fiber_oracle.json "$out/exact_fiber_oracle.json"
python code/independent_review.py . > "$out/independent_review.json"
cmp results/independent_review.json "$out/independent_review.json"
python code/verify_interface.py > "$out/interface_audit.json"
cmp results/interface_audit.json "$out/interface_audit.json"
python code/verify_convex_exact.py --out "$out/convex_exact.json"
cmp results/convex_exact.json "$out/convex_exact.json"
python code/mixed_realized_replay.py "$out/mixed_realized"
for f in mixed_realized_by_run.csv mixed_realized_pooled.csv mixed_realized_audit.json; do cmp "results/mixed_realized/$f" "$out/mixed_realized/$f"; done
python make_lp_input.py "$out/lp_input.zip"
python code/check_convex_relaxation.py "$out/lp_input.zip" "$out/convex_replay"
for f in recorded_by_run.csv recorded_pooled.csv; do cmp "results/convex_replay/$f" "$out/convex_replay/$f"; done
python compare_lp_audit.py results/convex_replay/audit.json "$out/convex_replay/audit.json"
printf '\nCORE_REVIEW_REPLAY: PASS\n'
