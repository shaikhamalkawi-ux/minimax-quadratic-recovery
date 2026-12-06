#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
sha256sum -c SHA256SUMS.txt
out=$(mktemp -d "${TMPDIR:-/tmp}/neclos-figures.XXXXXXXX")
python figure_sources/build_figures_editorial.py --replay . --out "$out"
python - "$out" <<'VERIFY'
import json, sys
from pathlib import Path
out=Path(sys.argv[1])
for name in ('FIGURE_FIDELITY.json','FIGURE_NUMERIC_AUDIT.json'):
    assert json.loads((out/name).read_text()) == json.loads((Path('figure_sources')/name).read_text()), name
VERIFY
manifest="$PWD/figure_sources/EXPECTED_PDF_SHA256SUMS.txt"
(cd "$out" && sha256sum -c "$manifest")
printf '\nFIGURE_REPRODUCTION: PASS\nRebuilt output: %s\n' "$out"
