# Sharp general-interval consistency bounds — R124

Author-review scientific companion for the four-coordinate, three balanced squared contrast, maximum-norm model. R123 code and input data are preserved. The manuscript proves the sharp bounds R_mix/R_f <= 4/3 and R_c/R_f <= 9/5 for any nonempty interval box with R_f>0, including arbitrary finite endpoints and degeneracies. The single-state equality criterion and the strict result for positive widths are proved in Theorem 4. The 4/3 convex bound is established mathematics; the within-family attainment is the specialization. No full arbitrary-box mixed radius formula, higher-dimensional contrast generalization or independent field calibration is asserted.

## Reproduce

Use Python 3.13.5 (recorded benchmark), install `numpy==2.3.5`, `scipy==1.17.0`, `sympy==1.14.0`. Run from repository root:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python general_interval_bounds/verify_sharp_and_benchmark.py /tmp/r124-replay
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python general_interval_bounds/verify_equality_and_bracket.py /tmp/r124-replay/equality_audit.json
python general_interval_bounds/compare_replay.py /tmp/r124-replay
```

`output/benchmark.json`, `output/ordinary_queries.csv` and `output/equality_audit.json` preserve the actual reference run. Timings are intentionally not expected to reproduce byte-for-byte. Comparisons exclude timing, environment, and small floating cap-residual differences; exact labels, inputs, branch counts, stress outcomes and exact brackets are checked. The fixed protocol was recorded before the first benchmark. Equality/scale/bracket checks were a separately added post-proof audit, not used to tune timing. `sharp_bracket.py` provides the improved exact radius bracket; the original `interval_observations/interval_recovery.py` is unchanged. The browser application still implements the original two-exact-reading model. No new field data or native thermal simulation was run.

Public R123 companion is pinned at https://github.com/shaikhamalkawi-ux/minimax-quadratic-recovery/tree/690629dfbea1dec66674896fcb46a80c711af769 . The current companion includes the general-interval results for author review; no new software rights are granted. The archive is not proof of submission or all-author approval. The protocol records the pre-proof benchmark design; its then-open equality question is resolved by Theorem 4 and the separate post-proof equality audit.
