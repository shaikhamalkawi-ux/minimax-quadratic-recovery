# Canonical transient-conduction numerical illustration

This companion supports the supplementary conduction illustration of the manuscript. It is a dimensionless, constant-property, source-free one-dimensional heat equation with step boundary forcing, not a calibrated tank or CFD field validation. OpenModelica 1.27.1 (DASSL) was actually executed in the original run; MATLAB was not executed. See [model and protocol](MODEL_PROTOCOL.md).

## Reproduce the displayed results

From the repository root:

```sh
python -m pip install -r conduction/inputs/python/requirements.txt
python conduction/build_conduction_figures.py
```

The original figure/recovery evaluator is unchanged. It verifies its input manifest, checks 24 sensor maxima and 32 recovery statistics, and generates two PDFs and PNGs in `conduction/figures/`. The stored [sensor trajectories](reference_figures/conduction_sensor_trajectories.pdf) and [spatial convergence and tolerance sensitivity](reference_figures/conduction_solver_convergence.pdf) are the publication vector figures. The eight recovery rows are in [native_N800_recovery_summary.csv](inputs/audit/native_N800_recovery_summary.csv). All 1,212 pair-time rows are dependent deterministic observations, not independent trials. Mean completion has the smallest median realized loss in both scenarios, but weaker worst-case guarantees. The N400 fine-grid error and the corrected DASSL tolerance 1e-6 fail their respective criteria and are retained.

The 24 native CSVs are **lossless column projections** of the archived full-field results: time and T1 through T4 only, every row (including terminal duplicates), original decimal strings. [PROJECTION_PROVENANCE.json](PROJECTION_PROVENANCE.json) gives each original and projected SHA-256 and row count. Replaying figures and the recovery table from these traces is not the full 57-check intake audit, which also needs the full native fields, command logs and private archival inputs. The first ineffective tolerance-override attempt is excluded from the corrected sensitivity data and retained in the private evidence archive. No private logs or compiled binaries are published. The displayed native runtime settings are archived records, not a new run.

For independent Python simulation, run `python conduction/inputs/python/run_benchmark.py --out /tmp/neclos-conduction-reproduction`. For native N100 rerun, copy `SlabConduction.mo` and `run_openmodelica.mos` into a clean working directory, run `omc run_openmodelica.mos`, and retain native CSVs and logs. Native execution requires an OpenModelica installation. No new engine execution is claimed by replaying this repository. All error values refer to normalized temperatures or squared normalized temperatures, not physical sensor error, energy savings or prediction of the actual hidden temperatures.

The code is publicly accessible; no additional software reuse licence is asserted. This canonical synthetic benchmark contains no third-party measured data. The repository's three original data-source licences remain separate.
