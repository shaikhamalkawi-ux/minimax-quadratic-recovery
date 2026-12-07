# Current publication figures

This directory rebuilds the **nine figures** in the focused manuscript,
*Sharp Minimax Bounds for Consistent Recovery of Balanced Quadratic Contrasts*:
three main figures and six supplementary figures. It contains the complete
inherited publication generators and their two presentation helpers. The
numerical inputs remain in the repository's `code/`, `results/`, `source/`, and
`conduction/` directories.

## Rebuild all nine figures

From the repository root, using the pinned packages in `requirements.txt`:

```bash
python -m pip install -r requirements.txt
python publication_figures/build_all.py --out ./rebuilt_publication_figures
```

The output directory is chosen by the user. The wrapper can also be called
from any working directory with an explicit repository root:

```bash
python /path/to/repository/publication_figures/build_all.py \
  --repo /path/to/repository \
  --out /path/to/output
```

Add `--strict-pdf-hashes` to require byte-for-byte agreement with the archived
publication PDFs. The wrapper always verifies the required archived input
hashes, runs the inherited mathematical/plot checks, and reports the PDF
hash comparison in `PUBLICATION_FIGURE_BUILD.json`. Default mode reports
environment-dependent PDF byte differences without treating them as a failed
scientific check. The pinned Matplotlib and font environment matters for exact
PDF bytes.

## Figure map and sources

| Current location | Output PDF | Generator and source |
|---|---|---|
| Main F1 | `consistency_geometry.pdf` | `build_figures_editorial.py`; exact radius formulas and analytical attainment loci |
| Main F2 | `three_state_geometry.pdf` | `build_figures_editorial.py`; the exact three-state construction |
| Main F3 | `error_guarantee_comparison.pdf` | `build_figures_editorial.py`; the unrounded five-panel ledger in `results/mixed_realized/mixed_realized_pooled.csv` |
| Supplement S1 | `scalar_envelope.pdf` | `build_figures_editorial.py`; the analytical edge-midpoint example |
| Supplement S2 | `packed_bed_application.pdf` | `build_figures_editorial.py`; the original measured row in the public horizontal packed-bed archive |
| Supplement S3 | `minimum_change_geometry.pdf` | `build_figures_editorial.py`; the exact rational minimum-change example |
| Supplement S4 | `reporting_workflow.pdf` | `build_workflow.py`; the existing retain–repair–continue rule |
| Supplement S5 | `conduction_sensor_trajectories.pdf` | `build_conduction_ep2.py`; archived analytical curves and native N100 CSV samples |
| Supplement S6 | `conduction_solver_convergence.pdf` | `build_conduction_ep2.py`; archived mesh and tolerance audit values checked against native CSVs |

The six-figure generator retains its original internal audit keys
(`figure1`, `figure2`, `figure3`, `figureS1`, `figureS2`, `figureS3`). Those keys
describe its historical construction order; the table above gives the current
manuscript numbering. The layout move changes neither plotted data nor the
scientific interpretation.

The wrapper writes the nine PDFs, two conduction PNG previews, the inherited
scientific-artist and numerical audits, an archived-data replay audit, a build
summary, and three build logs into the requested output directory. Logs are
generated locally and are not reference inputs.

## Provenance and limits

`SOURCE_PROVENANCE.json` records hashes for the supplied R122-EP5 generator
sources and for the repository-ready copies. The only inherited generator
change is to give the conduction script explicit `--repo` and `--out`
arguments. Its formulas, checks, labels, plotting choices, and archived inputs
are unchanged. The other four supplied Python sources are byte-identical.
`INPUT_SHA256SUMS.txt` pins the repository inputs used by the wrapper;
`conduction/INPUT_MANIFEST.json` additionally pins the complete conduction
input set. `REFERENCE_PDF_SHA256SUMS.txt` identifies the nine publication PDFs.

This workflow reads archived native outputs and replays 24 plotted maxima
checks plus 32 N800 recovery statistics. It evaluates the analytical reference
formula, but does not launch OpenModelica, DASSL, MATLAB, or a Python BDF
simulation. The conduction figures retain the failed coarse-grid and loose
tolerance evidence. MATLAB was not executed in the inherited study.

The older root command `bash RUN_FIGURES.sh` remains the frozen **six-figure**
reproduction path. It does not generate the workflow or the two conduction
figures and does not replace this nine-figure wrapper. The historical replay
dependency limitations described in the root README still apply.

These scripts support reproducible figures. They do not add experimental
evidence, establish improved typical prediction, or change the browser model.
Source-data rights and the existing absence of a software reuse licence remain
as described in the root README.
