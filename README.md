# Sharp Minimax Bounds for Consistent Recovery of Balanced Quadratic Contrasts

Neclos research companion: analytical recovery bounds, numerical verification, public data, and an interactive common-box demonstration.


## General-interval sharp bounds

The additional `general_interval_bounds/` directory contains the proved sharp general-interval bounds, exact-bracket wrapper and complete benchmark replay. The earlier statement that the single-state general-interval sharp ratio is not supplied describes the historical R123 module only; R124 proves 9/5 and its full equality criterion. The general mixed-to-free sharp ratio is 4/3; an arbitrary-box mixed-radius formula is still not supplied. See `general_interval_bounds/README.md`. The earlier public R123 snapshot remains available at commit `690629dfbea1dec66674896fcb46a80c711af769`. The browser model is unchanged.

## Interactive demonstration

**[Launch the interactive web application](https://shaikhamalkawi-ux.github.io/minimax-quadratic-recovery/).** The HTML + JavaScript interface runs entirely in the browser, without server-side computation, an account, a database, external JavaScript libraries or user-data upload. Python is reserved for scientific reproduction and verification. The application links back to the [public repository](https://github.com/shaikhamalkawi-ux/minimax-quadratic-recovery). For offline use, download and open [`docs/index.html`](docs/index.html) in a browser.

- **Consistency cost:** observations 0 and 50 in [0,100], tolerance 900 (squared reading units). Free, convex-average and single-state optimal radii are 703.125, 833.333… and 1250. The first two classes can meet the tolerance; the third cannot. The free midpoint is not a single compatible state.
- **Minimum change:** observations 15 and 55 in [0,100], preferred missing pair (55,5), tolerance 1168.75. A minimum-change solution is (70,0), with squared change 250. The app illustrates the common-box, zero-robustness-reserve minimum-change construction. Numerical boundary witnesses are approximate, not exact certificates.
- **Zero premium:** an example where the free and constrained radii are equal; equality does not make the canonical midpoint a compatible state.

The browser's feasibility and equality decisions use integer arithmetic for supported finite-decimal inputs. Radii, centers, weights and minimum-change coordinates are numerical. See the input restrictions and claim boundaries in the app. The example is analytic, not a new physical experiment. All inputs stay in the browser. The tool does not recover the actual hidden temperatures with a guaranteed physical error, optimize sensor networks or demonstrate energy savings. The recorded-data negative finding remains: mean completion has the smallest median realized indicator error among the fixed selectors in all five panels, despite weaker worst-case guarantees.

## Browser interface 1.1

Choose one of the three built-in examples, or enter the two known readings, interval and tolerance. The application reports exact decimal feasibility for the three report classes, numerical minimax radii and tolerance margins, relative consistency premiums, the mean-completion reference, and numerical minimum-change results. The completion-space diagram shows numerically clipped feasible polygons; the exact decision, not the drawing, determines feasibility. The indicator tables include coordinate envelopes and within-envelope tolerance intervals. The latter do not establish joint consistency.

Export the current calculation as JSON or CSV, or print/save a PDF using the browser. Exports distinguish exact decisions from numerical witnesses, include the input values and scope, and are not physical measurement certificates. The original mathematical model is byte-identical to the previous release. The interface works on small screens and hides stale results until recalculation. No input is sent to a server.

For the v1.1 browser integration check, run `python tests/verify_ui_v11.py` with Playwright and Chromium installed (set `CHROMIUM_PATH` if required). The archived result is `tests/UI_V11_VERIFICATION.json`. This finite test checks exports, responsive rendering and new derived display calculations; it is not new scientific or field validation.

## Reproduction

Install the pinned Python dependencies from `requirements.txt` (the inherited reference environment used Python 3.13.5):

```bash
python -m pip install -r requirements.txt
bash RUN_CORE_REVIEW.sh
```

`RUN_CORE_REVIEW.sh` reproduces the six supported verification stages. The frozen `bash RUN_FIGURES.sh` path still reproduces its **six historical figures** and checks their archived audits and PDF hashes.

For the **current nine publication figures**—main F1–3 and supplementary S1–6—use the complete [publication figure companion](publication_figures/README.md):

```bash
python publication_figures/build_all.py --out ./rebuilt_publication_figures
```

This wrapper combines the inherited six-figure generator, reporting workflow, and two conduction figures. It verifies archived input identity, checks the plotted calculations, and records PDF hashes and the figure map. Add `--strict-pdf-hashes` to require byte-identical reference PDFs; platform, library, and font differences may affect those bytes. The conduction portion replays archived native outputs and evaluates the analytical reference; it does not rerun OpenModelica, DASSL, MATLAB, or Python BDF simulations.

The inherited model algorithms and recorded inputs are preserved. The legacy raw-source/archived-witness and sharp-premium replay programs require historical dependencies that are not part of this companion; those results remain frozen references, not a claim that every historical pipeline is executable here.

The unchanged mathematical model is implemented in `model.js`; its standalone copy is embedded in `docs/index.html`. To verify the app against the frozen Python algorithms and an independent numerical polygon projection, install Node.js (tested with Node 22), then run `python tests/verify_app.py --out /tmp/neclos-app-verification.json`. Optional UI smoke test: `python tests/verify_browser.py` with Playwright and Chromium installed. The finite test output `tests/APP_NUMERICAL_VERIFICATION.json` is included. This is software verification, not new experimental validation or an independent mathematical proof.


## Interval observations

The separate [interval-observations module](interval_observations/README.md) tests whether one state in a four-coordinate interval box can meet a requested maximum-component error for the three balanced squared contrasts. It covers exact, missing, and interval-valued readings. Signed contrast bands reduce feasibility to nine fixed directions; the implementation uses exact rational comparisons and returns a certified bracket for the single-state radius.

```bash
python interval_observations/interval_recovery.py --demo
python interval_observations/interval_recovery.py \
  --input interval_observations/example_intervals.json --bits 40
python -m pip install -r interval_observations/requirements-verification.txt
python interval_observations/verify_interval_recovery.py \
  --out interval_validation.json
```

Use decimal or fractional strings in JSON for exact input values. The saved validation is finite software verification against independent linear programming and known special cases; it is not a substitute for the accompanying proof. The module supplies exact feasibility decisions and radius brackets, not an exact reconstruction of the unknown true state. The browser application retains its original two-exact-reading common-box model.

The analytical interval extension also identifies a sharp limit to the old mixed/free premium. For the family `K_delta = {0} × [(1/2-delta)G, (1/2+delta)G] × [0,G]^2`, with `0 <= delta <= 1/2`, the radii are `R_f = G^2(3/2+delta)^2/32` and `R_mix = G^2(1+2delta)/12`. Their ratio increases from `32/27` to `4/3`. Thus the exact-reading constant must not be applied unchanged to uncertain observations. This is an analytical result for the stated family, not a new experiment or a guarantee for every uncertainty model.

## Thermal-conduction numerical illustration

The [conduction companion](conduction/README.md) includes the synthetic OpenModelica sensor traces, numerical verification, original figure-generating script and publication-ready figures. It reproduces the sensor/convergence plots and recovery table from archived data. The current supplementary S5–S6 presentation is rebuilt by `publication_figures/build_all.py`. It is a numerical illustration, not field validation. MATLAB was not executed.

## Data and rights

`SOURCE_PROVENANCE.md` identifies the three original public data deposits, original hashes, and attribution. The deposits specify CC BY 4.0. Original acquired files are preserved as-is; only the admitted R4 data are used from the radial archive. No restricted datasets, private manuscript archives, referee-style reports, or institutional data are included. The selected research code and demonstration are made publicly accessible at the project owner's request. No software reuse licence is asserted here; a public repository is not itself an open-source licence. Any further reuse or redistribution of the software requires the applicable rights-holder permission. The three source-data licences remain distinct from the software licence.

For citations, use the manuscript title and the original data DOIs in the provenance file. No article DOI, journal acceptance or worldwide publication priority is claimed.


## Equal-width exact recovery (R125)

See [equal_width](equal_width/README.md) for the closed-form radius, exact attaining-state certificate, conditional CIEMAT replay, source attribution and verification. The existing browser demonstration retains the two-exact-reading model.


## R125 practical Excel interface

[Open the Excel-enabled browser tool](https://shaikhamalkawi-ux.github.io/minimax-quadratic-recovery/excel.html). The new standalone page contains a populated .xlsx example download, batch import, exact feasibility decisions, result .xlsx export, and exact certificate JSON. The original two-exact-reading app remains available. Data are processed locally; use the Inputs template, not arbitrary spreadsheets. CIEMAT example excerpts are attributed in the workbook to Degn et al., Zenodo 22079956 V1, CC BY 4.0; the tolerances are illustrative. Bounds are user assumptions, not verified physical limits. General unequal intervals give a decision and bracket, not an exact state witness. No new software reuse licence is granted.

### Original-input replay

After analysis, use **Download original input (.xlsx)** to save the original uploaded workbook byte-for-byte, including invalid cells. For a repeat analysis, upload that workbook rather than the results report, which can exceed the 10 MiB (10,485,760-byte) input limit. The 5,000-row limit is unchanged. The exact calculation engine and Excel parser/writer are unchanged. Local Chromium regression testing passed 18 checks, including a byte-exact 5,000-row synthetic replay; this is not an independent hosted-site, human-user or field validation.
