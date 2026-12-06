# Minimax quadratic recovery — Neclos

Research companion to **Exact Minimax Optimization under Consistency Constraints: Sharp Bounds for Balanced Quadratic Contrasts**.

## Interactive demonstration

**[Launch the interactive web application](https://shaikhamalkawi-ux.github.io/minimax-quadratic-recovery/).** The HTML + JavaScript interface runs entirely in the browser, without server-side computation, an account, a database, external JavaScript libraries or user-data upload. Python is reserved for scientific reproduction and verification. The application links back to the [public repository](https://github.com/shaikhamalkawi-ux/minimax-quadratic-recovery). For offline use, download and open [`docs/index.html`](docs/index.html) in a browser.

- **Consistency cost:** observations 0 and 50 in [0,100], tolerance 900 (squared reading units). Free, convex-average and single-state optimal radii are 703.125, 833.333… and 1250. The first two classes can meet the tolerance; the third cannot. The free midpoint is not a single compatible state.
- **Minimum change:** observations 15 and 55 in [0,100], preferred missing pair (55,5), tolerance 1168.75. A minimum-change solution is (70,0), with squared change 250. The app illustrates the common-box, zero-robustness-reserve case of Proposition 3. Numerical boundary witnesses are approximate, not exact certificates.
- **Zero premium:** an example where the free and constrained radii are equal; equality does not make the canonical midpoint a compatible state.

The browser's feasibility and equality decisions use integer arithmetic for supported finite-decimal inputs. Radii, centers, weights and minimum-change coordinates are numerical. See the input restrictions and claim boundaries in the app. The example is analytic, not a new physical experiment. All inputs stay in the browser. The tool does not recover the actual hidden temperatures with a guaranteed physical error, optimize sensor networks or demonstrate energy savings. The recorded-data negative finding remains: mean completion has the smallest median realized indicator error among the fixed selectors in all five panels, despite weaker worst-case guarantees.

## Browser interface 1.1

Choose one of the three built-in examples, or enter the two known readings, interval and tolerance. The application reports exact decimal feasibility for the three report classes, numerical minimax radii and tolerance margins, relative consistency premiums, the mean-completion reference, and numerical minimum-change results. The completion-space diagram shows numerically clipped feasible polygons; the exact decision, not the drawing, determines feasibility. The indicator tables include coordinate envelopes and within-envelope tolerance intervals. The latter do not establish joint consistency.

Export the current calculation as JSON or CSV, or print/save a PDF using the browser. Exports distinguish exact decisions from numerical witnesses, include the input values and scope, and are not physical measurement certificates. The original mathematical model is byte-identical to the previous release. The interface works on small screens and hides stale results until recalculation. No input is sent to a server.

For the v1.1 browser integration check, run `python tests/verify_ui_v11.py` with Playwright and Chromium installed (set `CHROMIUM_PATH` if required). The archived result is `tests/UI_V11_VERIFICATION.json`. This finite test checks exports, responsive rendering and new derived display calculations; it is not new scientific or field validation.

## Reproduction

Install the pinned Python dependencies from `requirements.txt` (original environment: Python 3.13.5), then run `bash RUN_CORE_REVIEW.sh` and `bash RUN_FIGURES.sh` separately. The wrapper verifies the immutable source hashes and compares each generated result against its archived reference. These reproduce the six supported verification stages and the six publication figures. Platform/library differences may affect byte-level numeric or figure output. The code and archived data are unchanged from the reduced research companion. The legacy raw-source/archived-witness and sharp-premium replay programs require historical dependencies that are not part of this release candidate; those results are supplied as frozen references, not claimed as fully executable here.

The unchanged mathematical model is implemented in `model.js`; its standalone copy is embedded in `docs/index.html`. To verify the app against the frozen Python algorithms and an independent numerical polygon projection, install Node.js (tested with Node 22), then run `python tests/verify_app.py --out /tmp/neclos-app-verification.json`. Optional UI smoke test: `python tests/verify_browser.py` with Playwright and Chromium installed. The finite test output `tests/APP_NUMERICAL_VERIFICATION.json` is included. This is software verification, not new experimental validation or an independent mathematical proof.

## Thermal-conduction numerical illustration

The [conduction companion](conduction/README.md) includes the synthetic OpenModelica sensor traces, numerical verification, original figure-generating script and publication-ready figures. It reproduces the supplementary sensor/convergence plots and recovery table from archived data. It is a numerical illustration, not field validation. MATLAB was not executed.

## Data and rights

`SOURCE_PROVENANCE.md` identifies the three original public data deposits, original hashes, and attribution. The deposits specify CC BY 4.0. Original acquired files are preserved as-is; only the admitted R4 data are used from the radial archive. No restricted datasets, private manuscript archives, referee-style reports, or institutional data are included. The selected research code and demonstration are made publicly accessible at the project owner's request. No software reuse licence is asserted here; a public repository is not itself an open-source licence. Any further reuse or redistribution of the software requires the applicable rights-holder permission. The three source-data licences remain distinct from the software licence.

For citations, use the manuscript title and the original data DOIs in the provenance file. No article DOI, journal acceptance or worldwide publication priority is claimed.
