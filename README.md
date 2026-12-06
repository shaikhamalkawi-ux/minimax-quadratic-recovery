# Minimax quadratic recovery — Neclos

Research companion to **Exact Minimax Optimization under Consistency Constraints: Sharp Bounds for Balanced Quadratic Contrasts** (scientific baseline R121; EP7 journal-facing layout).

## Interactive demonstration

Open `docs/index.html` in a browser. It is a self-contained static web application; it needs no server-side computation, account, database, external JavaScript library or user-data upload. For a hosted demonstration, deploy the `docs/` directory on GitHub Pages. The application includes a link to the [public repository](https://github.com/shaikhamalkawi-ux/minimax-quadratic-recovery) in both local and hosted use. For now, open or download the standalone HTML file from [`docs/index.html`](docs/index.html); a live site is not claimed until GitHub Pages deployment is verified.

- **Consistency cost:** observations 0 and 50 in [0,100], tolerance 900 (squared reading units). Free, convex-average and single-state optimal radii are 703.125, 833.333… and 1250. The first two classes can meet the tolerance; the third cannot. The free midpoint is not a single compatible state.
- **Minimum change:** observations 15 and 55 in [0,100], preferred missing pair (55,5), tolerance 1168.75. A minimum-change solution is (70,0), with squared change 250. The app illustrates the common-box, zero-robustness-reserve case of Proposition 3. Numerical boundary witnesses are approximate, not exact certificates.
- **Zero premium:** an example where the free and constrained radii are equal; equality does not make the canonical midpoint a compatible state.

The browser's feasibility and equality decisions use integer arithmetic for supported finite-decimal inputs. Radii, centers, weights and minimum-change coordinates are numerical. See the input restrictions and claim boundaries in the app. The example is analytic, not a new physical experiment. All inputs stay in the browser. The tool does not recover the actual hidden temperatures with a guaranteed physical error, optimize sensor networks or demonstrate energy savings. The recorded-data negative finding remains: mean completion has the smallest median realized indicator error among the fixed selectors in all five panels, despite weaker worst-case guarantees.

## Reproduction

Install the pinned Python dependencies from `requirements.txt` (original environment: Python 3.13.5), then run `bash RUN_CORE_REVIEW.sh` and `bash RUN_FIGURES.sh` separately. The wrapper verifies the immutable source hashes and compares each generated result against its archived reference. These reproduce the six supported verification stages and the six publication figures. Platform/library differences may affect byte-level numeric or figure output. The code and archived data are unchanged from the reduced research companion. The legacy raw-source/archived-witness and sharp-premium replay programs require historical dependencies that are not part of this release candidate; those results are supplied as frozen references, not claimed as fully executable here.

The new app is implemented in `model.js`; its standalone copy is embedded in `docs/index.html`. To verify the app against the frozen Python algorithms and an independent numerical polygon projection, install Node.js (tested with Node 22), then run `python tests/verify_app.py --out /tmp/neclos-app-verification.json`. Optional UI smoke test: `python tests/verify_browser.py` with Playwright and Chromium installed. The finite test output `tests/APP_NUMERICAL_VERIFICATION.json` is included. This is software verification, not new experimental validation or an independent mathematical proof.

## Data and rights

`SOURCE_PROVENANCE.md` identifies the three original public data deposits, original hashes, and attribution. The deposits specify CC BY 4.0. Original acquired files are preserved as-is; only the admitted R4 data are used from the radial archive. No restricted datasets, private manuscript archives, referee-style reports, or institutional data are included. The selected research code and demonstration are made publicly accessible at the project owner's request. No software reuse licence is asserted here; a public repository is not itself an open-source licence. Any further reuse or redistribution of the software requires the applicable rights-holder permission. The three source-data licences remain distinct from the software licence.

For citations, use the manuscript title and the original data DOIs in the provenance file. No article DOI, journal acceptance or worldwide publication priority is claimed.
