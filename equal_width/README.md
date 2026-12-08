# Equal-width recovery: exact radius and attaining report (R125 companion)

For four intervals with a common positive half-width, the single-state radius is rational for rational endpoints. `code/equal_width.py` implements the R125 formula; `code/equal_width_witness.py` additionally returns a rational optimal indicator report and an exact algebraic attaining input. Each input coordinate is represented by a rational constant plus signed square roots; it is not a rounded estimate of the true state. The certificate verifies membership in the input box, the symbolic contrast identity, and the exact cap. This implements the witness construction in R125, rather than a new theorem or a claim about physical accuracy.

## Quick start

Python 3, standard library only for the exact radius and witness:

```sh
python code/equal_width_witness.py --demo
python code/equal_width_witness.py --input example.json
```

Use decimal or fraction strings (not JSON floats). The budget decision compares the supplied budget with the exact optimal radius. Example: on [0,1]^4 the free radius is 1/8 and the optimal single-state radius is 3/16; the certificate returns (1/16,1/16,1/16) with an exact compatible state. Unequal widths and zero widths require the general interval implementation in the parent repository.

## Recorded-data replay

Source: Rasmus Degn, Diego Araña Almeida, Henrik Kjeldsen, Jan Nielsen, Marina Casanova, Margarita Rodriguez-Garcia, Mark Søndergaard, Peter Thomas, Xin Lu, and Jose Manuel Mantilla, *Evaluation of Fibre-Optic Temperature Monitoring techniques for Thermal Energy Storage Tank application*, Zenodo V1, published 24 August 2026, https://doi.org/10.5281/zenodo.22079956 . Data license: CC BY 4.0, https://creativecommons.org/licenses/by/4.0/ . Official record and both MD5s rechecked 8 December 2026. No third-party source binary is rehosted here. Obtain `HYME.csv` (MD5 192079b910c1ab4b3ef021b14c3e7bd2) and `paper_data_CEMCIEMAT.xlsx` (MD5 c0d7ab0101e9ac37e202b947cc2c2f3e) from https://zenodo.org/records/22079956 and put the exact files in `source/`. The original protocol and source-reader implementation are preserved. The source-reported expanded uncertainties U(k=2) are conditional box half-widths, not independently justified deterministic bounds or joint coverage intervals. The 1,300 quartets arise from four profiles and are dependent. HYME is audited only. No independent true temperature validation or operational savings claim.

To regenerate outputs, work in a copy of this directory, install NumPy and SciPy, and execute:

```sh
bash RUN.sh
```

The recorded environment was Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0 (see reference/summary.json). The replay regenerates the full CSVs, the formula validation and 1,300 exact witness records. Frozen summary and QA JSON files are preserved in `reference/`; replay writes `output/` and `witness_output/`. The source and two reference CSV SHA-256 values are in `reference/REPLAY_REFERENCE_SHA256.txt`. Compare exact arithmetic decisions and source identity; numerical LP output and environment-dependent logs need not be byte-identical. Full original archived CSVs and raw files remain in the private author/reviewer companion. `verify_witness.py` compares against the regenerated specialized outputs; the frozen source CSV hashes allow a separate exact replay comparison. The two inherited core modules match the parent public revision e752243a8e29975ee34b02a29952be90b4232813. No new software reuse license is granted.
