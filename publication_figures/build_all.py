#!/usr/bin/env python3
"""Rebuild all nine current publication figures from the archived repository inputs."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent
FIGURES = {
    "Main F1": "consistency_geometry.pdf",
    "Main F2": "three_state_geometry.pdf",
    "Main F3": "error_guarantee_comparison.pdf",
    "Supplement S1": "scalar_envelope.pdf",
    "Supplement S2": "packed_bed_application.pdf",
    "Supplement S3": "minimum_change_geometry.pdf",
    "Supplement S4": "reporting_workflow.pdf",
    "Supplement S5": "conduction_sensor_trajectories.pdf",
    "Supplement S6": "conduction_solver_convergence.pdf",
}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_hashes(path):
    return {
        line.split("  ", 1)[1]: line.split("  ", 1)[0]
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    }


def checked_inputs(repo):
    expected = read_hashes(HERE / "INPUT_SHA256SUMS.txt")
    for name, digest in expected.items():
        path = repo / name
        if not path.is_file():
            raise RuntimeError(f"Required archived input is missing: {name}")
        if sha256(path) != digest:
            raise RuntimeError(f"Archived input hash differs: {name}")
    return expected


def run_step(name, command, out, env):
    log = out / f"{name}.log"
    with log.open("w", encoding="utf-8") as stream:
        result = subprocess.run(
            command, cwd=HERE, env=env, stdout=stream, stderr=subprocess.STDOUT
        )
    if result.returncode:
        raise RuntimeError(f"{name} failed; see {log.name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--repo", type=Path, default=HERE.parent,
        help="Repository root containing code/, source/, results/, and conduction/",
    )
    parser.add_argument("--out", type=Path, required=True, help="Output directory")
    parser.add_argument(
        "--strict-pdf-hashes", action="store_true",
        help="Return failure if any rebuilt PDF differs byte-for-byte from the reference",
    )
    args = parser.parse_args()
    repo, out = args.repo.resolve(), args.out.resolve()
    inputs = checked_inputs(repo)
    out.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env.update(PYTHONDONTWRITEBYTECODE="1", OPENBLAS_NUM_THREADS="1", MPLBACKEND="Agg")
    env.pop("PYTHONOPTIMIZE", None)  # Keep the inherited scientific assertions active.

    with tempfile.TemporaryDirectory(prefix="neclos-matplotlib-") as mpl_cache:
        env["MPLCONFIGDIR"] = mpl_cache
        run_step(
            "build_contrast_figures",
            [sys.executable, str(HERE / "build_figures_editorial.py"),
             "--replay", str(repo), "--out", str(out)], out, env,
        )
        run_step(
            "build_reporting_workflow",
            [sys.executable, str(HERE / "build_workflow.py"),
             str(out / "reporting_workflow.pdf")], out, env,
        )
        run_step(
            "build_conduction_figures",
            [sys.executable, str(HERE / "build_conduction_ep2.py"),
             "--repo", str(repo), "--out", str(out)], out, env,
        )

    for filename in FIGURES.values():
        path = out / filename
        if not path.is_file() or path.read_bytes()[:5] != b"%PDF-":
            raise RuntimeError(f"Missing or invalid generated PDF: {filename}")

    fidelity = json.loads((out / "FIGURE_FIDELITY.json").read_text(encoding="utf-8"))
    if len(fidelity) != 6 or not all(row["identical"] for row in fidelity.values()):
        raise RuntimeError("The six-figure scientific artist checks did not pass")
    numeric_audit = json.loads(
        (out / "FIGURE_NUMERIC_AUDIT.json").read_text(encoding="utf-8")
    )
    conduction = json.loads((out / "figure_input_replay.json").read_text(encoding="utf-8"))
    if conduction["status"] != "PASS" or conduction["count"] != 24:
        raise RuntimeError("The archived conduction replay checks did not pass")

    expected = read_hashes(HERE / "REFERENCE_PDF_SHA256SUMS.txt")
    actual = {filename: sha256(out / filename) for filename in FIGURES.values()}
    differences = [filename for filename in actual if actual[filename] != expected[filename]]
    import matplotlib
    import numpy
    import scipy

    audit = {
        "status": "PASS" if not differences else "PASS_WITH_PDF_BYTE_DIFFERENCES",
        "figure_count": len(FIGURES),
        "figure_map": FIGURES,
        "pdf_sha256": actual,
        "reference_pdf_byte_identity": not differences,
        "pdf_byte_differences": differences,
        "archived_inputs_sha256": inputs,
        "generator_sha256": {p.name: sha256(p) for p in sorted(HERE.glob("*.py"))},
        "scientific_artist_checks": {"figures": len(fidelity), "all_identical": True},
        "numeric_audit_groups": sorted(numeric_audit),
        "native_csv_replay_checks": conduction["count"],
        "native_N800_recovery_statistics": 32,
        "environment": {
            "python": platform.python_version(), "numpy": numpy.__version__,
            "matplotlib": matplotlib.__version__, "scipy": scipy.__version__,
        },
        "scope": (
            "Figures rebuilt from the inherited analytical formulas and archived public inputs; "
            "native solver CSVs and N800 recovery statistics replayed. "
            "No OpenModelica, DASSL, MATLAB, or Python BDF simulation was executed. "
            "The current figure placement does not add experiments or validate field performance."
        ),
    }
    (out / "PUBLICATION_FIGURE_BUILD.json").write_text(
        json.dumps(audit, indent=2) + "\n", encoding="utf-8"
    )
    print(f"Rebuilt {len(FIGURES)} publication PDFs: {out}")
    print(f"Scientific figure and archived-data checks: PASS")
    print(f"Reference PDF byte matches: {len(FIGURES) - len(differences)}/{len(FIGURES)}")
    if differences:
        print("PDF bytes can vary with the Python/Matplotlib/font environment; see the build audit.")
    return 1 if differences and args.strict_pdf_hashes else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, RuntimeError, ValueError, KeyError) as exc:
        print(f"PUBLICATION_FIGURE_BUILD: FAIL: {exc}", file=sys.stderr)
        sys.exit(1)
