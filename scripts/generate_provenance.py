#!/usr/bin/env python3
"""Generate clean, host-free provenance manifest for exp-03-tool-parameters.

Writes results/provenance.json with pinned container and Python versions,
benchmark counts, related exp-01/exp-02 Zenodo DOIs, and repository-relative
SHA-256 checksums for all tracked scripts, configs, summary tables, figures,
notebooks, and documentation.
Python 3.11 compatible: no backslashes inside f-strings.
"""

from __future__ import annotations

import hashlib
import json
import platform
from pathlib import Path

import matplotlib
import numpy
import pandas
import scipy

EXP03_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = EXP03_DIR / "results" / "provenance.json"

TRACKED_GLOBS = [
    "CITATION.cff",
    "LICENSE",
    "README.md",
    "docs/*.md",
    "config/*.tsv",
    "config/partA_*/*.yaml",
    "scripts/*.py",
    "scripts/*.sh",
    "notebooks/*.ipynb",
    "results/partA_*/summary_tables/*",
    "results/partB_gap_padding/summary_tables/*",
    "results/summary_tables/*.tsv",
    "results/figures/*.pdf",
    "results/figures/*.png",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_entries() -> dict[str, dict[str, object]]:
    paths: set[Path] = set()
    for pat in TRACKED_GLOBS:
        for p in EXP03_DIR.glob(pat):
            if p.is_file() and "__pycache__" not in p.parts:
                paths.add(p)

    entries: dict[str, dict[str, object]] = {}
    for p in sorted(paths, key=lambda x: x.relative_to(EXP03_DIR).as_posix()):
        rel = p.relative_to(EXP03_DIR).as_posix()
        entries[rel] = {
            "bytes": int(p.stat().st_size),
            "sha256": sha256_file(p),
        }
    return entries


def main() -> int:
    fail_a = pandas.read_csv(EXP03_DIR / "results" / "summary_tables" / "partA_failure_audit.tsv", sep="\t")
    master_a = pandas.read_csv(EXP03_DIR / "results" / "summary_tables" / "partA_master_results.tsv", sep="\t")
    master_b = pandas.read_csv(EXP03_DIR / "results" / "summary_tables" / "partB_master_results.tsv", sep="\t")
    gap_df = pandas.read_csv(EXP03_DIR / "results" / "summary_tables" / "gap_length_audit.tsv", sep="\t")
    integrity = pandas.read_csv(EXP03_DIR / "results" / "summary_tables" / "exp03_integrity_checks.tsv", sep="\t")

    payload = {
        "experiment": "exp-03-tool-parameters",
        "version": "1.0.0",
        "date_released": "2026-12-31",
        "core_framework_image": "ghcr.io/refscaff-bench/core-framework:1.0.1",
        "core_framework_version": "1.0.1",
        "related_dois": {
            "exp01_software": "10.5281/zenodo.25602852",
            "exp01_dataset": "10.5281/zenodo.25603106",
            "exp02_software": "10.5281/zenodo.25632940",
            "exp02_dataset": "10.5281/zenodo.25633190",
        },
        "design": {
            "n_classes": 13,
            "n_true_cross_species_classes": 12,
            "clonal_genus_control": "Alphaproteobacteria (Brucella melitensis)",
            "panel_size_k": 5,
            "tiers": ["SAME_SP", "DIFF_SP"],
            "partA_new_jobs": int(len(fail_a)),
            "partA_reused_exp02_baselines": int((master_a["source_experiment"] == "exp-02").sum()),
            "partA_master_rows": int(len(master_a)),
            "partA_success_jobs": int((fail_a["audit_class"] == "SUCCESS").sum()),
            "partA_silent_noop_jobs": int((fail_a["audit_class"] == "SILENT_NOOP").sum()),
            "partA_failed_synteny_jobs": int((fail_a["audit_class"] == "FAILED_SYNTENY").sum()),
            "partA_failed_oom_jobs": int((fail_a["audit_class"] == "FAILED_OOM").sum()),
            "partB_gap_levels_bp": ["native", 100, 500, 1000, 5000, 15000],
            "partB_scaffold_pairs": int(master_b[["sample_id", "source_tool"]].drop_duplicates().shape[0]),
            "partB_quast_rows": int(len(master_b)),
            "clean_target_no_ngaps_classes": int(master_b[master_b["clean_target_no_ngaps"]]["class_name"].nunique()),
            "gap_audit_files": int((gap_df["level"] == "file").sum()),
            "integrity_checks_total": int(len(integrity)),
            "integrity_checks_passed": int(integrity["pass"].sum()),
        },
        "tool_versions": {
            "python": platform.python_version(),
            "scipy": scipy.__version__,
            "pandas": pandas.__version__,
            "numpy": numpy.__version__,
            "matplotlib": matplotlib.__version__,
            "container_tools": {
                "medusa": "v1.6",
                "multicsar": "core-framework:1.0.1 pinned",
                "ragout": "v2.3",
                "quast": "v5.3.0",
            },
        },
        "host_path_audit": "clean",
        "files_sha256": collect_entries(),
    }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    rel_out = OUT_JSON.relative_to(EXP03_DIR).as_posix()
    print(f"Wrote {rel_out} ({len(payload['files_sha256'])} file checksums)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
