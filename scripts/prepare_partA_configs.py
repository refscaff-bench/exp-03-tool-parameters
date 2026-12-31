#!/usr/bin/env python3
"""Generate and validate the 5 isolated Part A core-framework configs for exp-03.

Writes:
- config/partA_medusa_same/config.yaml    (3 conditions x 13 SAME_SP = 39 jobs)
- config/partA_multicsar_same/config.yaml (2 conditions x 13 SAME_SP = 26 jobs)
- config/partA_multicsar_diff/config.yaml (1 condition  x 13 DIFF_SP = 13 jobs)
- config/partA_ragout_same/config.yaml    (4 conditions x 13 SAME_SP = 52 jobs)
- config/partA_ragout_diff/config.yaml    (2 conditions x 13 DIFF_SP = 26 jobs)
Total: 156 jobs.

Validates every generated YAML strictly against core-framework/config/schema.json
using jsonschema, and confirms referenced manifests and staged FASTA paths exist.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys
from typing import Any

import jsonschema
import yaml

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_SCHEMA_PATH = REPO_ROOT.parent / "core-framework" / "config" / "schema.json"
REQUIRED_MANIFEST_COLS = ("sample_id", "group", "target_fasta", "guides_dir", "reference_fasta")
EXPECTED_TOTAL_JOBS = 156
EXPECTED_SMOKE_JOBS = 12

BASE_STANDARDIZATION: dict[str, Any] = {
    "gap_padding_mode": "native",
    "fixed_gap_bp": 100,
}


def build_base_config(
    *,
    title: str,
    description: str,
    samples_container_path: str,
    results_container_dir: str,
    enabled_scaffolders: list[str],
    conditions: list[dict[str, Any]],
) -> dict[str, Any]:
    """Assemble a schema-compliant core-framework v1.0.1 config dictionary."""
    return {
        "experiment": {
            "id": "exp-03",
            "title": title,
            "description": description,
        },
        "paths": {
            "samples_tsv": samples_container_path,
            "data_root": "/data",
            "results_dir": results_container_dir,
            "work_dir": f"{results_container_dir}/work",
            "databases_dir": None,
        },
        "sanitization": {
            "allowed_alphabet": "ATCGN",
            "replace_char": "N",
            "enforce_unique_headers_for_ragout": True,
        },
        "scaffolders": {
            "enabled": list(enabled_scaffolders),
        },
        "conditions": conditions,
        "ani": {
            "enabled": False,
            "method": "skani",
            "anti_leakage_max_ani": 100.0,
        },
        "mining": {
            "enabled": False,
        },
        "execution": {
            "threads_per_job": 4,
            "scaffolder_timeout_sec": 21600,
            "keep_workdirs": False,
        },
    }


def parta_config_specs() -> list[tuple[str, dict[str, Any]]]:
    """Return ordered (subdir_name, config_dict) specs for all 5 Part A configs."""
    std = dict(BASE_STANDARDIZATION)

    specs: list[tuple[str, dict[str, Any]]] = [
        (
            "partA_medusa_same",
            build_base_config(
                title="Exp-03 Part A1: MeDuSa Hyperparameters (SAME_SP)",
                description=(
                    "Isolated SAME_SP parameter sensitivity sweep for MeDuSa "
                    "(distance estimation, weighting w2, and random rounds=20)."
                ),
                samples_container_path="/config/samples_same_sp.tsv",
                results_container_dir="/results/partA_medusa_same",
                enabled_scaffolders=["medusa"],
                conditions=[
                    {
                        "condition_id": "MEDUSA_DIST",
                        "panel_top_k": 5,
                        "medusa_params": {
                            "distance_estimation": True,
                            "weighting_w2": False,
                            "random_rounds": 5,
                        },
                        "standardization": dict(std),
                    },
                    {
                        "condition_id": "MEDUSA_W2",
                        "panel_top_k": 5,
                        "medusa_params": {
                            "distance_estimation": False,
                            "weighting_w2": True,
                            "random_rounds": 5,
                        },
                        "standardization": dict(std),
                    },
                    {
                        "condition_id": "MEDUSA_R20",
                        "panel_top_k": 5,
                        "medusa_params": {
                            "distance_estimation": False,
                            "weighting_w2": False,
                            "random_rounds": 20,
                        },
                        "standardization": dict(std),
                    },
                ],
            ),
        ),
        (
            "partA_multicsar_same",
            build_base_config(
                title="Exp-03 Part A2: Multi-CSAR Hyperparameters (SAME_SP)",
                description=(
                    "Isolated SAME_SP parameter sensitivity sweep for Multi-CSAR "
                    "(weighting and PROmer protein-level alignment)."
                ),
                samples_container_path="/config/samples_same_sp.tsv",
                results_container_dir="/results/partA_multicsar_same",
                enabled_scaffolders=["multicsar"],
                conditions=[
                    {
                        "condition_id": "MCSAR_W",
                        "panel_top_k": 5,
                        "multicsar_params": {
                            "aligner": "nuc",
                            "weighting": True,
                        },
                        "standardization": dict(std),
                    },
                    {
                        "condition_id": "MCSAR_PRO",
                        "panel_top_k": 5,
                        "multicsar_params": {
                            "aligner": "pro",
                            "weighting": False,
                        },
                        "standardization": dict(std),
                    },
                ],
            ),
        ),
        (
            "partA_multicsar_diff",
            build_base_config(
                title="Exp-03 Part A3: Multi-CSAR PROmer Aligner (DIFF_SP)",
                description=(
                    "Isolated DIFF_SP evaluation of Multi-CSAR PROmer protein-level "
                    "alignment under cross-species divergence."
                ),
                samples_container_path="/config/samples_diff_sp.tsv",
                results_container_dir="/results/partA_multicsar_diff",
                enabled_scaffolders=["multicsar"],
                conditions=[
                    {
                        "condition_id": "DIFF_MCSAR_PRO",
                        "panel_top_k": 5,
                        "multicsar_params": {
                            "aligner": "pro",
                            "weighting": False,
                        },
                        "standardization": dict(std),
                    },
                ],
            ),
        ),
        (
            "partA_ragout_same",
            build_base_config(
                title="Exp-03 Part A4: Ragout Hyperparameters (SAME_SP)",
                description=(
                    "Isolated SAME_SP parameter sensitivity sweep for Ragout "
                    "(ANI-NJ tree, fine synteny blocks, refine, and solid-scaffolds)."
                ),
                samples_container_path="/config/samples_same_sp.tsv",
                results_container_dir="/results/partA_ragout_same",
                enabled_scaffolders=["ragout"],
                conditions=[
                    {
                        "condition_id": "RAGOUT_ANINJ",
                        "panel_top_k": 5,
                        "ragout_params": {
                            "tree_mode": "auto_ani_nj",
                            "synteny_blocks_schedule": [[5000, 500, 100], [500, 100, 50]],
                            "refine": False,
                            "solid_scaffolds": False,
                            "repeats": False,
                            "include_unplaced": True,
                        },
                        "standardization": dict(std),
                    },
                    {
                        "condition_id": "RAGOUT_FINE",
                        "panel_top_k": 5,
                        "ragout_params": {
                            "tree_mode": "auto_synteny",
                            "synteny_blocks_schedule": [[500, 100, 50], [200, 50, 20]],
                            "refine": False,
                            "solid_scaffolds": False,
                            "repeats": False,
                            "include_unplaced": True,
                        },
                        "standardization": dict(std),
                    },
                    {
                        "condition_id": "RAGOUT_REFINE",
                        "panel_top_k": 5,
                        "ragout_params": {
                            "tree_mode": "auto_synteny",
                            "synteny_blocks_schedule": [[5000, 500, 100], [500, 100, 50]],
                            "refine": True,
                            "solid_scaffolds": False,
                            "repeats": False,
                            "include_unplaced": True,
                        },
                        "standardization": dict(std),
                    },
                    {
                        "condition_id": "RAGOUT_SOLID",
                        "panel_top_k": 5,
                        "ragout_params": {
                            "tree_mode": "auto_synteny",
                            "synteny_blocks_schedule": [[5000, 500, 100], [500, 100, 50]],
                            "refine": False,
                            "solid_scaffolds": True,
                            "repeats": False,
                            "include_unplaced": True,
                        },
                        "standardization": dict(std),
                    },
                ],
            ),
        ),
        (
            "partA_ragout_diff",
            build_base_config(
                title="Exp-03 Part A5: Ragout Recovery Parameters (DIFF_SP)",
                description=(
                    "Isolated DIFF_SP evaluation of Ragout fine synteny blocks and "
                    "ANI-NJ phylogeny under cross-species divergence."
                ),
                samples_container_path="/config/samples_diff_sp.tsv",
                results_container_dir="/results/partA_ragout_diff",
                enabled_scaffolders=["ragout"],
                conditions=[
                    {
                        "condition_id": "DIFF_RAGOUT_FINE",
                        "panel_top_k": 5,
                        "ragout_params": {
                            "tree_mode": "auto_synteny",
                            "synteny_blocks_schedule": [[500, 100, 50], [200, 50, 20]],
                            "refine": False,
                            "solid_scaffolds": False,
                            "repeats": False,
                            "include_unplaced": True,
                        },
                        "standardization": dict(std),
                    },
                    {
                        "condition_id": "DIFF_RAGOUT_ANINJ",
                        "panel_top_k": 5,
                        "ragout_params": {
                            "tree_mode": "auto_ani_nj",
                            "synteny_blocks_schedule": [[5000, 500, 100], [500, 100, 50]],
                            "refine": False,
                            "solid_scaffolds": False,
                            "repeats": False,
                            "include_unplaced": True,
                        },
                        "standardization": dict(std),
                    },
                ],
            ),
        ),
    ]
    return specs


def validate_manifest_on_host(manifest_path: Path, data_root: Path) -> int:
    """Validate 5-column manifest TSV and verify all referenced files exist under data_root."""
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Sample manifest not found: {manifest_path}")

    with manifest_path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fieldnames = [c.strip() for c in (reader.fieldnames or [])]
        if tuple(fieldnames) != REQUIRED_MANIFEST_COLS:
            raise ValueError(
                f"Manifest {manifest_path} columns {fieldnames} != expected {list(REQUIRED_MANIFEST_COLS)}"
            )
        rows = list(reader)

    if not rows:
        raise ValueError(f"Manifest {manifest_path} has 0 rows")

    seen_ids: set[str] = set()
    for row in rows:
        sid = row["sample_id"].strip()
        if not sid or sid in seen_ids:
            raise ValueError(f"Invalid or duplicate sample_id {sid!r} in {manifest_path}")
        seen_ids.add(sid)

        target_p = data_root / row["target_fasta"].strip()
        ref_p = data_root / row["reference_fasta"].strip()
        guides_p = data_root / row["guides_dir"].strip()

        if not target_p.is_file() or target_p.stat().st_size == 0:
            raise FileNotFoundError(f"Missing/empty target_fasta for {sid}: {target_p}")
        if not ref_p.is_file() or ref_p.stat().st_size == 0:
            raise FileNotFoundError(f"Missing/empty reference_fasta for {sid}: {ref_p}")
        if not guides_p.is_dir():
            raise FileNotFoundError(f"Missing guides_dir for {sid}: {guides_p}")
        guide_fastas = [
            f for f in guides_p.iterdir()
            if f.is_file() and f.suffix.lower() in (".fna", ".fasta", ".fa") and f.stat().st_size > 0
        ]
        if len(guide_fastas) != 5:
            raise ValueError(f"Expected 5 guide FASTAs in {guides_p}, found {len(guide_fastas)}")

    return len(rows)


def write_manifest_tsv(path: Path, rows: list[dict[str, str]], fieldnames: tuple[str, ...] = REQUIRED_MANIFEST_COLS) -> None:
    """Write a 5-column sample manifest TSV atomically."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_suffix(".tsv.tmp")
    with tmp_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(fieldnames), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    tmp_path.replace(path)


def generate_and_validate(schema_path: Path, smoke: bool = False) -> int:
    """Write all 5 Part A config.yaml files (prod or smoke) and validate each against schema.json."""
    if not schema_path.is_file():
        raise FileNotFoundError(f"Core-framework schema not found: {schema_path}")
    schema = json.loads(schema_path.read_text(encoding="utf-8"))

    config_root = REPO_ROOT / "config"
    data_root = REPO_ROOT / "data"

    if smoke:
        smoke_manifest_path = config_root / "samples_smoke_1class.tsv"
        validate_manifest_on_host(smoke_manifest_path, data_root)
        with smoke_manifest_path.open("r", encoding="utf-8", newline="") as fh:
            smoke_rows = list(csv.DictReader(fh, delimiter="\t"))

        smoke_same_rows = [r for r in smoke_rows if r["group"].strip() == "SAME_SP"]
        smoke_diff_rows = [r for r in smoke_rows if r["group"].strip() == "DIFF_SP"]
        if len(smoke_same_rows) != 1 or len(smoke_diff_rows) != 1:
            raise ValueError(
                f"Expected 1 SAME_SP and 1 DIFF_SP row in {smoke_manifest_path}, "
                f"got {len(smoke_same_rows)} SAME_SP and {len(smoke_diff_rows)} DIFF_SP"
            )

        out_root = config_root / "smoke"
        smoke_same_path = out_root / "samples_smoke_same_sp.tsv"
        smoke_diff_path = out_root / "samples_smoke_diff_sp.tsv"
        write_manifest_tsv(smoke_same_path, smoke_same_rows)
        write_manifest_tsv(smoke_diff_path, smoke_diff_rows)

        manifest_counts = {
            "samples_smoke_same_sp.tsv": validate_manifest_on_host(smoke_same_path, data_root),
            "samples_smoke_diff_sp.tsv": validate_manifest_on_host(smoke_diff_path, data_root),
        }
        expected_total = EXPECTED_SMOKE_JOBS
        label = "smoke"
    else:
        out_root = config_root
        manifest_counts = {}
        for manifest_name in ("samples_same_sp.tsv", "samples_diff_sp.tsv", "samples_smoke_1class.tsv"):
            mpath = config_root / manifest_name
            manifest_counts[manifest_name] = validate_manifest_on_host(mpath, data_root)
        expected_total = EXPECTED_TOTAL_JOBS
        label = "production"

    total_jobs = 0
    results: list[dict[str, Any]] = []
    all_passed = True

    for subdir, cfg in parta_config_specs():
        if smoke:
            orig_manifest = Path(cfg["paths"]["samples_tsv"]).name
            if orig_manifest == "samples_same_sp.tsv":
                cfg["paths"]["samples_tsv"] = "/config/smoke/samples_smoke_same_sp.tsv"
            elif orig_manifest == "samples_diff_sp.tsv":
                cfg["paths"]["samples_tsv"] = "/config/smoke/samples_smoke_diff_sp.tsv"
            else:
                raise ValueError(f"Unexpected manifest name in spec {subdir}: {orig_manifest}")
            cfg["paths"]["results_dir"] = f"/results/smoke/{subdir}"
            cfg["paths"]["work_dir"] = f"/results/smoke/{subdir}/work"

        cfg_dir = out_root / subdir
        cfg_dir.mkdir(parents=True, exist_ok=True)
        cfg_path = cfg_dir / "config.yaml"

        yaml_text = yaml.safe_dump(cfg, sort_keys=False, default_flow_style=False)
        cfg_path.write_text(yaml_text, encoding="utf-8")

        reloaded = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
        status = "PASS"
        error_msg = ""
        try:
            jsonschema.validate(instance=reloaded, schema=schema)
            # Explicit invariant check for every Ragout condition
            if "ragout" in reloaded["scaffolders"]["enabled"]:
                for cond in reloaded["conditions"]:
                    rp = cond.get("ragout_params", {})
                    if rp.get("include_unplaced") is not True:
                        raise ValueError(f"{cond['condition_id']}: include_unplaced must be true")
                    if not rp.get("synteny_blocks_schedule"):
                        raise ValueError(f"{cond['condition_id']}: synteny_blocks_schedule required")
        except Exception as exc:
            status = "FAIL"
            error_msg = str(exc)
            all_passed = False

        manifest_name = Path(reloaded["paths"]["samples_tsv"]).name
        n_samples = manifest_counts[manifest_name]
        n_scaff = len(reloaded["scaffolders"]["enabled"])
        n_conds = len(reloaded["conditions"])
        n_jobs = n_samples * n_scaff * n_conds
        total_jobs += n_jobs

        entry: dict[str, Any] = {
            "config": str(cfg_path.relative_to(REPO_ROOT)),
            "status": status,
            "manifest": manifest_name,
            "samples": n_samples,
            "scaffolder": ",".join(reloaded["scaffolders"]["enabled"]),
            "conditions": [c["condition_id"] for c in reloaded["conditions"]],
            "jobs": n_jobs,
        }
        if error_msg:
            entry["error"] = error_msg
        results.append(entry)

    print(f"Part A {label} config jsonschema validation:")
    for r in results:
        cond_list = ", ".join(r["conditions"])
        print(
            f"  [{r['status']}] {r['config']} | {r['manifest']} ({r['samples']}) "
            f"| {r['scaffolder']} | {len(r['conditions'])} cond [{cond_list}] | {r['jobs']} jobs"
        )
        if "error" in r:
            print(f"         ERROR: {r['error']}", file=sys.stderr)

    print(f"Total planned Part A {label} jobs: {total_jobs} (expected {expected_total})")
    if not all_passed:
        return 1
    if total_jobs != expected_total:
        print(f"ERROR: Expected {expected_total} total {label} jobs, got {total_jobs}", file=sys.stderr)
        return 1
    return 0


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Generate and jsonschema-validate all 5 Part A core-framework configs for exp-03."
    )
    parser.add_argument(
        "--schema",
        type=Path,
        default=DEFAULT_SCHEMA_PATH,
        help=f"Path to core-framework/config/schema.json (default: {DEFAULT_SCHEMA_PATH})",
    )
    parser.add_argument(
        "--smoke",
        action="store_true",
        help="Generate isolated 1-Class smoke configs and filtered manifests under config/smoke/.",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    return generate_and_validate(schema_path=args.schema, smoke=args.smoke)


if __name__ == "__main__":
    sys.exit(main())
