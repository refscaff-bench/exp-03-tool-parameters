#!/usr/bin/env python3
"""Stage read-only exp-02 inputs into exp-03-tool-parameters via hardlinks.

Hardlinks (os.link, falling back to shutil.copy2 only on cross-device EXDEV):
- 26 target FASTAs (13 draft + 13 ground_truth) verified by SHA-256 against
  exp-02-phylogenetic-distance/data/targets/verified_13_targets.tsv
- verified_13_targets.tsv itself for provenance
- 130 reference panel FASTAs (26 panels x 5 .fna files)

Generates 5-column core-framework-compliant sample manifests under config/:
- config/samples_same_sp.tsv (13 SAME_SP rows)
- config/samples_diff_sp.tsv (13 DIFF_SP rows)
- config/samples_smoke_1class.tsv (2 rows for smoke testing)
"""

from __future__ import annotations

import argparse
import csv
import errno
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_EXP02_DIR = REPO_ROOT.parent / "exp-02-phylogenetic-distance"
DEFAULT_SMOKE_CLASS = "Chlamydiia"
MANIFEST_FIELDS = ["sample_id", "group", "target_fasta", "guides_dir", "reference_fasta"]
TIERS = ("SAME_SP", "DIFF_SP")
EXPECTED_TARGETS = 26
EXPECTED_PANELS = 26
EXPECTED_REFS_PER_PANEL = 5
EXPECTED_TOTAL_REFS = EXPECTED_PANELS * EXPECTED_REFS_PER_PANEL


def compute_sha256(filepath: Path) -> str:
    """Return lowercase 64-hex SHA-256 digest for filepath."""
    digest = hashlib.sha256()
    with filepath.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def normalize_expected_sha256(raw: str) -> str:
    """Strip optional 'sha256:' prefix and whitespace from expected digest."""
    val = raw.strip().lower()
    if val.startswith("sha256:"):
        val = val[len("sha256:"):]
    return val


def hardlink_or_copy(src: Path, dst: Path) -> str:
    """Hardlink src -> dst, falling back to shutil.copy2 ONLY on EXDEV."""
    if not src.is_file():
        raise FileNotFoundError(f"Source file missing: {src}")
    if src.is_symlink():
        raise ValueError(f"Refusing to stage symlink source: {src}")

    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.is_symlink():
        dst.unlink()
    elif dst.exists():
        if os.path.samefile(src, dst):
            return "hardlinked"
        dst.unlink()

    try:
        os.link(src, dst)
        return "hardlinked"
    except OSError as exc:
        if exc.errno == errno.EXDEV:
            shutil.copy2(src, dst)
            return "copied"
        raise


def write_manifest_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    """Write a 5-column core-framework sample manifest TSV atomically."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_suffix(".tsv.tmp")
    with tmp_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=MANIFEST_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    tmp_path.replace(path)


def stage_inputs(exp02_dir: Path, smoke_class: str = DEFAULT_SMOKE_CLASS) -> dict[str, object]:
    """Stage targets and reference panels from exp02_dir and generate manifests."""
    exp02_dir = exp02_dir.resolve()
    targets_tsv_src = exp02_dir / "data" / "targets" / "verified_13_targets.tsv"
    if not targets_tsv_src.is_file():
        raise FileNotFoundError(f"Missing targets metadata TSV: {targets_tsv_src}")

    targets_tsv_dst = REPO_ROOT / "data" / "targets" / "verified_13_targets.tsv"
    tsv_mode = hardlink_or_copy(targets_tsv_src, targets_tsv_dst)

    with targets_tsv_src.open("r", encoding="utf-8", newline="") as fh:
        records = list(csv.DictReader(fh, delimiter="\t"))

    if len(records) != 13:
        raise ValueError(f"Expected 13 rows in verified_13_targets.tsv, found {len(records)}")

    stats = {
        "targets_hardlinked": 0,
        "targets_copied": 0,
        "targets_sha256_verified": 0,
        "refs_hardlinked": 0,
        "refs_copied": 0,
        "symlinks_detected": 0,
        "empty_files_detected": 0,
        "metadata_tsv_mode": tsv_mode,
    }

    same_rows: list[dict[str, str]] = []
    diff_rows: list[dict[str, str]] = []
    staged_target_paths: list[Path] = []
    staged_ref_paths: list[Path] = []

    for rec in records:
        cls = rec["class_name"].strip()
        draft_rel_repo = rec["draft_fasta"].strip()
        gt_rel_repo = rec["gt_fasta"].strip()
        expected_draft_sha = normalize_expected_sha256(rec["draft_sha256"])
        expected_gt_sha = normalize_expected_sha256(rec["gt_sha256"])

        for rel_repo, expected_sha, label in (
            (draft_rel_repo, expected_draft_sha, "draft"),
            (gt_rel_repo, expected_gt_sha, "ground_truth"),
        ):
            src = exp02_dir / rel_repo
            dst = REPO_ROOT / rel_repo
            mode = hardlink_or_copy(src, dst)
            if mode == "hardlinked":
                stats["targets_hardlinked"] += 1
            else:
                stats["targets_copied"] += 1

            if dst.is_symlink():
                stats["symlinks_detected"] += 1
                raise ValueError(f"Staged target is unexpectedly a symlink: {dst}")
            if not dst.is_file() or dst.stat().st_size == 0:
                stats["empty_files_detected"] += 1
                raise ValueError(f"Staged target missing or empty: {dst}")

            actual_sha = compute_sha256(dst)
            if actual_sha != expected_sha:
                raise ValueError(
                    f"SHA-256 mismatch for {cls} {label} ({dst}): "
                    f"expected {expected_sha}, got {actual_sha}"
                )
            stats["targets_sha256_verified"] += 1
            staged_target_paths.append(dst)

        draft_rel_data = str(Path(draft_rel_repo).relative_to("data"))
        gt_rel_data = str(Path(gt_rel_repo).relative_to("data"))

        for tier in TIERS:
            sample_id = f"{cls}__{tier}"
            panel_rel_data = f"references/panels/{sample_id}"
            src_panel_dir = exp02_dir / "data" / panel_rel_data
            dst_panel_dir = REPO_ROOT / "data" / panel_rel_data

            if not src_panel_dir.is_dir():
                raise FileNotFoundError(f"Missing reference panel directory: {src_panel_dir}")

            src_fastas = sorted(p for p in src_panel_dir.iterdir() if p.suffix.lower() == ".fna")
            if len(src_fastas) != EXPECTED_REFS_PER_PANEL:
                raise ValueError(
                    f"Expected {EXPECTED_REFS_PER_PANEL} .fna files in {src_panel_dir}, "
                    f"found {len(src_fastas)}"
                )

            for src_fna in src_fastas:
                dst_fna = dst_panel_dir / src_fna.name
                mode = hardlink_or_copy(src_fna, dst_fna)
                if mode == "hardlinked":
                    stats["refs_hardlinked"] += 1
                else:
                    stats["refs_copied"] += 1

                if dst_fna.is_symlink():
                    stats["symlinks_detected"] += 1
                    raise ValueError(f"Staged reference is unexpectedly a symlink: {dst_fna}")
                if not dst_fna.is_file() or dst_fna.stat().st_size == 0:
                    stats["empty_files_detected"] += 1
                    raise ValueError(f"Staged reference missing or empty: {dst_fna}")
                staged_ref_paths.append(dst_fna)

            manifest_row = {
                "sample_id": sample_id,
                "group": tier,
                "target_fasta": draft_rel_data,
                "guides_dir": panel_rel_data,
                "reference_fasta": gt_rel_data,
            }
            if tier == "SAME_SP":
                same_rows.append(manifest_row)
            else:
                diff_rows.append(manifest_row)

    # Final tree-level audit under exp-03 data/
    if len(staged_target_paths) != EXPECTED_TARGETS:
        raise ValueError(f"Expected {EXPECTED_TARGETS} staged targets, got {len(staged_target_paths)}")
    if stats["targets_sha256_verified"] != EXPECTED_TARGETS:
        raise ValueError(
            f"Expected {EXPECTED_TARGETS} SHA-256 verified targets, "
            f"got {stats['targets_sha256_verified']}"
        )
    if len(staged_ref_paths) != EXPECTED_TOTAL_REFS:
        raise ValueError(f"Expected {EXPECTED_TOTAL_REFS} staged refs, got {len(staged_ref_paths)}")

    all_data_entries = list((REPO_ROOT / "data").rglob("*"))
    tree_symlinks = [p for p in all_data_entries if p.is_symlink()]
    tree_empty = [p for p in all_data_entries if p.is_file() and p.stat().st_size == 0]
    if tree_symlinks:
        raise ValueError(f"Symlinks found under data/: {[str(p) for p in tree_symlinks]}")
    if tree_empty:
        raise ValueError(f"Empty files found under data/: {[str(p) for p in tree_empty]}")

    config_dir = REPO_ROOT / "config"
    same_tsv = config_dir / "samples_same_sp.tsv"
    diff_tsv = config_dir / "samples_diff_sp.tsv"
    smoke_tsv = config_dir / "samples_smoke_1class.tsv"

    smoke_same = [r for r in same_rows if r["sample_id"] == f"{smoke_class}__SAME_SP"]
    smoke_diff = [r for r in diff_rows if r["sample_id"] == f"{smoke_class}__DIFF_SP"]
    smoke_rows = smoke_same + smoke_diff
    if len(smoke_rows) != 2:
        raise ValueError(f"Smoke class '{smoke_class}' did not produce 2 rows (got {len(smoke_rows)})")

    write_manifest_tsv(same_tsv, same_rows)
    write_manifest_tsv(diff_tsv, diff_rows)
    write_manifest_tsv(smoke_tsv, smoke_rows)

    summary = {
        "exp02_source": str(exp02_dir),
        "exp03_data_root": str(REPO_ROOT / "data"),
        "targets_staged": len(staged_target_paths),
        "targets_hardlinked": stats["targets_hardlinked"],
        "targets_copied": stats["targets_copied"],
        "targets_sha256_verified": stats["targets_sha256_verified"],
        "panels_staged": EXPECTED_PANELS,
        "references_staged": len(staged_ref_paths),
        "references_hardlinked": stats["refs_hardlinked"],
        "references_copied": stats["refs_copied"],
        "symlinks_in_data": len(tree_symlinks),
        "empty_files_in_data": len(tree_empty),
        "metadata_tsv_mode": tsv_mode,
        "manifests": {
            str(same_tsv.relative_to(REPO_ROOT)): len(same_rows),
            str(diff_tsv.relative_to(REPO_ROOT)): len(diff_rows),
            str(smoke_tsv.relative_to(REPO_ROOT)): len(smoke_rows),
        },
        "smoke_class": smoke_class,
    }
    return summary


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Hardlink verified exp-02 inputs into exp-03 and generate core-framework sample manifests."
    )
    parser.add_argument(
        "--exp02-dir",
        type=Path,
        default=DEFAULT_EXP02_DIR,
        help=f"Read-only path to exp-02-phylogenetic-distance (default: {DEFAULT_EXP02_DIR})",
    )
    parser.add_argument(
        "--smoke-class",
        default=DEFAULT_SMOKE_CLASS,
        help=f"Class name for samples_smoke_1class.tsv (default: {DEFAULT_SMOKE_CLASS})",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    summary = stage_inputs(exp02_dir=args.exp02_dir, smoke_class=args.smoke_class)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
