#!/usr/bin/env python3
"""Exact-paired N-gap padding sensitivity pipeline (Exp-03 Part B).

Designed to run INSIDE the refscaff-core-v1-0-1 container using:
- /opt/conda/envs/orchestrator/bin/python3 /opt/refscaff-bench/scripts/clean_fasta.py
- /opt/snakemake_conda/1e568bd4dcb42e8008c45b9b30c9572b_/bin/quast.py

For each available (sample_id, source_tool) standardized scaffold FASTA:
1. Generates fixed N-gap padded copies into
   <output_dir>/work/{sample_id}/{source_tool}/pad_{bp}.fasta
   for bp in [100, 500, 1000, 5000, 15000], ALWAYS reading from the original
   unmodified native FASTA.
2. Runs a single multi-label QUAST v5.3.0 evaluation:
   -r Reference.fasta --threads <N>
   --labels Reference,Target,native,pad_100,pad_500,pad_1000,pad_5000,pad_15000
3. Aggregates all QUAST report.tsv files into
   <output_dir>/summary_tables/partB_quast_metrics.tsv
   with auNGA_norm = auNGA / auNGA(Reference), NGA50, misassemblies,
   local_misassemblies, scaffold gap misassemblies, genome_fraction_pct,
   ns_per_100kbp, gaps_normalized, and has_target_preexisting_ngaps.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from dataclasses import dataclass
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent

DEFAULT_CLEAN_PYTHON = "/opt/conda/envs/orchestrator/bin/python3"
DEFAULT_CLEAN_SCRIPT = "/opt/refscaff-bench/scripts/clean_fasta.py"
DEFAULT_QUAST_BIN = "/opt/snakemake_conda/1e568bd4dcb42e8008c45b9b30c9572b_/bin/quast.py"

FIXED_GAP_BPS = (100, 500, 1000, 5000, 15000)
QUAST_LABELS = ("Reference", "Target", "native") + tuple(f"pad_{bp}" for bp in FIXED_GAP_BPS)
PREEXISTING_NGAP_CLASSES = frozenset(
    {"Actinomycetes", "Bacteroidia", "Fusobacteriia", "Mollicutes"}
)

OUTPUT_COLUMNS = [
    "sample_id",
    "class_name",
    "group",
    "source_condition",
    "source_tool",
    "assembly",
    "fixed_gap_bp",
    "has_target_preexisting_ngaps",
    "gaps_normalized",
    "contigs",
    "total_length",
    "N50",
    "NGA50",
    "auNGA",
    "auNGA_norm",
    "misassemblies",
    "local_misassemblies",
    "scaffold_gap_ext_mis",
    "scaffold_gap_loc_mis",
    "genome_fraction_pct",
    "ns_per_100kbp",
]


@dataclass(frozen=True)
class ScaffoldPair:
    sample_id: str
    class_name: str
    group: str
    source_condition: str
    source_tool: str
    ref_fasta: Path
    target_fasta: Path
    native_fasta: Path


def default_exp02_work_dir() -> Path:
    container_k05 = Path("/exp02_work/K05_DEFAULT")
    if container_k05.is_dir():
        return container_k05
    container_mount = Path("/exp02_work")
    if container_mount.is_dir():
        return container_mount
    return (
        REPO_ROOT.parent
        / "exp-02-phylogenetic-distance"
        / "results"
        / "03_scaffolding"
        / "work"
        / "K05_DEFAULT"
    )


def default_parta1_work_dir(smoke: bool = False) -> Path:
    if smoke:
        smoke_container = Path("/results/smoke/partA_medusa_same/work/MEDUSA_DIST")
        if smoke_container.is_dir():
            return smoke_container
        smoke_host = REPO_ROOT / "results" / "smoke" / "partA_medusa_same" / "work" / "MEDUSA_DIST"
        if smoke_host.is_dir():
            return smoke_host
        return smoke_container if Path("/results").is_dir() else smoke_host
    container_mount = Path("/results/partA_medusa_same/work/MEDUSA_DIST")
    if container_mount.is_dir():
        return container_mount
    return REPO_ROOT / "results" / "partA_medusa_same" / "work" / "MEDUSA_DIST"


def default_output_dir(smoke: bool = False) -> Path:
    if smoke:
        if Path("/results").is_dir():
            return Path("/results/smoke/partB_gap_padding")
        return REPO_ROOT / "results" / "smoke" / "partB_gap_padding"
    if Path("/results").is_dir():
        return Path("/results/partB_gap_padding")
    return REPO_ROOT / "results" / "partB_gap_padding"


def default_samples_same_sp_tsv() -> Path:
    container_path = Path("/config/samples_same_sp.tsv")
    if container_path.is_file():
        return container_path
    return REPO_ROOT / "config" / "samples_same_sp.tsv"


def _to_float(val: Any) -> float:
    if val is None:
        return float("nan")
    if isinstance(val, (int, float)):
        return float(val)
    text = str(val).strip().replace(",", "")
    if not text or text in ("-", "NA", "NaN", "nan", "None"):
        return float("nan")
    try:
        return float(text)
    except ValueError:
        return float("nan")


def _parse_sample_id(sample_id: str) -> tuple[str, str]:
    if "__" in sample_id:
        cls, grp = sample_id.split("__", 1)
        return cls, grp
    return sample_id, ""


def _resolve_standardized_file(std_dir: Path, label: str) -> Path:
    """Resolve standardized FASTA locally without trusting container-internal manifest paths."""
    return std_dir / f"{label}.fasta"


def discover_exp02_pairs(exp02_work_dir: Path) -> list[ScaffoldPair]:
    """Discover all AVAILABLE scaffolded (sample_id, source_tool) pairs from exp-02 K05_DEFAULT."""
    if not exp02_work_dir.is_dir():
        raise FileNotFoundError(f"exp-02 work directory not found: {exp02_work_dir}")
    if (exp02_work_dir / "K05_DEFAULT").is_dir():
        exp02_work_dir = exp02_work_dir / "K05_DEFAULT"

    pairs: list[ScaffoldPair] = []
    for sample_dir in sorted(exp02_work_dir.iterdir()):
        if not sample_dir.is_dir():
            continue
        std_dir = sample_dir / "standardized"
        manifest_path = std_dir / "assemblies_manifest.json"
        if not manifest_path.is_file():
            continue

        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        assemblies = manifest.get("assemblies", {})
        sample_id = sample_dir.name
        class_name, group = _parse_sample_id(sample_id)

        ref_fasta = _resolve_standardized_file(std_dir, "Reference")
        target_fasta = _resolve_standardized_file(std_dir, "Target")
        if not ref_fasta.is_file() or ref_fasta.stat().st_size == 0:
            raise FileNotFoundError(f"Missing/empty Reference.fasta for {sample_id}: {ref_fasta}")
        if not target_fasta.is_file() or target_fasta.stat().st_size == 0:
            raise FileNotFoundError(f"Missing/empty Target.fasta for {sample_id}: {target_fasta}")

        for label, info in sorted(assemblies.items()):
            if info.get("role") != "scaffolded":
                continue
            if info.get("status") != "AVAILABLE":
                continue
            native_fasta = _resolve_standardized_file(std_dir, label)
            if not native_fasta.is_file() or native_fasta.stat().st_size == 0:
                raise FileNotFoundError(
                    f"Manifest marks {sample_id}/{label} AVAILABLE, but FASTA missing/empty: {native_fasta}"
                )
            pairs.append(
                ScaffoldPair(
                    sample_id=sample_id,
                    class_name=class_name,
                    group=group,
                    source_condition="K05_DEFAULT",
                    source_tool=label,
                    ref_fasta=ref_fasta,
                    target_fasta=target_fasta,
                    native_fasta=native_fasta,
                )
            )
    return pairs


def discover_medusa_dist_pairs(parta1_work_dir: Path) -> list[ScaffoldPair]:
    """Discover AVAILABLE Part A1 MEDUSA_DIST standardized scaffolds (source_tool='MEDUSA_DIST')."""
    if not parta1_work_dir.is_dir():
        return []

    pairs: list[ScaffoldPair] = []
    for sample_dir in sorted(parta1_work_dir.iterdir()):
        if not sample_dir.is_dir():
            continue
        std_dir = sample_dir / "standardized"
        manifest_path = std_dir / "assemblies_manifest.json"
        if not manifest_path.is_file():
            continue

        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        assemblies = manifest.get("assemblies", {})
        medusa_info = assemblies.get("Medusa", {})
        if medusa_info.get("status") != "AVAILABLE":
            continue

        sample_id = sample_dir.name
        class_name, group = _parse_sample_id(sample_id)
        ref_fasta = _resolve_standardized_file(std_dir, "Reference")
        target_fasta = _resolve_standardized_file(std_dir, "Target")
        native_fasta = _resolve_standardized_file(std_dir, "Medusa")
        if not (
            ref_fasta.is_file()
            and ref_fasta.stat().st_size > 0
            and target_fasta.is_file()
            and target_fasta.stat().st_size > 0
            and native_fasta.is_file()
            and native_fasta.stat().st_size > 0
        ):
            continue

        pairs.append(
            ScaffoldPair(
                sample_id=sample_id,
                class_name=class_name,
                group=group,
                source_condition="MEDUSA_DIST",
                source_tool="MEDUSA_DIST",
                ref_fasta=ref_fasta,
                target_fasta=target_fasta,
                native_fasta=native_fasta,
            )
        )
    return pairs


def discover_all_pairs(
    *,
    exp02_work_dir: Path,
    parta1_work_dir: Path,
    include_medusa_dist: bool,
    smoke: bool,
    smoke_class: str,
) -> list[ScaffoldPair]:
    """Collect requested scaffold pairs from exp-02 and optionally Part A1 MEDUSA_DIST."""
    pairs = discover_exp02_pairs(exp02_work_dir)
    if include_medusa_dist:
        md_pairs = discover_medusa_dist_pairs(parta1_work_dir)
        if not md_pairs:
            print(
                f"WARNING: --include-medusa-dist requested, but no AVAILABLE MEDUSA_DIST "
                f"scaffolds found in {parta1_work_dir}; proceeding with exp-02 pairs only.",
                file=sys.stderr,
            )
        else:
            pairs.extend(md_pairs)

    if smoke:
        pairs = [p for p in pairs if p.class_name == smoke_class]

    return pairs


def pair_is_complete(pair_work_dir: Path) -> bool:
    """Return True if all pad clean reports and QUAST report.tsv exist and are non-empty."""
    report_tsv = pair_work_dir / "quast" / "report.tsv"
    if not report_tsv.is_file() or report_tsv.stat().st_size == 0:
        return False
    for bp in FIXED_GAP_BPS:
        rp = pair_work_dir / f"pad_{bp}_clean_report.json"
        if not rp.is_file() or rp.stat().st_size == 0:
            return False
    return True


def run_single_pair(
    pair: ScaffoldPair,
    *,
    output_dir: Path,
    clean_python: str,
    clean_script: str,
    quast_bin: str,
    threads: int,
    skip_existing: bool,
) -> tuple[ScaffoldPair, str]:
    """Generate 5 fixed-gap padded FASTAs from native and run multi-label QUAST."""
    pair_work_dir = output_dir / "work" / pair.sample_id / pair.source_tool
    if skip_existing and pair_is_complete(pair_work_dir):
        return pair, "SKIPPED"

    pair_work_dir.mkdir(parents=True, exist_ok=True)
    padded_fastas: list[Path] = []
    real_native = os.path.realpath(pair.native_fasta)

    for bp in FIXED_GAP_BPS:
        pad_fa = pair_work_dir / f"pad_{bp}.fasta"
        pad_json = pair_work_dir / f"pad_{bp}_clean_report.json"
        if os.path.realpath(pad_fa) == real_native:
            raise RuntimeError(f"Refusing to overwrite native input FASTA: {pad_fa}")

        cmd_clean = [
            clean_python,
            clean_script,
            "--input",
            str(pair.native_fasta),
            "--output",
            str(pad_fa),
            "--report-json",
            str(pad_json),
            "--gap-padding-mode",
            "fixed",
            "--fixed-gap-bp",
            str(bp),
        ]
        proc = subprocess.run(cmd_clean, capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            err_tail = (proc.stderr or proc.stdout)[-1000:]
            raise RuntimeError(
                f"clean_fasta.py failed for {pair.sample_id}/{pair.source_tool} pad_{bp} "
                f"(rc={proc.returncode}): {err_tail}"
            )
        if not pad_fa.is_file() or pad_fa.stat().st_size == 0:
            raise RuntimeError(f"Expected padded FASTA missing or empty: {pad_fa}")
        padded_fastas.append(pad_fa)

    quast_dir = pair_work_dir / "quast"
    if quast_dir.exists():
        shutil.rmtree(quast_dir)
    quast_dir.mkdir(parents=True, exist_ok=True)

    labels_csv = ",".join(QUAST_LABELS)
    input_fastas = [str(pair.ref_fasta), str(pair.target_fasta), str(pair.native_fasta)] + [
        str(p) for p in padded_fastas
    ]
    cmd_quast = [
        quast_bin,
        "-o",
        str(quast_dir),
        "-r",
        str(pair.ref_fasta),
        "--threads",
        str(threads),
        "--labels",
        labels_csv,
        "--silent",
    ] + input_fastas

    quast_env = os.environ.copy()
    quast_bin_dir = str(Path(quast_bin).resolve().parent)
    existing_path = quast_env.get("PATH", "")
    quast_env["PATH"] = f"{quast_bin_dir}:{existing_path}" if existing_path else quast_bin_dir
    quast_env.setdefault("LC_ALL", "C.UTF-8")
    quast_env.setdefault("LANG", "C.UTF-8")

    proc_q = subprocess.run(cmd_quast, env=quast_env, capture_output=True, text=True, check=False)
    if proc_q.returncode != 0:
        err_tail = (proc_q.stderr or proc_q.stdout)[-1000:]
        raise RuntimeError(
            f"quast.py failed for {pair.sample_id}/{pair.source_tool} "
            f"(rc={proc_q.returncode}): {err_tail}"
        )

    report_tsv = quast_dir / "report.tsv"
    if not report_tsv.is_file() or report_tsv.stat().st_size == 0:
        raise RuntimeError(f"QUAST report.tsv missing or empty: {report_tsv}")

    return pair, "OK"


def parse_quast_report_tsv(report_tsv: Path) -> dict[str, dict[str, float]]:
    """Parse vertical QUAST report.tsv into {assembly_label: {metric_name: float}}."""
    with report_tsv.open("r", encoding="utf-8", newline="") as fh:
        rows = [r for r in csv.reader(fh, delimiter="\t") if r and any(c.strip() for c in r)]

    if len(rows) < 2:
        raise ValueError(f"QUAST report has insufficient rows: {report_tsv}")

    header = [h.strip() for h in rows[0]]
    asm_labels = header[1:]
    parsed: dict[str, dict[str, float]] = {lbl: {} for lbl in asm_labels}
    for row in rows[1:]:
        metric = row[0].strip()
        for idx, lbl in enumerate(asm_labels):
            raw = row[idx + 1] if idx + 1 < len(row) else None
            parsed[lbl][metric] = _to_float(raw)
    return parsed


def _read_gaps_normalized(pair_work_dir: Path, label: str) -> int:
    if not label.startswith("pad_"):
        return 0
    bp_str = label[len("pad_"):]
    rp = pair_work_dir / f"pad_{bp_str}_clean_report.json"
    if not rp.is_file():
        return 0
    data = json.loads(rp.read_text(encoding="utf-8"))
    return int(data.get("gaps_normalized", 0))


def _format_num(val: float) -> str:
    if math.isnan(val):
        return ""
    if float(val).is_integer():
        return str(int(val))
    return f"{val:.6f}".rstrip("0").rstrip(".")


def aggregate_reports(pairs: list[ScaffoldPair], output_dir: Path) -> Path:
    """Aggregate all completed QUAST report.tsv files into partB_quast_metrics.tsv."""
    summary_dir = output_dir / "summary_tables"
    summary_dir.mkdir(parents=True, exist_ok=True)
    out_tsv = summary_dir / "partB_quast_metrics.tsv"
    tmp_tsv = out_tsv.with_suffix(".tsv.tmp")

    rows: list[dict[str, Any]] = []
    missing_reports: list[str] = []

    for pair in pairs:
        pair_work_dir = output_dir / "work" / pair.sample_id / pair.source_tool
        report_tsv = pair_work_dir / "quast" / "report.tsv"
        if not report_tsv.is_file() or report_tsv.stat().st_size == 0:
            missing_reports.append(f"{pair.sample_id}/{pair.source_tool}")
            continue

        metrics = parse_quast_report_tsv(report_tsv)
        ref_aunga = metrics.get("Reference", {}).get("auNGA", float("nan"))
        has_preexisting = pair.class_name in PREEXISTING_NGAP_CLASSES

        for lbl, md in metrics.items():
            aunga = md.get("auNGA", float("nan"))
            if math.isnan(aunga) or math.isnan(ref_aunga) or ref_aunga <= 0.0:
                aunga_norm = float("nan")
            else:
                aunga_norm = aunga / ref_aunga

            fixed_gap_bp = lbl[len("pad_"):] if lbl.startswith("pad_") else ""
            gaps_norm = _read_gaps_normalized(pair_work_dir, lbl)

            rows.append(
                {
                    "sample_id": pair.sample_id,
                    "class_name": pair.class_name,
                    "group": pair.group,
                    "source_condition": pair.source_condition,
                    "source_tool": pair.source_tool,
                    "assembly": lbl,
                    "fixed_gap_bp": fixed_gap_bp,
                    "has_target_preexisting_ngaps": "true" if has_preexisting else "false",
                    "gaps_normalized": str(gaps_norm),
                    "contigs": _format_num(md.get("# contigs", float("nan"))),
                    "total_length": _format_num(md.get("Total length", float("nan"))),
                    "N50": _format_num(md.get("N50", float("nan"))),
                    "NGA50": _format_num(md.get("NGA50", float("nan"))),
                    "auNGA": _format_num(aunga),
                    "auNGA_norm": f"{aunga_norm:.8f}" if not math.isnan(aunga_norm) else "",
                    "misassemblies": _format_num(md.get("# misassemblies", float("nan"))),
                    "local_misassemblies": _format_num(md.get("# local misassemblies", float("nan"))),
                    "scaffold_gap_ext_mis": _format_num(md.get("# scaffold gap ext. mis.", float("nan"))),
                    "scaffold_gap_loc_mis": _format_num(md.get("# scaffold gap loc. mis.", float("nan"))),
                    "genome_fraction_pct": _format_num(md.get("Genome fraction (%)", float("nan"))),
                    "ns_per_100kbp": _format_num(md.get("# N's per 100 kbp", float("nan"))),
                }
            )

    with tmp_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=OUTPUT_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    tmp_tsv.replace(out_tsv)

    if missing_reports:
        print(
            f"WARNING: {len(missing_reports)} pair(s) missing report.tsv during aggregation: "
            f"{missing_reports}",
            file=sys.stderr,
        )
    print(f"Aggregated {len(rows)} rows into {out_tsv}")
    return out_tsv


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Exact-paired N-gap padding sensitivity pipeline (Exp-03 Part B). "
            "Run inside refscaff-core-v1-0-1."
        )
    )
    parser.add_argument(
        "--smoke",
        action="store_true",
        help="Run 1 Class only (default: Chlamydiia).",
    )
    parser.add_argument(
        "--smoke-class",
        default="Chlamydiia",
        help="Class name used with --smoke (default: Chlamydiia).",
    )
    parser.add_argument(
        "--include-medusa-dist",
        action="store_true",
        help=(
            "Include Part A1's 13 MEDUSA_DIST (SAME_SP) standardized scaffolds "
            "when present; otherwise run exp-02 standardized scaffolds only."
        ),
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Validate tools and report expected Part B evaluation counts without writing outputs.",
    )
    parser.add_argument(
        "--exp02-work-dir",
        type=Path,
        default=default_exp02_work_dir(),
        help="Path to exp-02 K05_DEFAULT work directory.",
    )
    parser.add_argument(
        "--parta1-work-dir",
        type=Path,
        default=None,
        help="Path to Part A1 MEDUSA_DIST work directory (defaults depend on --smoke).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Output root for Part B work files and summary tables (defaults depend on --smoke).",
    )
    parser.add_argument(
        "--samples-same-sp-tsv",
        type=Path,
        default=default_samples_same_sp_tsv(),
        help="Path to samples_same_sp.tsv for planned MEDUSA_DIST counts in --dry-run.",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=4,
        help="Threads per quast.py invocation (default: 4).",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=1,
        help="Number of concurrent (sample_id, source_tool) workers (default: 1).",
    )
    parser.add_argument(
        "--skip-existing",
        action="store_true",
        help="Skip pairs whose clean reports and quast/report.tsv already exist.",
    )
    parser.add_argument(
        "--aggregate-only",
        action="store_true",
        help="Only aggregate existing QUAST report.tsv files into partB_quast_metrics.tsv.",
    )
    parser.add_argument(
        "--clean-python",
        default=DEFAULT_CLEAN_PYTHON,
        help=f"Python interpreter for clean_fasta.py (default: {DEFAULT_CLEAN_PYTHON}).",
    )
    parser.add_argument(
        "--clean-script",
        default=DEFAULT_CLEAN_SCRIPT,
        help=f"Path to clean_fasta.py (default: {DEFAULT_CLEAN_SCRIPT}).",
    )
    parser.add_argument(
        "--quast-bin",
        default=DEFAULT_QUAST_BIN,
        help=f"Path to quast.py (default: {DEFAULT_QUAST_BIN}).",
    )
    return parser


def _count_planned_medusa_dist(samples_tsv: Path, smoke: bool, smoke_class: str) -> int:
    if not samples_tsv.is_file():
        return 0
    with samples_tsv.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if smoke:
        prefix = f"{smoke_class}__"
        return sum(1 for r in rows if r.get("sample_id", "").startswith(prefix))
    return len(rows)


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    if args.threads < 1:
        print("ERROR: --threads must be >= 1", file=sys.stderr)
        return 2
    if args.jobs < 1:
        print("ERROR: --jobs must be >= 1", file=sys.stderr)
        return 2

    parta1_work_dir = args.parta1_work_dir if args.parta1_work_dir is not None else default_parta1_work_dir(smoke=args.smoke)
    output_dir = args.output_dir if args.output_dir is not None else default_output_dir(smoke=args.smoke)

    if args.dry_run:
        for tool_path, label in (
            (args.clean_python, "--clean-python"),
            (args.clean_script, "--clean-script"),
            (args.quast_bin, "--quast-bin"),
        ):
            if not Path(tool_path).exists():
                print(
                    f"ERROR: Required container binary/script not found for {label}: {tool_path}. "
                    f"Run this script inside refscaff-core-v1-0-1.",
                    file=sys.stderr,
                )
                return 2

        exp02_pairs = discover_exp02_pairs(args.exp02_work_dir)
        md_available = discover_medusa_dist_pairs(parta1_work_dir)
        if args.smoke:
            exp02_pairs = [p for p in exp02_pairs if p.class_name == args.smoke_class]
            md_available = [p for p in md_available if p.class_name == args.smoke_class]

        md_planned = _count_planned_medusa_dist(args.samples_same_sp_tsv, args.smoke, args.smoke_class)
        gap_levels = 1 + len(FIXED_GAP_BPS)
        labels_per_run = len(QUAST_LABELS)
        total_with_md = len(exp02_pairs) + md_planned
        selected_total = total_with_md if args.include_medusa_dist else len(exp02_pairs)

        print("Part B Dry-Run Summary:")
        print(f"  mode                         : {'smoke' if args.smoke else 'prod'}")
        print(f"  exp02_work_dir               : {args.exp02_work_dir}")
        print(f"  parta1_work_dir              : {parta1_work_dir}")
        print(f"  output_dir (not written)     : {output_dir}")
        print(f"  include_medusa_dist          : {args.include_medusa_dist}")
        print(f"  exp-02 K05_DEFAULT available : {len(exp02_pairs)} scaffolds")
        print(f"  MEDUSA_DIST currently avail  : {len(md_available)} scaffolds")
        print(f"  MEDUSA_DIST planned (SAME_SP): {md_planned} scaffolds (from {args.samples_same_sp_tsv})")
        print(f"  full planned scaffolds       : {total_with_md} ({len(exp02_pairs)} exp-02 + {md_planned} MEDUSA_DIST)")
        print(f"  selected scaffolds (this cfg): {selected_total}")
        print(f"  gap levels per scaffold      : {gap_levels} (native + {list(FIXED_GAP_BPS)})")
        print(f"  scaffold gap evaluations     : {selected_total * gap_levels} ({selected_total} x {gap_levels})")
        print(f"  QUAST labels per run         : {labels_per_run} ({','.join(QUAST_LABELS)})")
        print(f"  expected TSV rows            : {selected_total * labels_per_run} ({selected_total} x {labels_per_run})")
        print(f"  concurrency                  : jobs={args.jobs}, threads={args.threads}")
        print("  tools verified               : OK (clean_python, clean_script, quast_bin)")
        return 0

    pairs = discover_all_pairs(
        exp02_work_dir=args.exp02_work_dir,
        parta1_work_dir=parta1_work_dir,
        include_medusa_dist=args.include_medusa_dist,
        smoke=args.smoke,
        smoke_class=args.smoke_class,
    )
    if not pairs:
        print("ERROR: No AVAILABLE scaffold pairs discovered.", file=sys.stderr)
        return 1

    print(
        f"Discovered {len(pairs)} scaffold pair(s) "
        f"(smoke={args.smoke}, include_medusa_dist={args.include_medusa_dist}, "
        f"output_dir={output_dir})"
    )

    if not args.aggregate_only:
        for tool_path, label in (
            (args.clean_python, "--clean-python"),
            (args.clean_script, "--clean-script"),
            (args.quast_bin, "--quast-bin"),
        ):
            if not Path(tool_path).exists():
                print(
                    f"ERROR: Required container binary/script not found for {label}: {tool_path}. "
                    f"Run this script inside refscaff-core-v1-0-1.",
                    file=sys.stderr,
                )
                return 2

        failures: list[str] = []
        completed = 0
        if args.jobs == 1:
            for pair in pairs:
                try:
                    _, status = run_single_pair(
                        pair,
                        output_dir=output_dir,
                        clean_python=args.clean_python,
                        clean_script=args.clean_script,
                        quast_bin=args.quast_bin,
                        threads=args.threads,
                        skip_existing=args.skip_existing,
                    )
                    completed += 1
                    print(
                        f"[{completed}/{len(pairs)}] {status}: "
                        f"{pair.sample_id}/{pair.source_tool}"
                    )
                except Exception as exc:
                    failures.append(f"{pair.sample_id}/{pair.source_tool}: {exc}")
                    print(
                        f"ERROR [{pair.sample_id}/{pair.source_tool}]: {exc}",
                        file=sys.stderr,
                    )
        else:
            with ThreadPoolExecutor(max_workers=args.jobs) as executor:
                future_map = {
                    executor.submit(
                        run_single_pair,
                        pair,
                        output_dir=output_dir,
                        clean_python=args.clean_python,
                        clean_script=args.clean_script,
                        quast_bin=args.quast_bin,
                        threads=args.threads,
                        skip_existing=args.skip_existing,
                    ): pair
                    for pair in pairs
                }
                for fut in as_completed(future_map):
                    pair = future_map[fut]
                    try:
                        _, status = fut.result()
                        completed += 1
                        print(
                            f"[{completed}/{len(pairs)}] {status}: "
                            f"{pair.sample_id}/{pair.source_tool}"
                        )
                    except Exception as exc:
                        failures.append(f"{pair.sample_id}/{pair.source_tool}: {exc}")
                        print(
                            f"ERROR [{pair.sample_id}/{pair.source_tool}]: {exc}",
                            file=sys.stderr,
                        )

        if failures:
            print(f"ERROR: {len(failures)} pair(s) failed.", file=sys.stderr)
            aggregate_reports(pairs, output_dir)
            return 1

    aggregate_reports(pairs, output_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
