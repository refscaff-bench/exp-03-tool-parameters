#!/usr/bin/env python3
"""Live progress monitor for exp-03-tool-parameters (Part A + Part B).

Python 3.11 compatible (stdlib only, no backslashes inside f-strings).
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import sys
import time

REPO_ROOT = Path(__file__).resolve().parent.parent

FIXED_GAP_BPS = (100, 500, 1000, 5000, 15000)

PARTA_SUITES = (
    ("partA_medusa_same", "medusa", 39, 3, 13, 3, 1),
    ("partA_multicsar_same", "multicsar", 26, 2, 13, 2, 1),
    ("partA_multicsar_diff", "multicsar", 13, 1, 13, 1, 1),
    ("partA_ragout_same", "ragout", 52, 4, 13, 4, 1),
    ("partA_ragout_diff", "ragout", 26, 2, 13, 2, 1),
)

PARTB_EXPECTED_PROD_GROUPS = 85  # 72 exp-02 + 13 MEDUSA_DIST
PARTB_EXPECTED_PROD_ROWS = 680   # 85 x 8 QUAST labels
PARTB_EXPECTED_SMOKE_GROUPS = 6  # 5 Chlamydiia exp-02 + 1 MEDUSA_DIST
PARTB_EXPECTED_SMOKE_ROWS = 48   # 6 x 8 QUAST labels


@dataclass
class SuiteStats:
    name: str
    done: int
    expected: int
    success: int
    failed: int
    quast_done: int
    quast_expected: int
    job_wall_sum: float
    elapsed_wall: float | None
    finalized: bool


def format_duration(seconds: float | None) -> str:
    if seconds is None or seconds < 0:
        return "-"
    total_sec = int(round(seconds))
    hours, rem = divmod(total_sec, 3600)
    minutes, secs = divmod(rem, 60)
    if hours > 0:
        return f"{hours}h {minutes:02d}m {secs:02d}s"
    if minutes > 0:
        return f"{minutes}m {secs:02d}s"
    return f"{secs}s"


def _scan_dir_mtimes(roots: list[Path]) -> tuple[float | None, float | None]:
    earliest: float | None = None
    latest: float | None = None
    for root in roots:
        if not root.exists():
            continue
        if root.is_file():
            try:
                mt = root.stat().st_mtime
            except OSError:
                continue
            earliest = mt if earliest is None else min(earliest, mt)
            latest = mt if latest is None else max(latest, mt)
            continue
        for dirpath, _, filenames in os.walk(root):
            for fname in filenames:
                fpath = Path(dirpath) / fname
                try:
                    mt = fpath.stat().st_mtime
                except OSError:
                    continue
                earliest = mt if earliest is None else min(earliest, mt)
                latest = mt if latest is None else max(latest, mt)
    return earliest, latest


def collect_parta_suite(
    results_root: Path,
    suite_name: str,
    scaffolder: str,
    expected_jobs: int,
    expected_quast: int,
) -> SuiteStats:
    suite_dir = results_root / suite_name
    if not suite_dir.is_dir():
        return SuiteStats(
            name=suite_name,
            done=0,
            expected=expected_jobs,
            success=0,
            failed=0,
            quast_done=0,
            quast_expected=expected_quast,
            job_wall_sum=0.0,
            elapsed_wall=None,
            finalized=False,
        )

    records: dict[tuple[str, str, str], tuple[str, float]] = {}
    audit_path = suite_dir / "summary_tables" / "failure_audit.tsv"
    finalized = audit_path.is_file() and audit_path.stat().st_size > 0

    if finalized:
        with audit_path.open("r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                cid = (row.get("condition_id") or "").strip()
                sid = (row.get("sample_id") or "").strip()
                scf = (row.get("scaffolder") or scaffolder).strip()
                status = (row.get("status") or "").strip().upper()
                raw_wall = (row.get("wall_seconds") or "0").strip()
                try:
                    wall = float(raw_wall) if raw_wall else 0.0
                except ValueError:
                    wall = 0.0
                if cid and sid:
                    records[(cid, sid, scf)] = (status, wall)

    work_dir = suite_dir / "work"
    quast_keys: set[tuple[str, str]] = set()
    if work_dir.is_dir():
        for status_file in work_dir.glob("*/*/scaffold/*/job_status.json"):
            try:
                data = json.loads(status_file.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError):
                continue
            cid = str(data.get("condition_id", "")).strip()
            sid = str(data.get("sample_id", "")).strip()
            scf = str(data.get("scaffolder", scaffolder)).strip()
            status = str(data.get("status", "")).strip().upper()
            try:
                wall = float(data.get("wall_seconds", 0.0) or 0.0)
            except (TypeError, ValueError):
                wall = 0.0
            key = (cid, sid, scf)
            if cid and sid and key not in records:
                records[key] = (status, wall)

        for qfile in work_dir.glob("*/*/evaluation/quast/report.tsv"):
            try:
                if qfile.stat().st_size > 0:
                    sample_dir = qfile.parents[2]
                    cond_dir = sample_dir.parent
                    quast_keys.add((cond_dir.name, sample_dir.name))
            except OSError:
                continue

    quast_tsv = suite_dir / "summary_tables" / "quast_metrics.tsv"
    if not quast_keys and quast_tsv.is_file() and quast_tsv.stat().st_size > 0:
        with quast_tsv.open("r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                cid = (row.get("condition_id") or "").strip()
                sid = (row.get("sample_id") or "").strip()
                if cid and sid:
                    quast_keys.add((cid, sid))

    success_cnt = sum(1 for st, _ in records.values() if st == "SUCCESS")
    failed_cnt = sum(1 for st, _ in records.values() if st != "SUCCESS")
    done_cnt = len(records)
    job_wall_sum = sum(w for _, w in records.values())

    earliest, latest = _scan_dir_mtimes(
        [suite_dir / "provenance", suite_dir / "work", suite_dir / "summary_tables"]
    )
    elapsed_wall: float | None = None
    if earliest is not None:
        if finalized and latest is not None:
            elapsed_wall = max(0.0, latest - earliest)
        elif done_cnt >= expected_jobs and latest is not None:
            elapsed_wall = max(0.0, latest - earliest)
        else:
            elapsed_wall = max(0.0, time.time() - earliest)

    return SuiteStats(
        name=suite_name,
        done=done_cnt,
        expected=expected_jobs,
        success=success_cnt,
        failed=failed_cnt,
        quast_done=len(quast_keys),
        quast_expected=expected_quast,
        job_wall_sum=job_wall_sum,
        elapsed_wall=elapsed_wall,
        finalized=finalized,
    )


def collect_partb_stats(results_root: Path, mode: str) -> tuple[SuiteStats, int, int]:
    partb_dir = results_root / "partB_gap_padding"
    if mode == "smoke":
        expected_groups = PARTB_EXPECTED_SMOKE_GROUPS
        expected_rows = PARTB_EXPECTED_SMOKE_ROWS
    else:
        expected_groups = PARTB_EXPECTED_PROD_GROUPS
        expected_rows = PARTB_EXPECTED_PROD_ROWS

    if not partb_dir.is_dir():
        return (
            SuiteStats(
                name="partB_gap_padding",
                done=0,
                expected=expected_groups,
                success=0,
                failed=0,
                quast_done=0,
                quast_expected=expected_groups,
                job_wall_sum=0.0,
                elapsed_wall=None,
                finalized=False,
            ),
            0,
            expected_rows,
        )

    metrics_tsv = partb_dir / "summary_tables" / "partB_quast_metrics.tsv"
    finalized = metrics_tsv.is_file() and metrics_tsv.stat().st_size > 0
    tsv_rows = 0
    if finalized:
        with metrics_tsv.open("r", encoding="utf-8", newline="") as fh:
            tsv_rows = sum(1 for _ in csv.DictReader(fh, delimiter="\t"))

    work_dir = partb_dir / "work"
    success_cnt = 0
    failed_cnt = 0
    if work_dir.is_dir():
        for sample_dir in sorted(work_dir.iterdir()):
            if not sample_dir.is_dir():
                continue
            for tool_dir in sorted(sample_dir.iterdir()):
                if not tool_dir.is_dir():
                    continue
                report_tsv = tool_dir / "quast" / "report.tsv"
                pads_ok = all(
                    (tool_dir / f"pad_{bp}_clean_report.json").is_file()
                    and (tool_dir / f"pad_{bp}_clean_report.json").stat().st_size > 0
                    for bp in FIXED_GAP_BPS
                )
                if report_tsv.is_file() and report_tsv.stat().st_size > 0 and pads_ok:
                    success_cnt += 1
                elif finalized:
                    failed_cnt += 1

    done_cnt = success_cnt + failed_cnt
    earliest, latest = _scan_dir_mtimes([partb_dir / "work", partb_dir / "summary_tables"])
    elapsed_wall: float | None = None
    if earliest is not None:
        if finalized and latest is not None:
            elapsed_wall = max(0.0, latest - earliest)
        elif done_cnt >= expected_groups and latest is not None:
            elapsed_wall = max(0.0, latest - earliest)
        else:
            elapsed_wall = max(0.0, time.time() - earliest)

    return (
        SuiteStats(
            name="partB_gap_padding",
            done=done_cnt,
            expected=expected_groups,
            success=success_cnt,
            failed=failed_cnt,
            quast_done=success_cnt,
            quast_expected=expected_groups,
            job_wall_sum=0.0,
            elapsed_wall=elapsed_wall,
            finalized=finalized,
        ),
        tsv_rows,
        expected_rows,
    )


def render_snapshot(results_root: Path, mode: str) -> str:
    now_str = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")
    lines: list[str] = []
    lines.append(f"exp-03-tool-parameters Monitor [{mode}] | {now_str}")
    lines.append(f"Results root: {results_root}")

    header = (
        f"{'Suite':<22} {'Done/Exp':>9} {'SUCCESS':>8} {'FAILED':>7} "
        f"{'QUAST':>9} {'JobSum':>11} {'Elapsed':>11}  {'State'}"
    )
    sep = "-" * len(header)
    lines.append(sep)
    lines.append(header)
    lines.append(sep)

    parta_stats: list[SuiteStats] = []
    for name, scf, p_jobs, _p_cond, _p_s, s_jobs, _s_s in PARTA_SUITES:
        exp_jobs = s_jobs if mode == "smoke" else p_jobs
        exp_quast = s_jobs if mode == "smoke" else p_jobs
        st = collect_parta_suite(results_root, name, scf, exp_jobs, exp_quast)
        parta_stats.append(st)

        if st.finalized and st.done >= st.expected:
            state = "DONE"
        elif st.done > 0 or st.elapsed_wall is not None:
            state = "RUNNING"
        else:
            state = "PENDING"

        done_str = f"{st.done}/{st.expected}"
        quast_str = f"{st.quast_done}/{st.quast_expected}"
        job_sum_str = format_duration(st.job_wall_sum) if st.done > 0 else "-"
        elapsed_str = format_duration(st.elapsed_wall)
        lines.append(
            f"{st.name:<22} {done_str:>9} {st.success:>8} {st.failed:>7} "
            f"{quast_str:>9} {job_sum_str:>11} {elapsed_str:>11}  {state}"
        )

    pa_done = sum(s.done for s in parta_stats)
    pa_exp = sum(s.expected for s in parta_stats)
    pa_ok = sum(s.success for s in parta_stats)
    pa_fail = sum(s.failed for s in parta_stats)
    pa_q_done = sum(s.quast_done for s in parta_stats)
    pa_q_exp = sum(s.quast_expected for s in parta_stats)
    pa_job_sum = sum(s.job_wall_sum for s in parta_stats)
    pa_elapsed_vals = [s.elapsed_wall for s in parta_stats if s.elapsed_wall is not None]
    pa_elapsed = sum(pa_elapsed_vals) if pa_elapsed_vals else None
    pa_state = "DONE" if (all(s.finalized for s in parta_stats) and pa_done >= pa_exp) else (
        "RUNNING" if pa_done > 0 or pa_elapsed is not None else "PENDING"
    )

    lines.append(sep)
    pa_done_str = f"{pa_done}/{pa_exp}"
    pa_quast_str = f"{pa_q_done}/{pa_q_exp}"
    pa_job_sum_str = format_duration(pa_job_sum) if pa_done > 0 else "-"
    lines.append(
        f"{'Part A Subtotal':<22} {pa_done_str:>9} {pa_ok:>8} {pa_fail:>7} "
        f"{pa_quast_str:>9} {pa_job_sum_str:>11} {format_duration(pa_elapsed):>11}  {pa_state}"
    )

    pb_stat, pb_rows, pb_exp_rows = collect_partb_stats(results_root, mode)
    pb_done_str = f"{pb_stat.done}/{pb_stat.expected}"
    pb_quast_str = f"{pb_stat.quast_done}/{pb_stat.quast_expected}"
    pb_state = "DONE" if (pb_stat.finalized and pb_stat.done >= pb_stat.expected) else (
        "RUNNING" if pb_stat.done > 0 or pb_stat.elapsed_wall is not None else "PENDING"
    )
    lines.append(sep)
    lines.append(
        f"{pb_stat.name:<22} {pb_done_str:>9} {pb_stat.success:>8} {pb_stat.failed:>7} "
        f"{pb_quast_str:>9} {'-':>11} {format_duration(pb_stat.elapsed_wall):>11}  {pb_state}"
    )
    lines.append(sep)
    lines.append(
        f"Part B TSV rows: {pb_rows}/{pb_exp_rows} | "
        f"Total wall (sum of suites): {format_duration((pa_elapsed or 0.0) + (pb_stat.elapsed_wall or 0.0)) if (pa_elapsed is not None or pb_stat.elapsed_wall is not None) else '-'}"
    )
    return "\n".join(lines)


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Live progress monitor for exp-03-tool-parameters (Part A + Part B)."
    )
    parser.add_argument(
        "--mode",
        choices=("prod", "smoke"),
        default="prod",
        help="Monitor production or smoke outputs (default: prod).",
    )
    parser.add_argument(
        "--watch",
        type=int,
        default=0,
        help="Refresh interval in seconds (0 = print once and exit).",
    )
    parser.add_argument(
        "--results-dir",
        type=Path,
        default=None,
        help="Override results root directory.",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    if args.watch < 0:
        print("ERROR: --watch must be >= 0", file=sys.stderr)
        return 2

    if args.results_dir is not None:
        results_root = args.results_dir
    elif args.mode == "smoke":
        results_root = REPO_ROOT / "results" / "smoke"
    else:
        results_root = REPO_ROOT / "results"

    if args.watch == 0:
        print(render_snapshot(results_root, args.mode))
        return 0

    try:
        while True:
            sys.stdout.write("\033[2J\033[H")
            print(render_snapshot(results_root, args.mode))
            print(f"\nRefreshing every {args.watch}s (Ctrl-C to exit)...")
            sys.stdout.flush()
            time.sleep(args.watch)
    except KeyboardInterrupt:
        print("\nMonitor stopped.")
        return 0


if __name__ == "__main__":
    sys.exit(main())
