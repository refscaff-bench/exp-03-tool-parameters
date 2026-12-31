#!/usr/bin/env python3
"""Production audit and master-table aggregation for exp-03-tool-parameters (Part 4).

Builds under results/summary_tables/:
  1. exp03_integrity_checks.tsv
  2. partA_failure_audit.tsv        (156 rows)
  3. partA_master_results.tsv       (234 rows = 156 Part A + 78 exp-02 K05_DEFAULT baselines)
  4. partB_master_results.tsv       (680 rows = 85 pairs x 8 labels)
  5. gap_length_audit.tsv           (98 file-level + pooled summaries)

Read-only inputs from exp-02-phylogenetic-distance are never modified.
Python 3.11 safe: no backslashes inside f-strings.
"""

from __future__ import annotations

from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import re
from typing import Any

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
EXP02_ROOT = REPO_ROOT.parent / "exp-02-phylogenetic-distance"
RESULTS_DIR = REPO_ROOT / "results"
OUT_DIR = RESULTS_DIR / "summary_tables"
LOGS_DIR = REPO_ROOT / "logs"

EXP02_MASTER_TSV = EXP02_ROOT / "results" / "summary_tables" / "master_benchmark_results.tsv"
EXP02_FAIL_TSV = EXP02_ROOT / "results" / "03_scaffolding" / "summary_tables" / "failure_audit.tsv"
EXP02_WORK_K05 = EXP02_ROOT / "results" / "03_scaffolding" / "work" / "K05_DEFAULT"

PARTB_TSV = RESULTS_DIR / "partB_gap_padding" / "summary_tables" / "partB_quast_metrics.tsv"
PARTB_WORK = RESULTS_DIR / "partB_gap_padding" / "work"

PARTA_SUITES = [
    ("partA_medusa_same", 39),
    ("partA_multicsar_same", 26),
    ("partA_multicsar_diff", 13),
    ("partA_ragout_same", 52),
    ("partA_ragout_diff", 26),
]

TOOL_KEY_TO_LABEL = {
    "medusa": "Medusa",
    "multicsar": "Multi-CSAR",
    "ragout": "Ragout",
}

EXPECTED_PREEXISTING_CLASSES = frozenset(
    {"Actinomycetes", "Bacteroidia", "Fusobacteriia", "Mollicutes"}
)

LOG_CHECK_PATTERNS = [
    ("exit_137", r"exit(?:ed)?(?: with)?(?: status| code)?\s*137"),
    ("sigkill", r"SIGKILL"),
    ("killed_word", r"\bKilled\b"),
    ("out_of_memory", r"out of memory"),
    ("oom_word", r"\boom\b"),
    ("memory_error", r"MemoryError"),
    ("bad_alloc", r"bad_alloc"),
    ("timed_out", r"timed out"),
    ("timeout_word", r"timeout"),
    ("error_in_rule", r"Error in rule"),
    ("exiting_job_failed", r"Exiting because a job execution failed"),
]

OOM_TIMEOUT_RE = re.compile(
    r"(exit(?:ed)?(?: with)?(?: status| code)?\s*137|SIGKILL|\bKilled\b|out of memory|\boom\b|MemoryError|bad_alloc|timed out|timeout)",
    re.IGNORECASE,
)
OOM_ONLY_RE = re.compile(
    r"(exit(?:ed)?(?: with)?(?: status| code)?\s*137|SIGKILL|\bKilled\b|out of memory|\boom\b|MemoryError|bad_alloc)",
    re.IGNORECASE,
)
SYNTENY_RE = re.compile(r"synteny block", re.IGNORECASE)
N_RUN_RE = re.compile(r"N+")


def clean_str(val: Any) -> str:
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return ""
    return str(val).replace("\r", " ").replace("\n", " ").strip()


def to_float_quast(val: Any) -> float:
    if val is None:
        return float("nan")
    s = str(val).strip()
    if s in ("", "-", "nan", "NaN", "None", "NA", "N/A"):
        return float("nan")
    return float(s)


def parse_quast_report_tsv(report_tsv: Path) -> dict[str, dict[str, float]]:
    """Parse vertical QUAST report.tsv into {assembly_label: {metric_name: float}}."""
    with report_tsv.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    if len(rows) < 2:
        raise ValueError("QUAST report has insufficient rows: " + str(report_tsv))
    header = [h.strip() for h in rows[0]]
    labels = header[1:]
    out: dict[str, dict[str, float]] = {lbl: {} for lbl in labels}
    for row in rows[1:]:
        if not row:
            continue
        metric = row[0].strip()
        for idx, lbl in enumerate(labels, start=1):
            raw = row[idx].strip() if idx < len(row) else ""
            if metric in ("Assembly",):
                continue
            try:
                out[lbl][metric] = to_float_quast(raw)
            except ValueError:
                continue
    return out


def parse_ragout_schedules_from_config(config_yaml: Path) -> dict[str, str]:
    """Parse ragout synteny_blocks_schedule per condition_id using stdlib only."""
    text = config_yaml.read_text(encoding="utf-8")
    # Try PyYAML if available, otherwise simple regex parser
    try:
        import yaml  # type: ignore

        cfg = yaml.safe_load(text)
        schedules: dict[str, str] = {}
        for cond in cfg.get("conditions", []):
            cid = str(cond["condition_id"])
            rp = cond.get("ragout_params", {})
            sched = rp.get("synteny_blocks_schedule", [])
            parts = [",".join(str(int(x)) for x in tier) for tier in sched]
            schedules[cid] = " -> ".join(parts)
        return schedules
    except Exception:
        return {}


def parse_ragout_workdir(workdir: Path, status: str) -> dict[str, Any]:
    """Parse ragout.rcp and skani_triangle.tsv for a Ragout run."""
    rcp_path = workdir / "ragout.rcp"
    skani_path = workdir / "skani_triangle.tsv"
    last_blocks = ""
    has_tree_line = False
    if rcp_path.is_file() and rcp_path.stat().st_size > 0:
        for line in rcp_path.read_text(encoding="utf-8").splitlines():
            s = line.strip()
            if s.startswith(".blocks"):
                parts = s.split("=", 1)
                if len(parts) == 2:
                    last_blocks = parts[1].strip()
            elif s.startswith(".tree"):
                parts = s.split("=", 1)
                if len(parts) == 2 and parts[1].strip():
                    has_tree_line = True

    skani_nonempty = skani_path.is_file() and skani_path.stat().st_size > 0
    skani_tree_generated = bool(skani_nonempty and has_tree_line)

    if status == "SUCCESS":
        if not rcp_path.is_file():
            raise FileNotFoundError("Ragout SUCCESS missing ragout.rcp: " + str(rcp_path))
        if not last_blocks:
            raise ValueError("Ragout SUCCESS ragout.rcp missing .blocks line: " + str(rcp_path))
        winning = last_blocks
    else:
        winning = "NONE"

    return {
        "ragout_winning_blocks": winning,
        "ragout_last_attempted_blocks": last_blocks if last_blocks else "NONE",
        "skani_tree_generated": skani_tree_generated,
        "rcp_exists": rcp_path.is_file(),
        "rcp_has_tree_line": has_tree_line,
        "skani_file_nonempty": skani_nonempty,
    }


def iter_fasta_records(fasta_path: Path):
    """Yield uppercase sequence strings from a FASTA file."""
    chunks: list[str] = []
    in_rec = False
    with fasta_path.open("r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if in_rec:
                    yield "".join(chunks).upper()
                    chunks = []
                in_rec = True
            else:
                chunks.append(line)
        if in_rec:
            yield "".join(chunks).upper()


def fasta_sha256_file(fasta_path: Path) -> str:
    h = hashlib.sha256()
    with fasta_path.open("rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def fasta_seq_signature(fasta_path: Path) -> tuple[Counter[str], Counter[int], int, int]:
    """Return (sha256_multiset, length_multiset, n_seqs, total_bp)."""
    hashes: Counter[str] = Counter()
    lengths: Counter[int] = Counter()
    total_bp = 0
    n_seqs = 0
    for seq in iter_fasta_records(fasta_path):
        n_seqs += 1
        slen = len(seq)
        total_bp += slen
        lengths[slen] += 1
        hashes[hashlib.sha256(seq.encode("ascii")).hexdigest()] += 1
    return hashes, lengths, n_seqs, total_bp


def extract_n_run_lengths(fasta_path: Path) -> tuple[list[int], int, int]:
    """Return (list of N-run lengths across all records, n_seqs, total_bp)."""
    runs: list[int] = []
    n_seqs = 0
    total_bp = 0
    for seq in iter_fasta_records(fasta_path):
        n_seqs += 1
        total_bp += len(seq)
        for m in N_RUN_RE.finditer(seq):
            runs.append(m.end() - m.start())
    return runs, n_seqs, total_bp


def summarize_gap_lengths(lengths: list[int], prefix: str) -> dict[str, Any]:
    n = len(lengths)
    if n == 0:
        return {
            prefix + "_count": 0,
            prefix + "_median": np.nan,
            prefix + "_q25": np.nan,
            prefix + "_q75": np.nan,
            prefix + "_min": np.nan,
            prefix + "_max": np.nan,
            prefix + "_pct_exact_100": np.nan,
        }
    arr = np.asarray(lengths, dtype=float)
    pct100 = 100.0 * float(np.sum(arr == 100.0)) / float(n)
    return {
        prefix + "_count": int(n),
        prefix + "_median": float(np.median(arr)),
        prefix + "_q25": float(np.percentile(arr, 25)),
        prefix + "_q75": float(np.percentile(arr, 75)),
        prefix + "_min": float(np.min(arr)),
        prefix + "_max": float(np.max(arr)),
        prefix + "_pct_exact_100": pct100,
    }


def extract_failure_reason(stderr_clean: str) -> str:
    if not stderr_clean:
        return ""
    idx = stderr_clean.rfind("ERROR:")
    if idx >= 0:
        return stderr_clean[idx:].strip()[:300]
    return ""


def classify_audit(status: str, is_noop: bool, exit_code: int, stderr_clean: str) -> str:
    if status == "SUCCESS":
        return "SILENT_NOOP" if is_noop else "SUCCESS"
    if exit_code in (137, -9) or OOM_ONLY_RE.search(stderr_clean):
        return "FAILED_OOM"
    if SYNTENY_RE.search(stderr_clean):
        return "FAILED_SYNTENY"
    return "FAILED_OTHER"


def read_clean_tsv(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    df.columns = [c.strip() for c in df.columns]
    for col in df.columns:
        df[col] = df[col].astype(str).str.replace("\r", "", regex=False).str.strip()
    return df


def run_integrity_checks(
    parta_audit_df: pd.DataFrame,
    parta_quast_map: dict[tuple[str, str], pd.DataFrame],
    partb_df: pd.DataFrame,
) -> pd.DataFrame:
    checks: list[dict[str, Any]] = []

    def add_check(name: str, expected: Any, observed: Any, passed: bool) -> None:
        checks.append(
            {
                "check": name,
                "expected": str(expected),
                "observed": str(observed),
                "pass": bool(passed),
            }
        )

    parta_log_path = LOGS_DIR / "partA_prod.log"
    partb_log_path = LOGS_DIR / "partB_prod.log"
    parta_log = parta_log_path.read_text(encoding="utf-8", errors="replace")
    partb_log = partb_log_path.read_text(encoding="utf-8", errors="replace")

    for log_name, text in [("partA_prod.log", parta_log), ("partB_prod.log", partb_log)]:
        for pat_name, pat in LOG_CHECK_PATTERNS:
            hits = len(re.findall(pat, text, flags=re.IGNORECASE))
            add_check(
                "log_" + log_name + "_" + pat_name,
                0,
                hits,
                hits == 0,
            )

    # Check Part A completed suites line
    comp_lines = [ln.strip() for ln in parta_log.splitlines() if "Completed suite(s):" in ln]
    expected_suite_names = [s for s, _ in PARTA_SUITES]
    comp_ok = False
    if comp_lines:
        last_comp = comp_lines[-1]
        comp_ok = all(sn in last_comp for sn in expected_suite_names) and "(mode=prod)" in last_comp
    add_check(
        "partA_log_completed_all_5_suites",
        "all 5 suites + mode=prod",
        comp_lines[-1] if comp_lines else "MISSING",
        comp_ok,
    )

    # Check Part A exit codes and stderr_tail
    bad_exit_mask = parta_audit_df["exit_code"].isin([137, -9, 124])
    n_bad_exit = int(bad_exit_mask.sum())
    add_check("partA_bad_exit_codes_137_neg9_124", 0, n_bad_exit, n_bad_exit == 0)

    n_stderr_oom_to = int(
        parta_audit_df["stderr_tail_full"].apply(lambda s: bool(OOM_TIMEOUT_RE.search(s))).sum()
    )
    add_check("partA_stderr_oom_or_timeout_hits", 0, n_stderr_oom_to, n_stderr_oom_to == 0)

    # Check Part A total and per-suite counts
    add_check("partA_total_audit_rows", 156, len(parta_audit_df), len(parta_audit_df) == 156)
    for suite_name, exp_n in PARTA_SUITES:
        obs_n = int((parta_audit_df["suite"] == suite_name).sum())
        add_check("partA_suite_rows_" + suite_name, exp_n, obs_n, obs_n == exp_n)

    # Check every SUCCESS has QUAST tool row, every FAILED has none
    succ_missing = 0
    fail_present = 0
    for _, r in parta_audit_df.iterrows():
        qdf = parta_quast_map[(r["suite"], r["condition_id"])]
        sub = qdf[(qdf["sample_id"] == r["sample_id"]) & (qdf["assembly"] == r["tool_label"])]
        if r["status"] == "SUCCESS":
            if len(sub) != 1:
                succ_missing += 1
        else:
            if len(sub) != 0:
                fail_present += 1
    add_check("partA_success_missing_quast_row", 0, succ_missing, succ_missing == 0)
    add_check("partA_failed_has_unexpected_quast_row", 0, fail_present, fail_present == 0)

    # Part B log OK count and table row count
    ok_pairs = set(re.findall(r"\[(\d+)/85\]\s+OK:\s+(\S+)", partb_log))
    ok_labels = {p[1] for p in ok_pairs}
    add_check("partB_log_distinct_ok_pairs", 85, len(ok_labels), len(ok_labels) == 85)
    add_check("partB_table_rows", 680, len(partb_df), len(partb_df) == 680)
    agg_ok = "Aggregated 680 rows" in partb_log
    add_check("partB_log_aggregated_680_line", True, agg_ok, agg_ok)

    chk_df = pd.DataFrame(checks)
    return chk_df


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # Load exp-02 reference tables (read-only)
    exp02_master = pd.read_csv(EXP02_MASTER_TSV, sep="\t")
    exp02_fail = read_clean_tsv(EXP02_FAIL_TSV)
    assert len(exp02_master) == 78, "Expected 78 rows in exp-02 master, got " + str(len(exp02_master))

    # Build lookup of panel/target metadata from exp-02 master (unique per class_name, tier)
    panel_cols = [
        "class_name",
        "phylum",
        "target_species",
        "tier",
        "cohort_flag",
        "fastani_med_ani",
        "fastani_med_af",
        "skani_med_ani",
        "draft_seqs",
        "draft_bp",
        "target_auNGA_norm",
        "target_misassemblies",
        "target_gf_pct",
        "target_ns_per_100kbp",
    ]
    panel_meta = exp02_master[panel_cols].drop_duplicates(subset=["class_name", "tier"]).copy()
    assert len(panel_meta) == 26, "Expected 26 class x tier rows, got " + str(len(panel_meta))
    panel_lookup: dict[tuple[str, str], dict[str, Any]] = {
        (r["class_name"], r["tier"]): r.to_dict() for _, r in panel_meta.iterrows()
    }

    # Parse exp-02 K05 QUAST report.tsv for Target NGA50/local_mis and baseline local_mis
    exp02_target_extra: dict[str, dict[str, float]] = {}
    exp02_local_mis: dict[tuple[str, str, str], float] = {}
    exp02_ragout_rcp: dict[tuple[str, str], dict[str, Any]] = {}
    for _, er in exp02_master.iterrows():
        cls = str(er["class_name"])
        tier = str(er["tier"])
        tool = str(er["scaffolder"])
        sample_id = cls + "__" + tier
        rep_path = EXP02_WORK_K05 / sample_id / "evaluation" / "quast" / "report.tsv"
        assert rep_path.is_file(), "Missing exp-02 QUAST report: " + str(rep_path)
        qm = parse_quast_report_tsv(rep_path)
        tgt_m = qm["Target"]
        if cls not in exp02_target_extra:
            exp02_target_extra[cls] = {
                "target_NGA50": tgt_m.get("NGA50", float("nan")),
                "target_local_misassemblies": tgt_m.get("# local misassemblies", float("nan")),
            }
        if er["status"] == "SUCCESS":
            exp02_local_mis[(cls, tier, tool)] = qm[tool].get("# local misassemblies", float("nan"))
        else:
            exp02_local_mis[(cls, tier, tool)] = float("nan")
        if tool == "Ragout":
            rcp_workdir = EXP02_WORK_K05 / sample_id / "scaffold" / "ragout" / "workdir"
            exp02_ragout_rcp[(cls, tier)] = parse_ragout_workdir(rcp_workdir, str(er["status"]))

    # Map exp-02 failure audit stderr for failed Ragout DIFF_SP
    exp02_fail_lookup: dict[tuple[str, str], dict[str, Any]] = {}
    for _, fr in exp02_fail.iterrows():
        sid = fr["sample_id"]
        scaf = TOOL_KEY_TO_LABEL[fr["scaffolder"]]
        exp02_fail_lookup[(sid, scaf)] = {
            "exit_code": int(fr["exit_code"]),
            "stderr_tail": clean_str(fr["stderr_tail"]),
        }

    # 1b. Read all 5 Part A suites
    audit_rows: list[dict[str, Any]] = []
    parta_quast_map: dict[tuple[str, str], pd.DataFrame] = {}
    parta_quast_lookup: dict[tuple[str, str, str, str], dict[str, Any]] = {}
    parta_local_mis_lookup: dict[tuple[str, str, str], float] = {}
    noop_disagreements = 0
    target_sig_cache: dict[Path, tuple[Counter[str], Counter[int], int, int]] = {}

    for suite_name, expected_n in PARTA_SUITES:
        suite_dir = RESULTS_DIR / suite_name
        fa_df = read_clean_tsv(suite_dir / "summary_tables" / "failure_audit.tsv")
        q_df = read_clean_tsv(suite_dir / "summary_tables" / "quast_metrics.tsv")
        assert len(fa_df) == expected_n, suite_name + ": expected " + str(expected_n) + ", got " + str(len(fa_df))

        cfg_yaml = REPO_ROOT / "config" / suite_name / "config.yaml"
        ragout_schedules = parse_ragout_schedules_from_config(cfg_yaml) if "ragout" in suite_name else {}

        for cid, g in q_df.groupby("condition_id"):
            parta_quast_map[(suite_name, cid)] = g.copy()
        for _, qr in q_df.iterrows():
            key = (suite_name, qr["condition_id"], qr["sample_id"], qr["assembly"])
            parta_quast_lookup[key] = qr.to_dict()

        for _, fr in fa_df.iterrows():
            cid = fr["condition_id"]
            sid = fr["sample_id"]
            cls, tier = sid.split("__", 1)
            tool_key = fr["scaffolder"]
            tool_label = TOOL_KEY_TO_LABEL[tool_key]
            status = fr["status"]
            exit_code = int(fr["exit_code"])
            wall_seconds = float(fr["wall_seconds"])
            output_bytes = int(fr["output_bytes"]) if fr["output_bytes"] not in ("", "NA") else 0
            output_sha = fr["output_sha256"]
            stderr_full = clean_str(fr["stderr_tail"])
            stderr_trunc = stderr_full[:300]

            job_work = suite_dir / "work" / cid / sid
            tgt_row_q = parta_quast_lookup[(suite_name, cid, sid, "Target")]
            tgt_meta = panel_lookup[(cls, tier)]

            # Assert Part A QUAST Target matches exp-02 target values
            assert abs(to_float_quast(tgt_row_q["auNGA_norm"]) - float(tgt_meta["target_auNGA_norm"])) < 1e-6, (
                "Target auNGA_norm mismatch for " + cid + "/" + sid
            )
            assert abs(to_float_quast(tgt_row_q["contigs"]) - float(tgt_meta["draft_seqs"])) < 1e-3, (
                "Target contigs mismatch for " + cid + "/" + sid
            )
            assert abs(to_float_quast(tgt_row_q["misassemblies"]) - float(tgt_meta["target_misassemblies"])) < 1e-3, (
                "Target misassemblies mismatch for " + cid + "/" + sid
            )
            assert abs(to_float_quast(tgt_row_q["genome_fraction_pct"]) - float(tgt_meta["target_gf_pct"])) < 1e-3, (
                "Target gf mismatch for " + cid + "/" + sid
            )
            assert abs(to_float_quast(tgt_row_q["ns_per_100kbp"]) - float(tgt_meta["target_ns_per_100kbp"])) < 0.01, (
                "Target ns mismatch for " + cid + "/" + sid
            )

            # Parse local_misassemblies from Part A QUAST report.tsv
            rep_tsv = job_work / "evaluation" / "quast" / "report.tsv"
            assert rep_tsv.is_file(), "Missing Part A report.tsv: " + str(rep_tsv)
            qm_parta = parse_quast_report_tsv(rep_tsv)
            if status == "SUCCESS":
                assert tool_label in qm_parta, "Missing " + tool_label + " in " + str(rep_tsv)
                parta_local_mis_lookup[(suite_name, cid, sid)] = qm_parta[tool_label].get(
                    "# local misassemblies", float("nan")
                )
            else:
                parta_local_mis_lookup[(suite_name, cid, sid)] = float("nan")

            # No-op detection
            tgt_fa = job_work / "standardized" / "Target.fasta"
            scf_fa = job_work / "standardized" / (tool_label + ".fasta")
            if status == "SUCCESS":
                tool_row_q = parta_quast_lookup[(suite_name, cid, sid, tool_label)]
                noop_metric_rule = (
                    (to_float_quast(tool_row_q["contigs"]) == to_float_quast(tgt_row_q["contigs"]))
                    and (abs(to_float_quast(tool_row_q["auNGA_norm"]) - to_float_quast(tgt_row_q["auNGA_norm"])) < 1e-9)
                    and (to_float_quast(tool_row_q["misassemblies"]) == to_float_quast(tgt_row_q["misassemblies"]))
                )
                assert tgt_fa.is_file() and scf_fa.is_file(), "Missing standardized FASTAs in " + str(job_work)
                if tgt_fa not in target_sig_cache:
                    target_sig_cache[tgt_fa] = fasta_seq_signature(tgt_fa)
                t_hash, t_len, t_n, _ = target_sig_cache[tgt_fa]
                s_hash, s_len, s_n, _ = fasta_seq_signature(scf_fa)
                noop_seq_identical = bool(s_hash == t_hash)
                noop_len_multiset_identical = bool(s_len == t_len)
                n_seqs_scaffold = int(s_n)
                n_seqs_target = int(t_n)
                noop_disagree = bool(noop_metric_rule != noop_seq_identical)
                if noop_disagree:
                    noop_disagreements += 1
            else:
                noop_metric_rule = False
                noop_seq_identical = False
                noop_len_multiset_identical = False
                n_seqs_scaffold = np.nan
                n_seqs_target = int(tgt_meta["draft_seqs"])
                noop_disagree = False

            is_noop = bool(noop_metric_rule)
            audit_class = classify_audit(status, is_noop, exit_code, stderr_full)
            failure_reason = extract_failure_reason(stderr_full) if status != "SUCCESS" else ""

            # Ragout-specific fields
            if tool_key == "ragout":
                rag_wd = job_work / "scaffold" / "ragout" / "workdir"
                rag_info = parse_ragout_workdir(rag_wd, status)
                rag_win = rag_info["ragout_winning_blocks"]
                rag_last = rag_info["ragout_last_attempted_blocks"]
                rag_skani = bool(rag_info["skani_tree_generated"])
                rag_sched = ragout_schedules.get(cid, "")
            else:
                rag_win = ""
                rag_last = ""
                rag_skani = np.nan
                rag_sched = ""

            audit_rows.append(
                {
                    "suite": suite_name,
                    "condition_id": cid,
                    "sample_id": sid,
                    "class_name": cls,
                    "tier": tier,
                    "scaffolder": tool_key,
                    "tool_label": tool_label,
                    "status": status,
                    "audit_class": audit_class,
                    "exit_code": exit_code,
                    "wall_seconds": wall_seconds,
                    "output_bytes": output_bytes,
                    "output_sha256": output_sha,
                    "noop_metric_rule": noop_metric_rule,
                    "noop_seq_identical": noop_seq_identical,
                    "noop_len_multiset_identical": noop_len_multiset_identical,
                    "noop_rule_disagreement": noop_disagree,
                    "is_noop": is_noop,
                    "n_seqs_scaffold": n_seqs_scaffold,
                    "n_seqs_target": n_seqs_target,
                    "ragout_winning_blocks": rag_win,
                    "ragout_last_attempted_blocks": rag_last,
                    "skani_tree_generated": rag_skani,
                    "ragout_schedule": rag_sched,
                    "failure_reason": failure_reason,
                    "stderr_tail_full": stderr_full,
                    "stderr_tail": stderr_trunc,
                }
            )

    parta_audit_full = pd.DataFrame(audit_rows)
    assert len(parta_audit_full) == 156, "Expected 156 audit rows, got " + str(len(parta_audit_full))
    assert noop_disagreements <= 2, "Too many noop rule disagreements: " + str(noop_disagreements)

    # Save partA_failure_audit.tsv (drop internal stderr_tail_full)
    parta_audit_out = parta_audit_full.drop(columns=["stderr_tail_full"]).copy()
    parta_audit_out.to_csv(OUT_DIR / "partA_failure_audit.tsv", sep="\t", index=False)

    # 1c. Build partA_master_results.tsv (234 rows = 156 tuned + 78 exp-02 defaults)
    master_rows: list[dict[str, Any]] = []

    # Tuned rows (156)
    for _, ar in parta_audit_full.iterrows():
        suite_name = ar["suite"]
        cid = ar["condition_id"]
        sid = ar["sample_id"]
        cls = ar["class_name"]
        tier = ar["tier"]
        tool_label = ar["tool_label"]
        status = ar["status"]
        pm = panel_lookup[(cls, tier)]
        tx = exp02_target_extra[cls]

        t_au = float(pm["target_auNGA_norm"])
        t_nga = float(tx["target_NGA50"])
        t_mis = float(pm["target_misassemblies"])
        t_lmis = float(tx["target_local_misassemblies"])
        t_gf = float(pm["target_gf_pct"])
        t_ns = float(pm["target_ns_per_100kbp"])
        t_ctg = int(pm["draft_seqs"])

        if status == "SUCCESS":
            qr = parta_quast_lookup[(suite_name, cid, sid, tool_label)]
            au_obs = to_float_quast(qr["auNGA_norm"])
            nga_obs = to_float_quast(qr["NGA50"])
            mis_obs = to_float_quast(qr["misassemblies"])
            lmis_obs = float(parta_local_mis_lookup[(suite_name, cid, sid)])
            gf_obs = to_float_quast(qr["genome_fraction_pct"])
            ns_obs = to_float_quast(qr["ns_per_100kbp"])
            ctg_obs = to_float_quast(qr["contigs"])
            tlen_obs = to_float_quast(qr["total_length"])
            ctg_red_obs = (1.0 - ctg_obs / float(t_ctg)) * 100.0
            au_itt, nga_itt, mis_itt, lmis_itt, gf_itt, ns_itt, ctg_itt = (
                au_obs,
                nga_obs,
                mis_obs,
                lmis_obs,
                gf_obs,
                ns_obs,
                ctg_obs,
            )
            ctg_red_itt = ctg_red_obs
            d_au_obs = au_obs - t_au
            d_au_itt = au_itt - t_au
        else:
            au_obs = nga_obs = mis_obs = lmis_obs = gf_obs = ns_obs = ctg_obs = tlen_obs = np.nan
            ctg_red_obs = np.nan
            d_au_obs = np.nan
            au_itt = t_au
            nga_itt = t_nga
            mis_itt = t_mis
            lmis_itt = t_lmis
            gf_itt = t_gf
            ns_itt = t_ns
            ctg_itt = float(t_ctg)
            ctg_red_itt = 0.0
            d_au_itt = 0.0

        master_rows.append(
            {
                "class_name": cls,
                "phylum": pm["phylum"],
                "target_species": pm["target_species"],
                "sample_id": sid,
                "tier": tier,
                "cohort_flag": pm["cohort_flag"],
                "scaffolder": tool_label,
                "condition_id": cid,
                "condition_role": "tuned",
                "source_experiment": "exp-03",
                "status": status,
                "audit_class": ar["audit_class"],
                "is_noop": bool(ar["is_noop"]),
                "ragout_winning_blocks": ar["ragout_winning_blocks"],
                "skani_tree_generated": ar["skani_tree_generated"],
                "fastani_med_ani": float(pm["fastani_med_ani"]),
                "fastani_med_af": float(pm["fastani_med_af"]),
                "skani_med_ani": float(pm["skani_med_ani"]) if pd.notna(pm["skani_med_ani"]) else np.nan,
                "draft_seqs": t_ctg,
                "draft_bp": float(pm["draft_bp"]),
                "target_auNGA_norm": t_au,
                "target_NGA50": t_nga,
                "target_misassemblies": t_mis,
                "target_local_misassemblies": t_lmis,
                "target_gf_pct": t_gf,
                "target_ns_per_100kbp": t_ns,
                "auNGA_norm": au_obs,
                "auNGA_norm_itt": au_itt,
                "delta_auNGA_vs_target": d_au_obs,
                "delta_auNGA_vs_target_itt": d_au_itt,
                "NGA50": nga_obs,
                "NGA50_itt": nga_itt,
                "misassemblies": mis_obs,
                "misassemblies_itt": mis_itt,
                "local_misassemblies": lmis_obs,
                "local_misassemblies_itt": lmis_itt,
                "genome_fraction_pct": gf_obs,
                "genome_fraction_pct_itt": gf_itt,
                "ns_per_100kbp": ns_obs,
                "ns_per_100kbp_itt": ns_itt,
                "contigs": ctg_obs,
                "contigs_itt": ctg_itt,
                "contig_reduction_pct": ctg_red_obs,
                "contig_reduction_pct_itt": ctg_red_itt,
                "total_length": tlen_obs,
                "wall_seconds": float(ar["wall_seconds"]),
            }
        )

    # Baseline rows (78) from exp-02 K05_DEFAULT
    for _, er in exp02_master.iterrows():
        cls = str(er["class_name"])
        tier = str(er["tier"])
        sid = cls + "__" + tier
        tool_label = str(er["scaffolder"])
        status = str(er["status"])
        is_noop = bool(er["is_noop"])
        tx = exp02_target_extra[cls]

        t_au = float(er["target_auNGA_norm"])
        t_nga = float(tx["target_NGA50"])
        t_mis = float(er["target_misassemblies"])
        t_lmis = float(tx["target_local_misassemblies"])
        t_gf = float(er["target_gf_pct"])
        t_ns = float(er["target_ns_per_100kbp"])
        t_ctg = int(er["draft_seqs"])

        if status == "SUCCESS":
            audit_cls = "SILENT_NOOP" if is_noop else "SUCCESS"
            lmis_obs = float(exp02_local_mis[(cls, tier, tool_label)])
            lmis_itt = lmis_obs
            nga_obs = float(er["NGA50"]) if pd.notna(er["NGA50"]) else np.nan
            nga_itt = nga_obs
            ctg_red_obs = float(er["contig_reduction_pct"]) if pd.notna(er["contig_reduction_pct"]) else np.nan
            ctg_red_itt = ctg_red_obs
        else:
            finfo = exp02_fail_lookup[(sid, tool_label)]
            audit_cls = classify_audit(status, False, finfo["exit_code"], finfo["stderr_tail"])
            lmis_obs = np.nan
            lmis_itt = t_lmis
            nga_obs = np.nan
            nga_itt = t_nga
            ctg_red_obs = np.nan
            ctg_red_itt = 0.0

        if tool_label == "Ragout":
            rinfo = exp02_ragout_rcp[(cls, tier)]
            rag_win = rinfo["ragout_winning_blocks"]
            rag_skani = False
        else:
            rag_win = ""
            rag_skani = np.nan

        master_rows.append(
            {
                "class_name": cls,
                "phylum": er["phylum"],
                "target_species": er["target_species"],
                "sample_id": sid,
                "tier": tier,
                "cohort_flag": er["cohort_flag"],
                "scaffolder": tool_label,
                "condition_id": "K05_DEFAULT",
                "condition_role": "default",
                "source_experiment": "exp-02",
                "status": status,
                "audit_class": audit_cls,
                "is_noop": is_noop,
                "ragout_winning_blocks": rag_win,
                "skani_tree_generated": rag_skani,
                "fastani_med_ani": float(er["fastani_med_ani"]),
                "fastani_med_af": float(er["fastani_med_af"]),
                "skani_med_ani": float(er["skani_med_ani"]) if pd.notna(er["skani_med_ani"]) else np.nan,
                "draft_seqs": t_ctg,
                "draft_bp": float(er["draft_bp"]),
                "target_auNGA_norm": t_au,
                "target_NGA50": t_nga,
                "target_misassemblies": t_mis,
                "target_local_misassemblies": t_lmis,
                "target_gf_pct": t_gf,
                "target_ns_per_100kbp": t_ns,
                "auNGA_norm": float(er["auNGA_norm"]) if pd.notna(er["auNGA_norm"]) else np.nan,
                "auNGA_norm_itt": float(er["auNGA_norm_itt"]),
                "delta_auNGA_vs_target": float(er["delta_auNGA_vs_target"]) if pd.notna(er["delta_auNGA_vs_target"]) else np.nan,
                "delta_auNGA_vs_target_itt": float(er["delta_auNGA_vs_target_itt"]),
                "NGA50": nga_obs,
                "NGA50_itt": nga_itt,
                "misassemblies": float(er["misassemblies"]) if pd.notna(er["misassemblies"]) else np.nan,
                "misassemblies_itt": float(er["misassemblies_itt"]),
                "local_misassemblies": lmis_obs,
                "local_misassemblies_itt": lmis_itt,
                "genome_fraction_pct": float(er["genome_fraction_pct"]) if pd.notna(er["genome_fraction_pct"]) else np.nan,
                "genome_fraction_pct_itt": float(er["genome_fraction_pct_itt"]),
                "ns_per_100kbp": float(er["ns_per_100kbp"]) if pd.notna(er["ns_per_100kbp"]) else np.nan,
                "ns_per_100kbp_itt": float(er["ns_per_100kbp_itt"]),
                "contigs": float(er["contigs"]) if pd.notna(er["contigs"]) else np.nan,
                "contigs_itt": float(er["contigs_itt"]),
                "contig_reduction_pct": ctg_red_obs,
                "contig_reduction_pct_itt": ctg_red_itt,
                "total_length": float(er["total_length"]) if pd.notna(er["total_length"]) else np.nan,
                "wall_seconds": float(er["wall_seconds"]),
            }
        )

    parta_master = pd.DataFrame(master_rows)
    assert len(parta_master) == 234, "Expected 234 rows in partA_master, got " + str(len(parta_master))
    parta_master["_role_ord"] = parta_master["condition_role"].map({"default": 0, "tuned": 1})
    parta_master = (
        parta_master.sort_values(
            ["tier", "class_name", "scaffolder", "_role_ord", "condition_id"],
            ascending=[False, True, True, True, True],
        )
        .drop(columns=["_role_ord"])
        .reset_index(drop=True)
    )
    parta_master.to_csv(OUT_DIR / "partA_master_results.tsv", sep="\t", index=False)

    # 1e. Gap length audit (85 native scaffolds + 13 unique Targets = 98 FASTAs)
    partb_raw = pd.read_csv(PARTB_TSV, sep="\t")
    assert len(partb_raw) == 680, "Expected 680 rows in partB_quast_metrics.tsv, got " + str(len(partb_raw))

    # Build expected pair set from Part B
    partb_pairs = sorted(
        {(str(r["sample_id"]), str(r["source_tool"]), str(r["source_condition"]), str(r["class_name"]), str(r["group"]))
         for _, r in partb_raw.iterrows()}
    )
    assert len(partb_pairs) == 85, "Expected 85 Part B pairs, got " + str(len(partb_pairs))

    # Scan 13 Targets (SAME_SP) and verify identical sha256 to DIFF_SP Target
    classes_13 = sorted({p[3] for p in partb_pairs})
    assert len(classes_13) == 13, "Expected 13 classes, got " + str(len(classes_13))

    gap_file_rows: list[dict[str, Any]] = []
    pooled_buckets: dict[tuple[str, str], list[tuple[list[int], list[int], list[int]]]] = {}
    pooled_tool_buckets: dict[str, list[tuple[list[int], list[int], list[int]]]] = {}
    target_ge10_by_class: dict[str, int] = {}

    for cls in classes_13:
        same_t = EXP02_WORK_K05 / (cls + "__SAME_SP") / "standardized" / "Target.fasta"
        diff_t = EXP02_WORK_K05 / (cls + "__DIFF_SP") / "standardized" / "Target.fasta"
        assert same_t.is_file() and diff_t.is_file(), "Missing Target FASTA for " + cls
        assert fasta_sha256_file(same_t) == fasta_sha256_file(diff_t), (
            "SAME_SP vs DIFF_SP Target.fasta sha256 mismatch for " + cls
        )
        all_runs, n_seqs, total_bp = extract_n_run_lengths(same_t)
        lt10 = [x for x in all_runs if x < 10]
        ge10 = [x for x in all_runs if x >= 10]
        target_ge10_by_class[cls] = len(ge10)

        row: dict[str, Any] = {
            "level": "file",
            "source_experiment": "exp-02",
            "source_tool": "Target",
            "tier": "TARGET",
            "class_name": cls,
            "n_files": 1,
            "n_seqs": n_seqs,
            "total_bp": total_bp,
            "target_ge10_count": len(ge10),
            "introduced_ge10_count": 0,
            "lt10_count_file_median": float(len(lt10)),
            "ge10_count_file_median": float(len(ge10)),
            "all_count_file_median": float(len(all_runs)),
        }
        row.update(summarize_gap_lengths(lt10, "lt10"))
        row.update(summarize_gap_lengths(ge10, "ge10"))
        row.update(summarize_gap_lengths(all_runs, "all"))
        gap_file_rows.append(row)

        pooled_buckets.setdefault(("Target", "TARGET"), []).append((lt10, ge10, all_runs))
        pooled_tool_buckets.setdefault("Target", []).append((lt10, ge10, all_runs))

    # Assert Target-derived classes with >=10 bp N-gaps matches expected 4 classes
    derived_preexisting = frozenset(c for c, cnt in target_ge10_by_class.items() if cnt >= 1)
    assert derived_preexisting == EXPECTED_PREEXISTING_CLASSES, (
        "Target >=10bp N-gap classes mismatch: got " + str(sorted(derived_preexisting))
    )

    # Scan 85 native scaffold FASTAs
    for sid, src_tool, src_cond, cls, tier in partb_pairs:
        if src_tool == "MEDUSA_DIST":
            fa_path = RESULTS_DIR / "partA_medusa_same" / "work" / "MEDUSA_DIST" / sid / "standardized" / "Medusa.fasta"
            src_exp = "exp-03"
        else:
            manifest_path = EXP02_WORK_K05 / sid / "standardized" / "assemblies_manifest.json"
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            assert manifest["assemblies"][src_tool]["status"] == "AVAILABLE", (
                "exp-02 manifest not AVAILABLE for " + sid + "/" + src_tool
            )
            fa_path = EXP02_WORK_K05 / sid / "standardized" / (src_tool + ".fasta")
            src_exp = "exp-02"
        assert fa_path.is_file() and fa_path.stat().st_size > 0, "Missing native FASTA: " + str(fa_path)

        all_runs, n_seqs, total_bp = extract_n_run_lengths(fa_path)
        lt10 = [x for x in all_runs if x < 10]
        ge10 = [x for x in all_runs if x >= 10]
        tgt_ge10 = target_ge10_by_class[cls]

        row = {
            "level": "file",
            "source_experiment": src_exp,
            "source_tool": src_tool,
            "tier": tier,
            "class_name": cls,
            "n_files": 1,
            "n_seqs": n_seqs,
            "total_bp": total_bp,
            "target_ge10_count": tgt_ge10,
            "introduced_ge10_count": len(ge10) - tgt_ge10,
            "lt10_count_file_median": float(len(lt10)),
            "ge10_count_file_median": float(len(ge10)),
            "all_count_file_median": float(len(all_runs)),
        }
        row.update(summarize_gap_lengths(lt10, "lt10"))
        row.update(summarize_gap_lengths(ge10, "ge10"))
        row.update(summarize_gap_lengths(all_runs, "all"))
        gap_file_rows.append(row)

        pooled_buckets.setdefault((src_tool, tier), []).append((lt10, ge10, all_runs))
        pooled_tool_buckets.setdefault(src_tool, []).append((lt10, ge10, all_runs))

    assert len(gap_file_rows) == 98, "Expected 98 file-level gap rows, got " + str(len(gap_file_rows))

    # Build pooled summaries
    gap_all_rows = list(gap_file_rows)
    for (src_tool, tier), items in sorted(pooled_buckets.items()):
        p_lt10 = [x for it in items for x in it[0]]
        p_ge10 = [x for it in items for x in it[1]]
        p_all = [x for it in items for x in it[2]]
        prow: dict[str, Any] = {
            "level": "pooled_by_tool_tier",
            "source_experiment": "exp-03" if src_tool == "MEDUSA_DIST" else "exp-02",
            "source_tool": src_tool,
            "tier": tier,
            "class_name": "ALL",
            "n_files": len(items),
            "n_seqs": np.nan,
            "total_bp": np.nan,
            "target_ge10_count": np.nan,
            "introduced_ge10_count": np.nan,
            "lt10_count_file_median": float(np.median([len(it[0]) for it in items])),
            "ge10_count_file_median": float(np.median([len(it[1]) for it in items])),
            "all_count_file_median": float(np.median([len(it[2]) for it in items])),
        }
        prow.update(summarize_gap_lengths(p_lt10, "lt10"))
        prow.update(summarize_gap_lengths(p_ge10, "ge10"))
        prow.update(summarize_gap_lengths(p_all, "all"))
        gap_all_rows.append(prow)

    for src_tool, items in sorted(pooled_tool_buckets.items()):
        p_lt10 = [x for it in items for x in it[0]]
        p_ge10 = [x for it in items for x in it[1]]
        p_all = [x for it in items for x in it[2]]
        prow = {
            "level": "pooled_by_tool",
            "source_experiment": "exp-03" if src_tool == "MEDUSA_DIST" else "exp-02",
            "source_tool": src_tool,
            "tier": "ALL",
            "class_name": "ALL",
            "n_files": len(items),
            "n_seqs": np.nan,
            "total_bp": np.nan,
            "target_ge10_count": np.nan,
            "introduced_ge10_count": np.nan,
            "lt10_count_file_median": float(np.median([len(it[0]) for it in items])),
            "ge10_count_file_median": float(np.median([len(it[1]) for it in items])),
            "all_count_file_median": float(np.median([len(it[2]) for it in items])),
        }
        prow.update(summarize_gap_lengths(p_lt10, "lt10"))
        prow.update(summarize_gap_lengths(p_ge10, "ge10"))
        prow.update(summarize_gap_lengths(p_all, "all"))
        gap_all_rows.append(prow)

    gap_df = pd.DataFrame(gap_all_rows)
    gap_df.to_csv(OUT_DIR / "gap_length_audit.tsv", sep="\t", index=False)

    # 1d. Enrich Part B master results (680 rows) from raw report.tsv files
    raw_report_cache: dict[tuple[str, str], dict[str, dict[str, float]]] = {}
    for sid, src_tool, _, _, _ in partb_pairs:
        rep_tsv = PARTB_WORK / sid / src_tool / "quast" / "report.tsv"
        assert rep_tsv.is_file() and rep_tsv.stat().st_size > 0, "Missing Part B report.tsv: " + str(rep_tsv)
        raw_report_cache[(sid, src_tool)] = parse_quast_report_tsv(rep_tsv)

    def nums_equal(a: float, b: float, tol: float = 1e-6) -> bool:
        if math.isnan(a) and math.isnan(b):
            return True
        if math.isnan(a) or math.isnan(b):
            return False
        return abs(a - b) <= tol

    partb_enriched_rows: list[dict[str, Any]] = []
    for _, br in partb_raw.iterrows():
        d = br.to_dict()
        sid = str(d["sample_id"])
        src_tool = str(d["source_tool"])
        cls = str(d["class_name"])
        tier = str(d["group"])
        asm = str(d["assembly"])

        qm = raw_report_cache[(sid, src_tool)]
        assert asm in qm, "Label " + asm + " missing in " + sid + "/" + src_tool
        md = qm[asm]
        ref_au = qm["Reference"].get("auNGA", float("nan"))
        raw_au = md.get("auNGA", float("nan"))
        recomp_au_norm = raw_au / ref_au if (not math.isnan(raw_au) and not math.isnan(ref_au) and ref_au > 0) else float("nan")

        raw_ext = md.get("# scaffold gap ext. mis.", float("nan"))
        raw_loc = md.get("# scaffold gap loc. mis.", float("nan"))
        raw_ctg = md.get("# contigs", float("nan"))
        raw_tlen = md.get("Total length", float("nan"))
        raw_n50 = md.get("N50", float("nan"))
        raw_nga50 = md.get("NGA50", float("nan"))
        raw_local_mis = md.get("# local misassemblies", float("nan"))

        # Strict verification against existing partB_quast_metrics.tsv
        assert nums_equal(to_float_quast(d["scaffold_gap_ext_mis"]), raw_ext, 1e-6), "ext mis mismatch " + sid + "/" + src_tool + "/" + asm
        assert nums_equal(to_float_quast(d["scaffold_gap_loc_mis"]), raw_loc, 1e-6), "loc mis mismatch " + sid + "/" + src_tool + "/" + asm
        assert nums_equal(to_float_quast(d["contigs"]), raw_ctg, 1e-6), "contigs mismatch " + sid + "/" + src_tool + "/" + asm
        assert nums_equal(to_float_quast(d["total_length"]), raw_tlen, 1e-6), "total_length mismatch " + sid + "/" + src_tool + "/" + asm
        assert nums_equal(to_float_quast(d["N50"]), raw_n50, 1e-6), "N50 mismatch " + sid + "/" + src_tool + "/" + asm
        assert nums_equal(to_float_quast(d["NGA50"]), raw_nga50, 1e-6), "NGA50 mismatch " + sid + "/" + src_tool + "/" + asm
        assert nums_equal(to_float_quast(d["local_misassemblies"]), raw_local_mis, 1e-6), "local_mis mismatch " + sid + "/" + src_tool + "/" + asm
        assert nums_equal(to_float_quast(d["auNGA_norm"]), recomp_au_norm, 1e-6), "auNGA_norm mismatch " + sid + "/" + src_tool + "/" + asm

        pm = panel_lookup[(cls, tier)]
        has_pre = bool(d["has_target_preexisting_ngaps"])
        expected_pre = cls in EXPECTED_PREEXISTING_CLASSES
        assert has_pre == expected_pre, "has_target_preexisting_ngaps mismatch for " + cls
        assert has_pre == (target_ge10_by_class[cls] >= 1), "Target N-gap audit mismatch for " + cls

        d["scaffold_gap_ext_mis"] = raw_ext
        d["scaffold_gap_loc_mis"] = raw_loc
        d["n_contigs"] = raw_ctg
        d["total_length"] = raw_tlen
        d["N50"] = raw_n50
        d["NGA50_raw"] = raw_nga50
        d["local_misassemblies_raw"] = raw_local_mis
        d["cohort_flag"] = pm["cohort_flag"]
        d["fastani_med_ani"] = float(pm["fastani_med_ani"])
        d["fastani_med_af"] = float(pm["fastani_med_af"])
        d["gap_level"] = asm
        d["has_target_preexisting_ngaps"] = has_pre
        d["clean_target_no_ngaps"] = not has_pre
        partb_enriched_rows.append(d)

    partb_master = pd.DataFrame(partb_enriched_rows)
    assert len(partb_master) == 680, "Expected 680 rows in partB_master, got " + str(len(partb_master))
    clean_classes = sorted(partb_master.loc[partb_master["clean_target_no_ngaps"], "class_name"].unique().tolist())
    assert len(clean_classes) == 9, "Expected 9 clean classes, got " + str(len(clean_classes))
    partb_master.to_csv(OUT_DIR / "partB_master_results.tsv", sep="\t", index=False)

    # 1a. Integrity checks
    integrity_df = run_integrity_checks(parta_audit_full, parta_quast_map, partb_master)
    integrity_df.to_csv(OUT_DIR / "exp03_integrity_checks.tsv", sep="\t", index=False)
    n_failed_checks = int((~integrity_df["pass"]).sum())
    assert n_failed_checks == 0, "Integrity check failures:\n" + integrity_df[~integrity_df["pass"]].to_string(index=False)

    # Stdout summary
    print("=== exp-03 Part 4 Audit & Aggregation Summary ===")
    print("Integrity checks: " + str(len(integrity_df)) + "/" + str(len(integrity_df)) + " PASS")
    print("partA_failure_audit.tsv: " + str(len(parta_audit_out)) + " rows")
    print("audit_class counts:")
    for k, v in parta_audit_out["audit_class"].value_counts().sort_index().items():
        print("  " + str(k) + ": " + str(int(v)))
    print("noop rule disagreements: " + str(noop_disagreements))
    print("partA_master_results.tsv: " + str(len(parta_master)) + " rows")
    print("partB_master_results.tsv: " + str(len(partb_master)) + " rows (9 clean classes)")
    print("gap_length_audit.tsv: " + str(len(gap_df)) + " rows (98 file-level)")
    print("Pooled gap summary:")
    pooled = gap_df[gap_df["level"] == "pooled_by_tool"][
        ["source_tool", "n_files", "lt10_count", "ge10_count", "ge10_median", "ge10_pct_exact_100"]
    ]
    print(pooled.to_string(index=False))


if __name__ == "__main__":
    main()
