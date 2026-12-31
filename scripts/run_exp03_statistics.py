#!/usr/bin/env python3
"""Paired non-parametric statistical analysis for exp-03-tool-parameters (Part 4).

Generates under results/summary_tables/:
  1. partA_descriptive_summary.tsv
  2. partA_wilcoxon_vs_default.tsv
  3. partA_friedman_within_tool.tsv
  4. partB_gap_padding_stats.tsv
  5. partB_descriptive_summary.tsv
  6. partA2_diff_sp_rescue_table.tsv

Optionally writes a Markdown summary report when --report-md is provided.

Python 3.11 safe: no backslashes inside f-strings.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = REPO_ROOT / "results" / "summary_tables"

PARTA_MASTER_TSV = OUT_DIR / "partA_master_results.tsv"
PARTB_MASTER_TSV = OUT_DIR / "partB_master_results.tsv"

TOOLS = ["Medusa", "Multi-CSAR", "Ragout"]
PARTB_TOOLS = ["Medusa", "Multi-CSAR", "Ragout", "MEDUSA_DIST"]
GAP_LEVELS = ["native", "pad_100", "pad_500", "pad_1000", "pad_5000", "pad_15000"]

# Direction map: True = higher is better, False = lower is better
HIGHER_IS_BETTER = {
    "auNGA_norm": True,
    "auNGA_norm_itt": True,
    "NGA50": True,
    "NGA50_itt": True,
    "genome_fraction_pct": True,
    "genome_fraction_pct_itt": True,
    "misassemblies": False,
    "misassemblies_itt": False,
    "local_misassemblies": False,
    "local_misassemblies_itt": False,
    "ns_per_100kbp": False,
    "ns_per_100kbp_itt": False,
    "wall_seconds": False,
    "scaffold_gap_ext_mis": False,
    "scaffold_gap_loc_mis": False,
}


def holm_adjust(pvals):
    m = len(pvals)
    order = np.argsort(pvals)
    adj = np.empty(m, dtype=float)
    running_max = 0.0
    for rank, idx in enumerate(order):
        p = pvals[idx]
        if np.isnan(p):
            adj[idx] = np.nan
        else:
            val = min(1.0, (m - rank) * p)
            running_max = max(running_max, val)
            adj[idx] = running_max
    return adj


def paired_wilcoxon_r(x, y):
    """Two-sided paired Wilcoxon signed-rank test + matched-pairs rank-biserial r."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    mask = ~(np.isnan(x) | np.isnan(y))
    x, y = x[mask], y[mask]
    diff = x - y
    nz = diff[diff != 0.0]
    n_pairs = len(x)
    n_nz = len(nz)
    if n_nz == 0:
        return n_pairs, n_nz, np.nan, 1.0, 0.0
    res = stats.wilcoxon(x, y, zero_method="wilcox", alternative="two-sided", method="auto")
    ranks = stats.rankdata(np.abs(nz))
    w_plus = float(np.sum(ranks[nz > 0]))
    w_minus = float(np.sum(ranks[nz < 0]))
    denom = w_plus + w_minus
    r_rb = (w_plus - w_minus) / denom if denom > 0 else 0.0
    return n_pairs, n_nz, float(res.statistic), float(res.pvalue), float(r_rb)


def subset_role(tier: str, subset: str) -> str:
    if tier == "SAME_SP":
        return "primary" if subset == "all_13" else "sensitivity"
    return "primary" if subset == "true_cross_sp_12" else "sensitivity"


def filter_subset(df: pd.DataFrame, subset: str) -> pd.DataFrame:
    if subset == "all_13":
        return df.copy()
    if subset == "true_cross_sp_12":
        return df[df["cohort_flag"] == "true_cross_species"].copy()
    raise ValueError("Unknown subset: " + subset)


def qstats(series: pd.Series) -> tuple[float, float, float, float]:
    vals = pd.to_numeric(series, errors="coerce").dropna().to_numpy(dtype=float)
    if len(vals) == 0:
        return np.nan, np.nan, np.nan, np.nan
    med = float(np.median(vals))
    q25 = float(np.percentile(vals, 25))
    q75 = float(np.percentile(vals, 75))
    return med, q25, q75, q75 - q25


def dir_counts(test_vals: np.ndarray, ref_vals: np.ndarray, higher_better: bool) -> tuple[int, int, int]:
    diff = test_vals - ref_vals
    if higher_better:
        n_better = int(np.sum(diff > 0))
        n_worse = int(np.sum(diff < 0))
    else:
        n_better = int(np.sum(diff < 0))
        n_worse = int(np.sum(diff > 0))
    n_ties = int(np.sum(diff == 0))
    return n_better, n_worse, n_ties


def safe_friedman_ranks(pivot_df: pd.DataFrame, higher_better: bool) -> dict[str, Any]:
    """Compute Friedman test, Kendall's W, and mean ranks (rank 1 = best per direction)."""
    clean = pivot_df.dropna(axis=0, how="any")
    n, k = clean.shape
    cols = list(clean.columns)
    if n < 2 or k < 3:
        return {
            "n": n,
            "k": k,
            "chi2": np.nan,
            "p": np.nan,
            "kendall_W": np.nan,
            "mean_ranks": "",
            "best_condition": "",
            "note": "insufficient n or k",
        }

    # Mean ranks (rank 1 = best)
    if higher_better:
        ranked = (-clean).rank(axis=1, method="average")
    else:
        ranked = clean.rank(axis=1, method="average")
    mr_series = ranked.mean(axis=0)
    mr_dict = {str(c): round(float(mr_series[c]), 4) for c in cols}
    best_cond = str(mr_series.idxmin())

    # Check if all rows are constant (all tied)
    all_tied = bool(np.all(clean.to_numpy(dtype=float).std(axis=1) == 0.0))
    if all_tied:
        return {
            "n": n,
            "k": k,
            "chi2": np.nan,
            "p": np.nan,
            "kendall_W": np.nan,
            "mean_ranks": json.dumps(mr_dict),
            "best_condition": best_cond,
            "note": "all rows tied",
        }

    try:
        arrays = [clean[c].to_numpy(dtype=float) for c in cols]
        res = stats.friedmanchisquare(*arrays)
        chi2 = float(res.statistic)
        pval = float(res.pvalue)
        if math.isnan(chi2) or math.isnan(pval):
            return {
                "n": n,
                "k": k,
                "chi2": np.nan,
                "p": np.nan,
                "kendall_W": np.nan,
                "mean_ranks": json.dumps(mr_dict),
                "best_condition": best_cond,
                "note": "scipy returned NaN (degenerate ties)",
            }
        w_val = chi2 / float(n * (k - 1))
        return {
            "n": n,
            "k": k,
            "chi2": chi2,
            "p": pval,
            "kendall_W": w_val,
            "mean_ranks": json.dumps(mr_dict),
            "best_condition": best_cond,
            "note": "",
        }
    except Exception as exc:
        return {
            "n": n,
            "k": k,
            "chi2": np.nan,
            "p": np.nan,
            "kendall_W": np.nan,
            "mean_ranks": json.dumps(mr_dict),
            "best_condition": best_cond,
            "note": "friedman error: " + str(exc),
        }


def build_parta_descriptive(master_a: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    base_metrics = [
        ("auNGA_norm", "auNGA_norm", "auNGA_norm_itt", "target_auNGA_norm"),
        ("NGA50", "NGA50", "NGA50_itt", "target_NGA50"),
        ("misassemblies", "misassemblies", "misassemblies_itt", "target_misassemblies"),
        ("genome_fraction_pct", "genome_fraction_pct", "genome_fraction_pct_itt", "target_gf_pct"),
        ("ns_per_100kbp", "ns_per_100kbp", "ns_per_100kbp_itt", "target_ns_per_100kbp"),
    ]

    for tier in ["SAME_SP", "DIFF_SP"]:
        tdf = master_a[master_a["tier"] == tier]
        for subset in ["all_13", "true_cross_sp_12"]:
            sdf = filter_subset(tdf, subset)
            role = subset_role(tier, subset)

            # TARGET_DRAFT pseudo-condition
            tgt_u = sdf.drop_duplicates(subset=["class_name"])
            trow: dict[str, Any] = {
                "tier": tier,
                "subset": subset,
                "subset_role": role,
                "scaffolder": "Target",
                "condition_id": "TARGET_DRAFT",
                "n_total": int(len(tgt_u)),
                "n_success": int(len(tgt_u)),
                "n_failed": 0,
                "n_noop": 0,
            }
            for mname, _, _, tcol in base_metrics:
                med, q25, q75, iqr = qstats(tgt_u[tcol])
                for mode in ["available_case", "itt"]:
                    trow[mname + "_" + mode + "_median"] = med
                    trow[mname + "_" + mode + "_q25"] = q25
                    trow[mname + "_" + mode + "_q75"] = q75
                    trow[mname + "_" + mode + "_iqr"] = iqr
            trow["wall_seconds_median"] = np.nan
            trow["wall_seconds_q25"] = np.nan
            trow["wall_seconds_q75"] = np.nan
            rows.append(trow)

            # Tool x condition rows
            for tool in TOOLS:
                sub_tool = sdf[sdf["scaffolder"] == tool]
                conds = sorted(
                    sub_tool["condition_id"].unique().tolist(),
                    key=lambda c: (0 if c == "K05_DEFAULT" else 1, c),
                )
                for cid in conds:
                    cdf = sub_tool[sub_tool["condition_id"] == cid]
                    row: dict[str, Any] = {
                        "tier": tier,
                        "subset": subset,
                        "subset_role": role,
                        "scaffolder": tool,
                        "condition_id": cid,
                        "n_total": int(len(cdf)),
                        "n_success": int((cdf["status"] == "SUCCESS").sum()),
                        "n_failed": int((cdf["status"] != "SUCCESS").sum()),
                        "n_noop": int(cdf["is_noop"].astype(bool).sum()),
                    }
                    for mname, col_obs, col_itt, _ in base_metrics:
                        for mode, col in [("available_case", col_obs), ("itt", col_itt)]:
                            med, q25, q75, iqr = qstats(cdf[col])
                            row[mname + "_" + mode + "_median"] = med
                            row[mname + "_" + mode + "_q25"] = q25
                            row[mname + "_" + mode + "_q75"] = q75
                            row[mname + "_" + mode + "_iqr"] = iqr
                    wmed, wq25, wq75, _ = qstats(cdf["wall_seconds"])
                    row["wall_seconds_median"] = wmed
                    row["wall_seconds_q25"] = wq25
                    row["wall_seconds_q75"] = wq75
                    rows.append(row)

    return pd.DataFrame(rows)


def build_parta_wilcoxon(master_a: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    itt_metrics = [
        "auNGA_norm_itt",
        "misassemblies_itt",
        "genome_fraction_pct_itt",
        "ns_per_100kbp_itt",
        "wall_seconds",
    ]
    avail_metrics_ragout_diff = [
        "auNGA_norm",
        "misassemblies",
        "genome_fraction_pct",
        "ns_per_100kbp",
    ]

    specs = [
        ("SAME_SP", ["all_13"]),
        ("DIFF_SP", ["true_cross_sp_12", "all_13"]),
    ]

    for tier, subsets in specs:
        tdf = master_a[master_a["tier"] == tier]
        for subset in subsets:
            sdf = filter_subset(tdf, subset)
            role = subset_role(tier, subset)
            for tool in TOOLS:
                sub_tool = sdf[sdf["scaffolder"] == tool]
                tuned_conds = sorted(sub_tool[sub_tool["condition_role"] == "tuned"]["condition_id"].unique().tolist())
                if not tuned_conds:
                    continue
                def_df = sub_tool[sub_tool["condition_id"] == "K05_DEFAULT"].set_index("class_name")

                metric_mode_list = [(m, "itt") for m in itt_metrics]
                if tier == "DIFF_SP" and tool == "Ragout":
                    metric_mode_list.extend([(m, "available_case") for m in avail_metrics_ragout_diff])

                for metric, mode in metric_mode_list:
                    hb = HIGHER_IS_BETTER[metric]
                    direction = "higher_better" if hb else "lower_better"
                    fam_rows: list[dict[str, Any]] = []
                    for cid in tuned_conds:
                        tun_df = sub_tool[sub_tool["condition_id"] == cid].set_index("class_name")
                        common_cls = sorted(set(def_df.index) & set(tun_df.index))
                        y = def_df.loc[common_cls, metric].to_numpy(dtype=float)
                        x = tun_df.loc[common_cls, metric].to_numpy(dtype=float)
                        mask = ~(np.isnan(x) | np.isnan(y))
                        xm, ym = x[mask], y[mask]
                        n_pairs, n_nz, w_stat, p_raw, r_rb = paired_wilcoxon_r(xm, ym)
                        if n_pairs > 0:
                            delta = xm - ym
                            med_def = float(np.median(ym))
                            med_tun = float(np.median(xm))
                            med_del = float(np.median(delta))
                            iqr_del = float(np.percentile(delta, 75) - np.percentile(delta, 25))
                            nb, nw, nt = dir_counts(xm, ym, hb)
                        else:
                            med_def = med_tun = med_del = iqr_del = np.nan
                            nb = nw = nt = 0
                        fam_rows.append(
                            {
                                "tier": tier,
                                "subset": subset,
                                "subset_role": role,
                                "scaffolder": tool,
                                "condition_id": cid,
                                "metric": metric,
                                "mode": mode,
                                "direction": direction,
                                "n_pairs": n_pairs,
                                "n_nonzero": n_nz,
                                "median_default": med_def,
                                "median_tuned": med_tun,
                                "median_delta": med_del,
                                "iqr_delta": iqr_del,
                                "n_better": nb,
                                "n_worse": nw,
                                "n_ties": nt,
                                "wilcoxon_W": w_stat,
                                "p_raw": p_raw,
                                "rank_biserial_r": r_rb,
                            }
                        )
                    p_adj = holm_adjust([r["p_raw"] for r in fam_rows])
                    for r, pa in zip(fam_rows, p_adj):
                        r["p_adj_holm"] = float(pa) if not math.isnan(pa) else np.nan
                    rows.extend(fam_rows)

    return pd.DataFrame(rows)


def build_parta_friedman(master_a: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    itt_metrics = [
        "auNGA_norm_itt",
        "misassemblies_itt",
        "genome_fraction_pct_itt",
        "ns_per_100kbp_itt",
        "wall_seconds",
    ]

    # Within-tool Friedman
    within_specs = [
        ("SAME_SP", "all_13", "Medusa"),
        ("SAME_SP", "all_13", "Multi-CSAR"),
        ("SAME_SP", "all_13", "Ragout"),
        ("DIFF_SP", "true_cross_sp_12", "Ragout"),
        ("DIFF_SP", "all_13", "Ragout"),
        ("DIFF_SP", "true_cross_sp_12", "Multi-CSAR"),
        ("DIFF_SP", "all_13", "Multi-CSAR"),
    ]
    for tier, subset, tool in within_specs:
        sdf = filter_subset(master_a[(master_a["tier"] == tier) & (master_a["scaffolder"] == tool)], subset)
        role = subset_role(tier, subset)
        conds = sorted(sdf["condition_id"].unique().tolist(), key=lambda c: (0 if c == "K05_DEFAULT" else 1, c))
        if len(conds) < 3:
            rows.append(
                {
                    "analysis": "within_tool",
                    "tier": tier,
                    "subset": subset,
                    "subset_role": role,
                    "scaffolder": tool,
                    "metric": "ALL",
                    "n": int(sdf["class_name"].nunique()),
                    "k": len(conds),
                    "chi2": np.nan,
                    "p": np.nan,
                    "kendall_W": np.nan,
                    "mean_ranks": "",
                    "best_condition": "",
                    "tool_order_default": "",
                    "tool_order_tuned": "",
                    "order_changed": np.nan,
                    "frac_classes_identical_ranking": np.nan,
                    "mean_kendall_tau_vs_default": np.nan,
                    "note": "k=2; see Wilcoxon",
                }
            )
            continue
        for metric in itt_metrics:
            hb = HIGHER_IS_BETTER[metric]
            piv = sdf.pivot(index="class_name", columns="condition_id", values=metric)[conds]
            fr = safe_friedman_ranks(piv, hb)
            rows.append(
                {
                    "analysis": "within_tool",
                    "tier": tier,
                    "subset": subset,
                    "subset_role": role,
                    "scaffolder": tool,
                    "metric": metric,
                    "n": fr["n"],
                    "k": fr["k"],
                    "chi2": fr["chi2"],
                    "p": fr["p"],
                    "kendall_W": fr["kendall_W"],
                    "mean_ranks": fr["mean_ranks"],
                    "best_condition": fr["best_condition"],
                    "tool_order_default": "",
                    "tool_order_tuned": "",
                    "order_changed": np.nan,
                    "frac_classes_identical_ranking": np.nan,
                    "mean_kendall_tau_vs_default": np.nan,
                    "note": fr["note"],
                }
            )

    # Cross-tool rank stability check
    cross_specs = [
        ("SAME_SP", "all_13"),
        ("DIFF_SP", "true_cross_sp_12"),
        ("DIFF_SP", "all_13"),
    ]
    for tier, subset in cross_specs:
        sdf = filter_subset(master_a[master_a["tier"] == tier], subset)
        role = subset_role(tier, subset)
        classes = sorted(sdf["class_name"].unique().tolist())

        for metric in ["auNGA_norm_itt", "misassemblies_itt"]:
            hb = HIGHER_IS_BETTER[metric]

            # Best tuned condition per tool (by median in this tier x subset; default included)
            best_cond_per_tool: dict[str, str] = {}
            def_cols: dict[str, pd.Series] = {}
            tun_cols: dict[str, pd.Series] = {}
            for tool in TOOLS:
                sub_t = sdf[sdf["scaffolder"] == tool]
                conds = sorted(sub_t["condition_id"].unique().tolist(), key=lambda c: (0 if c == "K05_DEFAULT" else 1, c))
                meds = {c: float(sub_t[sub_t["condition_id"] == c][metric].median()) for c in conds}
                best_c = max(meds, key=lambda c: meds[c]) if hb else min(meds, key=lambda c: meds[c])
                best_cond_per_tool[tool] = best_c
                def_cols[tool] = sub_t[sub_t["condition_id"] == "K05_DEFAULT"].set_index("class_name").loc[classes, metric]
                tun_cols[tool] = sub_t[sub_t["condition_id"] == best_c].set_index("class_name").loc[classes, metric]

            def_piv = pd.DataFrame(def_cols, index=classes)
            tun_piv = pd.DataFrame(tun_cols, index=classes)

            fr_def = safe_friedman_ranks(def_piv, hb)
            fr_tun = safe_friedman_ranks(tun_piv, hb)

            mr_def = json.loads(fr_def["mean_ranks"]) if fr_def["mean_ranks"] else {}
            mr_tun = json.loads(fr_tun["mean_ranks"]) if fr_tun["mean_ranks"] else {}
            order_def = " > ".join(sorted(mr_def, key=lambda k: mr_def[k]))
            order_tun = " > ".join(sorted(mr_tun, key=lambda k: mr_tun[k]))
            order_changed = bool(order_def != order_tun)

            # Per-class ranking comparison
            n_ident = 0
            taus: list[float] = []
            for cls in classes:
                r_def = (-def_piv.loc[cls] if hb else def_piv.loc[cls]).rank(method="average").to_numpy(dtype=float)
                r_tun = (-tun_piv.loc[cls] if hb else tun_piv.loc[cls]).rank(method="average").to_numpy(dtype=float)
                if np.allclose(r_def, r_tun):
                    n_ident += 1
                tau_val = float(stats.kendalltau(r_def, r_tun).statistic)
                if not math.isnan(tau_val):
                    taus.append(tau_val)
            frac_ident = float(n_ident) / float(len(classes))
            mean_tau = float(np.mean(taus)) if taus else np.nan
            best_map_str = json.dumps(best_cond_per_tool)

            # Default row
            rows.append(
                {
                    "analysis": "cross_tool_rank_stability_default",
                    "tier": tier,
                    "subset": subset,
                    "subset_role": role,
                    "scaffolder": "ALL_3_TOOLS",
                    "metric": metric,
                    "n": fr_def["n"],
                    "k": fr_def["k"],
                    "chi2": fr_def["chi2"],
                    "p": fr_def["p"],
                    "kendall_W": fr_def["kendall_W"],
                    "mean_ranks": fr_def["mean_ranks"],
                    "best_condition": "K05_DEFAULT",
                    "tool_order_default": order_def,
                    "tool_order_tuned": order_tun,
                    "order_changed": order_changed,
                    "frac_classes_identical_ranking": frac_ident,
                    "mean_kendall_tau_vs_default": mean_tau,
                    "note": "default baseline; best_tuned_map=" + best_map_str,
                }
            )
            # Best-tuned row
            rows.append(
                {
                    "analysis": "cross_tool_rank_stability_best_tuned",
                    "tier": tier,
                    "subset": subset,
                    "subset_role": role,
                    "scaffolder": "ALL_3_TOOLS",
                    "metric": metric,
                    "n": fr_tun["n"],
                    "k": fr_tun["k"],
                    "chi2": fr_tun["chi2"],
                    "p": fr_tun["p"],
                    "kendall_W": fr_tun["kendall_W"],
                    "mean_ranks": fr_tun["mean_ranks"],
                    "best_condition": best_map_str,
                    "tool_order_default": order_def,
                    "tool_order_tuned": order_tun,
                    "order_changed": order_changed,
                    "frac_classes_identical_ranking": frac_ident,
                    "mean_kendall_tau_vs_default": mean_tau,
                    "note": "best median per tool in tier/subset",
                }
            )

    return pd.DataFrame(rows)


def build_partb_stats(master_b: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    stat_rows: list[dict[str, Any]] = []
    desc_rows: list[dict[str, Any]] = []

    pb_metrics = [
        "auNGA_norm",
        "NGA50",
        "misassemblies",
        "scaffold_gap_ext_mis",
        "scaffold_gap_loc_mis",
        "ns_per_100kbp",
        "local_misassemblies",
        "genome_fraction_pct",
    ]

    pad_df = master_b[master_b["gap_level"].isin(GAP_LEVELS)].copy()

    for tier in ["SAME_SP", "DIFF_SP"]:
        tdf = pad_df[pad_df["group"] == tier]
        for tool in PARTB_TOOLS:
            ttdf = tdf[tdf["source_tool"] == tool]
            if len(ttdf) == 0:
                continue
            for subset in ["all", "clean_target_no_ngaps"]:
                if subset == "all":
                    sdf = ttdf.copy()
                else:
                    sdf = ttdf[ttdf["clean_target_no_ngaps"].astype(bool)].copy()
                n_cls = int(sdf["class_name"].nunique())

                for metric in pb_metrics:
                    hb = HIGHER_IS_BETTER[metric]
                    direction = "higher_better" if hb else "lower_better"

                    # Descriptive rows
                    for gl in GAP_LEVELS:
                        gdf = sdf[sdf["gap_level"] == gl]
                        med, q25, q75, iqr = qstats(gdf[metric])
                        desc_rows.append(
                            {
                                "tier": tier,
                                "source_tool": tool,
                                "subset": subset,
                                "n_classes": n_cls,
                                "gap_level": gl,
                                "metric": metric,
                                "median": med,
                                "q25": q25,
                                "q75": q75,
                                "iqr": iqr,
                            }
                        )

                    if n_cls < 5:
                        stat_rows.append(
                            {
                                "analysis": "friedman",
                                "tier": tier,
                                "source_tool": tool,
                                "subset": subset,
                                "metric": metric,
                                "direction": direction,
                                "ref_level": "",
                                "test_level": "ALL_6",
                                "n_pairs": n_cls,
                                "n_nonzero": np.nan,
                                "k": 6,
                                "chi2": np.nan,
                                "p_raw": np.nan,
                                "p_adj_holm": np.nan,
                                "kendall_W": np.nan,
                                "mean_ranks": "",
                                "median_ref": np.nan,
                                "median_test": np.nan,
                                "median_delta": np.nan,
                                "iqr_delta": np.nan,
                                "n_better": np.nan,
                                "n_worse": np.nan,
                                "n_ties": np.nan,
                                "wilcoxon_W": np.nan,
                                "rank_biserial_r": np.nan,
                                "note": "skipped: n < 5",
                            }
                        )
                        continue

                    piv = sdf.pivot(index="class_name", columns="gap_level", values=metric)[GAP_LEVELS]
                    fr = safe_friedman_ranks(piv, hb)
                    stat_rows.append(
                        {
                            "analysis": "friedman",
                            "tier": tier,
                            "source_tool": tool,
                            "subset": subset,
                            "metric": metric,
                            "direction": direction,
                            "ref_level": "",
                            "test_level": "ALL_6",
                            "n_pairs": fr["n"],
                            "n_nonzero": np.nan,
                            "k": fr["k"],
                            "chi2": fr["chi2"],
                            "p_raw": fr["p"],
                            "p_adj_holm": np.nan,
                            "kendall_W": fr["kendall_W"],
                            "mean_ranks": fr["mean_ranks"],
                            "median_ref": np.nan,
                            "median_test": np.nan,
                            "median_delta": np.nan,
                            "iqr_delta": np.nan,
                            "n_better": np.nan,
                            "n_worse": np.nan,
                            "n_ties": np.nan,
                            "wilcoxon_W": np.nan,
                            "rank_biserial_r": np.nan,
                            "note": fr["note"],
                        }
                    )

                    # Paired Wilcoxon vs native and vs pad_100
                    comp_specs = [
                        ("wilcoxon_vs_native", "native", ["pad_100", "pad_500", "pad_1000", "pad_5000", "pad_15000"]),
                        ("wilcoxon_vs_pad_100", "pad_100", ["pad_500", "pad_1000", "pad_5000", "pad_15000"]),
                    ]
                    for an_name, ref_lvl, test_lvls in comp_specs:
                        fam: list[dict[str, Any]] = []
                        y_all = piv[ref_lvl].to_numpy(dtype=float)
                        for t_lvl in test_lvls:
                            x_all = piv[t_lvl].to_numpy(dtype=float)
                            mask = ~(np.isnan(x_all) | np.isnan(y_all))
                            xm, ym = x_all[mask], y_all[mask]
                            n_pairs, n_nz, w_stat, p_raw, r_rb = paired_wilcoxon_r(xm, ym)
                            if n_pairs > 0:
                                delta = xm - ym
                                med_ref = float(np.median(ym))
                                med_test = float(np.median(xm))
                                med_del = float(np.median(delta))
                                iqr_del = float(np.percentile(delta, 75) - np.percentile(delta, 25))
                                nb, nw, nt = dir_counts(xm, ym, hb)
                            else:
                                med_ref = med_test = med_del = iqr_del = np.nan
                                nb = nw = nt = 0
                            fam.append(
                                {
                                    "analysis": an_name,
                                    "tier": tier,
                                    "source_tool": tool,
                                    "subset": subset,
                                    "metric": metric,
                                    "direction": direction,
                                    "ref_level": ref_lvl,
                                    "test_level": t_lvl,
                                    "n_pairs": n_pairs,
                                    "n_nonzero": n_nz,
                                    "k": np.nan,
                                    "chi2": np.nan,
                                    "p_raw": p_raw,
                                    "kendall_W": np.nan,
                                    "mean_ranks": "",
                                    "median_ref": med_ref,
                                    "median_test": med_test,
                                    "median_delta": med_del,
                                    "iqr_delta": iqr_del,
                                    "n_better": nb,
                                    "n_worse": nw,
                                    "n_ties": nt,
                                    "wilcoxon_W": w_stat,
                                    "rank_biserial_r": r_rb,
                                    "note": "",
                                }
                            )
                        p_adj = holm_adjust([r["p_raw"] for r in fam])
                        for r, pa in zip(fam, p_adj):
                            r["p_adj_holm"] = float(pa) if not math.isnan(pa) else np.nan
                        stat_rows.extend(fam)

    return pd.DataFrame(stat_rows), pd.DataFrame(desc_rows)


def build_diff_sp_rescue_table(master_a: pd.DataFrame) -> pd.DataFrame:
    ddf = master_a[master_a["tier"] == "DIFF_SP"].copy()
    classes = sorted(ddf["class_name"].unique().tolist())
    specs = [
        ("Multi-CSAR", "K05_DEFAULT", "mcsar_def"),
        ("Multi-CSAR", "DIFF_MCSAR_PRO", "mcsar_pro"),
        ("Ragout", "K05_DEFAULT", "rag_def"),
        ("Ragout", "DIFF_RAGOUT_FINE", "rag_fine"),
        ("Ragout", "DIFF_RAGOUT_ANINJ", "rag_aninj"),
    ]
    rows: list[dict[str, Any]] = []
    for cls in classes:
        cdf = ddf[ddf["class_name"] == cls]
        r0 = cdf.iloc[0]
        rec: dict[str, Any] = {
            "class_name": cls,
            "target_species": r0["target_species"],
            "cohort_flag": r0["cohort_flag"],
            "fastani_med_ani": float(r0["fastani_med_ani"]),
            "fastani_med_af": float(r0["fastani_med_af"]),
            "draft_seqs": int(r0["draft_seqs"]),
            "target_auNGA_norm": float(r0["target_auNGA_norm"]),
            "target_misassemblies": float(r0["target_misassemblies"]),
        }
        cache: dict[str, pd.Series] = {}
        for tool, cid, pfx in specs:
            s = cdf[(cdf["scaffolder"] == tool) & (cdf["condition_id"] == cid)].iloc[0]
            cache[pfx] = s
            rec[pfx + "_status"] = s["status"]
            rec[pfx + "_audit_class"] = s["audit_class"]
            if tool == "Ragout":
                rec[pfx + "_winning_blocks"] = s["ragout_winning_blocks"]
                rec[pfx + "_skani_tree"] = bool(s["skani_tree_generated"]) if pd.notna(s["skani_tree_generated"]) else False
            rec[pfx + "_auNGA_norm_itt"] = float(s["auNGA_norm_itt"])
            rec[pfx + "_misassemblies_itt"] = float(s["misassemblies_itt"])
            rec[pfx + "_gf_itt"] = float(s["genome_fraction_pct_itt"])
        # Deltas vs default
        rec["mcsar_pro_d_auNGA_itt"] = rec["mcsar_pro_auNGA_norm_itt"] - rec["mcsar_def_auNGA_norm_itt"]
        rec["mcsar_pro_d_mis_itt"] = rec["mcsar_pro_misassemblies_itt"] - rec["mcsar_def_misassemblies_itt"]
        rec["rag_fine_d_auNGA_itt"] = rec["rag_fine_auNGA_norm_itt"] - rec["rag_def_auNGA_norm_itt"]
        rec["rag_fine_d_mis_itt"] = rec["rag_fine_misassemblies_itt"] - rec["rag_def_misassemblies_itt"]
        rec["rag_aninj_d_auNGA_itt"] = rec["rag_aninj_auNGA_norm_itt"] - rec["rag_def_auNGA_norm_itt"]
        rec["rag_aninj_d_mis_itt"] = rec["rag_aninj_misassemblies_itt"] - rec["rag_def_misassemblies_itt"]
        rows.append(rec)
    out = pd.DataFrame(rows)
    out["_sort_key"] = out["cohort_flag"].map({"true_cross_species": 0, "clonal_genus_control": 1})
    out = out.sort_values(["_sort_key", "fastani_med_ani"], ascending=[True, False]).drop(columns=["_sort_key"]).reset_index(drop=True)
    return out


def fmt(val: Any, nd: int = 4) -> str:
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return "NA"
    if isinstance(val, (int, np.integer)):
        return str(int(val))
    return f"{float(val):.{nd}f}"


def fmt_p(val: Any) -> str:
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return "NA"
    v = float(val)
    if v < 0.0001:
        return f"{v:.2e}"
    return f"{v:.4f}"


def write_scratch_report_tables(
    report_path: Path,
    wilc: pd.DataFrame,
    fried: pd.DataFrame,
    rescue: pd.DataFrame,
    pb_stats: pd.DataFrame,
    pb_desc: pd.DataFrame,
    gap_df: pd.DataFrame,
) -> None:
    lines: list[str] = ["# Exp-03 Statistical Report Tables", ""]

    # Part A1 SAME_SP Wilcoxon
    lines.append("## Part A1: SAME_SP (all_13, n=13) Wilcoxon vs K05_DEFAULT")
    sub = wilc[(wilc["tier"] == "SAME_SP") & (wilc["subset"] == "all_13") & (wilc["mode"] == "itt")]
    lines.append("| Tool | Condition | Metric | Med Def | Med Tuned | Med Δ | p_adj | r_rb | B/W/T |")
    lines.append("|---|---|---|---:|---:|---:|---:|---:|---|")
    for _, r in sub.iterrows():
        nd = 4 if "auNGA" in r["metric"] else (1 if "ns_" in r["metric"] or "wall" in r["metric"] else 2)
        bwt = f"{int(r['n_better'])}/{int(r['n_worse'])}/{int(r['n_ties'])}"
        lines.append(
            f"| {r['scaffolder']} | {r['condition_id']} | {r['metric']} | {fmt(r['median_default'], nd)} | "
            f"{fmt(r['median_tuned'], nd)} | {fmt(r['median_delta'], nd)} | {fmt_p(r['p_adj_holm'])} | "
            f"{fmt(r['rank_biserial_r'], 3)} | {bwt} |"
        )
    lines.append("")

    # Part A2 DIFF_SP Wilcoxon
    lines.append("## Part A2: DIFF_SP Wilcoxon vs K05_DEFAULT")
    sub2 = wilc[wilc["tier"] == "DIFF_SP"]
    lines.append("| Subset | Tool | Condition | Mode | Metric | n | Med Def | Med Tuned | Med Δ | p_adj | r_rb | B/W/T |")
    lines.append("|---|---|---|---|---|---:|---:|---:|---:|---:|---:|---|")
    for _, r in sub2.iterrows():
        nd = 4 if "auNGA" in r["metric"] else (1 if "ns_" in r["metric"] or "wall" in r["metric"] else 2)
        bwt = f"{int(r['n_better'])}/{int(r['n_worse'])}/{int(r['n_ties'])}"
        lines.append(
            f"| {r['subset']} | {r['scaffolder']} | {r['condition_id']} | {r['mode']} | {r['metric']} | "
            f"{int(r['n_pairs'])} | {fmt(r['median_default'], nd)} | {fmt(r['median_tuned'], nd)} | "
            f"{fmt(r['median_delta'], nd)} | {fmt_p(r['p_adj_holm'])} | {fmt(r['rank_biserial_r'], 3)} | {bwt} |"
        )
    lines.append("")

    # Friedman
    lines.append("## Part A Friedman (within_tool + cross_tool)")
    for _, r in fried.iterrows():
        lines.append(
            f"- [{r['analysis']}] {r['tier']} {r['subset']} {r['scaffolder']} {r['metric']}: "
            f"n={r['n']} k={r['k']} chi2={fmt(r['chi2'], 3)} p={fmt_p(r['p'])} W={fmt(r['kendall_W'], 3)} "
            f"best={r['best_condition']} ord_def=({r['tool_order_default']}) ord_tun=({r['tool_order_tuned']}) "
            f"changed={r['order_changed']} note={r['note']}"
        )
    lines.append("")

    # Rescue table
    lines.append("## Part A2 Rescue Table (DIFF_SP)")
    lines.append(rescue.to_string(index=False))
    lines.append("")

    # Part B Friedman summary
    lines.append("## Part B Friedman Summary")
    fr_b = pb_stats[pb_stats["analysis"] == "friedman"]
    lines.append("| Tier | Tool | Subset | Metric | n | chi2 | p | W |")
    lines.append("|---|---|---|---|---:|---:|---:|---:|")
    for _, r in fr_b.iterrows():
        lines.append(
            f"| {r['tier']} | {r['source_tool']} | {r['subset']} | {r['metric']} | "
            f"{fmt(r['n_pairs'], 0)} | {fmt(r['chi2'], 3)} | {fmt_p(r['p_raw'])} | {fmt(r['kendall_W'], 3)} |"
        )
    lines.append("")

    # Part B medians compact
    lines.append("## Part B Medians (all vs clean_target_no_ngaps)")
    key_m = ["auNGA_norm", "misassemblies", "scaffold_gap_ext_mis", "scaffold_gap_loc_mis", "ns_per_100kbp"]
    for subset in ["all", "clean_target_no_ngaps"]:
        lines.append("### Subset: " + subset)
        lines.append("| Tier | Tool | n | Metric | native | 100 | 500 | 1000 | 5000 | 15000 |")
        lines.append("|---|---|---:|---|---:|---:|---:|---:|---:|---:|")
        sdesc = pb_desc[(pb_desc["subset"] == subset) & (pb_desc["metric"].isin(key_m))]
        for (tier, tool, metric), grp in sdesc.groupby(["tier", "source_tool", "metric"], sort=True):
            n_c = int(grp["n_classes"].iloc[0])
            mp = {r["gap_level"]: r["median"] for _, r in grp.iterrows()}
            nd = 4 if metric == "auNGA_norm" else (1 if metric == "ns_per_100kbp" else 1)
            vals = " | ".join(fmt(mp.get(gl, np.nan), nd) for gl in GAP_LEVELS)
            lines.append(f"| {tier} | {tool} | {n_c} | {metric} | {vals} |")
        lines.append("")

    # Gap length audit pooled
    lines.append("## Gap Length Audit (pooled)")
    pg = gap_df[gap_df["level"].isin(["pooled_by_tool", "pooled_by_tool_tier"])]
    lines.append(pg.to_string(index=False))

    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Paired non-parametric statistical analysis for exp-03-tool-parameters."
    )
    parser.add_argument(
        "--report-md",
        type=Path,
        default=None,
        help="Optional output path for a Markdown summary of all statistical tables.",
    )
    args = parser.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    master_a = pd.read_csv(PARTA_MASTER_TSV, sep="\t")
    master_b = pd.read_csv(PARTB_MASTER_TSV, sep="\t")
    gap_df = pd.read_csv(OUT_DIR / "gap_length_audit.tsv", sep="\t")

    assert len(master_a) == 234, "Expected 234 rows in partA_master_results.tsv"
    assert len(master_b) == 680, "Expected 680 rows in partB_master_results.tsv"

    desc_a = build_parta_descriptive(master_a)
    desc_a.to_csv(OUT_DIR / "partA_descriptive_summary.tsv", sep="\t", index=False)

    wilc_a = build_parta_wilcoxon(master_a)
    wilc_a.to_csv(OUT_DIR / "partA_wilcoxon_vs_default.tsv", sep="\t", index=False)

    fried_a = build_parta_friedman(master_a)
    fried_a.to_csv(OUT_DIR / "partA_friedman_within_tool.tsv", sep="\t", index=False)

    pb_stats, pb_desc = build_partb_stats(master_b)
    pb_stats.to_csv(OUT_DIR / "partB_gap_padding_stats.tsv", sep="\t", index=False)
    pb_desc.to_csv(OUT_DIR / "partB_descriptive_summary.tsv", sep="\t", index=False)

    rescue_df = build_diff_sp_rescue_table(master_a)
    rescue_df.to_csv(OUT_DIR / "partA2_diff_sp_rescue_table.tsv", sep="\t", index=False)

    print("=== exp-03 Statistical Analysis Complete ===")
    print("partA_descriptive_summary.tsv: " + str(len(desc_a)) + " rows")
    print("partA_wilcoxon_vs_default.tsv: " + str(len(wilc_a)) + " rows")
    print("partA_friedman_within_tool.tsv: " + str(len(fried_a)) + " rows")
    print("partB_gap_padding_stats.tsv: " + str(len(pb_stats)) + " rows")
    print("partB_descriptive_summary.tsv: " + str(len(pb_desc)) + " rows")
    print("partA2_diff_sp_rescue_table.tsv: " + str(len(rescue_df)) + " rows")
    if args.report_md is not None:
        write_scratch_report_tables(args.report_md, wilc_a, fried_a, rescue_df, pb_stats, pb_desc, gap_df)
        print("Report tables written to: " + str(args.report_md))


if __name__ == "__main__":
    main()
