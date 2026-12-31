#!/usr/bin/env python3
"""Generate publication-grade figures (fig01-fig06) for exp-03-tool-parameters.

Reads exclusively from results/summary_tables/*.tsv using repository-relative
paths (zero host paths). Writes 300 DPI PNG + vector PDF files to results/figures/:
  - fig01_partA1_same_sp_ablations.{pdf,png}
  - fig02_partA1_pareto_frontier.{pdf,png}
  - fig03_partA2_diff_sp_rescue.{pdf,png}
  - fig04_partB_gap_padding_curves.{pdf,png}
  - fig05_partB_gap_misassembly_swap.{pdf,png}
  - fig06_native_gap_length_audit.{pdf,png}

Palette: Okabe-Ito colorblind-safe colors.
Python 3.11 compatible: no backslashes inside f-strings.
"""

from __future__ import annotations

import os
import tempfile
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "mpl_exp03"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Paths & Okabe-Ito Colorblind-Safe Palette
# ---------------------------------------------------------------------------
EXP03_DIR = Path(__file__).resolve().parents[1]
SUM_DIR = EXP03_DIR / "results" / "summary_tables"
FIG_DIR = EXP03_DIR / "results" / "figures"

COL_TARGET = "#7F7F7F"
COL_MEDUSA = "#E69F00"       # orange
COL_MULTICSAR = "#0072B2"    # blue
COL_RAGOUT = "#009E73"       # bluish green
COL_ALERT = "#D55E00"        # vermilion (MEDUSA_DIST / degradation / ext mis)
COL_SKY = "#56B4E9"          # sky blue (local mis / sub-10 bp)
COL_CLONAL = "#CC79A7"       # reddish purple (clonal-genus control)
COL_YELLOW = "#F0E442"       # yellow
COL_INK = "#222222"

TOOL_COLOR = {
    "Medusa": COL_MEDUSA,
    "Multi-CSAR": COL_MULTICSAR,
    "Ragout": COL_RAGOUT,
    "MEDUSA_DIST": COL_ALERT,
    "Target": COL_TARGET,
}
TOOL_DISPLAY = {
    "Medusa": "MeDuSa",
    "Multi-CSAR": "Multi-CSAR",
    "Ragout": "Ragout",
    "MEDUSA_DIST": "MEDUSA_DIST (-d)",
    "Target": "Target draft",
}

GAP_LEVELS = ["native", "pad_100", "pad_500", "pad_1000", "pad_5000", "pad_15000"]
GAP_LABELS = ["native", "100 bp", "500 bp", "1 kb", "5 kb", "15 kb"]
GAP_X = np.arange(len(GAP_LEVELS), dtype=float)
CLONAL_CLASS = "Alphaproteobacteria"


def configure_style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.2,
        "axes.titlesize": 10.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.8,
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.color": COL_INK,
        "ytick.color": COL_INK,
        "xtick.labelsize": 8.6,
        "ytick.labelsize": 8.6,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "legend.frameon": True,
        "legend.edgecolor": "#DDDDDD",
        "legend.facecolor": "white",
    })


def save_fig(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        out = FIG_DIR / f"{stem}.{ext}"
        kwargs = {"bbox_inches": "tight", "pad_inches": 0.14}
        if ext == "png":
            kwargs["dpi"] = 300
        fig.savefig(out, **kwargs)
    plt.close(fig)
    print(f"Saved {stem}.{{pdf,png}}")


def abbrev_species(sp: str) -> str:
    parts = sp.strip().split()
    if len(parts) >= 2:
        return f"{parts[0][0]}. {' '.join(parts[1:])}"
    return sp


def fmt_p_short(p: float) -> str:
    if pd.isna(p):
        return "NA"
    if p < 0.001:
        return f"p={p:.4f}"
    if p < 0.01:
        return f"p={p:.4f}"
    if p < 0.05:
        return f"p={p:.3f}"
    return f"p={p:.2f}"


# ---------------------------------------------------------------------------
# Figure 1: Part A1 SAME_SP OFAT ablations (paired deltas vs K05_DEFAULT)
# ---------------------------------------------------------------------------
def make_fig01(master_a: pd.DataFrame, wilc_a: pd.DataFrame) -> None:
    conditions = [
        ("Medusa", "MEDUSA_DIST", "MEDUSA_DIST (-d)", COL_ALERT),
        ("Medusa", "MEDUSA_W2", "MEDUSA_W2 (-w2)", COL_MEDUSA),
        ("Medusa", "MEDUSA_R20", "MEDUSA_R20 (-random 20)", COL_MEDUSA),
        ("Multi-CSAR", "MCSAR_PRO", "MCSAR_PRO (--pro)", COL_MULTICSAR),
        ("Multi-CSAR", "MCSAR_W", "MCSAR_W (--w)", COL_MULTICSAR),
        ("Ragout", "RAGOUT_FINE", "RAGOUT_FINE (fine blocks)", COL_RAGOUT),
        ("Ragout", "RAGOUT_ANINJ", "RAGOUT_ANINJ (skani NJ)", COL_RAGOUT),
        ("Ragout", "RAGOUT_REFINE", "RAGOUT_REFINE (--refine)", COL_RAGOUT),
        ("Ragout", "RAGOUT_SOLID", "RAGOUT_SOLID (--solid)", COL_RAGOUT),
    ]
    # Top to bottom y positions with small group gaps
    y_pos = np.array([10.0, 9.0, 8.0, 6.4, 5.4, 3.8, 2.8, 1.8, 0.8])

    sa = master_a[master_a["tier"] == "SAME_SP"].copy()
    wsub = wilc_a[
        (wilc_a["tier"] == "SAME_SP")
        & (wilc_a["subset"] == "all_13")
        & (wilc_a["mode"] == "itt")
    ].copy()

    def get_deltas(tool: str, cid: str, col: str) -> pd.Series:
        d = sa[(sa["scaffolder"] == tool) & (sa["condition_id"] == "K05_DEFAULT")].set_index("class_name")[col]
        t = sa[(sa["scaffolder"] == tool) & (sa["condition_id"] == cid)].set_index("class_name")[col]
        return (t - d).dropna()

    def get_padj(cid: str, metric: str) -> float:
        row = wsub[(wsub["condition_id"] == cid) & (wsub["metric"] == metric)]
        if len(row) == 0:
            return float("nan")
        return float(row["p_adj_holm"].iloc[0])

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 6.0), sharey=True)
    fig.subplots_adjust(wspace=0.10, top=0.81, bottom=0.15, left=0.205, right=0.98)

    panels = [
        ("auNGA_norm_itt", "A. Δ auNGA_norm (tuned − default)", (-0.60, 0.85), "linear", "right better →"),
        ("misassemblies_itt", "B. Δ Extensive misassemblies", (-12.5, 42.0), "linear", "← left better"),
        ("ns_per_100kbp_itt", "C. Δ N's per 100 kbp (symlog)", (-22000, 5600), "symlog", "← fewer N's"),
    ]

    rng = np.random.default_rng(42)

    for ax_idx, (col, title, xlim, scale, dir_note) in enumerate(panels):
        ax = axes[ax_idx]
        if scale == "symlog":
            ax.set_xscale("symlog", linthresh=50.0, linscale=1.0)
        ax.set_xlim(*xlim)
        ax.axvline(0.0, color="#444444", linestyle="--", linewidth=1.0, zorder=1)
        ax.grid(axis="x", color="#EEEEEE", linewidth=0.8, zorder=0)

        # Group separator lines
        for sep_y in (7.2, 4.6):
            ax.axhline(sep_y, color="#CCCCCC", linestyle="-", linewidth=0.8, zorder=0)

        # Highlight MEDUSA_DIST row softly
        ax.axhspan(9.55, 10.45, color="#FBEAE2", alpha=0.65, zorder=0)
        if ax_idx == 2:
            ax.axhspan(3.35, 4.25, color="#E4F4EE", alpha=0.60, zorder=0)
            ax.axhspan(0.35, 1.25, color="#E4F4EE", alpha=0.60, zorder=0)

        for row_idx, (tool, cid, label, color) in enumerate(conditions):
            y0 = y_pos[row_idx]
            deltas = get_deltas(tool, cid, col)
            is_clonal = deltas.index == CLONAL_CLASS
            vals_main = deltas[~is_clonal].to_numpy(dtype=float)
            vals_ctrl = deltas[is_clonal].to_numpy(dtype=float)

            jitter_m = rng.uniform(-0.18, 0.18, size=len(vals_main))
            ax.scatter(
                vals_main,
                y0 + jitter_m,
                s=22,
                color=color,
                alpha=0.58,
                edgecolor="white",
                linewidth=0.35,
                zorder=3,
            )
            if len(vals_ctrl) > 0:
                ax.scatter(
                    vals_ctrl,
                    [y0],
                    s=34,
                    marker="D",
                    color=COL_CLONAL,
                    edgecolor="white",
                    linewidth=0.5,
                    zorder=4,
                )

            q25, med, q75 = np.percentile(deltas.to_numpy(dtype=float), [25, 50, 75])
            ax.plot([q25, q75], [y0, y0], color=COL_INK, linewidth=2.2, zorder=5)
            ax.scatter(
                [med],
                [y0],
                s=54,
                color=color,
                edgecolor=COL_INK,
                linewidth=1.0,
                zorder=6,
            )

            padj = get_padj(cid, col)
            if not pd.isna(padj) and padj < 0.05:
                if ax_idx == 0:
                    txt = f"med {med:+.4f} ({fmt_p_short(padj)})"
                    ax.text(0.82, y0, txt, va="center", ha="right", fontsize=7.6, color="#8C2D04", fontweight="bold")
                elif ax_idx == 1:
                    txt = f"med {med:+.1f} ({fmt_p_short(padj)})"
                    ax.text(40.8, y0, txt, va="center", ha="right", fontsize=7.6, color="#8C2D04", fontweight="bold")
                elif ax_idx == 2:
                    tcol = "#005A40" if "RAGOUT" in cid else "#8C2D04"
                    txt = f"med {med:+.0f} ({fmt_p_short(padj)})"
                    if cid == "RAGOUT_FINE":
                        ax.text(4900, y0, txt, va="center", ha="right", fontsize=7.3, color=tcol, fontweight="bold")
                    elif cid == "RAGOUT_SOLID":
                        ax.text(-19500, y0 + 0.23, txt, va="bottom", ha="left", fontsize=7.2, color=tcol, fontweight="bold")
                    else:
                        ax.text(4900, y0, txt, va="center", ha="right", fontsize=7.3, color=tcol, fontweight="bold")

        ax.set_title(title, pad=10, loc="left", fontsize=10.0)
        ax.set_xlabel(dir_note, fontsize=8.8, color="#444444", labelpad=5)
        ax.set_ylim(0.15, 10.65)
        if ax_idx == 2:
            ax.set_xticks([-10000, -1000, -100, 0, 100, 1000])
            ax.set_xticklabels(["−10k", "−1k", "−100", "0", "+100", "+1k"])

    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels([c[2] for c in conditions], fontsize=8.9)
    axes[0].tick_params(axis="y", length=0, pad=6)

    # Subtle group labels on far left edge via figure text
    fig.text(0.015, 0.655, "MeDuSa", fontsize=9.0, fontweight="bold", color=COL_MEDUSA, rotation=90, va="center")
    fig.text(0.015, 0.440, "Multi-CSAR", fontsize=9.0, fontweight="bold", color=COL_MULTICSAR, rotation=90, va="center")
    fig.text(0.015, 0.270, "Ragout", fontsize=9.0, fontweight="bold", color=COL_RAGOUT, rotation=90, va="center")

    fig.suptitle(
        "Part A1: Same-species (SAME_SP, n = 13) OFAT hyperparameter shifts vs. exp-02 K05_DEFAULT",
        fontsize=12.2,
        fontweight="bold",
        y=0.955,
    )
    legend_handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#666666", markeredgecolor="white", markersize=6, alpha=0.7, label="True cross-sp. cohort class (n = 12)"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor=COL_CLONAL, markeredgecolor="white", markersize=6, label="B. melitensis clonal control (n = 1)"),
        Line2D([0], [0], color=COL_INK, linewidth=2.2, marker="o", markerfacecolor="white", markeredgecolor=COL_INK, markersize=6.5, label="Median & IQR [Q25, Q75] (Holm p_adj < 0.05 annotated)"),
    ]
    fig.legend(handles=legend_handles, loc="upper center", bbox_to_anchor=(0.54, 0.905), ncol=3, fontsize=8.2, frameon=False)
    save_fig(fig, "fig01_partA1_same_sp_ablations")


# ---------------------------------------------------------------------------
# Figure 2: SAME_SP Pareto frontier + Part B Ragout pad_100 jump
# ---------------------------------------------------------------------------
def make_fig02(desc_a: pd.DataFrame, desc_b: pd.DataFrame) -> None:
    s = desc_a[(desc_a["tier"] == "SAME_SP") & (desc_a["subset"] == "all_13")].copy()
    rb = desc_b[
        (desc_b["tier"] == "SAME_SP")
        & (desc_b["source_tool"] == "Ragout")
        & (desc_b["subset"] == "all")
        & (desc_b["gap_level"] == "pad_100")
    ]
    rag100_au = float(rb[rb["metric"] == "auNGA_norm"]["median"].iloc[0])
    rag100_au_q25 = float(rb[rb["metric"] == "auNGA_norm"]["q25"].iloc[0])
    rag100_au_q75 = float(rb[rb["metric"] == "auNGA_norm"]["q75"].iloc[0])
    rag100_mis = float(rb[rb["metric"] == "misassemblies"]["median"].iloc[0])
    rag100_mis_q25 = float(rb[rb["metric"] == "misassemblies"]["q25"].iloc[0])
    rag100_mis_q75 = float(rb[rb["metric"] == "misassemblies"]["q75"].iloc[0])

    fig, ax = plt.subplots(figsize=(9.2, 6.2))
    fig.subplots_adjust(left=0.11, right=0.96, top=0.86, bottom=0.13)

    ax.grid(True, color="#EEEEEE", linewidth=0.8, zorder=0)

    def pt_coords(cid: str, tool: str) -> tuple[float, float, float, float, float, float]:
        r = s[(s["condition_id"] == cid) & (s["scaffolder"] == tool)].iloc[0]
        return (
            float(r["misassemblies_itt_median"]),
            float(r["auNGA_norm_itt_median"]),
            float(r["misassemblies_itt_q25"]),
            float(r["misassemblies_itt_q75"]),
            float(r["auNGA_norm_itt_q25"]),
            float(r["auNGA_norm_itt_q75"]),
        )

    # Light IQR crosshairs for K05_DEFAULT + Target + Ragout pad_100 only (keeps chart uncluttered)
    iqr_items = [
        (*pt_coords("TARGET_DRAFT", "Target"), COL_TARGET, 0.25),
        (*pt_coords("K05_DEFAULT", "Medusa"), COL_MEDUSA, 0.25),
        (*pt_coords("K05_DEFAULT", "Multi-CSAR"), COL_MULTICSAR, 0.25),
        (*pt_coords("K05_DEFAULT", "Ragout"), COL_RAGOUT, 0.25),
        (rag100_mis, rag100_au, rag100_mis_q25, rag100_mis_q75, rag100_au_q25, rag100_au_q75, COL_RAGOUT, 0.30),
    ]
    for mx, my, x1, x2, y1, y2, col, alp in iqr_items:
        ax.plot([x1, x2], [my, my], color=col, alpha=alp, linewidth=1.3, zorder=1)
        ax.plot([mx, mx], [y1, y2], color=col, alpha=alp, linewidth=1.3, zorder=1)

    # Plot Target baseline
    tx, ty = pt_coords("TARGET_DRAFT", "Target")[:2]
    ax.scatter([tx], [ty], s=110, marker="s", color=COL_TARGET, edgecolor=COL_INK, linewidth=1.0, zorder=5)

    # Plot exp-02 K05_DEFAULT (open circles)
    for tool, col in [("Medusa", COL_MEDUSA), ("Multi-CSAR", COL_MULTICSAR), ("Ragout", COL_RAGOUT)]:
        x, y = pt_coords("K05_DEFAULT", tool)[:2]
        ax.scatter([x], [y], s=135, marker="o", facecolor="white", edgecolor=col, linewidth=2.4, zorder=6)

    # Plot tuned Part A1 conditions
    tuned_specs = [
        ("MEDUSA_DIST", "Medusa", COL_ALERT, "X", 145),
        ("MEDUSA_W2", "Medusa", COL_MEDUSA, "^", 95),
        ("MEDUSA_R20", "Medusa", COL_MEDUSA, "v", 70),
        ("MCSAR_PRO", "Multi-CSAR", COL_MULTICSAR, "^", 110),
        ("MCSAR_W", "Multi-CSAR", COL_MULTICSAR, "v", 95),
        ("RAGOUT_FINE", "Ragout", COL_RAGOUT, "^", 125),
        ("RAGOUT_ANINJ", "Ragout", COL_RAGOUT, "<", 65),
        ("RAGOUT_REFINE", "Ragout", COL_RAGOUT, ">", 65),
        ("RAGOUT_SOLID", "Ragout", COL_RAGOUT, "v", 105),
    ]
    for cid, tool, col, mk, sz in tuned_specs:
        x, y = pt_coords(cid, tool)[:2]
        # Subtle offset for exact ties so shapes remain visible
        dx = 0.0
        dy = 0.0
        if cid == "MEDUSA_R20":
            dx = 0.18
        elif cid == "RAGOUT_ANINJ":
            dx = -0.18
        elif cid == "RAGOUT_REFINE":
            dx = 0.18
        ax.scatter([x + dx], [y + dy], s=sz, marker=mk, facecolor=col, edgecolor=COL_INK, linewidth=0.7, zorder=7)

    # Plot Ragout pad_100 from Part B
    ax.scatter([rag100_mis], [rag100_au], s=210, marker="*", facecolor=COL_RAGOUT, edgecolor=COL_INK, linewidth=1.0, zorder=9)

    # Arrows: MEDUSA_DIST degradation & Ragout native -> pad_100 jump
    mdef_x, mdef_y = pt_coords("K05_DEFAULT", "Medusa")[:2]
    mdist_x, mdist_y = pt_coords("MEDUSA_DIST", "Medusa")[:2]
    ax.annotate(
        "",
        xy=(mdist_x - 0.35, mdist_y + 0.003),
        xytext=(mdef_x + 0.45, mdef_y - 0.004),
        arrowprops=dict(arrowstyle="-|>", color=COL_ALERT, lw=1.8, linestyle="--"),
        zorder=4,
    )
    ax.annotate(
        "MEDUSA_DIST shift:\n−0.047 auNGA, +6.0 mis.\n(p_adj ≤ 0.0015)",
        xy=(17.2, 0.176),
        xytext=(16.5, 0.088),
        fontsize=7.4,
        color="#8C2D04",
        ha="center",
        va="center",
        bbox=dict(boxstyle="round,pad=0.22", fc="#FBEAE2", ec=COL_ALERT, lw=0.7, alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=COL_ALERT, lw=0.9),
        zorder=10,
    )

    rdef_x, rdef_y = pt_coords("K05_DEFAULT", "Ragout")[:2]
    ax.annotate(
        "",
        xy=(rag100_mis + 0.05, rag100_au - 0.012),
        xytext=(rdef_x - 0.08, rdef_y + 0.014),
        arrowprops=dict(arrowstyle="-|>", color=COL_RAGOUT, lw=2.4, linestyle="--", connectionstyle="arc3,rad=-0.18"),
        zorder=8,
    )

    # Non-overlapping point annotations
    annots = [
        ((tx, ty), (1.4, 0.025), "Target draft\n(0.076, 1)", COL_INK, "left"),
        ((mdef_x, mdef_y), (17.5, 0.242), "MeDuSa K05_DEFAULT\n& MEDUSA_R20 (tie: 0.201, 14)", COL_MEDUSA, "left"),
        (pt_coords("MEDUSA_W2", "Medusa")[:2], (6.2, 0.145), "MEDUSA_W2\n(0.201, 13)", COL_MEDUSA, "left"),
        ((mdist_x, mdist_y), (22.4, 0.154), "MEDUSA_DIST\n(0.154, 20)", COL_ALERT, "left"),
        (pt_coords("K05_DEFAULT", "Multi-CSAR")[:2], (10.5, 0.348), "Multi-CSAR K05_DEFAULT\n(0.348, 7)", COL_MULTICSAR, "left"),
        (pt_coords("MCSAR_PRO", "Multi-CSAR")[:2], (10.5, 0.402), "MCSAR_PRO (0.375, 7)", COL_MULTICSAR, "left"),
        (pt_coords("MCSAR_W", "Multi-CSAR")[:2], (10.5, 0.296), "MCSAR_W (0.348, 8)", COL_MULTICSAR, "left"),
        (pt_coords("K05_DEFAULT", "Ragout")[:2], (9.4, 0.248), "Ragout K05_DEFAULT,\nANINJ & REFINE\n(tie: 0.248, 5)", COL_RAGOUT, "left"),
        (pt_coords("RAGOUT_FINE", "Ragout")[:2], (0.2, 0.300), "RAGOUT_FINE\n(0.331, 4)", COL_RAGOUT, "left"),
        (pt_coords("RAGOUT_SOLID", "Ragout")[:2], (0.6, 0.200), "RAGOUT_SOLID\n(0.238, 7)", COL_RAGOUT, "left"),
    ]
    for (px, py), (tx_, ty_), txt, col, ha in annots:
        ax.annotate(
            txt,
            xy=(px, py),
            xytext=(tx_, ty_),
            ha=ha,
            va="center",
            fontsize=7.7,
            fontweight="bold" if "MEDUSA_DIST" in txt else "normal",
            color=COL_INK if col != COL_ALERT else "#8C2D04",
            arrowprops=dict(arrowstyle="-", color="#999999", lw=0.75, shrinkA=2, shrinkB=5),
            zorder=10,
        )

    ax.annotate(
        "Part B: Ragout K05_DEFAULT + pad_100\n0.248 → 0.454 (+0.206, 4 mis.)\np_adj = 0.0012 (13/13 improved)",
        xy=(rag100_mis + 0.4, rag100_au + 0.003),
        xytext=(6.6, 0.478),
        ha="left",
        va="center",
        fontsize=7.8,
        fontweight="bold",
        color="#005A40",
        bbox=dict(boxstyle="round,pad=0.28", fc="#E4F4EE", ec=COL_RAGOUT, lw=0.95, alpha=0.96),
        arrowprops=dict(arrowstyle="-|>", color=COL_RAGOUT, lw=1.2),
        zorder=10,
    )

    # Optimal corner cue
    ax.text(0.45, 0.546, "↖ Better (higher contiguity, fewer misassemblies)", fontsize=8.0, color="#444444", style="italic", va="top")

    ax.set_xlim(-0.5, 36.5)
    ax.set_ylim(-0.005, 0.56)
    ax.set_xlabel("Median extensive misassemblies (SAME_SP, n = 13)")
    ax.set_ylabel("Median auNGA_norm (SAME_SP, n = 13)")
    ax.set_title("Part A1 + Part B: SAME_SP contiguity–accuracy Pareto shift (with IQR crosshairs on baselines)", pad=12, fontsize=11.4)

    legend_handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor="white", markeredgecolor=COL_INK, markeredgewidth=2.0, markersize=8, label="exp-02 K05_DEFAULT (native)"),
        Line2D([0], [0], marker="^", color="none", markerfacecolor="#666666", markeredgecolor=COL_INK, markersize=7.5, label="Part A1 tuned condition"),
        Line2D([0], [0], marker="X", color="none", markerfacecolor=COL_ALERT, markeredgecolor=COL_INK, markersize=8.5, label="MEDUSA_DIST (-d)"),
        Line2D([0], [0], marker="*", color="none", markerfacecolor=COL_RAGOUT, markeredgecolor=COL_INK, markersize=11, label="Part B Ragout pad_100"),
    ]
    ax.legend(handles=legend_handles, loc="upper right", fontsize=8.0, framealpha=0.95)
    save_fig(fig, "fig02_partA1_pareto_frontier")


# ---------------------------------------------------------------------------
# Figure 3: Part A2 DIFF_SP rescue matrix + Multi-CSAR --pro paired trade-off
# ---------------------------------------------------------------------------
def make_fig03(rescue: pd.DataFrame, wilc_a: pd.DataFrame) -> None:
    df = rescue.copy()
    # Keep order: 12 true_cross_species descending fastANI, then clonal control
    df["_grp"] = df["cohort_flag"].map({"true_cross_species": 0, "clonal_genus_control": 1})
    df = df.sort_values(["_grp", "fastani_med_ani"], ascending=[True, False]).reset_index(drop=True)

    fig = plt.figure(figsize=(14.4, 7.6))
    gs = GridSpec(2, 2, width_ratios=[1.55, 1.0], height_ratios=[1.0, 1.0], hspace=0.34, wspace=0.22)
    ax_hm = fig.add_subplot(gs[:, 0])
    ax_gf = fig.add_subplot(gs[0, 1])
    ax_ms = fig.add_subplot(gs[1, 1])
    fig.subplots_adjust(left=0.20, right=0.97, top=0.80, bottom=0.10)

    # Panel A: 13 x 6 status & auNGA_norm heatmap
    cols = [
        ("target_auNGA_norm", None, None, "Target\ndraft"),
        ("mcsar_def_auNGA_norm_itt", "mcsar_def_audit_class", None, "Multi-CSAR\ndefault (--nuc)"),
        ("mcsar_pro_auNGA_norm_itt", "mcsar_pro_audit_class", None, "DIFF_MCSAR_PRO\n(--pro)"),
        ("rag_def_auNGA_norm_itt", "rag_def_audit_class", "rag_def_winning_blocks", "Ragout\ndefault"),
        ("rag_fine_auNGA_norm_itt", "rag_fine_audit_class", "rag_fine_winning_blocks", "DIFF_RAGOUT\n_FINE"),
        ("rag_aninj_auNGA_norm_itt", "rag_aninj_audit_class", "rag_aninj_winning_blocks", "DIFF_RAGOUT\n_ANINJ"),
    ]
    mat = np.zeros((len(df), len(cols)), dtype=float)
    for j, (vcol, _, _, _) in enumerate(cols):
        mat[:, j] = df[vcol].to_numpy(dtype=float)

    cmap = LinearSegmentedColormap.from_list("refscaff_seq", ["#F7F7F7", "#BCE0D4", "#4FA88B", "#0072B2"])
    im = ax_hm.imshow(mat, aspect="auto", cmap=cmap, vmin=0.0, vmax=1.0, interpolation="nearest")

    block_short = {
        "5000,500,100": "5k",
        "500,100,50": "500",
        "200,50,20": "200",
        "NONE": "FAIL",
    }

    for i in range(len(df)):
        row = df.iloc[i]
        for j, (vcol, acol, bcol, _) in enumerate(cols):
            val = float(row[vcol])
            ac = str(row[acol]) if acol else "SUCCESS"
            blk = str(row[bcol]) if bcol else ""
            if ac == "FAILED_SYNTENY":
                rect = mpatches.Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor="#E8CFC4", edgecolor="white", linewidth=1.2, hatch="///", alpha=0.95)
                ax_hm.add_patch(rect)
                ax_hm.text(j, i, f"{val:.3f}\nFAIL", ha="center", va="center", fontsize=7.0, fontweight="bold", color="#7A2400")
            elif ac == "SILENT_NOOP":
                rect = mpatches.Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor="#F5EBC7", edgecolor="white", linewidth=1.2, hatch="...", alpha=0.95)
                ax_hm.add_patch(rect)
                tag = f"NOOP [{block_short.get(blk, blk)}]" if blk else "NOOP"
                ax_hm.text(j, i, f"{val:.3f}\n{tag}", ha="center", va="center", fontsize=6.7, fontweight="bold", color="#6B5100")
            else:
                txt_col = "white" if val >= 0.62 else COL_INK
                if bcol:
                    tag = block_short.get(blk, blk)
                    ax_hm.text(j, i, f"{val:.3f}\n[{tag}]", ha="center", va="center", fontsize=7.1, color=txt_col)
                else:
                    ax_hm.text(j, i, f"{val:.3f}", ha="center", va="center", fontsize=7.5, color=txt_col)

    # White cell borders
    for x in np.arange(-0.5, len(cols), 1):
        ax_hm.axvline(x, color="white", linewidth=1.0)
    for y in np.arange(-0.5, len(df), 1):
        ax_hm.axhline(y, color="white", linewidth=1.0)
    # Divider between 12 true cross-species and Brucella clonal control
    ax_hm.axhline(11.5, color=COL_CLONAL, linewidth=2.2, linestyle="-")
    # Divider between Multi-CSAR and Ragout blocks
    ax_hm.axvline(0.5, color="#333333", linewidth=1.1)
    ax_hm.axvline(2.5, color="#333333", linewidth=1.1)

    ylabels = []
    for _, r in df.iterrows():
        sp = abbrev_species(str(r["target_species"]))
        tag = "  [clonal]" if r["cohort_flag"] == "clonal_genus_control" else ""
        ylabels.append(f"{r['class_name']}\n({sp} | {r['fastani_med_ani']:.1f}%, AF {r['fastani_med_af']:.0f}%){tag}")

    ax_hm.set_yticks(np.arange(len(df)))
    ax_hm.set_yticklabels(ylabels, fontsize=7.2)
    ax_hm.set_xticks(np.arange(len(cols)))
    ax_hm.set_xticklabels([c[3] for c in cols], fontsize=8.0, fontweight="bold")
    ax_hm.tick_params(top=True, bottom=False, labeltop=True, labelbottom=False, length=0, pad=5)
    for spine in ax_hm.spines.values():
        spine.set_visible(False)

    cbar = fig.colorbar(im, ax=ax_hm, orientation="horizontal", fraction=0.032, pad=0.04, aspect=34)
    cbar.set_label("auNGA_norm (ITT; failed jobs retain Target baseline)", fontsize=8.4)
    cbar.ax.tick_params(labelsize=7.8)

    ax_hm.set_title("A. DIFF_SP status & auNGA_norm (ITT) across 13 Classes", loc="left", pad=34, fontsize=10.5)

    # Legend below Panel A for badges
    badge_handles = [
        mpatches.Patch(facecolor="#E8CFC4", edgecolor="#7A2400", hatch="///", label="FAIL: Sibelia synteny crash"),
        mpatches.Patch(facecolor="#F5EBC7", edgecolor="#6B5100", hatch="...", label="NOOP: identical to Target"),
        mpatches.Patch(facecolor="#FFFFFF", edgecolor="#AAAAAA", label="[5k / 500 / 200]: winning Ragout block tier"),
    ]
    ax_hm.legend(handles=badge_handles, loc="upper center", bbox_to_anchor=(0.5, -0.145), ncol=3, fontsize=7.2, frameon=False)

    # Panel B: Paired DIFF_MCSAR_PRO vs default (--nuc)
    w_pro = wilc_a[
        (wilc_a["tier"] == "DIFF_SP")
        & (wilc_a["subset"] == "true_cross_sp_12")
        & (wilc_a["condition_id"] == "DIFF_MCSAR_PRO")
    ].set_index("metric")

    def plot_paired_slope(ax: plt.Axes, c_def: str, c_pro: str, ylabel: str, title: str, metric_key: str, unit: str, highlights: dict[str, tuple[float, float, str]]) -> None:
        x0, x1 = 0.0, 1.0
        for _, r in df.iterrows():
            y0 = float(r[c_def])
            y1 = float(r[c_pro])
            cls = str(r["class_name"])
            if r["cohort_flag"] == "clonal_genus_control":
                ax.plot([x0, x1], [y0, y1], color=COL_CLONAL, lw=2.0, linestyle="--", zorder=4)
                ax.scatter([x0, x1], [y0, y1], s=46, marker="D", color=COL_CLONAL, edgecolor="white", lw=0.5, zorder=5)
            else:
                improved = (y1 > y0) if metric_key == "genome_fraction_pct_itt" else (y1 < y0)
                col = COL_MULTICSAR if improved else COL_ALERT
                ax.plot([x0, x1], [y0, y1], color=col, lw=1.4, alpha=0.68, zorder=2)
                ax.scatter([x0, x1], [y0, y1], s=26, color=col, edgecolor="white", lw=0.35, zorder=3)
            if cls in highlights:
                dx, dy, lbl = highlights[cls]
                ax.annotate(lbl, xy=(x1, y1), xytext=(x1 + dx, y1 + dy), fontsize=6.9, color=COL_INK,
                            va="center", ha="left", arrowprops=dict(arrowstyle="-", color="#999999", lw=0.5))

        wr = w_pro.loc[metric_key]
        med_def = float(wr["median_default"])
        med_pro = float(wr["median_tuned"])
        med_d = float(wr["median_delta"])
        padj = float(wr["p_adj_holm"])
        nb = int(wr["n_better"])
        nw = int(wr["n_worse"])
        ax.plot([x0, x1], [med_def, med_pro], color=COL_INK, lw=2.8, zorder=6)
        ax.scatter([x0, x1], [med_def, med_pro], s=58, color="white", edgecolor=COL_INK, lw=1.8, zorder=7)

        summary_txt = f"n = 12 median: {med_def:.2f} → {med_pro:.2f}{unit}\nΔ = {med_d:+.2f}{unit} ({fmt_p_short(padj)}; {nb}↑/{nw}↓)"
        if metric_key == "misassemblies_itt":
            summary_txt = f"n = 12 median: {med_def:.1f} → {med_pro:.1f}\nΔ = {med_d:+.1f} ({fmt_p_short(padj)}; {nw}/12 worse)"
            ax.text(0.03, 0.96, summary_txt, transform=ax.transAxes, va="top", ha="left", fontsize=7.6, color="#7A2400",
                    bbox=dict(boxstyle="round,pad=0.24", fc="#FBEAE2", ec=COL_ALERT, lw=0.7))
        else:
            ax.text(0.03, 0.05, summary_txt, transform=ax.transAxes, va="bottom", ha="left", fontsize=7.6, color="#004C78",
                    bbox=dict(boxstyle="round,pad=0.24", fc="#E6F2FA", ec=COL_MULTICSAR, lw=0.7))

        ax.set_xticks([x0, x1])
        ax.set_xticklabels(["Default\n(--nuc)", "DIFF_MCSAR_PRO\n(--pro)"], fontsize=8.4)
        ax.set_xlim(-0.18, 1.56)
        ax.set_ylabel(ylabel, fontsize=9.0)
        ax.set_title(title, loc="left", pad=8, fontsize=9.8)
        ax.grid(axis="y", color="#EEEEEE", linewidth=0.8, zorder=0)

    plot_paired_slope(
        ax_gf,
        "mcsar_def_gf_itt",
        "mcsar_pro_gf_itt",
        "Genome fraction (%)",
        "B1. Multi-CSAR --pro rescues contig deletion",
        "genome_fraction_pct_itt",
        " pp",
        {
            "Mollicutes": (0.07, -1.5, "M. bovis (+24.7 pp)"),
            "Clostridia": (0.07, -1.5, "C. perfringens (+16.6 pp)"),
            "Bacteroidia": (0.07, -2.5, "B. fragilis (+10.3 pp)"),
        },
    )
    ax_gf.set_ylim(46, 103)

    plot_paired_slope(
        ax_ms,
        "mcsar_def_misassemblies_itt",
        "mcsar_pro_misassemblies_itt",
        "Extensive misassemblies",
        "B2. Paired misassembly trade-off",
        "misassemblies_itt",
        "",
        {
            "Betaproteobacteria": (0.07, -2.0, "B. pertussis (157→169)"),
            "Bacteroidia": (0.07, 4.0, "B. fragilis (62→83)"),
            "Leptospiria": (0.07, 2.0, "L. interrogans (31→59)"),
            "Mollicutes": (0.07, -5.5, "M. bovis (23→44)"),
        },
    )
    ax_ms.set_ylim(-6, 182)

    slope_legend = [
        Line2D([0], [0], color=COL_MULTICSAR, lw=1.6, marker="o", markersize=4.5, label="Improved"),
        Line2D([0], [0], color=COL_ALERT, lw=1.6, marker="o", markersize=4.5, label="Worse"),
        Line2D([0], [0], color=COL_CLONAL, lw=1.8, linestyle="--", marker="D", markersize=5, label="B. melitensis control"),
        Line2D([0], [0], color=COL_INK, lw=2.6, marker="o", markerfacecolor="white", markeredgecolor=COL_INK, markersize=5.5, label="Median (n = 12)"),
    ]
    ax_ms.legend(handles=slope_legend, loc="upper left", bbox_to_anchor=(0.02, 0.78), fontsize=7.1, framealpha=0.95)

    fig.suptitle(
        "Part A2: Cross-species (DIFF_SP) rescue attempts vs. exp-02 K05_DEFAULT",
        fontsize=12.4,
        fontweight="bold",
        y=0.965,
    )
    save_fig(fig, "fig03_partA2_diff_sp_rescue")


# ---------------------------------------------------------------------------
# Figure 4: Part B exact-paired N-gap padding sensitivity curves (2 x 2)
# ---------------------------------------------------------------------------
def make_fig04(desc_b: pd.DataFrame) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 8.2), sharex=True)
    fig.subplots_adjust(left=0.08, right=0.97, top=0.81, bottom=0.10, hspace=0.22, wspace=0.16)

    series_by_tier = {
        "SAME_SP": [
            ("Multi-CSAR", "Multi-CSAR (n = 13)", COL_MULTICSAR, "o", "-"),
            ("Ragout", "Ragout (n = 13)", COL_RAGOUT, "s", "-"),
            ("Medusa", "MeDuSa (n = 13)", COL_MEDUSA, "^", "-"),
            ("MEDUSA_DIST", "MEDUSA_DIST (-d, n = 13)", COL_ALERT, "D", "--"),
        ],
        "DIFF_SP": [
            ("Multi-CSAR", "Multi-CSAR (n = 13)", COL_MULTICSAR, "o", "-"),
            ("Ragout", "Ragout (obs. n = 7)", COL_RAGOUT, "s", "-"),
            ("Medusa", "MeDuSa (n = 13)", COL_MEDUSA, "^", "-"),
        ],
    }

    for col_idx, tier in enumerate(["SAME_SP", "DIFF_SP"]):
        for row_idx, (metric, ylabel, ylim) in enumerate([
            ("auNGA_norm", "auNGA_norm (median ± IQR)", (-0.015, 0.62)),
            ("misassemblies", "Extensive misassemblies (median ± IQR)", (-2, 102)),
        ]):
            ax = axes[row_idx, col_idx]
            ax.grid(axis="y", color="#EEEEEE", linewidth=0.8, zorder=0)

            # Vertical QUAST thresholds: 1,000 bp at x=3, 10,000 bp between x=4 (5k) and x=5 (15k)
            ax.axvline(3.0, color="#666666", linestyle=":", linewidth=1.2, zorder=1)
            ax.axvline(4.5, color="#8C2D04", linestyle="--", linewidth=1.3, zorder=1)

            if row_idx == 0:
                ax.text(3.0, ylim[1] * 0.96, "1 kb\n(ext.-mis-size)", ha="center", va="top", fontsize=7.0, color="#555555",
                        bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.85))
                ax.text(4.5, ylim[1] * 0.96, "10 kb\n(gap-max-size)", ha="center", va="top", fontsize=7.0, color="#8C2D04",
                        bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.85))

            offsets = {"Multi-CSAR": -0.07, "Ragout": -0.02, "Medusa": 0.03, "MEDUSA_DIST": 0.08}
            for tool, label, color, mk, ls in series_by_tier[tier]:
                sub = desc_b[
                    (desc_b["tier"] == tier)
                    & (desc_b["source_tool"] == tool)
                    & (desc_b["subset"] == "all")
                    & (desc_b["metric"] == metric)
                ].set_index("gap_level").loc[GAP_LEVELS]
                med = sub["median"].to_numpy(dtype=float)
                q25 = sub["q25"].to_numpy(dtype=float)
                q75 = sub["q75"].to_numpy(dtype=float)
                xp = GAP_X + offsets[tool]
                ax.fill_between(xp, q25, q75, color=color, alpha=0.10, zorder=1)
                ax.plot(xp, med, color=color, linestyle=ls, linewidth=2.1, label=label, zorder=4)
                ax.errorbar(
                    xp,
                    med,
                    yerr=[np.maximum(0, med - q25), np.maximum(0, q75 - med)],
                    fmt=mk,
                    color=color,
                    markeredgecolor="white",
                    markeredgewidth=0.5,
                    markersize=6.2,
                    elinewidth=0.9,
                    capsize=2.2,
                    alpha=0.95,
                    zorder=5,
                )

            if tier == "SAME_SP" and metric == "auNGA_norm":
                ax.annotate(
                    "Ragout:\n0.248 → 0.454\n(p_adj = 0.0012)",
                    xy=(0.98, 0.454),
                    xytext=(1.15, 0.56),
                    fontsize=7.3,
                    fontweight="bold",
                    color="#005A40",
                    va="top",
                    arrowprops=dict(arrowstyle="-|>", color=COL_RAGOUT, lw=1.1),
                )
                ax.text(2.45, 0.03, "MEDUSA_DIST flat\n(native–5 kb: 0.154)", fontsize=7.0, color="#8C2D04", ha="center",
                        bbox=dict(boxstyle="round,pad=0.18", fc="#FBEAE2", ec=COL_ALERT, lw=0.6, alpha=0.92))
            elif tier == "SAME_SP" and metric == "misassemblies":
                ax.annotate(
                    "Collapse beyond\n10 kb gap limit",
                    xy=(4.95, 65.0),
                    xytext=(3.60, 86.0),
                    fontsize=7.2,
                    color="#8C2D04",
                    ha="center",
                    arrowprops=dict(arrowstyle="-|>", color="#8C2D04", lw=1.0),
                )
            elif tier == "DIFF_SP" and metric == "misassemblies":
                ax.annotate(
                    "Universal surge\nat 15 kb",
                    xy=(4.95, 37.0),
                    xytext=(3.55, 76.0),
                    fontsize=7.2,
                    color="#8C2D04",
                    ha="center",
                    arrowprops=dict(arrowstyle="-|>", color="#8C2D04", lw=1.0),
                )

            ax.set_ylim(*ylim)
            ax.set_xlim(-0.35, 5.38)
            if col_idx == 0:
                ax.set_ylabel(ylabel)
            if row_idx == 0:
                panel_lbl = "A. SAME_SP (all 13 Classes)" if tier == "SAME_SP" else "B. DIFF_SP (all 13; Ragout obs. n = 7)"
                ax.set_title(panel_lbl, loc="left", pad=10, fontsize=10.5)
            else:
                ax.set_xticks(GAP_X)
                ax.set_xticklabels(GAP_LABELS, fontsize=8.8)
                ax.set_xlabel("Fixed N-gap padding length (applied to unmodified native FASTAs)")

    legend_handles = [
        Line2D([0], [0], color=COL_MULTICSAR, lw=2.2, marker="o", markersize=6.5, label="Multi-CSAR"),
        Line2D([0], [0], color=COL_RAGOUT, lw=2.2, marker="s", markersize=6.2, label="Ragout (DIFF_SP n = 7)"),
        Line2D([0], [0], color=COL_MEDUSA, lw=2.2, marker="^", markersize=6.5, label="MeDuSa"),
        Line2D([0], [0], color=COL_ALERT, lw=2.2, linestyle="--", marker="D", markersize=6.0, label="MEDUSA_DIST (-d, SAME_SP only)"),
        Line2D([0], [0], color="#666666", lw=1.2, linestyle=":", label="QUAST --extensive-mis-size (1 kb)"),
        Line2D([0], [0], color="#8C2D04", lw=1.3, linestyle="--", label="QUAST --scaffold-gap-max-size (10 kb)"),
    ]
    fig.legend(handles=legend_handles, loc="upper center", bbox_to_anchor=(0.52, 0.916), ncol=3, fontsize=8.2, frameon=False)
    fig.suptitle(
        "Part B: Exact-paired N-gap padding sensitivity across QUAST v5.3.0 thresholds",
        fontsize=12.4,
        fontweight="bold",
        y=0.966,
    )
    save_fig(fig, "fig04_partB_gap_padding_curves")


# ---------------------------------------------------------------------------
# Figure 5: Gap-misassembly local-to-extensive swap + clean_target_no_ngaps (n=9)
# ---------------------------------------------------------------------------
def make_fig05(desc_b: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(13.8, 8.1))
    gs = GridSpec(2, 4, height_ratios=[1.0, 1.05], hspace=0.40, wspace=0.22)
    fig.subplots_adjust(left=0.065, right=0.98, top=0.83, bottom=0.09)

    swap_tools = ["Medusa", "Multi-CSAR", "Ragout", "MEDUSA_DIST"]
    panel_letters = ["A1", "A2", "A3", "A4"]

    for idx, (tool, plet) in enumerate(zip(swap_tools, panel_letters)):
        ax = fig.add_subplot(gs[0, idx])
        ax.grid(axis="y", color="#EEEEEE", linewidth=0.8, zorder=0)
        ax.axvline(3.0, color="#666666", linestyle=":", linewidth=1.1, zorder=1)
        ax.axvline(4.5, color="#8C2D04", linestyle="--", linewidth=1.2, zorder=1)

        for mkey, mlbl, col, mk in [
            ("scaffold_gap_loc_mis", "Local gap mis. (≤1 kb)", COL_SKY, "o"),
            ("scaffold_gap_ext_mis", "Extensive gap mis. (1–10 kb)", COL_ALERT, "s"),
        ]:
            sub = desc_b[
                (desc_b["tier"] == "SAME_SP")
                & (desc_b["source_tool"] == tool)
                & (desc_b["subset"] == "all")
                & (desc_b["metric"] == mkey)
            ].set_index("gap_level").loc[GAP_LEVELS]
            med = sub["median"].to_numpy(dtype=float)
            q25 = sub["q25"].to_numpy(dtype=float)
            q75 = sub["q75"].to_numpy(dtype=float)
            ax.fill_between(GAP_X, q25, q75, color=col, alpha=0.14, zorder=1)
            ax.plot(GAP_X, med, color=col, lw=2.1, marker=mk, markersize=5.2, markeredgecolor="white", markeredgewidth=0.4, label=mlbl, zorder=4)

        ax.set_xticks(GAP_X)
        ax.set_xticklabels(["nat", "100", "500", "1k", "5k", "15k"], fontsize=7.8)
        ax.set_title(f"{plet}. {TOOL_DISPLAY[tool]}", loc="left", pad=7, fontsize=9.8)
        if idx == 0:
            ax.set_ylabel("Gap misassemblies\n(median & IQR, n = 13)", fontsize=9.0)
        ax.set_ylim(-2, 92)
        if tool == "MEDUSA_DIST":
            ax.text(2.5, 58, "Near-zero gap mis.\n(461 runs are 1–5 bp;\n0 new ≥10 bp runs)", ha="center", va="center",
                    fontsize=7.3, color="#8C2D04", bbox=dict(boxstyle="round,pad=0.22", fc="#FBEAE2", ec=COL_ALERT, lw=0.6))
        else:
            ax.text(4.0, 82, "5 kb\nswap", ha="center", va="top", fontsize=6.9, color="#7A2400")

    # Row B: all (n=13) vs clean_target_no_ngaps (n=9)
    ax_b1 = fig.add_subplot(gs[1, :2])
    ax_b2 = fig.add_subplot(gs[1, 2:])

    for ax, metric, ylabel, title, ylim in [
        (ax_b1, "auNGA_norm", "Median auNGA_norm (SAME_SP)", "B1. Sensitivity: auNGA_norm — all (n = 13) vs. clean targets (n = 9)", (-0.01, 0.57)),
        (ax_b2, "misassemblies", "Median extensive misassemblies (SAME_SP)", "B2. Sensitivity: misassemblies — all (n = 13) vs. clean targets (n = 9)", (-2, 74)),
    ]:
        ax.grid(axis="y", color="#EEEEEE", linewidth=0.8, zorder=0)
        ax.axvline(3.0, color="#666666", linestyle=":", linewidth=1.1, zorder=1)
        ax.axvline(4.5, color="#8C2D04", linestyle="--", linewidth=1.2, zorder=1)

        for tool in ["Multi-CSAR", "Ragout", "Medusa", "MEDUSA_DIST"]:
            col = TOOL_COLOR[tool]
            for subset, ls, mk, alpha in [
                ("all", "-", "o", 0.95),
                ("clean_target_no_ngaps", "--", "s", 0.85),
            ]:
                sub = desc_b[
                    (desc_b["tier"] == "SAME_SP")
                    & (desc_b["source_tool"] == tool)
                    & (desc_b["subset"] == subset)
                    & (desc_b["metric"] == metric)
                ].set_index("gap_level").loc[GAP_LEVELS]
                med = sub["median"].to_numpy(dtype=float)
                ax.plot(GAP_X, med, color=col, linestyle=ls, lw=1.9, alpha=alpha, marker=mk, markersize=4.8,
                        markeredgecolor="white", markeredgewidth=0.35, zorder=4 if subset == "clean_target_no_ngaps" else 3)

        if metric == "auNGA_norm":
            ax.annotate(
                "Ragout clean n=9:\n0.248 → 0.454 (p_adj = 0.0195)",
                xy=(1.0, 0.458),
                xytext=(1.15, 0.515),
                fontsize=7.3,
                fontweight="bold",
                color="#005A40",
                va="center",
                arrowprops=dict(arrowstyle="-|>", color=COL_RAGOUT, lw=1.0),
            )
            ax.annotate(
                "MEDUSA_DIST clean n=9\nflat at 15 kb (0.154)",
                xy=(4.98, 0.154),
                xytext=(3.20, 0.060),
                fontsize=6.9,
                color="#8C2D04",
                ha="center",
                va="center",
                bbox=dict(boxstyle="round,pad=0.18", fc="#FBEAE2", ec=COL_ALERT, lw=0.6, alpha=0.95),
                arrowprops=dict(arrowstyle="-|>", color=COL_ALERT, lw=0.9),
            )
        else:
            ax.annotate(
                "MEDUSA_DIST clean n=9\nconstant at 15.0 (all 6 levels)",
                xy=(2.95, 15.2),
                xytext=(2.15, 44.0),
                fontsize=7.0,
                color="#8C2D04",
                ha="center",
                va="center",
                bbox=dict(boxstyle="round,pad=0.18", fc="#FBEAE2", ec=COL_ALERT, lw=0.6, alpha=0.95),
                arrowprops=dict(arrowstyle="-|>", color=COL_ALERT, lw=0.9),
            )

        ax.set_xticks(GAP_X)
        ax.set_xticklabels(GAP_LABELS, fontsize=8.6)
        ax.set_xlabel("Fixed N-gap padding length")
        ax.set_ylabel(ylabel, fontsize=9.0)
        ax.set_ylim(*ylim)
        ax.set_title(title, loc="left", pad=8, fontsize=9.9)

    top_handles = [
        Line2D([0], [0], color=COL_SKY, lw=2.2, marker="o", markersize=5.5, label="Row A: scaffold_gap_loc_mis (≤1 kb)"),
        Line2D([0], [0], color=COL_ALERT, lw=2.2, marker="s", markersize=5.5, label="Row A: scaffold_gap_ext_mis (1–10 kb)"),
        Line2D([0], [0], color=COL_INK, lw=1.9, linestyle="-", marker="o", markersize=5, label="Row B: all (n = 13)"),
        Line2D([0], [0], color=COL_INK, lw=1.9, linestyle="--", marker="s", markersize=5, label="Row B: clean_target_no_ngaps (n = 9)"),
    ]
    tool_handles = [
        Line2D([0], [0], color=COL_MULTICSAR, lw=2.2, label="Multi-CSAR"),
        Line2D([0], [0], color=COL_RAGOUT, lw=2.2, label="Ragout"),
        Line2D([0], [0], color=COL_MEDUSA, lw=2.2, label="MeDuSa"),
        Line2D([0], [0], color=COL_ALERT, lw=2.2, label="MEDUSA_DIST (-d)"),
    ]
    fig.legend(handles=top_handles + tool_handles, loc="upper center", bbox_to_anchor=(0.52, 0.915), ncol=4, fontsize=8.0, frameon=False)
    fig.suptitle(
        "Part B: QUAST scaffold-gap reclassification swap and pre-existing N-gap sensitivity",
        fontsize=12.4,
        fontweight="bold",
        y=0.96,
    )
    save_fig(fig, "fig05_partB_gap_misassembly_swap")


# ---------------------------------------------------------------------------
# Figure 6: Native N-run length audit (1-9 bp vs >=10 bp, log10 x-axis)
# ---------------------------------------------------------------------------
def make_fig06(gap_df: pd.DataFrame) -> None:
    files_df = gap_df[gap_df["level"] == "file"].copy()
    pooled_tt = gap_df[gap_df["level"] == "pooled_by_tool_tier"].copy()

    fig, (ax_cnt, ax_len) = plt.subplots(1, 2, figsize=(14.2, 6.6), gridspec_kw={"width_ratios": [1.02, 1.38]})
    fig.subplots_adjust(left=0.11, right=0.97, top=0.75, bottom=0.12, wspace=0.33)

    # Panel A: Stacked N-run counts on SAME_SP (n = 13 files each)
    cnt_order = [
        ("Target", "TARGET", "Target draft\n(n = 13)"),
        ("MEDUSA_DIST", "SAME_SP", "MEDUSA_DIST (-d)\n(SAME_SP, n = 13)"),
        ("Medusa", "SAME_SP", "MeDuSa\n(SAME_SP, n = 13)"),
        ("Multi-CSAR", "SAME_SP", "Multi-CSAR\n(SAME_SP, n = 13)"),
        ("Ragout", "SAME_SP", "Ragout\n(SAME_SP, n = 13)"),
    ]
    y_a = np.arange(len(cnt_order))[::-1]

    for y, (tool, tier, _) in zip(y_a, cnt_order):
        g = files_df[(files_df["source_tool"] == tool) & (files_df["tier"] == tier)]
        n_lt10 = float(g["lt10_count"].sum())
        n_tgt_ge10 = float(g["target_ge10_count"].sum())
        n_intro_ge10 = float(g["introduced_ge10_count"].sum())
        pct100_row = pooled_tt[(pooled_tt["source_tool"] == tool) & (pooled_tt["tier"] == tier)]
        pct100 = float(pct100_row["ge10_pct_exact_100"].iloc[0]) if len(pct100_row) else 0.0

        ax_cnt.barh(y, n_lt10, height=0.58, color=COL_SKY, edgecolor="white", lw=0.7)
        ax_cnt.barh(y, n_tgt_ge10, left=n_lt10, height=0.58, color="#BFBFBF", edgecolor="white", lw=0.7)
        ax_cnt.barh(y, n_intro_ge10, left=n_lt10 + n_tgt_ge10, height=0.58, color=TOOL_COLOR[tool] if tool != "MEDUSA_DIST" else COL_ALERT, edgecolor="white", lw=0.7)

        tot = n_lt10 + n_tgt_ge10 + n_intro_ge10
        if tool == "MEDUSA_DIST":
            ax_cnt.text(tot + 25, y, f"{int(n_lt10)} <10 bp (+461 new)\n0 new ≥10 bp", va="center", ha="left", fontsize=7.5, color="#8C2D04", fontweight="bold")
        elif tool == "Target":
            ax_cnt.text(tot + 25, y, f"{int(n_lt10)} <10 bp | {int(n_tgt_ge10)} ≥10 bp", va="center", ha="left", fontsize=7.4, color="#444444")
        else:
            ax_cnt.text(tot + 25, y, f"+{int(n_intro_ge10)} new ≥10 bp\n({pct100:.1f}% exact 100 bp)", va="center", ha="left", fontsize=7.4, color=COL_INK)

    ax_cnt.set_yticks(y_a)
    ax_cnt.set_yticklabels([c[2] for c in cnt_order], fontsize=8.4)
    ax_cnt.set_xlim(0, 1780)
    ax_cnt.set_xlabel("Total N-runs summed across 13 genomes")
    ax_cnt.set_title("A. Native N-run composition (SAME_SP, n = 13 each)", loc="left", pad=10, fontsize=10.2)
    ax_cnt.grid(axis="x", color="#EEEEEE", linewidth=0.8, zorder=0)

    a_handles = [
        mpatches.Patch(facecolor=COL_SKY, edgecolor="white", label="1–9 bp (bypasses N{10,})"),
        mpatches.Patch(facecolor="#BFBFBF", edgecolor="white", label="≥10 bp inherited from Target"),
        mpatches.Patch(facecolor=COL_MULTICSAR, edgecolor="white", label="≥10 bp introduced by scaffolder"),
    ]
    ax_cnt.legend(handles=a_handles, loc="upper right", fontsize=7.3, framealpha=0.95)

    # Panel B: Log10 native N-run length distribution across all 98 audited FASTAs
    len_order = [
        ("Target", "TARGET", "Target (n = 13)"),
        ("MEDUSA_DIST", "SAME_SP", "MEDUSA_DIST (-d, SAME_SP)"),
        ("Medusa", "SAME_SP", "MeDuSa (SAME_SP)"),
        ("Medusa", "DIFF_SP", "MeDuSa (DIFF_SP)"),
        ("Multi-CSAR", "SAME_SP", "Multi-CSAR (SAME_SP)"),
        ("Multi-CSAR", "DIFF_SP", "Multi-CSAR (DIFF_SP)"),
        ("Ragout", "SAME_SP", "Ragout (SAME_SP)"),
        ("Ragout", "DIFF_SP", "Ragout (DIFF_SP, n = 7)"),
    ]
    y_b = np.arange(len(len_order))[::-1]
    rng = np.random.default_rng(7)

    # Vertical reference thresholds
    for xv, lbl, col, ls in [
        (10.0, "10 bp\n(N{10,} gate)", "#8C2D04", "--"),
        (100.0, "100 bp\n(default pad)", COL_MULTICSAR, ":"),
        (1000.0, "1 kb\n(QUAST ext.)", "#666666", ":"),
        (10000.0, "10 kb\n(gap max)", "#8C2D04", ":"),
    ]:
        ax_len.axvline(xv, color=col, linestyle=ls, linewidth=1.1, zorder=1)
        ax_len.text(xv, 7.62, lbl, ha="center", va="bottom", fontsize=6.9, color=col if col != "#666666" else "#444444")

    # Shade sub-10 bp bypass zone
    ax_len.axvspan(0.8, 10.0, color="#E6F4FA", alpha=0.55, zorder=0)

    for y, (tool, tier, _) in zip(y_b, len_order):
        col = TOOL_COLOR[tool]
        row = pooled_tt[(pooled_tt["source_tool"] == tool) & (pooled_tt["tier"] == tier)].iloc[0]
        fsub = files_df[(files_df["source_tool"] == tool) & (files_df["tier"] == tier)]

        # 1-9 bp range & IQR
        if float(row["lt10_count"]) > 0:
            lmin, lq25, lmed, lq75, lmax = float(row["lt10_min"]), float(row["lt10_q25"]), float(row["lt10_median"]), float(row["lt10_q75"]), float(row["lt10_max"])
            ax_len.plot([lmin, lmax], [y + 0.14, y + 0.14], color=COL_SKY, lw=1.6, zorder=3)
            ax_len.plot([lq25, lq75], [y + 0.14, y + 0.14], color=COL_SKY, lw=5.0, solid_capstyle="round", zorder=4)
            ax_len.scatter([lmed], [y + 0.14], s=32, color="white", edgecolor=COL_INK, lw=0.9, zorder=5)

        # >=10 bp range, IQR, and median
        if float(row["ge10_count"]) > 0:
            gmin, gq25, gmed, gq75, gmax = float(row["ge10_min"]), float(row["ge10_q25"]), float(row["ge10_median"]), float(row["ge10_q75"]), float(row["ge10_max"])
            ax_len.plot([gmin, gmax], [y - 0.13, y - 0.13], color=col, lw=1.6, zorder=3)
            ax_len.plot([gq25, gq75], [y - 0.13, y - 0.13], color=col, lw=5.5, solid_capstyle="round", alpha=0.88, zorder=4)
            ax_len.scatter([gmed], [y - 0.13], s=42, color="white", edgecolor=COL_INK, lw=1.1, zorder=6)

            # Per-file >=10 bp medians as jittered ticks
            fmeds = fsub["ge10_median"].dropna().to_numpy(dtype=float)
            ax_len.scatter(fmeds, y - 0.13 + rng.uniform(-0.08, 0.08, size=len(fmeds)), s=12, color=COL_INK, alpha=0.40, zorder=5)

            # Label max on Ragout heavy tail
            if tool == "Ragout":
                ax_len.text(gmax * 0.92, y - 0.34, f"max {int(gmax):,} bp", ha="right", va="top", fontsize=6.8, color="#005A40", fontweight="bold")
        if tool == "MEDUSA_DIST":
            ax_len.text(3.0, y + 0.27, "529 runs\n(1–5 bp)", ha="center", va="bottom", fontsize=6.7, color="#8C2D04", fontweight="bold")

    ax_len.set_xscale("log")
    ax_len.set_xlim(0.8, 350000)
    ax_len.set_ylim(-0.65, 7.60)
    ax_len.set_xticks([1, 5, 10, 100, 1000, 10000, 100000])
    ax_len.set_xticklabels(["1", "5", "10", "100", "1 kb", "10 kb", "100 kb"], fontsize=8.4)
    ax_len.set_yticks(y_b)
    ax_len.set_yticklabels([c[2] for c in len_order], fontsize=8.2)
    ax_len.set_xlabel("Native N-run length (bp, log10 scale)")
    ax_len.set_title("B. Native N-run length span: 1–9 bp vs. ≥10 bp (98 FASTAs)", loc="left", pad=28, fontsize=10.2)
    ax_len.grid(axis="x", color="#EEEEEE", linewidth=0.7, zorder=0)

    b_handles = [
        Line2D([0], [0], color=COL_SKY, lw=4.5, marker="o", markerfacecolor="white", markeredgecolor=COL_INK, markersize=5.5, label="1–9 bp [min–max, thick Q25–Q75, ○ median]"),
        Line2D([0], [0], color="#666666", lw=4.5, marker="o", markerfacecolor="white", markeredgecolor=COL_INK, markersize=5.5, label="≥10 bp [min–max, thick Q25–Q75, ○ median]"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=COL_INK, alpha=0.45, markersize=3.8, label="Per-file ≥10 bp median"),
    ]
    fig.legend(handles=b_handles, loc="upper center", bbox_to_anchor=(0.54, 0.918), ncol=3, fontsize=8.0, frameon=False)
    fig.suptitle(
        "Native N-gap length audit: why MEDUSA_DIST bypasses standardization and Ragout jumps at pad_100",
        fontsize=12.0,
        fontweight="bold",
        y=0.968,
    )
    save_fig(fig, "fig06_native_gap_length_audit")


def main() -> int:
    configure_style()
    master_a = pd.read_csv(SUM_DIR / "partA_master_results.tsv", sep="\t")
    desc_a = pd.read_csv(SUM_DIR / "partA_descriptive_summary.tsv", sep="\t")
    wilc_a = pd.read_csv(SUM_DIR / "partA_wilcoxon_vs_default.tsv", sep="\t")
    rescue = pd.read_csv(SUM_DIR / "partA2_diff_sp_rescue_table.tsv", sep="\t")
    desc_b = pd.read_csv(SUM_DIR / "partB_descriptive_summary.tsv", sep="\t")
    gap_df = pd.read_csv(SUM_DIR / "gap_length_audit.tsv", sep="\t")

    assert len(master_a) == 234, f"Expected 234 Part A master rows, got {len(master_a)}"
    assert len(rescue) == 13, f"Expected 13 rescue rows, got {len(rescue)}"

    make_fig01(master_a, wilc_a)
    make_fig02(desc_a, desc_b)
    make_fig03(rescue, wilc_a)
    make_fig04(desc_b)
    make_fig05(desc_b)
    make_fig06(gap_df)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
