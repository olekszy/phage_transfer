#!/usr/bin/env python3
"""
make_onefile_supp_report.py

Generate a single multi-page PDF supplementary QC report:
1) Summary (counts + correlations + definitions + parsing/n report snippets)
2) Depth distributions by compartment (boxplot + points + paired lines)
3) Depth vs translocated vOTUs scatter
4) Summary statistics table

Key fix vs your current PDF:
- DOES NOT print the OUTDIR (absolute path) inside the PDF.

Inputs expected in OUTDIR (filenames can be overridden by args):
- depth_by_subject_and_compartment.tsv
- paired_subject_depth_vs_translocated_votus.tsv
- parsing_report.txt (optional but recommended)
- n_report.txt (optional but recommended)
- supp_table_sequencing_depth_post_host_depletion.tsv (optional; used for row count)
"""

import argparse
import os
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages


# -----------------------------
# Helpers
# -----------------------------
def _read_text_file(path: Path, max_lines: int = 50) -> str:
    if not path.exists():
        return ""
    lines = path.read_text(errors="replace").splitlines()
    lines = lines[:max_lines]
    return "\n".join(lines).strip()


def _fmt_int(x) -> str:
    try:
        return f"{int(round(float(x))):,}"
    except Exception:
        return "NA"


def _safe_millions(arr):
    arr = np.asarray(arr, dtype=float)
    return arr / 1e6


def _wrap(s: str, width: int = 95) -> str:
    return "\n".join(textwrap.wrap(s, width=width))


def _require_cols(df: pd.DataFrame, required, label: str):
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"{label}: missing columns {missing}. Found: {list(df.columns)}")


# -----------------------------
# Main
# -----------------------------
def main():
    ap = argparse.ArgumentParser(
        description="Build a one-file supplementary QC PDF (sequencing depth vs translocated vOTUs)."
    )
    ap.add_argument("--outdir", required=True, help="Directory containing TSV/TXT outputs from the sbatch step.")
    ap.add_argument("--out", required=True, help="Output PDF path to write.")
    ap.add_argument("--mucosa-label", default="intestine", help="Label to use for the gut compartment (e.g., intestine or mucosa).")
    ap.add_argument("--presence-threshold", type=float, default=0.0, help="Presence threshold used when counting translocated vOTUs.")
    ap.add_argument("--depth-by-compartment", default="depth_by_subject_and_compartment.tsv")
    ap.add_argument("--merged-depth-vs-translocated", default="paired_subject_depth_vs_translocated_votus.tsv")
    ap.add_argument("--parsing-report", default="parsing_report.txt")
    ap.add_argument("--n-report", default="n_report.txt")
    ap.add_argument("--per-library-table", default="supp_table_sequencing_depth_post_host_depletion.tsv")
    ap.add_argument("--seed", type=int, default=7, help="Random seed for point jitter.")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    out_pdf = Path(args.out)
    out_pdf.parent.mkdir(parents=True, exist_ok=True)

    mucosa = args.mucosa_label
    presence_thr = args.presence_threshold

    # ---- Load data ----
    depth_path = outdir / args.depth_by_compartment
    merged_path = outdir / args.merged_depth_vs_translocated

    if not depth_path.exists():
        raise FileNotFoundError(f"Missing required file: {depth_path}")
    if not merged_path.exists():
        raise FileNotFoundError(f"Missing required file: {merged_path}")

    depth = pd.read_csv(depth_path, sep="\t")
    merged = pd.read_csv(merged_path, sep="\t")

    _require_cols(depth, ["subject", "compartment", "read_pairs"], "depth_by_subject_and_compartment")
    _require_cols(merged, ["subject", "paired_subject_read_pairs", "n_translocated_votus"], "paired_subject_depth_vs_translocated_votus")

    depth["subject"] = depth["subject"].astype(str)
    depth["compartment"] = depth["compartment"].astype(str)

    merged["subject"] = merged["subject"].astype(str)

    # Consistent compartments
    wanted_comps = {mucosa, "serum"}
    depth2 = depth[depth["compartment"].isin(wanted_comps)].copy()

    # Per-library count (optional)
    perlib_path = outdir / args.per_library_table
    perlib_rows = None
    if perlib_path.exists():
        try:
            perlib_rows = int(pd.read_csv(perlib_path, sep="\t").shape[0])
        except Exception:
            perlib_rows = None

    # Counts for page 1
    n_subjects_depth = depth2["subject"].nunique()
    n_subjects_trans = merged["subject"].nunique()
    n_merge = merged.shape[0]

    # Correlations (recomputed from merged file to avoid mismatches)
    x = merged["paired_subject_read_pairs"].astype(float).to_numpy()
    y = merged["n_translocated_votus"].astype(float).to_numpy()

    # Guard against constant arrays
    pear_r = pear_p = np.nan
    spear_r = spear_p = np.nan
    if np.nanstd(x) > 0 and np.nanstd(y) > 0:
        pear = stats.pearsonr(x, y)
        spear = stats.spearmanr(x, y, nan_policy="omit")
        pear_r, pear_p = float(pear.statistic), float(pear.pvalue)
        spear_r, spear_p = float(spear.correlation), float(spear.pvalue)

    # Parsing / n report snippets (optional)
    parsing_txt = _read_text_file(outdir / args.parsing_report, max_lines=30)
    n_txt = _read_text_file(outdir / args.n_report, max_lines=30)

    # Build paired-only table for the paired plot
    piv = (depth2.pivot_table(index="subject", columns="compartment", values="read_pairs", aggfunc="sum"))
    both = piv.dropna(subset=[mucosa, "serum"], how="any").copy()

    # ---- Page 4 summary stats ----
    def summary_stats(df, value_col="read_pairs"):
        g = df.groupby("compartment")[value_col]
        out = pd.DataFrame({
            "count": g.count(),
            "median": g.median(),
            "mean": g.mean(),
            "min": g.min(),
            "max": g.max(),
        }).reset_index()
        return out

    summ = summary_stats(depth2, "read_pairs")

    # Format for display
    summ_disp = summ.copy()
    for c in ["count", "median", "mean", "min", "max"]:
        summ_disp[c] = summ_disp[c].map(_fmt_int)

    # -----------------------------
    # Create PDF
    # -----------------------------
    rng = np.random.default_rng(args.seed)

    with PdfPages(out_pdf) as pdf:

        # ========= Page 1: Summary text =========
        fig = plt.figure(figsize=(8.5, 11))
        fig.patch.set_facecolor("white")
        ax = fig.add_axes([0, 0, 1, 1])
        ax.axis("off")

        title = "Supplementary QC: Sequencing depth vs translocated vOTUs"
        ax.text(0.05, 0.95, title, fontsize=16, fontweight="bold", va="top")

        # IMPORTANT: do NOT print the outdir path here (privacy)
        # (This is the main fix you requested.)

        y0 = 0.90
        ax.text(0.05, y0, "Key counts", fontsize=13, fontweight="bold", va="top")
        y0 -= 0.03

        lines = []
        if perlib_rows is not None:
            lines.append(f"- Per-library depth rows: {perlib_rows}")
        else:
            # If not available, still report what we can
            lines.append("- Per-library depth rows: (per-library table not provided)")
        lines.append(f"- Subjects with depth-by-compartment data: {n_subjects_depth}")
        lines.append(f"- Subjects with translocated vOTU counts: {n_subjects_trans}")
        lines.append(f"- Subjects in depth-vs-translocated merge: {n_merge}")

        ax.text(0.06, y0, "\n".join(lines), fontsize=11, va="top")
        y0 -= 0.12

        ax.text(0.05, y0, "Depth vs translocated vOTUs", fontsize=13, fontweight="bold", va="top")
        y0 -= 0.03
        corr_lines = [
            f"- Pearson r = {pear_r:.3f}, P = {pear_p:.3g}" if np.isfinite(pear_r) else "- Pearson r = NA, P = NA",
            f"- Spearman rho = {spear_r:.3f}, P = {spear_p:.3g}" if np.isfinite(spear_r) else "- Spearman rho = NA, P = NA",
        ]
        ax.text(0.06, y0, "\n".join(corr_lines), fontsize=11, va="top")
        y0 -= 0.08

        ax.text(0.05, y0, "Definition", fontsize=13, fontweight="bold", va="top")
        y0 -= 0.03
        def_lines = [
            f"- Paired-subject depth = sum of post-host-depletion read pairs across {mucosa} and serum (R1).",
            f"- Translocated vOTUs counted as (serum > {presence_thr}) AND (intestine > {presence_thr}) within subject.",
        ]
        ax.text(0.06, y0, "\n".join(def_lines), fontsize=11, va="top")
        y0 -= 0.10

        if parsing_txt:
            ax.text(0.05, y0, os.path.basename(args.parsing_report), fontsize=12, fontweight="bold", va="top")
            y0 -= 0.03
            ax.text(0.06, y0, parsing_txt, fontsize=10, family="monospace", va="top")
            y0 -= 0.12

        if n_txt:
            ax.text(0.05, y0, os.path.basename(args.n_report), fontsize=12, fontweight="bold", va="top")
            y0 -= 0.03
            ax.text(0.06, y0, n_txt, fontsize=10, family="monospace", va="top")
            y0 -= 0.12

        pdf.savefig(fig)
        plt.close(fig)

        # ========= Page 2: Depth distributions =========
        fig = plt.figure(figsize=(8.5, 11))
        fig.patch.set_facecolor("white")

        # page header (matches your layout style)
        fig.text(0.5, 0.96, "Sequencing depth distributions by compartment (post-host-depletion read pairs)",
                 ha="center", va="top", fontsize=14)

        ax = fig.add_axes([0.10, 0.15, 0.85, 0.75])

        # Plot in MILLIONS to avoid the "1e6" axis offset
        muc_vals = _safe_millions(both[mucosa].values)
        ser_vals = _safe_millions(both["serum"].values)

        ax.boxplot([muc_vals, ser_vals], widths=0.55, showfliers=False)

        # Scatter with small jitter
        jitter = 0.045
        ax.scatter(1 + rng.normal(0, jitter, size=len(muc_vals)), muc_vals, alpha=0.7)
        ax.scatter(2 + rng.normal(0, jitter, size=len(ser_vals)), ser_vals, alpha=0.7)

        # Paired lines
        for mv, sv in zip(muc_vals, ser_vals):
            ax.plot([1, 2], [mv, sv], alpha=0.25)

        ax.set_xticks([1, 2])
        ax.set_xticklabels([mucosa, "serum"])
        ax.set_ylabel("Post-host-depletion read pairs per subject-compartment (millions)")
        ax.set_title("Sequencing depth distributions by compartment")

        pdf.savefig(fig)
        plt.close(fig)

        # ========= Page 3: Depth vs translocated vOTUs =========
        fig = plt.figure(figsize=(8.5, 11))
        fig.patch.set_facecolor("white")
        fig.text(0.5, 0.96, "Sequencing depth vs translocated vOTU detection",
                 ha="center", va="top", fontsize=14)

        ax = fig.add_axes([0.12, 0.24, 0.80, 0.62])

        xm = _safe_millions(x)
        ax.scatter(xm, y, alpha=0.8)

        ax.set_xlabel(f"Paired-subject sequencing depth (read pairs; {mucosa}+serum) [millions]")
        ax.set_ylabel("Number of translocated vOTUs per subject")
        ax.set_title("Sequencing depth vs translocated vOTU detection")

        caption = (
            f"Pearson r={pear_r:.3f}, P={pear_p:.3g}; "
            f"Spearman rho={spear_r:.3f}, P={spear_p:.3g}. "
            f"n={n_merge} subjects. "
            f"Translocated vOTUs counted as (serum > {presence_thr}) AND (intestine > {presence_thr}) within subject."
        )
        fig.text(0.12, 0.17, _wrap(caption, 110), ha="left", va="top", fontsize=10)

        pdf.savefig(fig)
        plt.close(fig)

        # ========= Page 4: Summary statistics table =========
        fig = plt.figure(figsize=(8.5, 11))
        fig.patch.set_facecolor("white")
        ax = fig.add_axes([0.05, 0.05, 0.90, 0.90])
        ax.axis("off")

        ax.text(0.0, 0.97, "Summary statistics", fontsize=14, fontweight="bold", va="top")
        ax.text(0.0, 0.92, "Depth by compartment (read pairs per subject-compartment)", fontsize=12, va="top")

        # Create table
        table_df = summ_disp[["compartment", "count", "median", "mean", "min", "max"]].copy()
        table = ax.table(
            cellText=table_df.values,
            colLabels=table_df.columns,
            loc="upper left",
            cellLoc="left",
            colLoc="left",
            bbox=[0.0, 0.55, 0.80, 0.30],
        )
        table.auto_set_font_size(False)
        table.set_fontsize(11)

        # Mention basename only (no paths)
        perlib_name = os.path.basename(args.per_library_table)
        ax.text(
            0.0, 0.47,
            f"Full per-library depth table is provided as: {perlib_name}\n"
            "(recommended to deposit as Supplementary Data / Source Data; not embedded here due to length).",
            fontsize=11, va="top"
        )

        pdf.savefig(fig)
        plt.close(fig)

    print(f"[OK] Wrote PDF: {out_pdf}")


if __name__ == "__main__":
    main()
