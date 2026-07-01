#!/usr/bin/env python3
# ============================================================
# FULL PANEL (A/B/C) — Publication-quality build script
#
# Layout: vertical A (top), B (middle), C (bottom)
# Panel C is replaced by donut charts (1×3) per your code.
# ============================================================

import os
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import matplotlib.patheffects as pe
from matplotlib.patches import Patch
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests
from PIL import Image, ImageDraw, ImageFont
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
OUT_DIR = SCRIPT_DIR / "rendered_font_revision" / "figure5"
MERGED_ALL_SCAN_NAMES_PATH = Path("/Users/szymczaka/translokacja/vOTU/merged_tpm_pharokka_tax.tsv")
TRANSCYTOSED_INTEGRATED_EGG_PATH = Path("/Users/szymczaka/translokacja/vOTU/transcytosed_integrated_egg.tsv")
DEFENSE_PATH = Path("/Users/szymczaka/translokacja/vOTU/2026_manuskrypt/data_raw/vOTU_reps_defense_finder_genes.tsv")


def out_path(filename: str) -> str:
    return str(OUT_DIR / filename)


# -------------------------------
# 0) GLOBAL STYLE (unified fonts)
# -------------------------------
def set_pub_style(base_font=13):
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": base_font,
        "axes.titlesize": base_font + 2,
        "axes.labelsize": base_font + 1,
        "xtick.labelsize": base_font,
        "ytick.labelsize": base_font,
        "legend.fontsize": base_font,
        "legend.title_fontsize": base_font,
        "pdf.fonttype": 42,   # editable in Illustrator
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.linewidth": 0.8,
        "lines.linewidth": 0.9,
        "figure.facecolor": "white",
        "savefig.bbox": "tight",
    })
    sns.set_theme(context="paper", style="whitegrid")


# ============================================================
# Robust TSV loading helpers (fix your 1-column TSV issue)
# ============================================================

def repair_one_column_tsv(df: pd.DataFrame) -> pd.DataFrame:
    """
    If a TSV was read as 1 column (separator not applied) and the header contains tabs,
    split it into real columns.
    """
    if df.shape[1] != 1:
        return df

    col0 = str(df.columns[0])
    if "\t" not in col0:
        return df

    new_cols = [c.strip() for c in col0.split("\t")]
    body = df.iloc[:, 0].astype(str).str.split("\t", expand=True)

    if body.shape[1] >= len(new_cols):
        body = body.iloc[:, :len(new_cols)]
    else:
        for _ in range(len(new_cols) - body.shape[1]):
            body[body.shape[1]] = np.nan

    body.columns = new_cols
    return body


def load_defensefinder(def_path: str) -> pd.DataFrame:
    """
    Load DefenseFinder genes TSV robustly.
    Ensures columns 'type' and 'activity' exist.
    """
    df = pd.read_csv(def_path, sep="\t", low_memory=False)
    df.columns = df.columns.astype(str).str.strip()

    df = repair_one_column_tsv(df)
    df.columns = df.columns.astype(str).str.strip()

    lower_map = {c.lower(): c for c in df.columns}
    if "type" not in df.columns and "type" in lower_map:
        df = df.rename(columns={lower_map["type"]: "type"})
    if "activity" not in df.columns and "activity" in lower_map:
        df = df.rename(columns={lower_map["activity"]: "activity"})

    if "type" not in df.columns:
        raise KeyError(f"'type' column not found. Columns: {df.columns.tolist()}")
    if "activity" not in df.columns:
        raise KeyError(f"'activity' column not found. Columns: {df.columns.tolist()}")

    df["type"] = df["type"].astype(str).str.strip()
    df["activity"] = df["activity"].astype(str).str.strip()
    return df


# ============================================================
# PANEL A
# ============================================================

STATUS_TRANS = "Translocated"
STATUS_NON   = "Only gut presence"

CATEGORY_ORDER = ["Tail", "Capsid", "Baseplate", "Lysis", "Structural"]
CATEGORY_MAP = {c: i for i, c in enumerate(CATEGORY_ORDER)}
CATEGORY_COLORS = {
    "Tail": "#1f77b4",
    "Capsid": "#ff7f0e",
    "Baseplate": "#2ca02c",
    "Lysis": "#d62728",
    "Structural": "#9467bd"
}

def auto_category(name: str):
    if not isinstance(name, str) or name.strip() == "":
        return None
    n = name.lower()
    if any(k in n for k in ["tail", "fiber", "sheath", "tube", "tape measure"]):
        return "Tail"
    if any(k in n for k in ["capsid", "head", "portal"]):
        return "Capsid"
    if any(k in n for k in ["baseplate", "wedge", "tail pin"]):
        return "Baseplate"
    if any(k in n for k in ["lys", "endolysin", "lysozyme"]):
        return "Lysis"
    if any(k in n for k in ["structural", "virion"]):
        return "Structural"
    return None

def build_translocation_long_df(merged_all_scan_names: pd.DataFrame) -> pd.DataFrame:
    df = merged_all_scan_names.copy()

    serum_cols = [c for c in df.columns if c.endswith("_serum")]
    intestine_cols = [c for c in df.columns if c.endswith("_intestine")]

    serum_samples = sorted({c.split("_")[0] for c in serum_cols})
    intestine_samples = sorted({c.split("_")[0] for c in intestine_cols})
    shared_samples = sorted(set(serum_samples) & set(intestine_samples))

    rows = []
    for _, row in df.iterrows():
        pg = row.get("protein_group", np.nan)
        if pd.isna(pg):
            continue

        for s in shared_samples:
            intest = row.get(f"{s}_intestine", np.nan)
            serum  = row.get(f"{s}_serum",     0.0)

            if pd.isna(intest) or intest <= 0:
                continue

            serum_val = 0 if pd.isna(serum) else serum
            is_trans = (intest > 0) and (serum_val > 0)

            rows.append({
                "sample": s,
                "protein_group": pg,
                "intestine_value": float(intest),
                "status": STATUS_TRANS if is_trans else STATUS_NON,
            })

    long_df = pd.DataFrame(rows)

    valid = long_df[long_df["status"] == STATUS_TRANS]["protein_group"].unique()
    long_df = long_df[long_df["protein_group"].isin(valid)].copy()

    long_df["log10_intestine"] = np.log10(long_df["intestine_value"] + 1)
    long_df["category"] = long_df["protein_group"].apply(auto_category)
    long_df = long_df[long_df["category"].notna()].copy()
    return long_df

def compute_significance_by_group(long_df: pd.DataFrame, out_tsv: str | None = None):
    rows = []
    for pg, sub in long_df.groupby("protein_group"):
        agg = (sub.groupby(["sample", "status"], as_index=False)["log10_intestine"]
                 .median())
        pivot = agg.pivot(index="sample", columns="status", values="log10_intestine")

        if not {STATUS_TRANS, STATUS_NON} <= set(pivot.columns):
            rows.append({"protein_group": pg, "n_paired": 0, "p_raw": np.nan})
            continue

        paired = pivot.dropna(subset=[STATUS_TRANS, STATUS_NON])
        if len(paired) < 2:
            rows.append({"protein_group": pg, "n_paired": len(paired), "p_raw": np.nan})
            continue

        _, p = wilcoxon(paired[STATUS_TRANS], paired[STATUS_NON], zero_method="wilcox")
        rows.append({"protein_group": pg, "n_paired": len(paired), "p_raw": p})

    stats_df = pd.DataFrame(rows)

    mask = stats_df["p_raw"].notna()
    pvals = stats_df.loc[mask, "p_raw"].values

    if len(pvals) > 0:
        _, p_adj, _, _ = multipletests(pvals, method="fdr_bh")
        stats_df.loc[mask, "p_adj"] = p_adj
    else:
        stats_df["p_adj"] = np.nan

    def p_to_stars(p):
        if pd.isna(p): return ""
        if p < 0.0001: return "****"
        if p < 0.001:  return "***"
        if p < 0.01:   return "**"
        if p < 0.05:   return "*"
        return ""

    stats_df["stars"] = stats_df["p_adj"].apply(p_to_stars)

    if out_tsv:
        stats_df.to_csv(out_tsv, sep="\t", index=False)

    stats_dict = {
        row["protein_group"]: {"p_adj": row["p_adj"], "stars": row["stars"], "n_paired": row["n_paired"]}
        for _, row in stats_df.iterrows()
    }
    return stats_df, stats_dict

def add_category_background(ax, sorted_groups, long_df):
    g = (long_df.drop_duplicates(subset=["protein_group", "category"])
               .set_index("protein_group").loc[sorted_groups].reset_index())
    for cat in CATEGORY_ORDER:
        inds = g.index[g["category"] == cat].tolist()
        if not inds:
            continue
        start, end = inds[0] - 0.5, inds[-1] + 0.5
        ax.axvspan(start, end, color=CATEGORY_COLORS[cat], alpha=0.06, zorder=0)

def add_category_bar(ax, sorted_groups, long_df, fs=13):
    g = (long_df.drop_duplicates(subset=["protein_group", "category"])
               .set_index("protein_group").loc[sorted_groups].reset_index())
    for cat in CATEGORY_ORDER:
        inds = g.index[g["category"] == cat].tolist()
        if not inds:
            continue
        start, end = inds[0] - 0.5, inds[-1] + 0.5
        rect = patches.Rectangle(
            (start, 1.02), end - start, 0.05,
            transform=ax.get_xaxis_transform(),
            color=CATEGORY_COLORS[cat], alpha=0.9, clip_on=False
        )
        ax.add_patch(rect)
        mid = (inds[0] + inds[-1]) / 2
        ax.text(mid, 1.08, cat, transform=ax.get_xaxis_transform(),
                ha="center", va="bottom", fontsize=fs, fontweight="bold")

def plot_box_only(long_df, stats_dict, ax):
    tmp = (long_df.drop_duplicates(subset=["protein_group", "category"])
                 .assign(category_rank=lambda d: d["category"].map(CATEGORY_MAP))
                 .sort_values(["category_rank", "protein_group"]))
    sorted_groups = tmp["protein_group"].tolist()

    add_category_background(ax, sorted_groups, long_df)

    pal = {STATUS_NON: "#F27C7C", STATUS_TRANS: "#00AFCB"}
    sns.boxplot(
        data=long_df,
        x="protein_group", y="log10_intestine",
        hue="status", order=sorted_groups,
        palette=pal, showfliers=False, ax=ax, linewidth=0.8
    )
    sns.stripplot(
        data=long_df,
        x="protein_group", y="log10_intestine",
        hue="status", order=sorted_groups,
        palette=pal, dodge=True, alpha=0.35, s=2.3, ax=ax
    )

    handles, labels = ax.get_legend_handles_labels()
    by_label = {}
    for h, l in zip(handles, labels):
        if l in (STATUS_NON, STATUS_TRANS) and (l not in by_label):
            by_label[l] = h

    ax.legend(
        [by_label[STATUS_NON], by_label[STATUS_TRANS]],
        [STATUS_NON, STATUS_TRANS],
        frameon=False,
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
        borderaxespad=0.0
    )

    y_min, y_max = ax.get_ylim()
    y_range = y_max - y_min
    y_pos = y_min - 0.07 * y_range

    for i, pg in enumerate(sorted_groups):
        stars = stats_dict.get(pg, {}).get("stars", "")
        if stars:
            ax.text(i, y_pos, stars, ha="center", va="top", fontsize=13)

    ax.set_ylim(y_min - 0.12 * y_range, y_max)

    add_category_bar(ax, sorted_groups, long_df, fs=13)

    plt.setp(ax.get_xticklabels(), rotation=90)
    ax.tick_params(axis="x", labelsize=11)
    ax.tick_params(axis="y", labelsize=13)
    # Category names are already shown as tick labels; omitting this prevents
    # crowding between the boxplot and alluvial subpanel.
    ax.set_xlabel("")
    ax.set_ylabel("Intestinal abundance (log10)")

def compute_contig_counts(merged_all_scan_names: pd.DataFrame):
    df = merged_all_scan_names.copy()
    df["category"] = df["protein_group"].apply(auto_category)
    df = df[df["category"].notna()]

    all_counts = df["category"].value_counts().reindex(CATEGORY_ORDER, fill_value=0)

    serum_cols = [c for c in df.columns if c.endswith("_serum")]
    intestine_cols = [c for c in df.columns if c.endswith("_intestine")]

    serum_samples = sorted({c.split("_")[0] for c in serum_cols})
    intestine_samples = sorted({c.split("_")[0] for c in intestine_cols})
    shared_samples = sorted(set(serum_samples) & set(intestine_samples))

    trans_flags = []
    for _, row in df.iterrows():
        is_trans = False
        for s in shared_samples:
            intest = row.get(f"{s}_intestine", np.nan)
            serum  = row.get(f"{s}_serum",     np.nan)
            if (not pd.isna(intest)) and intest > 0 and (not pd.isna(serum)) and serum > 0:
                is_trans = True
                break
        trans_flags.append(is_trans)

    df["is_translocated"] = trans_flags

    trans_counts = (df[df["is_translocated"]]["category"]
                    .value_counts()
                    .reindex(CATEGORY_ORDER, fill_value=0))
    return all_counts, trans_counts

def plot_horizontal_alluvial(all_counts, trans_counts, ax):
    cats = all_counts.index.tolist()
    all_vals = all_counts.astype(float).values
    trans_vals = trans_counts.astype(float).values

    def build_edges(vals):
        lefts, rights, cur = [], [], 0.0
        for v in vals:
            lefts.append(cur)
            rights.append(cur + v)
            cur += v
        return lefts, rights

    all_left, all_right = build_edges(all_vals)
    trans_left, trans_right = build_edges(trans_vals)
    max_range = max(all_right) if len(all_right) else 1
    min_label_width = max(50, 0.04 * max_range)

    y_all, y_trans = 1.0, 0.0
    bar_h = 0.30

    for cat, L, R in zip(cats, all_left, all_right):
        ax.barh(y_all, R-L, left=L, height=bar_h,
                color=CATEGORY_COLORS[cat], edgecolor="black", linewidth=0.6)
        if (R-L) >= min_label_width:
            ax.text(L + (R-L)/2, y_all, f"N={int(R-L)}",
                    ha="center", va="center", fontsize=13)

    for cat, L, R in zip(cats, trans_left, trans_right):
        ax.barh(y_trans, R-L, left=L, height=bar_h,
                color=CATEGORY_COLORS[cat], edgecolor="black", linewidth=0.6)
        if (R-L) >= min_label_width:
            ax.text(L + (R-L)/2, y_trans, f"N={int(R-L)}",
                    ha="center", va="center", fontsize=13)

    for i, cat in enumerate(cats):
        L1, R1 = all_left[i], all_right[i]
        L2, R2 = trans_left[i], trans_right[i]
        poly = patches.Polygon(
            [(L1, y_all - bar_h/2), (R1, y_all - bar_h/2),
             (R2, y_trans + bar_h/2), (L2, y_trans + bar_h/2)],
            closed=True, fc=CATEGORY_COLORS[cat], alpha=0.35
        )
        ax.add_patch(poly)

    ax.set_xlim(-max_range*0.02, max_range*1.02)
    ax.set_yticks([y_all, y_trans])
    ax.set_yticklabels(["All contigs", "Translocated contigs"])
    ax.set_xlabel("Number of contigs")

    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)

    handles = [patches.Patch(color=CATEGORY_COLORS[c], label=c) for c in cats]
    ax.legend(handles=handles, title="Category",
              bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)

def render_panel_A(merged_all_scan_names: pd.DataFrame, out_png="panel_A.png", dpi=700):
    long_df = build_translocation_long_df(merged_all_scan_names)
    _, stats_dict = compute_significance_by_group(long_df)
    all_counts, trans_counts = compute_contig_counts(merged_all_scan_names)

    fig = plt.figure(figsize=(14.5, 8.4))

    # Keep the protein-group tick labels clear of the alluvial subpanel.
    gs = fig.add_gridspec(2, 1, height_ratios=[3.0, 1.10], hspace=1.65)

    ax1 = fig.add_subplot(gs[0])
    ax2 = fig.add_subplot(gs[1])

    plot_box_only(long_df, stats_dict, ax1)
    plot_horizontal_alluvial(all_counts, trans_counts, ax2)

    pos2 = ax2.get_position()
    ax2.set_position([pos2.x0, pos2.y0 - 0.06, pos2.width, pos2.height])

    fig.subplots_adjust(bottom=0.13)

    fig.savefig(out_png, dpi=dpi, bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)
    return out_png


# ============================================================
# PANEL B (your existing clustermap function should be here)
# Keep using your current render_panel_B() implementation.

COG_FULL = {
    "A": "RNA processing & modification",
    "B": "Chromatin structure & dynamics",
    "C": "Energy production & conversion",
    "D": "Cell cycle control & division",
    "E": "Amino acid transport & metabolism",
    "F": "Nucleotide transport & metabolism",
    "G": "Carbohydrate transport & metabolism",
    "H": "Coenzyme transport & metabolism",
    "I": "Lipid transport & metabolism",
    "J": "Translation & ribosomal biogenesis",
    "K": "Transcription",
    "L": "Replication, recombination & repair",
    "M": "Cell wall/membrane/envelope biogenesis",
    "N": "Cell motility",
    "O": "Posttranslational modification & chaperones",
    "P": "Inorganic ion transport & metabolism",
    "Q": "Secondary metabolites & catabolism",
    "R": "General function prediction only",
    "S": "Function unknown",
    "T": "Signal transduction mechanisms",
    "U": "Intracellular trafficking & secretion",
    "V": "Defense mechanisms",
    "W": "Extracellular structures",
    "X": "Uncharacterised",
    "Y": "Nuclear structure",
    "Z": "Cytoskeleton",
}

def render_panel_B(transcytosed_integrated_egg: pd.DataFrame,
                   out_png="panel_B.png",
                   dpi=700,
                   # geometry: compact for full-page scaling
                   cell_w=0.40,
                   cell_h=0.35,
                   # fonts
                   xtick_fs=14, ytick_fs=12,
                   axis_fs=15,
                   cog_title_fs=15,
                   legend_fs=12, legend_title_fs=13,
                   # requested: rotate y tick labels
                   ytick_rotation=0):
    df = transcytosed_integrated_egg.copy()

    sample_cols = [c for c in df.columns if c.endswith("_serum") or c.endswith("_intestine")]
    df[sample_cols] = df[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0)
    df = df[df[sample_cols].sum(axis=1) > 0]

    def extract_real_kegg(ks):
        if pd.isna(ks): return []
        parts = [p.strip() for p in str(ks).split(",")]
        return [p for p in parts if p.startswith("ko") and len(p) == 7]

    df["KEGG_list"] = df["KEGG_Pathway"].apply(extract_real_kegg)
    df = df[df["KEGG_list"].str.len() > 0]
    df_exp = df.explode("KEGG_list").rename(columns={"KEGG_list": "KEGG_pathway"})

    df_exp["total_abundance"] = df_exp[sample_cols].sum(axis=1)
    df_exp = df_exp[df_exp["ictv_family"].notna() & df_exp["COG_category"].notna() & df_exp["host_phylum"].notna()]

    mat = df_exp.pivot_table(
        index="KEGG_pathway",
        columns="ictv_family",
        values="total_abundance",
        aggfunc="sum",
        fill_value=0
    )

    # Row colors: modal COG per KEGG
    cog_map = (df_exp.groupby("KEGG_pathway")["COG_category"]
               .agg(lambda x: x.dropna().mode().iloc[0])
               .map(lambda x: COG_FULL.get(x, x)))
    cog_series = cog_map.reindex(mat.index)

    unique_cogs = pd.Index(cog_series.dropna().unique()).tolist()
    cog_palette = sns.color_palette("tab20", max(1, len(unique_cogs)))
    cog_color_map = {cat: cog_palette[i % len(cog_palette)] for i, cat in enumerate(unique_cogs)}
    row_colors = cog_series.map(cog_color_map)

    # Col colors: modal host phylum per family
    host_map = df_exp.groupby("ictv_family")["host_phylum"].agg(lambda x: x.dropna().mode().iloc[0])
    host_series = host_map.reindex(mat.columns)

    unique_hosts = pd.Index(host_series.dropna().unique()).tolist()
    host_palette = sns.color_palette("Set2", max(1, len(unique_hosts)))
    host_color_map = {cat: host_palette[i % len(host_palette)] for i, cat in enumerate(unique_hosts)}
    col_colors = host_series.map(host_color_map)

    def safe_z(row):
        sd = row.std()
        return (row - row.mean()) / sd if sd != 0 else np.zeros_like(row)

    zmat = mat.apply(safe_z, axis=1)

    n_rows, n_cols = zmat.shape
    heat_w = max(6.0, n_cols * cell_w)
    heat_h = max(10.0, n_rows * cell_h)
    fig_w = heat_w + 4.0
    fig_h = heat_h + 5.0

    sns.set_theme(context="paper", style="white")
    g = sns.clustermap(
        zmat,
        cmap="vlag",
        figsize=(fig_w, fig_h),
        row_cluster=True,
        col_cluster=True,
        linewidths=0.10,
        xticklabels=True,
        yticklabels=True,
        row_colors=row_colors,
        col_colors=[col_colors],
        dendrogram_ratio=(0.06, 0.10),
        colors_ratio=0.03,
        cbar_pos=(0.02, 0.92, 0.03, 0.08)
    )

    # Move metadata bars between dendrogram and heatmap
    col_d = g.ax_col_dendrogram.get_position()
    row_d = g.ax_row_dendrogram.get_position()
    g.ax_col_colors.set_position([col_d.x0, col_d.y0 - 0.02, col_d.width, 0.02])
    g.ax_row_colors.set_position([row_d.x1, row_d.y0, 0.02, row_d.height])

    # Horizontal label for COG strip (no overlap)
    g.ax_row_colors.set_xticks([])
    g.ax_row_colors.set_xlabel("")
    g.ax_row_colors.set_title("COG      ", fontsize=cog_title_fs, pad=6)

    # Ticks + labels
    plt.setp(g.ax_heatmap.get_xticklabels(), rotation=90, fontsize=xtick_fs, fontweight="bold")
    plt.setp(g.ax_heatmap.get_yticklabels(), fontsize=ytick_fs, rotation=ytick_rotation)
    plt.setp(g.ax_heatmap.get_yticklabels(), ha="left", va="center")
    
    shift_cm = 0.3
    shift_pt = shift_cm / 2.54 * 72

    g.ax_heatmap.yaxis.tick_right()
    g.ax_heatmap.yaxis.set_label_position("right")
    g.ax_heatmap.tick_params(axis="y", pad=shift_pt)

    # The family names are already shown as x tick labels; omitting the
    # redundant axis title prevents collision with the COG legend below.
    g.ax_heatmap.set_xlabel("")
    g.ax_heatmap.set_ylabel("KEGG pathway", fontsize=axis_fs)

    # Legends below heatmap
    cog_handles = [Patch(facecolor=cog_color_map[c], label=str(c)) for c in unique_cogs]
    host_handles = [Patch(facecolor=host_color_map[h], label=str(h)) for h in unique_hosts]

    g.fig.subplots_adjust(bottom=0.31, right=0.86)

    ncol_cog  = min(3, max(2, int(np.ceil(len(cog_handles) / 4))))
    ncol_host = min(5, max(2, len(host_handles)))

    leg1 = g.fig.legend(
        handles=cog_handles,
        title="COG category",
        loc="upper center",
        bbox_to_anchor=(0.5, 0.18),
        frameon=False,
        ncol=ncol_cog,
        fontsize=legend_fs,
        title_fontsize=legend_title_fs,
        columnspacing=1.0,
        handletextpad=0.4
    )
    leg2 = g.fig.legend(
        handles=host_handles,
        title="Host phylum",
        loc="upper center",
        bbox_to_anchor=(0.5, 0.07),
        frameon=False,
        ncol=ncol_host,
        fontsize=legend_fs,
        title_fontsize=legend_title_fs,
        columnspacing=1.0,
        handletextpad=0.4
    )
    g.fig.add_artist(leg1)
    g.fig.add_artist(leg2)

    # No suptitle (requested)
    g.fig.savefig(out_png, dpi=dpi, bbox_inches="tight", pad_inches=0.06)
    plt.close(g.fig)
    return out_png


# ============================================================
# IMPORTANT: I am not rewriting your whole Panel B again here.
# Use your current render_panel_B() that already includes:
# - readability changes (narrow cells + taller cells)
# - legends below
# - y ticks rotation, tick padding, etc.
#
# If you want, paste your latest render_panel_B and I’ll merge it into this file.
# ============================================================


# ============================================================
# PANEL C (REPLACEMENT): Donut charts (1×3)
# ============================================================

def render_panel_C_donuts(defense_csv: pd.DataFrame,
                          transcytosed_integrated_egg: pd.DataFrame,
                          out_png="panel_C.png",
                          dpi=700,
                          top_types_n=8,
                          top_amr_n=6):
    # Palette
    C_DEFENSE = "#2166AC"
    C_ANTIDEFENSE = "#D6904D"
    PAL = {"Defense": C_DEFENSE, "Antidefense": C_ANTIDEFENSE}

    # ---- DefenseFinder: contig counts per type/activity (deduplicate replicon × type)
    df_def = defense_csv.copy()
    df_def = df_def.drop_duplicates(subset=["replicon", "type"])

    contig_counts = (
        df_def.groupby(["type", "activity"])
              .size()
              .reset_index(name="contigs_count")
              .sort_values("contigs_count", ascending=False)
    )

    # ---- AMR subclasses (fix from your snippet: reset_index columns are index/count)
    amr_counts = (
        transcytosed_integrated_egg["Subclass"]
        .dropna()
        .value_counts()
        .reset_index()
        .rename(columns={"index": "subclass", "Subclass": "subclass", "count": "contigs_count"})
    )
    if "contigs_count" not in amr_counts.columns:
        # depending on pandas version, it can be "count"
        if "count" in amr_counts.columns:
            amr_counts = amr_counts.rename(columns={"count": "contigs_count"})
        else:
            # last resort: the second column is counts
            amr_counts.columns = ["subclass", "contigs_count"]

    # ---- Figure
    fig, (ax_a, ax_b, ax_c) = plt.subplots(1, 3, figsize=(15, 5.7))

    # Panel 1: Defense vs Antidefense
    act_counts = contig_counts.groupby("activity")["contigs_count"].sum()
    act_counts = act_counts.reindex([a for a in ["Defense", "Antidefense"] if a in act_counts.index])

    wedges_a, texts_a, autotexts_a = ax_a.pie(
        act_counts,
        labels=act_counts.index,
        colors=[PAL.get(a, "#999999") for a in act_counts.index],
        autopct=lambda p: f"{p:.1f}%\n(n={int(round(p * act_counts.sum() / 100))})",
        startangle=90,
        pctdistance=0.75,
        wedgeprops=dict(width=0.4, edgecolor="white", linewidth=2),
    )
    for t in texts_a:
        t.set_fontsize(12)
        t.set_color("black")
    for at in autotexts_a:
        at.set_fontsize(13)
        at.set_color("black")
        at.set_fontweight("bold")
        at.set_path_effects([pe.withStroke(linewidth=2, foreground="white")])
    ax_a.set_title("1. Defense vs Antidefense", fontweight="bold", fontsize=14)

    # Panel 2: Top defense system types (aggregate to ONE slice per type)
    type_totals = (contig_counts.groupby("type", as_index=False)["contigs_count"].sum()
                   .sort_values("contigs_count", ascending=False))
    top_types = type_totals.head(top_types_n)["type"].tolist()

    # assign a representative activity per type (mode across rows for that type)
    type_activity = (contig_counts.groupby("type")["activity"]
                     .agg(lambda x: x.dropna().mode().iloc[0] if len(x.dropna().mode()) else "Defense"))
    top_type_activity = type_activity.reindex(top_types)

    top_vals = type_totals.set_index("type").loc[top_types, "contigs_count"].tolist()
    other_count = int(type_totals.iloc[top_types_n:]["contigs_count"].sum())

    donut_labels = list(top_types) + ["Other"]
    donut_vals = list(top_vals) + [other_count]

    n_def = int((top_type_activity == "Defense").sum())
    n_anti = int((top_type_activity == "Antidefense").sum())

    base_blues = plt.cm.Blues(np.linspace(0.4, 0.85, max(n_def, 1)))
    base_oranges = plt.cm.Oranges(np.linspace(0.4, 0.85, max(n_anti, 1)))

    bi, oi = 0, 0
    donut_colors = []
    for t in top_types:
        a = str(top_type_activity.loc[t])
        if a == "Defense":
            donut_colors.append(base_blues[bi]); bi += 1
        else:
            donut_colors.append(base_oranges[oi]); oi += 1
    donut_colors.append("#CCCCCC")  # Other

    wedges_b, texts_b, autotexts_b = ax_b.pie(
        donut_vals,
        labels=donut_labels,
        colors=donut_colors,
        autopct=lambda p: f"{int(round(p * sum(donut_vals) / 100))}" if p > 3 else "",
        startangle=90,
        pctdistance=0.78,
        wedgeprops=dict(width=0.4, edgecolor="white", linewidth=2),
    )
    for t in texts_b:
        t.set_fontsize(12)
        t.set_color("black")
    for at in autotexts_b:
        at.set_fontsize(12)
        at.set_color("black")
        at.set_fontweight("bold")
        at.set_path_effects([pe.withStroke(linewidth=2, foreground="white")])
    ax_b.set_title("2. Defense system types", fontweight="bold", fontsize=14)

    # Panel 3: Top AMR subclasses with leader lines
    top_amr = amr_counts.head(top_amr_n)
    other_amr = int(amr_counts.iloc[top_amr_n:]["contigs_count"].sum())

    amr_labels = list(top_amr["subclass"]) + ["Other"]
    amr_vals = list(top_amr["contigs_count"]) + [other_amr]

    amr_cmap = plt.cm.Set2(np.linspace(0, 0.85, top_amr_n))
    amr_colors = list(amr_cmap) + ["#CCCCCC"]

    wedges_c, _ = ax_c.pie(
        amr_vals,
        colors=amr_colors,
        startangle=90,
        wedgeprops=dict(width=0.4, edgecolor="white", linewidth=2),
    )

    total_amr = sum(amr_vals) if sum(amr_vals) else 1
    for wedge, val in zip(wedges_c, amr_vals):
        pct = val / total_amr * 100
        if pct > 5:
            ang = (wedge.theta2 + wedge.theta1) / 2
            x = 0.75 * np.cos(np.radians(ang))
            y = 0.75 * np.sin(np.radians(ang))
            ax_c.text(x, y, f"{pct:.1f}%\n(n={int(val)})",
                      ha="center", va="center",
                      fontsize=12, fontweight="bold", color="black",
                      path_effects=[pe.withStroke(linewidth=2, foreground="white")])

    # spread labels to reduce overlaps
    raw_positions = []
    for wedge in wedges_c:
        ang = (wedge.theta2 + wedge.theta1) / 2
        x_edge = np.cos(np.radians(ang))
        y_edge = np.sin(np.radians(ang))
        x_label = 1.65 * x_edge
        y_label = 1.55 * y_edge
        raw_positions.append((x_edge, y_edge, x_label, y_label, ang))

    MIN_GAP = 0.24
    for side_filter in [lambda x: x >= 0, lambda x: x < 0]:
        indices = [i for i, (xe, ye, xl, yl, a) in enumerate(raw_positions) if side_filter(xe)]
        if len(indices) < 2:
            continue
        indices.sort(key=lambda i: raw_positions[i][3])
        for _ in range(10):
            moved = False
            for j in range(1, len(indices)):
                idx_prev = indices[j - 1]
                idx_curr = indices[j]
                y_prev = raw_positions[idx_prev][3]
                y_curr = raw_positions[idx_curr][3]
                if y_curr - y_prev < MIN_GAP:
                    shift = (MIN_GAP - (y_curr - y_prev)) / 2 + 0.01
                    xe, ye, xl, yl, a = raw_positions[idx_prev]
                    raw_positions[idx_prev] = (xe, ye, xl, yl - shift, a)
                    xe, ye, xl, yl, a = raw_positions[idx_curr]
                    raw_positions[idx_curr] = (xe, ye, xl, yl + shift, a)
                    moved = True
            if not moved:
                break

    for (wedge, label, val, (x_edge, y_edge, x_label, y_label, ang)) in zip(wedges_c, amr_labels, amr_vals, raw_positions):
        pct = float(val) / total_amr * 100
        display_label = (
            f"{label} ({pct:.1f}%)"
            if label not in {"BETA-LACTAM", "KANAMYCIN"}
            else label
        )
        ha = "left" if x_edge >= 0 else "right"
        x_label = max(x_label, 1.55) if x_edge >= 0 else min(x_label, -1.55)
        ann = ax_c.annotate(
            display_label,
            xy=(x_edge, y_edge),
            xytext=(x_label, y_label),
            fontsize=12,
            ha=ha, va="center",
            bbox=dict(facecolor="white", edgecolor="none", pad=0.25, alpha=1.0),
            arrowprops=(
                dict(arrowstyle="-", color="#999999", lw=0.7, shrinkB=10, zorder=1)
                if label in {"BETA-LACTAM", "KANAMYCIN"} else None
            ),
        )
        ann.set_zorder(5)
        if ann.arrow_patch is not None:
            ann.arrow_patch.set_zorder(1)

    ax_c.set_title("3. AMR gene subclasses", fontweight="bold", fontsize=14)

    fig.tight_layout(w_pad=3)
    fig.savefig(out_png, dpi=dpi, bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)
    return out_png


# ============================================================
# FINAL ASSEMBLY (VERTICAL STACK) with panel letters
# ============================================================

def _load_bold_font(size_px: int) -> ImageFont.FreeTypeFont:
    candidates = [
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
        "/System/Library/Fonts/Supplemental/Helvetica Bold.ttf",
        "/Library/Fonts/Arial Bold.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
        "/usr/share/fonts/truetype/liberation2/LiberationSans-Bold.ttf",
    ]
    for fp in candidates:
        if os.path.exists(fp):
            return ImageFont.truetype(fp, size_px)
    return ImageFont.load_default()

def _resize_to_width(im: Image.Image, target_w: int) -> Image.Image:
    w, h = im.size
    if w == target_w:
        return im
    scale = target_w / float(w)
    nh = int(round(h * scale))
    return im.resize((target_w, nh), Image.Resampling.LANCZOS)

def assemble_ABC_panel_vertical_PIL(panelA_png: str, panelB_png: str, panelC_png: str,
                                    out_prefix="Figure_Panel_A_B_C_vertical_final",
                                    inner_w=6000,
                                    b_width_frac=0.80,
                                    c_width_frac=1.00,
                                    pad_top=140, pad_bottom=140, pad_right=180,
                                    label_margin=360,
                                    vgap=170,
                                    dpi_out=600):

    A = Image.open(panelA_png).convert("RGB")
    B = Image.open(panelB_png).convert("RGB")
    C = Image.open(panelC_png).convert("RGB")

    A = _resize_to_width(A, inner_w)
    B = _resize_to_width(B, int(round(inner_w * b_width_frac)))
    C = _resize_to_width(C, int(round(inner_w * c_width_frac)))

    total_w = label_margin + inner_w + pad_right
    total_h = pad_top + A.size[1] + vgap + B.size[1] + vgap + C.size[1] + pad_bottom

    canvas = Image.new("RGB", (total_w, total_h), "white")
    x0 = label_margin

    xB = x0 + (inner_w - B.size[0]) // 2
    xC = x0 + (inner_w - C.size[0]) // 2

    yA = pad_top
    yB = yA + A.size[1] + vgap
    yC = yB + B.size[1] + vgap

    canvas.paste(A, (x0, yA))
    canvas.paste(B, (xB, yB))
    canvas.paste(C, (xC, yC))

    draw = ImageDraw.Draw(canvas)
    letter_fs = max(64, int(round(inner_w * 0.018)))
    font = _load_bold_font(letter_fs)

    dx = int(letter_fs * 0.9)
    dy = int(letter_fs * 0.10)

    def put_letter(letter: str, x_panel: int, y_panel: int):
        x = max(10, x_panel - dx)
        y = y_panel + dy
        draw.text((x, y), letter, font=font, fill=(0, 0, 0),
                  stroke_width=2, stroke_fill=(255, 255, 255))

    put_letter("A", x0, yA)
    put_letter("B", xB, yB)
    put_letter("C", xC, yC)

    out_png  = f"{out_prefix}.png"
    out_pdf  = f"{out_prefix}.pdf"
    out_tiff = f"{out_prefix}.tiff"

    canvas.save(out_png, dpi=(dpi_out, dpi_out))
    canvas.save(out_tiff, dpi=(dpi_out, dpi_out), compression="tiff_lzw")
    canvas.save(out_pdf, "PDF", resolution=float(dpi_out))

    return out_png, out_pdf, out_tiff


# ============================================================
# MAIN (EDIT PATHS HERE)
# ============================================================
import matplotlib.pyplot as plt
from PIL import Image

def save_panel_as_letter_pdf(panel_png, out_pdf="panel_letter.pdf",
                            orientation="portrait",
                            margins_in=(0.35, 0.35, 0.35, 0.35),  # left,right,top,bottom in inches
                            dpi=600):
    """
    Places your already-assembled final PNG onto a letter-sized PDF page.
    """
    W, H = (8.5, 11.0) if orientation == "portrait" else (11.0, 8.5)
    l, r, t, b = margins_in

    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([l/W, b/H, (W-l-r)/W, (H-t-b)/H])
    ax.axis("off")

    img = Image.open(panel_png).convert("RGB")
    ax.imshow(img)

    fig.savefig(out_pdf, dpi=dpi)  # PDF page is letter-size; dpi sets embedded raster resolution
    plt.close(fig)
    return out_pdf

if __name__ == "__main__":
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    set_pub_style(base_font=13)

    # ---- REQUIRED DATAFRAMES ----
    merged_all_scan_names = pd.read_csv(MERGED_ALL_SCAN_NAMES_PATH, sep="\t", low_memory=False)
    transcytosed_integrated_egg = pd.read_csv(TRANSCYTOSED_INTEGRATED_EGG_PATH, sep="\t", low_memory=False)

    defense_csv = load_defensefinder(DEFENSE_PATH)

    # ---- Render panels ----
    panelA = render_panel_A(merged_all_scan_names, out_png=out_path("panel_A.png"), dpi=700)

    # Panel B: call YOUR existing render_panel_B(...) here
    # Example:
    # panelB = render_panel_B(transcytosed_integrated_egg, out_png="panel_B.png", dpi=700, ...)
    # ---------------------------------------------------------
    panelB = render_panel_B(transcytosed_integrated_egg, out_png=out_path("panel_B.png"), dpi=700)

    # Panel C: donut triptych
    panelC = render_panel_C_donuts(defense_csv, transcytosed_integrated_egg,
                                   out_png=out_path("panel_C.png"), dpi=700,
                                   top_types_n=8, top_amr_n=6)

    # ---- Assemble final vertical multipanel ----
    out_png, out_pdf, out_tiff = assemble_ABC_panel_vertical_PIL(
        panelA, panelB, panelC,
        out_prefix=out_path("Figure_5_panel2_font_enlarged"),
        inner_w=6000,
        b_width_frac=0.80,  # wider B improves letter-page readability
        c_width_frac=1.00,  # use full width so Panel C text remains legible
        vgap=170,
        dpi_out=600
    )
    save_panel_as_letter_pdf(
        out_png,
        out_pdf=out_path("Figure_5_panel2_font_enlarged_letter.pdf"),
        orientation="portrait",
        margins_in=(0.25, 0.25, 0.25, 0.25),
        dpi=600
    )
    print("Saved:")
    print(" -", out_png)
    print(" -", out_pdf)
    print(" -", out_tiff)
