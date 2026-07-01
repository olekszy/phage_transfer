#!/usr/bin/env python3
# ============================================================
# A/B/C Publication-style figure panel
# Layout: A (top, full width) ; B (bottom-left) ; C (bottom-right)
#
# Implements your requested tweaks:
# - Unified fonts across panels
# - High-res outputs (PNG/TIFF + high-DPI PDF)
# - Panel A: legend outside right; "Non-translocated" -> "Only gut presence"
# - Panel B: NO title; bigger fonts; legends BELOW heatmap; x-label "Phage family"
#           + "COG category" label is HORIZONTAL (no overlap)
# - Panel C: y-axis label -> "Contigs count"
# - Panel letters (A/B/C) OUTSIDE panels (added only at final assembly stage)
# ============================================================

import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import Patch
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests
from PIL import Image

# -------------------------------
# 0) Global, unified style
# -------------------------------
def set_pub_style(base_font=10):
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
        "pdf.fonttype": 42,   # editable text in Illustrator
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.linewidth": 0.8,
        "lines.linewidth": 0.9,
    })
    sns.set_theme(context="paper", style="whitegrid")

set_pub_style(base_font=10)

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

    # keep only groups that actually translocate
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

def add_category_bar(ax, sorted_groups, long_df, fs=10):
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
            color=CATEGORY_COLORS[cat],
            alpha=0.9,
            clip_on=False
        )
        ax.add_patch(rect)

        mid = (inds[0] + inds[-1]) / 2
        ax.text(mid, 1.08, cat, transform=ax.get_xaxis_transform(),
                ha="center", va="bottom",
                fontsize=fs, fontweight="bold")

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
        hue="status",
        order=sorted_groups,
        palette=pal,
        showfliers=False,
        ax=ax,
        linewidth=0.8
    )
    sns.stripplot(
        data=long_df,
        x="protein_group", y="log10_intestine",
        hue="status",
        order=sorted_groups,
        palette=pal,
        dodge=True,
        alpha=0.35,
        s=2.3,
        ax=ax,
    )

    # De-duplicate legend + move outside right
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

    # Significance stars below x-axis
    y_min, y_max = ax.get_ylim()
    y_range = y_max - y_min
    y_pos = y_min - 0.07 * y_range
    for i, pg in enumerate(sorted_groups):
        stars = stats_dict.get(pg, {}).get("stars", "")
        if stars:
            ax.text(i, y_pos, stars, ha="center", va="top", fontsize=10)
    ax.set_ylim(y_min - 0.12 * y_range, y_max)

    add_category_bar(ax, sorted_groups, long_df, fs=10)

    plt.setp(ax.get_xticklabels(), rotation=90)
    ax.tick_params(axis="x", labelsize=8)
    ax.tick_params(axis="y", labelsize=10)
    ax.set_xlabel("Protein group")
    ax.set_ylabel("Intestinal abundance (log10)")

def compute_contig_counts(merged_all_scan_names):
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
                    .value_counts().reindex(CATEGORY_ORDER, fill_value=0))

    return all_counts, trans_counts

def plot_horizontal_alluvial(all_counts, trans_counts, ax):
    cats = all_counts.index.tolist()
    all_vals = all_counts.astype(float)
    trans_vals = trans_counts.astype(float)

    def build_edges(vals):
        lefts, rights, cur = [], [], 0.0
        for v in vals:
            lefts.append(cur)
            rights.append(cur + v)
            cur += v
        return lefts, rights

    all_left, all_right = build_edges(all_vals)
    trans_left, trans_right = build_edges(trans_vals)

    y_all, y_trans = 1.0, 0.0
    bar_h = 0.30

    # Top bars
    for cat, L, R in zip(cats, all_left, all_right):
        ax.barh(y_all, R-L, left=L, height=bar_h,
                color=CATEGORY_COLORS[cat], edgecolor="black", linewidth=0.6)
        if (R-L) > 0:
            ax.text(L + (R-L)/2, y_all, f"N={int(R-L)}",
                    ha="center", va="center", fontsize=10)

    # Bottom bars
    for cat, L, R in zip(cats, trans_left, trans_right):
        ax.barh(y_trans, R-L, left=L, height=bar_h,
                color=CATEGORY_COLORS[cat], edgecolor="black", linewidth=0.6)
        if (R-L) > 0:
            ax.text(L + (R-L)/2, y_trans, f"N={int(R-L)}",
                    ha="center", va="center", fontsize=10)

    # Ribbons
    for i, cat in enumerate(cats):
        L1, R1 = all_left[i], all_right[i]
        L2, R2 = trans_left[i], trans_right[i]
        poly = patches.Polygon(
            [(L1, y_all - bar_h/2), (R1, y_all - bar_h/2),
             (R2, y_trans + bar_h/2), (L2, y_trans + bar_h/2)],
            closed=True, fc=CATEGORY_COLORS[cat], alpha=0.35
        )
        ax.add_patch(poly)

    max_range = max(all_right) if len(all_right) else 1
    ax.set_xlim(-max_range*0.02, max_range*1.02)

    ax.set_yticks([y_all, y_trans])
    ax.set_yticklabels(["All contigs", "Translocated contigs"])

    ax.set_xlabel("Number of contigs")

    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)

    handles = [patches.Patch(color=CATEGORY_COLORS[c], label=c) for c in cats]
    ax.legend(handles=handles, title="Category",
              bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)

def render_panel_A(merged_all_scan_names, out_png="panel_A.png", dpi=700):
    long_df = build_translocation_long_df(merged_all_scan_names)
    _, stats_dict = compute_significance_by_group(long_df)

    all_counts, trans_counts = compute_contig_counts(merged_all_scan_names)

    fig = plt.figure(figsize=(14.5, 8.4))
    gs = fig.add_gridspec(2, 1, height_ratios=[3.0, 1.25], hspace=0.55)

    ax1 = fig.add_subplot(gs[0])
    ax2 = fig.add_subplot(gs[1])

    plot_box_only(long_df, stats_dict, ax1)
    plot_horizontal_alluvial(all_counts, trans_counts, ax2)

    fig.savefig(out_png, dpi=dpi, bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)
    return out_png


# ============================================================
# PANEL B
# ============================================================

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
    "Z": "Cytoskeleton"
}

def render_panel_B(transcytosed_integrated_egg, out_png="panel_B.png", dpi=700):
    df = transcytosed_integrated_egg.copy()

    # Abundance columns
    sample_cols = [c for c in df.columns if c.endswith("_serum") or c.endswith("_intestine")]
    df[sample_cols] = df[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0)
    df = df[df[sample_cols].sum(axis=1) > 0]

    # Extract real KEGG koXXXXX
    def extract_real_kegg(ks):
        if pd.isna(ks):
            return []
        parts = [p.strip() for p in str(ks).split(",")]
        return [p for p in parts if p.startswith("ko") and len(p) == 7]

    df["KEGG_list"] = df["KEGG_Pathway"].apply(extract_real_kegg)
    df = df[df["KEGG_list"].str.len() > 0]
    df_exp = df.explode("KEGG_list").rename(columns={"KEGG_list": "KEGG_pathway"})

    # total abundance + filter metadata
    df_exp["total_abundance"] = df_exp[sample_cols].sum(axis=1)
    df_exp = df_exp[df_exp["ictv_family"].notna() & df_exp["COG_category"].notna() & df_exp["host_phylum"].notna()]

    # KEGG × family matrix
    mat = df_exp.pivot_table(
        index="KEGG_pathway",
        columns="ictv_family",
        values="total_abundance",
        aggfunc="sum",
        fill_value=0
    )

    # Row colors (COG)
    cog_map = (df_exp.groupby("KEGG_pathway")["COG_category"]
               .agg(lambda x: x.dropna().mode().iloc[0])
               .map(lambda x: COG_FULL.get(x, x)))
    cog_series = cog_map.reindex(mat.index)

    unique_cogs = pd.Index(cog_series.dropna().unique()).tolist()
    cog_palette = sns.color_palette("tab20", max(1, len(unique_cogs)))
    cog_color_map = {cat: cog_palette[i % len(cog_palette)] for i, cat in enumerate(unique_cogs)}
    row_colors = cog_series.map(cog_color_map)

    # Col colors (host phylum)
    host_map = df_exp.groupby("ictv_family")["host_phylum"].agg(lambda x: x.dropna().mode().iloc[0])
    host_series = host_map.reindex(mat.columns)

    unique_hosts = pd.Index(host_series.dropna().unique()).tolist()
    host_palette = sns.color_palette("Set2", max(1, len(unique_hosts)))
    host_color_map = {cat: host_palette[i % len(host_palette)] for i, cat in enumerate(unique_hosts)}
    col_colors = host_series.map(host_color_map)

    # Z-score rows
    def safe_z(row):
        sd = row.std()
        return (row - row.mean()) / sd if sd != 0 else np.zeros_like(row)

    zmat = mat.apply(safe_z, axis=1)

    # Clustermap
    sns.set_theme(context="paper", style="white")
    g = sns.clustermap(
        zmat,
        cmap="vlag",
        figsize=(12.5, 12.0),
        row_cluster=True,
        col_cluster=True,
        linewidths=0.05,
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

    # ---- FIX requested: "COG category" horizontal (no overlap) ----
    # Remove the default vertical tick label and use a horizontal title ABOVE the strip.
    g.ax_row_colors.set_xticks([])
    g.ax_row_colors.set_xlabel("")
    g.ax_row_colors.set_title("COG category", fontsize=11, pad=4)

    # Bigger tick labels
    plt.setp(g.ax_heatmap.get_xticklabels(), rotation=90, fontsize=10, fontweight="bold")
    plt.setp(g.ax_heatmap.get_yticklabels(), fontsize=10)

    g.ax_heatmap.set_xlabel("Phage family", fontsize=11, labelpad=10)
    g.ax_heatmap.set_ylabel("KEGG pathway", fontsize=11)

    # Legends BELOW heatmap
    cog_handles = [Patch(facecolor=cog_color_map[c], label=str(c)) for c in unique_cogs]
    host_handles = [Patch(facecolor=host_color_map[h], label=str(h)) for h in unique_hosts]

    # Make room at bottom for legends
    g.fig.subplots_adjust(bottom=0.32)

    ncol_cog  = min(4, max(2, int(np.ceil(len(cog_handles) / 5))))
    ncol_host = min(4, max(2, len(host_handles)))

    leg1 = g.fig.legend(
        handles=cog_handles,
        title="COG category",
        loc="upper center",
        bbox_to_anchor=(0.5, 0.16),
        frameon=False,
        ncol=ncol_cog,
        fontsize=9,
        title_fontsize=10,
        handlelength=1.2,
        columnspacing=1.2
    )
    leg2 = g.fig.legend(
        handles=host_handles,
        title="Host phylum",
        loc="upper center",
        bbox_to_anchor=(0.5, 0.06),
        frameon=False,
        ncol=ncol_host,
        fontsize=9,
        title_fontsize=10,
        handlelength=1.2,
        columnspacing=1.2
    )
    g.fig.add_artist(leg1)
    g.fig.add_artist(leg2)

    # No title (requested)
    g.fig.savefig(out_png, dpi=dpi, bbox_inches="tight", pad_inches=0.06)
    plt.close(g.fig)
    return out_png


# ============================================================
# PANEL C
# ============================================================

def render_panel_C(defense_csv, transcytosed_integrated_egg, out_png="panel_C.png", dpi=700):
    df_def = defense_csv.copy()
    df_amr = transcytosed_integrated_egg.copy()

    # Defense panel
    df_def = df_def[df_def["type"].notna() & df_def["activity"].notna()]
    defense_counts = (df_def.groupby(["type", "activity"])
                      .size()
                      .reset_index(name="count"))

    type_order = (defense_counts.groupby("type")["count"]
                  .sum()
                  .sort_values(ascending=False)
                  .index.tolist())

    activity_order = (defense_counts.groupby("activity")["count"]
                      .sum()
                      .sort_values(ascending=False)
                      .index.tolist())

    # AMR panel
    subclass_counts = (df_amr["Subclass"]
                       .dropna()
                       .value_counts()
                       .sort_values(ascending=False))
    amr_counts = subclass_counts.reset_index()
    amr_counts.columns = ["Subclass", "count"]
    subclass_order = amr_counts["Subclass"].tolist()

    sns.set_theme(context="paper", style="whitegrid")

    title_fs = 12
    label_fs = 11
    tick_fs  = 10
    count_fs = 10

    edgecolor = "black"
    palette_defense = "colorblind"
    palette_amr = "colorblind"

    max_items = max(len(type_order), len(subclass_order))
    fig_width = max(9.0, max_items * 0.45)

    fig, axes = plt.subplots(
        2, 1,
        figsize=(fig_width, 7.8),
        sharex=False,
        gridspec_kw={"height_ratios": [1, 1.1]},
    )

    # Top — defense systems
    ax1 = axes[0]
    sns.barplot(
        data=defense_counts,
        x="type",
        y="count",
        hue="activity",
        ax=ax1,
        order=type_order,
        hue_order=activity_order,
        palette=palette_defense,
        edgecolor=edgecolor,
        linewidth=0.6
    )
    ax1.set_title("Defense Systems by Type and Activity", fontsize=title_fs, fontweight="bold")
    ax1.set_xlabel("")
    ax1.set_ylabel("Contigs count", fontsize=label_fs)  # changed
    ax1.tick_params(axis="x", rotation=45, labelsize=tick_fs)

    for p in ax1.patches:
        h = p.get_height()
        if h > 0:
            ax1.text(p.get_x() + p.get_width()/2, h + 0.3, f"{int(h)}",
                     ha="center", va="bottom", fontsize=count_fs, fontweight="bold")

    ax1.legend(title="Activity", bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)

    # Bottom — AMR subclasses
    ax2 = axes[1]
    sns.barplot(
        data=amr_counts,
        x="Subclass",
        y="count",
        order=subclass_order,
        ax=ax2,
        palette=palette_amr,
        edgecolor=edgecolor,
        linewidth=0.6
    )
    ax2.set_title("AMR Gene Subclasses Detected", fontsize=title_fs, fontweight="bold")
    ax2.set_xlabel("AMR subclass", fontsize=label_fs)
    ax2.set_ylabel("Contigs count", fontsize=label_fs)  # changed
    ax2.tick_params(axis="x", rotation=45, labelsize=tick_fs)

    maxv = float(amr_counts["count"].max()) if len(amr_counts) else 1.0
    for i, v in enumerate(amr_counts["count"]):
        ax2.text(i, v + (maxv * 0.02), str(int(v)),
                 ha="center", va="bottom", fontsize=count_fs, fontweight="bold")

    fig.tight_layout()
    fig.savefig(out_png, dpi=dpi, bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)
    return out_png


# ============================================================
# FINAL ASSEMBLY: A top; B bottom-left; C bottom-right
# Letters OUTSIDE (so they never drift into the middle)
# ============================================================

def assemble_ABC_panel(panelA_png, panelB_png, panelC_png,
                       out_prefix="Figure_Panel_A_B_C_publishable",
                       dpi_png=700, dpi_pdf=900, dpi_tiff=900):
    fig = plt.figure(figsize=(11.5, 11.0))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1.0], wspace=0.02, hspace=0.06)

    axA = fig.add_subplot(gs[0, :])
    axB = fig.add_subplot(gs[1, 0])
    axC = fig.add_subplot(gs[1, 1])

    for ax, path in [(axA, panelA_png), (axB, panelB_png), (axC, panelC_png)]:
        ax.imshow(Image.open(path).convert("RGBA"))
        ax.axis("off")

    # clean outer margins so letters have whitespace
    fig.subplots_adjust(left=0.06, right=0.995, top=0.985, bottom=0.03)

    # Letters outside each panel (axes coords)
    for ax, letter in [(axA, "A"), (axB, "B"), (axC, "C")]:
        ax.text(-0.04, 1.02, letter, transform=ax.transAxes,
                ha="left", va="bottom",
                fontsize=18, fontweight="bold",
                clip_on=False)

    out_png  = f"{out_prefix}.png"
    out_pdf  = f"{out_prefix}.pdf"
    out_tiff = f"{out_prefix}.tiff"

    # High-res outputs
    fig.savefig(out_png,  dpi=dpi_png,  bbox_inches="tight", pad_inches=0.08)
    fig.savefig(out_pdf,  dpi=dpi_pdf,  bbox_inches="tight", pad_inches=0.08)
    fig.savefig(out_tiff, dpi=dpi_tiff, bbox_inches="tight", pad_inches=0.08,
                pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    return out_png, out_pdf, out_tiff


# ============================================================
# EXECUTION
# ============================================================
if __name__ == "__main__":
    # EXPECTED INPUTS IN YOUR SESSION:
    # - merged_all_scan_names (DataFrame)
    # - transcytosed_integrated_egg (DataFrame)
    # - defense_csv (DataFrame)
    #
    # If you load from files, do it here (example):
    # merged_all_scan_names = pd.read_csv("merged_all_scan_names.tsv", sep="\t")
    # transcytosed_integrated_egg = pd.read_csv("transcytosed_integrated_egg.tsv", sep="\t")
    # defense_csv = pd.read_csv("defense.csv")

    panelA = render_panel_A(merged_all_scan_names, out_png="panel_A.png", dpi=700)
    panelB = render_panel_B(transcytosed_integrated_egg, out_png="panel_B.png", dpi=700)
    panelC = render_panel_C(defense_csv, transcytosed_integrated_egg, out_png="panel_C.png", dpi=700)

    out_png, out_pdf, out_tiff = assemble_ABC_panel(
        panelA, panelB, panelC,
        out_prefix="Figure_Panel_A_B_C_publishable_v3",
        dpi_png=700, dpi_pdf=900, dpi_tiff=900
    )

    print("Saved:")
    print(" -", out_png)
    print(" -", out_pdf)
    print(" -", out_tiff)
