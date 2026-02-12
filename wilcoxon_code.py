import re
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests


# ============================================================
# 0. AUTO CATEGORY CLASSIFIER
# ============================================================

def auto_category(name: str):
    """Robust keyword-based classifier."""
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

    return None  # <── OTHER is now fully removed


CATEGORY_ORDER = ["Tail", "Capsid", "Baseplate", "Lysis", "Structural"]
CATEGORY_MAP = {c: i for i, c in enumerate(CATEGORY_ORDER)}

CATEGORY_COLORS = {
    "Tail": "#1f77b4",
    "Capsid": "#ff7f0e",
    "Baseplate": "#2ca02c",
    "Lysis": "#d62728",
    "Structural": "#9467bd"
}


# ============================================================
# 1. BUILD TRANSLOCATION TABLE (long format)
# ============================================================

def build_translocation_long_df(merged_all_scan_names):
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
                "status": "Translocated" if is_trans else "Non-translocated",
            })

    long_df = pd.DataFrame(rows)

    # keep only groups that actually translocate
    valid = long_df[long_df["status"] == "Translocated"]["protein_group"].unique()
    long_df = long_df[long_df["protein_group"].isin(valid)].copy()

    long_df["log10_intestine"] = np.log10(long_df["intestine_value"] + 1)
    long_df["category"] = long_df["protein_group"].apply(auto_category)

    # DROP rows that failed categorization
    long_df = long_df[long_df["category"].notna()].copy()

    return long_df


# ============================================================
# 2. WILCOXON + FDR
# ============================================================

def compute_significance_by_group(long_df, out_tsv="translocation_wilcoxon_FDR.tsv"):
    rows = []

    for pg, sub in long_df.groupby("protein_group"):
        agg = (
            sub.groupby(["sample", "status"], as_index=False)["log10_intestine"]
               .median()
        )

        pivot = agg.pivot(index="sample", columns="status", values="log10_intestine")

        if not {"Translocated", "Non-translocated"} <= set(pivot.columns):
            rows.append({"protein_group": pg, "n_paired": 0, "p_raw": np.nan})
            continue

        paired = pivot.dropna(subset=["Translocated", "Non-translocated"])

        if len(paired) < 2:
            rows.append({"protein_group": pg, "n_paired": len(paired), "p_raw": np.nan})
            continue

        stat, p = wilcoxon(
            paired["Translocated"],
            paired["Non-translocated"],
            zero_method="wilcox"
        )

        rows.append({"protein_group": pg, "n_paired": len(paired), "p_raw": p})

    stats_df = pd.DataFrame(rows)

    mask = stats_df["p_raw"].notna()
    pvals = stats_df.loc[mask, "p_raw"]

    if len(pvals) > 0:
        rej, p_adj, _, _ = multipletests(pvals, method="fdr_bh")
        stats_df.loc[mask, "p_adj"] = p_adj
        stats_df.loc[mask, "significant_FDR"] = rej
    else:
        stats_df["p_adj"] = np.nan
        stats_df["significant_FDR"] = False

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
        row["protein_group"]: {
            "p_adj": row["p_adj"],
            "stars": row["stars"],
            "n_paired": row["n_paired"],
        }
        for _, row in stats_df.iterrows()
    }

    return stats_df, stats_dict


# ============================================================
# 3. CATEGORY BACKGROUND + BAR (NO OTHER)
# ============================================================

def add_category_background(ax, sorted_groups, long_df):
    g = (
        long_df.drop_duplicates(subset=["protein_group", "category"])
               .set_index("protein_group")
               .loc[sorted_groups]
               .reset_index()
    )

    for cat in CATEGORY_ORDER:
        inds = g.index[g["category"] == cat].tolist()
        if not inds: continue
        start, end = inds[0] - 0.5, inds[-1] + 0.5
        ax.axvspan(start, end, color=CATEGORY_COLORS[cat], alpha=0.06, zorder=0)


def add_category_bar(ax, sorted_groups, long_df):
    g = (
        long_df.drop_duplicates(subset=["protein_group", "category"])
               .set_index("protein_group")
               .loc[sorted_groups]
               .reset_index()
    )

    for cat in CATEGORY_ORDER:
        inds = g.index[g["category"] == cat].tolist()
        if not inds: continue

        start, end = inds[0] - 0.5, inds[-1] + 0.5

        rect = patches.Rectangle(
            (start, 1.02),
            end - start,
            0.05,
            transform=ax.get_xaxis_transform(),
            color=CATEGORY_COLORS[cat],
            alpha=0.9,
            clip_on=False
        )
        ax.add_patch(rect)

        mid = (inds[0] + inds[-1]) / 2
        ax.text(mid, 1.08, cat,
                transform=ax.get_xaxis_transform(),
                ha="center", va="bottom",
                fontsize=12, fontweight="bold")


# ============================================================
# 4. BOXPLOT (NO OTHER)
# ============================================================

def plot_box_only(long_df, stats_dict, ax):
    tmp = (
        long_df.drop_duplicates(subset=["protein_group", "category"])
               .assign(category_rank=lambda d: d["category"].map(CATEGORY_MAP))
               .sort_values(["category_rank", "protein_group"])
    )
    sorted_groups = tmp["protein_group"].tolist()

    add_category_background(ax, sorted_groups, long_df)

    sns.boxplot(
        data=long_df,
        x="protein_group",
        y="log10_intestine",
        hue="status",
        order=sorted_groups,
        palette={"Non-translocated": "#F27C7C", "Translocated": "#00AFCB"},
        showfliers=False,
        ax=ax,
    )

    sns.stripplot(
        data=long_df,
        x="protein_group",
        y="log10_intestine",
        hue="status",
        order=sorted_groups,
        palette={"Non-translocated": "#F27C7C", "Translocated": "#00AFCB"},
        dodge=True,
        alpha=0.35,
        s=3,
        ax=ax,
    )

    handles, labels = ax.get_legend_handles_labels()
    ax.legend(dict(zip(labels, handles)).values(),
              dict(zip(labels, handles)).keys(),
              frameon=False)

    # Significance stars
    y_min, y_max = ax.get_ylim()
    y_range = y_max - y_min
    y_pos = y_min - 0.07 * y_range

    for i, pg in enumerate(sorted_groups):
        stars = stats_dict.get(pg, {}).get("stars", "")
        if stars:
            ax.text(i, y_pos, stars, ha="center", va="top", fontsize=12)

    ax.set_ylim(y_min - 0.12 * y_range, y_max)

    add_category_bar(ax, sorted_groups, long_df)

    plt.setp(ax.get_xticklabels(), rotation=90)
    ax.set_xlabel("Protein group")
    ax.set_ylabel("Intestinal abundance (log10)")


# ============================================================
# 5. COUNT CONTIGS PER CATEGORY (NO OTHER)
# ============================================================

def compute_contig_counts(merged_all_scan_names):
    df = merged_all_scan_names.copy()
    df["category"] = df["protein_group"].apply(auto_category)
    df = df[df["category"].notna()]   # remove OTHER completely

    all_counts = df["category"].value_counts().reindex(CATEGORY_ORDER, fill_value=0)

    # detect translocated contigs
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
            if (not pd.isna(intest)) and intest > 0 and \
               (not pd.isna(serum))  and serum  > 0:
                is_trans = True
                break
        trans_flags.append(is_trans)

    df["is_translocated"] = trans_flags

    trans_counts = (
        df[df["is_translocated"]]["category"]
        .value_counts()
        .reindex(CATEGORY_ORDER, fill_value=0)
    )

    return all_counts, trans_counts


# ============================================================
# 6. HORIZONTAL ALLUVIAL (NO OTHER)
# ============================================================

def plot_horizontal_alluvial(all_counts, trans_counts, ax):
    cats = all_counts.index.tolist()
    all_vals = all_counts.astype(float)
    trans_vals = trans_counts.astype(float)

    def build_edges(vals):
        lefts, rights, cur = [], [], 0
        for v in vals:
            lefts.append(cur)
            rights.append(cur + v)
            cur += v
        return lefts, rights

    all_left, all_right = build_edges(all_vals)
    trans_left, trans_right = build_edges(trans_vals)

    y_all, y_trans = 1.0, 0.0
    bar_h = 0.30

    # top bars
    for cat, L, R in zip(cats, all_left, all_right):
        ax.barh(y_all, R-L, left=L, height=bar_h,
                color=CATEGORY_COLORS[cat], edgecolor="black")
        ax.text(L + (R-L)/2, y_all, f"N={int(R-L)}",
                ha="center", va="center", fontsize=12)

    # bottom bars
    for cat, L, R in zip(cats, trans_left, trans_right):
        ax.barh(y_trans, R-L, left=L, height=bar_h,
                color=CATEGORY_COLORS[cat], edgecolor="black")
        ax.text(L + (R-L)/2, y_trans, f"N={int(R-L)}",
                ha="center", va="center", fontsize=12)

    # ribbons
    for i, cat in enumerate(cats):
        L1, R1 = all_left[i], all_right[i]
        L2, R2 = trans_left[i], trans_right[i]
        poly = patches.Polygon(
            [(L1, y_all - bar_h/2),
             (R1, y_all - bar_h/2),
             (R2, y_trans + bar_h/2),
             (L2, y_trans + bar_h/2)],
            closed=True, fc=CATEGORY_COLORS[cat],
            alpha=0.35
        )
        ax.add_patch(poly)

    max_range = max(all_right)
    ax.set_xlim(-max_range*0.02, max_range*1.02)

    ax.set_yticks([y_all, y_trans])
    ax.set_yticklabels(["All Contigs", "Translocated Contigs"])

    ax.set_xlabel("Number of Contigs")

    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)

    handles = [patches.Patch(color=CATEGORY_COLORS[c], label=c) for c in cats]
    ax.legend(handles=handles, title="Category", bbox_to_anchor=(1.02,1),
              loc="upper left")


# ============================================================
# 7. COMBINED FIGURE (NO OTHER ANYWHERE)
# ============================================================

def plot_combined_with_alluvial(long_df, merged_all_scan_names):
    _, stats_dict = compute_significance_by_group(long_df)

    # true counts (OTHER already dropped)
    all_counts, trans_counts = compute_contig_counts(merged_all_scan_names)

    fig = plt.figure(figsize=(26, 17))
    gs = fig.add_gridspec(2, 1, height_ratios=[3, 1.3], hspace=0.75)

    ax1 = fig.add_subplot(gs[0])
    ax2 = fig.add_subplot(gs[1])

    plot_box_only(long_df, stats_dict, ax1)
    plot_horizontal_alluvial(all_counts, trans_counts, ax2)

    plt.show()


# ============================================================
# 8. USAGE
# ============================================================

long_df = build_translocation_long_df(merged_all_scan_names)
plot_combined_with_alluvial(long_df, merged_all_scan_names)

