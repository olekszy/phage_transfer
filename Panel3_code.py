"""
Publication-Quality Multipanel Figure Generator for Metagenomic/Phage Analysis
===============================================================================
Layout: A-B (top row), C (middle row), D (bottom row with 3 subpanels)
Style: Nature journal standards with consistent Arial fonts at 8-10pt

FINAL VERSION WITH PANEL C TICKS:
- Panel A: Shows N counts for each set (Intestine, Serum, IgG-reactivity)
- Panel B: Smaller dots (size**3)*2, density=30, colorbar moved right
- Panel C: X and Y tick labels shown
- Panel D: Lowered position for better balance
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib_venn import venn3
from adjustText import adjust_text
import seaborn as sns
from scipy.cluster.hierarchy import dendrogram
from scipy import stats
import statsmodels.formula.api as smf
from sklearn.neighbors import KernelDensity
import re
import os
import warnings
warnings.filterwarnings('ignore')


# ============================================================
# GLOBAL STYLE SETTINGS (Nature journal standards)
# ============================================================

def set_publication_style():
    """
    Set consistent style for all panels following Nature journal guidelines.
    Uses Arial/Helvetica fonts at 8-10pt range.
    Removes top and right spines for cleaner look.
    """
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
        'font.size': 8,
        'axes.labelsize': 9,
        'axes.titlesize': 10,
        'xtick.labelsize': 8,
        'ytick.labelsize': 8,
        'legend.fontsize': 8,
        'figure.titlesize': 10,
        'axes.linewidth': 0.8,
        'xtick.major.width': 0.8,
        'ytick.major.width': 0.8,
        'xtick.major.size': 3,
        'ytick.major.size': 3,
        'lines.linewidth': 1.0,
        'patch.linewidth': 0.8,
        'axes.spines.top': False,
        'axes.spines.right': False,
        'pdf.fonttype': 42,  # TrueType fonts for editability
        'ps.fonttype': 42,
    })


# ============================================================
# PANEL A: VENN DIAGRAM WITH N COUNTS
# ============================================================

def create_panel_A(df, ax, col_intestine="original_intestine", 
                   col_phagescan="phagescan_data", col_serum="original_serum",
                   thr_intestine=0.0, thr_phagescan=0.0, thr_serum=0.0):
    """
    Create Venn diagram with total N counts for each set.

    Shows total counts in set labels (e.g., "Intestine (n=157)")

    Parameters:
    -----------
    df : pd.DataFrame
        Data with protein abundance/presence
    ax : matplotlib.axes.Axes
        Axes to plot on
    col_* : str
        Column names for each category
    thr_* : float
        Threshold values for presence calling
    """
    # Calculate presence
    I = pd.to_numeric(df[col_intestine], errors="coerce") > thr_intestine
    P = pd.to_numeric(df[col_phagescan], errors="coerce") > thr_phagescan
    S = pd.to_numeric(df[col_serum], errors="coerce") > thr_serum

    set_I = set(df.index[I])
    set_P = set(df.index[P])
    set_S = set(df.index[S])

    # Calculate total N for each set
    n_intestine = len(set_I)
    n_igg = len(set_P)
    n_serum = len(set_S)

    # Create Venn diagram with N counts in labels
    v = venn3(
        subsets=(set_I, set_P, set_S), 
        set_labels=(
            f"Intestine (n={n_intestine})", 
            f"IgG-reactivity \n (n={n_igg})", 
            f"Serum (n={n_serum})"
        ), 
        ax=ax
    )

    # Color scheme (green-blue-red palette)
    color_map = {
        '100': '#81c784',  # Intestine only - light green
        '010': '#64b5f6',  # IgG-reactivity only - light blue
        '001': '#ff8a80',  # Serum only - light red
        '110': '#4caf50',  # Intestine & IgG-reactivity - green
        '101': '#ef5350',  # Intestine & Serum - red
        '011': '#42a5f5',  # IgG-reactivity & Serum - blue
        '111': '#e57373',  # All three - pink
    }

    for region_id, color in color_map.items():
        patch = v.get_patch_by_id(region_id)
        if patch is not None:
            patch.set_color(color)
            patch.set_alpha(0.65)
            patch.set_linewidth(0.8)

    # Emphasize Intestine & IgG-reactivity only region
    if v.get_patch_by_id('110') is not None:
        v.get_patch_by_id('110').set_alpha(0.85)
        v.get_patch_by_id('110').set_linewidth(1.2)
        v.get_patch_by_id('110').set_edgecolor('black')

    # Style labels
    for text in v.set_labels:
        if text:
            text.set_fontsize(9)
            text.set_fontweight('normal')

    for text in v.subset_labels:
        if text:
            text.set_fontsize(8)

    ax.set_aspect('equal')
    return ax


# ============================================================
# PANEL B: 2D SCATTER WITH KDE (SMALLER DOTS, DENSITY=30)
# ============================================================

def create_panel_B(feat, ax, x="mean_intestine", y="mean_serum",
                   color="mean_immunogenicity", size="total_immunogenicity_log10",
                   label="protein_group", density_percentile=30, bandwidth=0.15):
    """
    2D scatter plot with KDE-based labeling.

    - Smaller dots: (size**3)*2 instead of *20
    - Default density_percentile=30 (was 60)

    Parameters:
    -----------
    feat : pd.DataFrame
        Feature table with protein group statistics
    ax : matplotlib.axes.Axes
        Axes to plot on
    x, y : str
        Column names for x and y axes
    color : str
        Column name for color mapping (IgG-reactivity)
    size : str
        Column name for size mapping
    label : str
        Column name for labels
    density_percentile : float
        Percentile threshold for labeling (30 = fewer labels)
    bandwidth : float
        KDE bandwidth parameter
    """
    df = feat.dropna(subset=[x, y, color, label]).copy()

    if size not in df.columns:
        df[size] = 1

    # ----------------------------------------------------------
    # 1) Compute KDE density for each point
    # ----------------------------------------------------------
    coords = df[[x, y]].values

    kde = KernelDensity(kernel='gaussian', bandwidth=bandwidth)
    kde.fit(coords)

    # Score_samples returns log density → convert to linear density
    log_density = kde.score_samples(coords)
    density = np.exp(log_density)
    df["density"] = density

    # ----------------------------------------------------------
    # 2) Define which points get labels
    #    Points with density BELOW chosen percentile get labeled
    # ----------------------------------------------------------
    cutoff = np.percentile(df["density"], density_percentile)
    df_label = df[df["density"] < cutoff]      # label these
    df_no_label = df[df["density"] >= cutoff]  # do not label these

    # ----------------------------------------------------------
    # 3) Plot base scatter with SMALLER dots
    # ----------------------------------------------------------
    dot_sizes = ((df[size] + 1) ** 3) * 2  # UPDATED: *2 instead of *20

    scatter = ax.scatter(
        df[x],
        df[y],
        c=df[color],
        s=dot_sizes,
        cmap="viridis",
        edgecolors="black",
        linewidths=0.4,
        alpha=0.88,
        zorder=2
    )

    # ----------------------------------------------------------
    # 4) Add labels ONLY for low-density points
    # ----------------------------------------------------------
    texts = []
    for _, row in df_label.iterrows():
        texts.append(
            ax.text(
                row[x],
                row[y],
                str(row[label]),
                fontsize=7,
                ha="center",
                va="center",
                zorder=3
            )
        )

    # Strong repel for better readability
    if len(texts) > 0:
        adjust_text(
            texts,
            ax=ax,
            arrowprops=dict(arrowstyle="-", lw=0.4, alpha=0.5),
            expand_points=(2.5, 2.5),
            expand_text=(2.5, 2.5),
            force_points=(2.5, 2.5),
            force_text=(2.5, 2.5),
            only_move={'points':'xy', 'text':'xy'}
        )

    # ----------------------------------------------------------
    # 5) Axis formatting
    # ----------------------------------------------------------
    ax.set_xlabel("Mean intestine abundance", fontsize=9)
    ax.set_ylabel("Mean serum abundance          ", fontsize=9)
    ax.grid(alpha=0.2, linestyle=":", linewidth=0.5, zorder=1)

    return scatter


# ============================================================
# PANEL C: HEATMAP (WITH TICK LABELS)
# ============================================================

def create_panel_C(g1, mat1, g2, mat2, fig, gs_position, cmap='vlag'):
    """
    Create side-by-side heatmap WITH x/y tick labels.

    UPDATED: X and Y tick labels are now shown.

    Parameters:
    -----------
    g1, g2 : seaborn.ClusterGrid
        Pre-computed clustermaps for extracting order
    mat1, mat2 : pd.DataFrame
        Data matrices to plot
    fig : matplotlib.figure.Figure
        Figure object
    gs_position : gridspec.SubplotSpec
        Position in main grid
    cmap : str
        Colormap name
    """
    # Extract ordering from clustermaps
    try:
        row_idx = g1.dendrogram_row.reordered_ind
        row_order = mat1.index.to_numpy()[row_idx]
        row_linkage = getattr(g1.dendrogram_row, "linkage", None)
    except:
        row_order = mat1.index.to_numpy()
        row_linkage = None

    try:
        cols1 = mat1.columns.to_numpy()[g1.dendrogram_col.reordered_ind]
        col_linkage_1 = getattr(g1.dendrogram_col, "linkage", None)
    except:
        cols1 = mat1.columns.to_numpy()
        col_linkage_1 = None

    try:
        cols2 = mat2.columns.to_numpy()[g2.dendrogram_col.reordered_ind]
        col_linkage_2 = getattr(g2.dendrogram_col, "linkage", None)
    except:
        cols2 = mat2.columns.to_numpy()
        col_linkage_2 = None

    # Reindex matrices
    A = mat1.reindex(index=row_order, columns=cols1)
    B = mat2.reindex(index=row_order, columns=cols2)

    # Calculate shared color scale (centered at 0)
    vals = np.concatenate([A.to_numpy().ravel(), B.to_numpy().ravel()])
    vals = vals[np.isfinite(vals)]
    if vals.size > 0:
        q = np.nanpercentile(np.abs(vals), 95)
        vmax = float(q if np.isfinite(q) and q > 0 else 1.0)
        vmin = -vmax
    else:
        vmin, vmax = -1.0, 1.0

    # Calculate layout ratios
    n_rows = A.shape[0]
    total_cols = A.shape[1] + B.shape[1]

    wr_row_d = max(1, int(0.08 * total_cols))
    wr_hm1 = max(1, A.shape[1])
    wr_hm2 = max(1, B.shape[1])
    wr_gap = 3
    wr_cbar = max(1, int(0.01 * total_cols))

    hr_top = max(1, int(0.12 * n_rows))
    hr_bot = max(2, n_rows)

    # Create sub-gridspec
    gs_sub = gridspec.GridSpecFromSubplotSpec(
        2, 5,
        subplot_spec=gs_position,
        width_ratios=[wr_row_d, wr_hm1, wr_hm2, wr_gap, wr_cbar],
        height_ratios=[hr_top, hr_bot],
        wspace=0.04, hspace=0.02
    )

    # Create axes
    ax_row_d = fig.add_subplot(gs_sub[1, 0])
    ax_col_d1 = fig.add_subplot(gs_sub[0, 1])
    ax_col_d2 = fig.add_subplot(gs_sub[0, 2])
    ax1 = fig.add_subplot(gs_sub[1, 1])
    ax2 = fig.add_subplot(gs_sub[1, 2], sharey=ax1)
    cax = fig.add_subplot(gs_sub[:, 4])

    # Create heatmaps WITH tick labels
    sns.heatmap(A, ax=ax1, cmap=cmap, vmin=vmin, vmax=vmax,
                cbar=False, xticklabels=True, yticklabels=False)  # UPDATED: xticklabels=True
    hm2 = sns.heatmap(B, ax=ax2, cmap=cmap, vmin=vmin, vmax=vmax,
                      cbar=False, xticklabels=True, yticklabels=True)  # UPDATED: both True

    # Remove titles
    ax1.set_title('')
    ax2.set_title('')
    ax1.set_ylabel('')
    ax1.set_xlabel('')
    ax2.set_xlabel('')

    # Set y-label on right side
    ax2.set_ylabel('', fontsize=9, rotation=270, labelpad=15)
    ax2.yaxis.set_label_position('right')
    ax2.yaxis.set_ticks_position('right')

    # Configure tick labels
    for ax in (ax1, ax2):
        ax.tick_params(axis='x', labelrotation=45, labelsize=7)
        ax.tick_params(axis='y', labelrotation=0, labelsize=7)

    ax1.tick_params(axis='y', left=False, labelleft=False)

    # Draw dendrograms
    for ax in (ax_row_d, ax_col_d1, ax_col_d2):
        ax.set_axis_off()

    # Row dendrogram
    if row_linkage is not None:
        ax_row_d.set_axis_on()
        dendrogram(row_linkage, orientation='left', no_labels=True, 
                  ax=ax_row_d, color_threshold=None)
        ax_row_d.invert_yaxis()
        ax_row_d.tick_params(left=False, labelleft=False,
                            bottom=False, labelbottom=False)
        for name, spine in ax_row_d.spines.items():
            spine.set_visible(False)
        ax_row_d.spines['right'].set_visible(True)
        ax_row_d.spines['right'].set_linewidth(0.8)

    # Column dendrogram 1
    if col_linkage_1 is not None:
        ax_col_d1.set_axis_on()
        dendrogram(col_linkage_1, orientation='top', no_labels=True,
                  ax=ax_col_d1, color_threshold=None)
        ax_col_d1.tick_params(left=False, labelleft=False,
                             bottom=False, labelbottom=False)
        for spine in ax_col_d1.spines.values():
            spine.set_visible(False)
        ax_col_d1.spines['bottom'].set_visible(True)
        ax_col_d1.spines['bottom'].set_linewidth(0.8)

    # Column dendrogram 2
    if col_linkage_2 is not None:
        ax_col_d2.set_axis_on()
        dendrogram(col_linkage_2, orientation='top', no_labels=True,
                  ax=ax_col_d2, color_threshold=None)
        ax_col_d2.tick_params(left=False, labelleft=False,
                             bottom=False, labelbottom=False)
        for spine in ax_col_d2.spines.values():
            spine.set_visible(False)
        ax_col_d2.spines['bottom'].set_visible(True)
        ax_col_d2.spines['bottom'].set_linewidth(0.8)

    # Create colorbar
    cb = fig.colorbar(hm2.collections[0], cax=cax, orientation='vertical')
    cb.ax.tick_params(labelsize=7, length=3, width=0.6)
    cb.set_label('IgG-reactivity\n(row z-score)', fontsize=8, labelpad=8)
    cb.outline.set_linewidth(0.8)

    return (ax1, ax2), cax


# ============================================================
# PANEL D: THREE-PANEL CORRELATION PLOTS
# ============================================================

def create_panel_D(df_counts, df_phage, category_cols, axes_row,
                   suffix_serum='_serum', suffix_intestine='_intestine',
                   subject_regex_counts=r'^(\d+)', subject_regex_phage=r'^(\d+)$',
                   require_positive_both=True, min_value=0.0,
                   require_immuno_present=True, min_immuno=1.0,
                   add_category_vc=True):
    """
    Create three correlation plots showing IgG-reactivity vs translocation.

    Parameters:
    -----------
    df_counts : pd.DataFrame
        Count data with intestine and serum samples
    df_phage : pd.DataFrame
        PhageScan IgG-reactivity data
    category_cols : list
        List of 3 category columns to analyze
    axes_row : list
        List of 3 matplotlib axes
    """
    panel_titles = [
        'by phage host',
        'by phage lifecycle', 
        'by phage protein function'
    ]

    def _is_num(s):
        try:
            return pd.api.types.is_numeric_dtype(df_counts[s])
        except:
            return False

    # Identify sample columns
    serum_cols = [c for c in df_counts.columns 
                  if c.endswith(suffix_serum) and _is_num(c)]
    intest_cols = [c for c in df_counts.columns 
                   if c.endswith(suffix_intestine) and _is_num(c)]

    def parse_subject(col):
        base = re.sub(f'{re.escape(suffix_serum)}$', '', col)
        base = re.sub(f'{re.escape(suffix_intestine)}$', '', base)
        m = re.match(subject_regex_counts, base)
        return m.group(1) if m else base

    # Find shared subjects
    subjects_counts = set(parse_subject(c) for c in serum_cols + intest_cols)
    phage_subject_cols = [c for c in df_phage.columns 
                          if re.match(subject_regex_phage, str(c))]
    subjects_phage = set(str(c) for c in phage_subject_cols)
    shared_subjects = sorted(subjects_counts.intersection(subjects_phage))
    sample_cols = sorted(set(serum_cols + intest_cols))

    # Process each category
    for ax, category_col, title in zip(axes_row, category_cols, panel_titles):
        # Aggregate counts by category
        cat_counts = (df_counts.groupby(category_col, dropna=False)[sample_cols]
                               .sum(min_count=1).reset_index())

        # Convert to long format
        long_counts = cat_counts.melt(id_vars=[category_col], 
                                     var_name='sample', value_name='value')

        # Identify tissue type
        long_counts['tissue'] = np.where(
            long_counts['sample'].str.endswith(suffix_serum), 'serum',
            np.where(long_counts['sample'].str.endswith(suffix_intestine), 
                    'intestine', np.nan)
        )

        # Extract subject IDs
        bases = (long_counts['sample']
                   .str.replace(f'{re.escape(suffix_serum)}$', '', regex=True)
                   .str.replace(f'{re.escape(suffix_intestine)}$', '', regex=True))
        long_counts['subject'] = [
            re.match(subject_regex_counts, b).group(1) 
            if re.match(subject_regex_counts, b) else b
            for b in bases
        ]

        # Filter to shared subjects
        long_counts = long_counts[long_counts['subject'].isin(shared_subjects)]

        # Pivot to wide format (serum vs intestine)
        wide_pairs = (long_counts.pivot_table(
            index=[category_col, 'subject'],
            columns='tissue', values='value', aggfunc='mean')
            .reindex(columns=['serum', 'intestine'])
            .dropna()
        )

        # Filter for positive values if requested
        if require_positive_both:
            wide_pairs = wide_pairs[
                (wide_pairs['serum'] > min_value) & 
                (wide_pairs['intestine'] > min_value)
            ]

        wide_pairs = wide_pairs.reset_index()

        # Calculate translocation score
        wide_pairs['log2fc'] = np.log2(
            (wide_pairs['intestine'] + 1.0) / (wide_pairs['serum'] + 1.0)
        )

        # Process PhageScan data
        phage_by_cat = (df_phage.groupby(category_col, dropna=False)[phage_subject_cols]
                               .sum(min_count=1).reset_index())
        phage_long = phage_by_cat.melt(id_vars=[category_col], 
                                      var_name='subject', value_name='immuno_count')
        phage_long['subject'] = phage_long['subject'].astype(str)
        phage_long = phage_long[phage_long['subject'].isin(shared_subjects)]

        if require_immuno_present:
            phage_long = phage_long[phage_long['immuno_count'] > min_immuno]

        # Merge datasets
        obs = wide_pairs.merge(phage_long, on=[category_col, 'subject'], how='inner')

        # Calculate statistics
        obs_m = obs.dropna(subset=['log2fc', 'immuno_count', 'subject']).copy()
        obs_m['subject'] = obs_m['subject'].astype(str)
        obs_m['cat_str'] = obs_m[category_col].astype(str)

        # Mixed model
        try:
            if add_category_vc:
                model = smf.mixedlm(
                    "log2fc ~ immuno_count", 
                    data=obs_m,
                    groups=obs_m["subject"],
                    vc_formula={"catVC": "0 + C(cat_str)"}
                )
            else:
                model = smf.mixedlm(
                    "log2fc ~ immuno_count", 
                    data=obs_m,
                    groups=obs_m["subject"]
                )
            fit = model.fit(reml=True, method="lbfgs", maxiter=300, disp=False)
            mixed_beta = float(fit.params.get('immuno_count', np.nan))
            mixed_p = float(fit.pvalues.get('immuno_count', np.nan))
        except:
            mixed_beta = np.nan
            mixed_p = np.nan

        # Spearman correlation
        spear = stats.spearmanr(obs['immuno_count'], obs['log2fc'], nan_policy='omit')

        # Create plot
        sns.regplot(
            data=obs, x='immuno_count', y='log2fc',
            scatter_kws=dict(s=20, alpha=0.6, edgecolor='none', color='#1f77b4'),
            line_kws=dict(color='crimson', lw=1.5), ax=ax
        )

        # Add reference line at y=0
        ax.axhline(0, color='k', lw=0.8, linestyle='--', alpha=0.5)

        # Labels and title
        ax.set_title(title, fontsize=9, pad=8)
        ax.set_xlabel('IgG-reactivity\n(reads per subject-category)', fontsize=8)

        if ax == axes_row[0]:
            ax.set_ylabel('Translocation score\nlog₂(intestine/serum)', fontsize=8)
        else:
            ax.set_ylabel('')

        # Statistics annotation
        stat_text = (
            f"ρ={spear.correlation:.2f}, p={spear.pvalue:.1e}\n"
            f"β={mixed_beta:.2f}, p={mixed_p:.1e}"
        )
        ax.text(0.97, 0.97, stat_text, transform=ax.transAxes,
               ha='right', va='top', fontsize=7,
               bbox=dict(facecolor='white', alpha=0.75, edgecolor='gray', 
                        linewidth=0.5, boxstyle='round,pad=0.4'))

        # Grid and styling
        ax.grid(alpha=0.2, linestyle=':', linewidth=0.5)
        ax.tick_params(labelsize=7)


# ============================================================
# MAIN FUNCTION: CREATE COMPLETE MULTIPANEL FIGURE
# ============================================================

def create_multipanel_figure(
    # Data for Panel A
    heatmap_df_tmm,
    # Data for Panel B
    feat_protein_groups,
    # Data for Panel C
    g1, mat1, g2, mat2,
    # Data for Panel D
    merged_all_scan_names,
    phagescan_data_with_info,
    category_cols,
    # Output
    output_file='Figure_Multipanel_PublicationQuality.png',
    dpi=300,
    # Panel B KDE parameters
    panel_b_density_percentile=30,
    panel_b_bandwidth=0.15
):
    """
    Create the complete multipanel figure with proper layout and styling.

    FINAL VERSION:
    - Panel A: Shows N counts for Intestine, Serum, IgG-reactivity
    - Panel B: Smaller dots (size**3)*2, density=30, colorbar moved right
    - Panel C: X and Y tick labels shown
    - Panel D: Lowered position for better balance

    Layout:
    ┌──────────┬──────────┐
    │    A     │    B     │  (height: 3.5 units)
    ├──────────┴──────────┤
    │         C           │  (height: 4.0 units)
    ├─────────────────────┤
    │         D           │  (height: 2.8 units)
    │   (3 subpanels)     │
    └─────────────────────┘

    Parameters:
    -----------
    heatmap_df_tmm : pd.DataFrame
        Data for Venn diagram (Panel A)
    feat_protein_groups : pd.DataFrame
        Feature table for scatter plot (Panel B)
    g1, mat1, g2, mat2 : seaborn.ClusterGrid, pd.DataFrame
        Pre-computed clustermaps and data for heatmap (Panel C)
    merged_all_scan_names : pd.DataFrame
        Count data for translocation analysis (Panel D)
    phagescan_data_with_info : pd.DataFrame
        IgG-reactivity data (Panel D)
    category_cols : list
        Three category columns for Panel D
    output_file : str
        Output filename
    dpi : int
        Resolution for output
    panel_b_density_percentile : float
        KDE density percentile for Panel B (default: 30)
    panel_b_bandwidth : float
        KDE bandwidth for Panel B (default: 0.15)

    Returns:
    --------
    fig : matplotlib.figure.Figure
        The complete figure object
    """
    print("\n" + "="*60)
    print("Creating Publication-Quality Multipanel Figure")
    print("FINAL VERSION")
    print("="*60)

    set_publication_style()

    # Figure dimensions (Nature: double column = 183mm = 7.2 inches)
    fig_width = 183/25.4  # Convert mm to inches
    fig_height = 10.5     # Adjusted for content

    print(f"\nFigure size: {fig_width:.2f} × {fig_height:.2f} inches")
    print(f"Resolution: {dpi} DPI")

    fig = plt.figure(figsize=(fig_width, fig_height))

    # Create main grid: 3 rows with specific height ratios
    gs_main = gridspec.GridSpec(
        3, 2,
        figure=fig,
        height_ratios=[3.5, 4.0, 2.8],
        width_ratios=[1, 1],
        hspace=0.38,
        wspace=0.35,
        left=0.08,
        right=0.92,
        top=0.96,
        bottom=0.06
    )

    print("\n" + "-"*60)
    print("PANEL A: Venn Diagram with N counts")
    print("-"*60)

    # ============ PANEL A (top left) ============
    ax_A = fig.add_subplot(gs_main[0, 0])
    create_panel_A(heatmap_df_tmm, ax_A)
    ax_A.text(-0.15, 1.05, 'A', transform=ax_A.transAxes,
             fontsize=12, fontweight='bold', va='top')
    print("✓ Panel A completed (with N counts)")

    print("\n" + "-"*60)
    print("PANEL B: KDE-Based Scatter (smaller dots, density=30)")
    print(f"  Density percentile: {panel_b_density_percentile}")
    print(f"  KDE bandwidth: {panel_b_bandwidth}")
    print("-"*60)

    # ============ PANEL B (top right) ============
    ax_B = fig.add_subplot(gs_main[0, 1])
    scatter = create_panel_B(
        feat_protein_groups, ax_B,
        density_percentile=panel_b_density_percentile,
        bandwidth=panel_b_bandwidth
    )

    # Add colorbar for Panel B (moved right)
    cbar_ax_B = fig.add_axes([0.94, 0.72, 0.015, 0.20])
    cbar_B = plt.colorbar(scatter, cax=cbar_ax_B, orientation='vertical')
    cbar_B.set_label('IgG-reactivity\n(mean)', fontsize=8, labelpad=8)
    cbar_B.ax.tick_params(labelsize=7, length=3, width=0.6)
    cbar_B.outline.set_linewidth(0.8)

    ax_B.text(-0.15, 1.05, 'B', transform=ax_B.transAxes,
             fontsize=12, fontweight='bold', va='top')
    print("✓ Panel B completed (smaller dots, colorbar moved right)")

    print("\n" + "-"*60)
    print("PANEL C: Heatmap (with tick labels)")
    print("-"*60)

    # ============ PANEL C (middle row, full width) ============
    create_panel_C(g1, mat1, g2, mat2, fig, gs_main[1, :], cmap='vlag')

    # Add panel label for C
    ax_temp_C = fig.add_subplot(gs_main[1, :], frameon=False)
    ax_temp_C.tick_params(labelcolor='none', top=False, bottom=False,
                         left=False, right=False)
    ax_temp_C.set_xticks([])
    ax_temp_C.set_yticks([])
    ax_temp_C.text(-0.05, 1.02, 'C', transform=ax_temp_C.transAxes,
                  fontsize=12, fontweight='bold', va='top')
    print("✓ Panel C completed (tick labels shown)")

    print("\n" + "-"*60)
    print("PANEL D: IgG-reactivity vs Translocation")
    print("-"*60)

    # ============ PANEL D (bottom row, 3 subpanels) ============
    gs_D = gridspec.GridSpecFromSubplotSpec(
        1, 3,
        subplot_spec=gs_main[2, :],
        wspace=0.30
    )

    axes_D = [fig.add_subplot(gs_D[0, i]) for i in range(3)]

    create_panel_D(
        merged_all_scan_names,
        phagescan_data_with_info,
        category_cols,
        axes_D
    )

    axes_D[0].text(-0.25, 1.10, 'D', transform=axes_D[0].transAxes,
                  fontsize=12, fontweight='bold', va='top')
    print("✓ Panel D completed")

    print("\n" + "="*60)
    print("Saving figure...")
    print("="*60)

    # Save figure
    plt.savefig(output_file, dpi=dpi, bbox_inches='tight', 
               facecolor='white', edgecolor='none')

    print(f"\n✓ Figure saved successfully!")
    print(f"  Location: {output_file}")
    print(f"  Size: {fig_width:.2f} × {fig_height:.2f} inches")
    print(f"  Resolution: {dpi} DPI")
    print(f"  Format: PNG (high quality)")
    print("\n" + "="*60)
    print("\nFINAL FEATURES:")
    print("  ✓ Panel A: N counts in labels")
    print("  ✓ Panel B: Smaller dots, density=30, colorbar at x=0.94")
    print("  ✓ Panel C: X and Y tick labels shown")
    print("  ✓ Panel D: Optimal spacing")
    print("="*60)

    return fig


# ============================================================
# EXAMPLE USAGE
# ============================================================

if __name__ == "__main__":
    """
    Example usage with your data.
    """

    # First, prepare clustermaps for Panel C
    print("Step 1: Preparing clustermaps for Panel C...")
    g1 = sns.clustermap(mat1, cmap='vlag', figsize=(4, 4))
    g2 = sns.clustermap(mat2, cmap='vlag', figsize=(4, 4))
    print("✓ Clustermaps prepared\n")

    # Create multipanel figure
    print("Step 2: Creating multipanel figure...\n")
    fig = create_multipanel_figure(
        heatmap_df_tmm=heatmap_df_tmm,
        feat_protein_groups=feat_protein_groups,
        g1=g1, mat1=mat1, g2=g2, mat2=mat2,
        merged_all_scan_names=merged_all_scan_names,
        phagescan_data_with_info=phagescan_data_with_info,
        category_cols=[
            'phage_host_norm2',
            'phage_predicted_lifecycle',
            'protein_predicted_label'
        ],
        output_file='Figure_Multipanel_PublicationQuality.png',
        dpi=300,
        panel_b_density_percentile=30,
        panel_b_bandwidth=0.15
    )

    plt.show()

    print("\nDone! Your publication-quality figure is ready.")