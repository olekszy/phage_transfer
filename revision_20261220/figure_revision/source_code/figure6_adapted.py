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
import textwrap
warnings.filterwarnings('ignore')

def set_publication_style():
    plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'], 'font.size': 8, 'axes.labelsize': 9, 'axes.titlesize': 10, 'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 8, 'figure.titlesize': 10, 'axes.linewidth': 0.8, 'xtick.major.width': 0.8, 'ytick.major.width': 0.8, 'xtick.major.size': 3, 'ytick.major.size': 3, 'lines.linewidth': 1.0, 'patch.linewidth': 0.8, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42, 'ps.fonttype': 42})

def create_panel_A(df, ax, col_intestine='original_intestine', col_phagescan='phagescan_data', col_serum='original_serum', thr_intestine=0.0, thr_phagescan=0.0, thr_serum=0.0):
    I = pd.to_numeric(df[col_intestine], errors='coerce') > thr_intestine
    P = pd.to_numeric(df[col_phagescan], errors='coerce') > thr_phagescan
    S = pd.to_numeric(df[col_serum], errors='coerce') > thr_serum
    set_I = set(df.index[I])
    set_P = set(df.index[P])
    set_S = set(df.index[S])
    n_intestine = len(set_I)
    n_igg = len(set_P)
    n_serum = len(set_S)
    v = venn3(subsets=(set_I, set_P, set_S), set_labels=(f'Mucosa (n={n_intestine})', f'Phage-specific\nIgG reactivity\n(n={n_igg})', f'Serum (n={n_serum})'), ax=ax)
    color_map = {'100': '#81c784', '010': '#64b5f6', '001': '#ff8a80', '110': '#4caf50', '101': '#ef5350', '011': '#42a5f5', '111': '#e57373'}
    for region_id, color in color_map.items():
        patch = v.get_patch_by_id(region_id)
        if patch is not None:
            patch.set_color(color)
            patch.set_alpha(0.65)
            patch.set_linewidth(0.8)
    if v.get_patch_by_id('110') is not None:
        v.get_patch_by_id('110').set_alpha(0.85)
        v.get_patch_by_id('110').set_linewidth(1.2)
        v.get_patch_by_id('110').set_edgecolor('black')
    for text in v.set_labels:
        if text:
            text.set_fontsize(9)
            text.set_fontweight('normal')
    for text in v.subset_labels:
        if text:
            text.set_fontsize(8)
            if text.get_text() == '0':
                text.set_visible(False)
    ax.set_aspect('equal')
    return ax

def create_panel_B(feat, ax, x='mean_intestine', y='mean_serum', color='mean_immunogenicity', size='total_immunogenicity_log10', label='protein_group', density_percentile=30, bandwidth=0.15):
    df = feat.dropna(subset=[x, y, color, label]).copy()
    if size not in df.columns:
        df[size] = 1
    coords = df[[x, y]].values
    kde = KernelDensity(kernel='gaussian', bandwidth=bandwidth)
    kde.fit(coords)
    log_density = kde.score_samples(coords)
    density = np.exp(log_density)
    df['density'] = density
    cutoff = np.percentile(df['density'], density_percentile)
    df_label = df[df['density'] < cutoff]
    df_no_label = df[df['density'] >= cutoff]
    dot_sizes = (df[size] + 1) ** 3 * 2
    scatter = ax.scatter(df[x], df[y], c=df[color], s=dot_sizes, cmap='viridis', edgecolors='black', linewidths=0.4, alpha=0.88, zorder=2)
    texts = []
    for _, row in df_label.iterrows():
        texts.append(ax.text(row[x], row[y], textwrap.fill(str(row[label]), width=23), fontsize=7, ha='center', va='center', zorder=3))
    ax.set_xlim(-0.5, 4.5)
    ax.set_ylim(-0.15, 1.65)
    if len(texts) > 0:
        adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle='-', lw=0.4, alpha=0.5), only_move={'text': 'xy', 'static': 'xy', 'explode': 'xy', 'pull': 'xy'}, expand=(1.16, 1.35), force_text=(0.8, 1.0), force_static=(0.6, 0.8), iter_lim=2000)
    ax.set_xlabel('Mean $\\log_{10}$(1 + mucosa CPM)', fontsize=9)
    ax.set_ylabel('Mean $\\log_{10}$(1 + serum CPM)', fontsize=9)
    ax.grid(alpha=0.2, linestyle=':', linewidth=0.5, zorder=1)
    return scatter

def create_panel_C(g1, mat1, g2, mat2, fig, gs_position, cmap='vlag'):
    try:
        row_idx = g1.dendrogram_row.reordered_ind
        row_order = mat1.index.to_numpy()[row_idx]
        row_linkage = getattr(g1.dendrogram_row, 'linkage', None)
    except:
        row_order = mat1.index.to_numpy()
        row_linkage = None
    try:
        cols1 = mat1.columns.to_numpy()[g1.dendrogram_col.reordered_ind]
        col_linkage_1 = getattr(g1.dendrogram_col, 'linkage', None)
    except:
        cols1 = mat1.columns.to_numpy()
        col_linkage_1 = None
    try:
        cols2 = mat2.columns.to_numpy()[g2.dendrogram_col.reordered_ind]
        col_linkage_2 = getattr(g2.dendrogram_col, 'linkage', None)
    except:
        cols2 = mat2.columns.to_numpy()
        col_linkage_2 = None
    A = mat1.reindex(index=row_order, columns=cols1)
    B = mat2.reindex(index=row_order, columns=cols2)
    vals = np.concatenate([A.to_numpy().ravel(), B.to_numpy().ravel()])
    vals = vals[np.isfinite(vals)]
    if vals.size > 0:
        q = np.nanpercentile(np.abs(vals), 95)
        vmax = float(q if np.isfinite(q) and q > 0 else 1.0)
        vmin = -vmax
    else:
        vmin, vmax = (-1.0, 1.0)
    n_rows = A.shape[0]
    total_cols = A.shape[1] + B.shape[1]
    wr_row_d = max(1, int(0.08 * total_cols))
    wr_hm1 = max(1, A.shape[1])
    wr_hm2 = max(1, B.shape[1])
    wr_gap = 3
    wr_cbar = max(1, int(0.01 * total_cols))
    hr_top = max(1, int(0.12 * n_rows))
    hr_bot = max(2, n_rows)
    gs_sub = gridspec.GridSpecFromSubplotSpec(2, 5, subplot_spec=gs_position, width_ratios=[wr_row_d, wr_hm1, wr_hm2, wr_gap, wr_cbar], height_ratios=[hr_top, hr_bot], wspace=0.04, hspace=0.02)
    ax_row_d = fig.add_subplot(gs_sub[1, 0])
    ax_col_d1 = fig.add_subplot(gs_sub[0, 1])
    ax_col_d2 = fig.add_subplot(gs_sub[0, 2])
    ax1 = fig.add_subplot(gs_sub[1, 1])
    ax2 = fig.add_subplot(gs_sub[1, 2], sharey=ax1)
    cax = fig.add_subplot(gs_sub[:, 4])
    sns.heatmap(A, ax=ax1, cmap=cmap, vmin=vmin, vmax=vmax, cbar=False, xticklabels=True, yticklabels=False)
    hm2 = sns.heatmap(B, ax=ax2, cmap=cmap, vmin=vmin, vmax=vmax, cbar=False, xticklabels=True, yticklabels=True)
    ax1.set_title('')
    ax2.set_title('')
    ax1.set_ylabel('')
    ax1.set_xlabel('')
    ax2.set_xlabel('')
    ax2.set_ylabel('', fontsize=9, rotation=270, labelpad=15)
    ax2.yaxis.set_label_position('right')
    ax2.yaxis.set_ticks_position('right')
    ax2.set_yticks(ax2.get_yticks(), labels=[t.get_text().replace('Basepalte', 'Baseplate').replace('_', ' ') for t in ax2.get_yticklabels()])
    for ax in (ax1, ax2):
        ax.tick_params(axis='x', labelrotation=45, labelsize=7)
        ax.tick_params(axis='y', labelrotation=0, labelsize=7)
    ax1.tick_params(axis='y', left=False, labelleft=False)
    for ax in (ax_row_d, ax_col_d1, ax_col_d2):
        ax.set_axis_off()
    if row_linkage is not None:
        ax_row_d.set_axis_on()
        dendrogram(row_linkage, orientation='left', no_labels=True, ax=ax_row_d, color_threshold=None)
        ax_row_d.invert_yaxis()
        ax_row_d.tick_params(left=False, labelleft=False, bottom=False, labelbottom=False)
        for name, spine in ax_row_d.spines.items():
            spine.set_visible(False)
        ax_row_d.spines['right'].set_visible(True)
        ax_row_d.spines['right'].set_linewidth(0.8)
    if col_linkage_1 is not None:
        ax_col_d1.set_axis_on()
        dendrogram(col_linkage_1, orientation='top', no_labels=True, ax=ax_col_d1, color_threshold=None)
        ax_col_d1.tick_params(left=False, labelleft=False, bottom=False, labelbottom=False)
        for spine in ax_col_d1.spines.values():
            spine.set_visible(False)
        ax_col_d1.spines['bottom'].set_visible(True)
        ax_col_d1.spines['bottom'].set_linewidth(0.8)
    if col_linkage_2 is not None:
        ax_col_d2.set_axis_on()
        dendrogram(col_linkage_2, orientation='top', no_labels=True, ax=ax_col_d2, color_threshold=None)
        ax_col_d2.tick_params(left=False, labelleft=False, bottom=False, labelbottom=False)
        for spine in ax_col_d2.spines.values():
            spine.set_visible(False)
        ax_col_d2.spines['bottom'].set_visible(True)
        ax_col_d2.spines['bottom'].set_linewidth(0.8)
    cb = fig.colorbar(hm2.collections[0], cax=cax, orientation='vertical')
    cb.ax.tick_params(labelsize=7, length=3, width=0.6)
    cb.set_label('Peptide–participant detections\n(row z-score)', fontsize=8, labelpad=8)
    cb.outline.set_linewidth(0.8)
    return ((ax1, ax2), cax)

def create_panel_D(df_counts, df_phage, category_cols, axes_row, suffix_serum='_serum', suffix_intestine='_intestine', subject_regex_counts='^(\\d+)', subject_regex_phage='^(\\d+)$', require_positive_both=False, min_value=0.0, require_immuno_present=False, min_immuno=0.0, add_category_vc=True):
    required = {'category_axis', 'participant_id', 'igg_enrichment_score', 'relative_abundance_contrast'}
    if not required.issubset(df_counts.columns):
        raise ValueError('Expected corrected participant-category observations')
    titles = ['Phage host', 'Phage lifestyle', 'Protein function']
    for ax, category_col, title in zip(axes_row, category_cols, titles):
        obs = df_counts.loc[df_counts.category_axis == category_col]
        row = df_phage['statistics'].set_index('category_axis').loc[category_col]
        trend = df_phage['trends'][category_col]
        if obs.participant_id.nunique() != 29 or not obs.igg_enrichment_score.gt(0).all():
            raise ValueError('Expected all positive-score observations from 29 participants')
        if len(obs) != int(row.observations):
            raise ValueError('Plotted observations must match the conditional model')
        sns.regplot(data=obs, x='igg_enrichment_score', y='relative_abundance_contrast', fit_reg=False, scatter_kws=dict(s=20, alpha=0.6, edgecolor='none', color='#1f77b4'), line_kws=dict(color='crimson', lw=1.5), ax=ax)
        ax.fill_between(trend.igg_enrichment_score, trend.ci_lower, trend.ci_upper, color='crimson', alpha=0.15, linewidth=0, zorder=1)
        ax.plot(trend.igg_enrichment_score, trend.fitted, color='crimson', lw=1.5, zorder=2)
        ax.axhline(0, color='k', lw=0.8, linestyle='--', alpha=0.5)
        ax.set_title(title, fontsize=9, pad=8)
        ax.set_xlabel('Phage-specific IgG\nreactivity score (>0)', fontsize=8)
        zero_label = f'Zero IgG scores omitted\n{int(row.zeros_not_plotted):,} / {int(row.full_data_observations):,}'
        ax.text(0.5, -0.32, zero_label, transform=ax.transAxes, ha='center', va='top', fontsize=7)
        if ax == axes_row[0]:
            ax.set_ylabel('Relative abundance contrast\n' + '$\\log_2$[(mucosa CPM+1)/(serum CPM+1)]', fontsize=8)
        else:
            ax.set_ylabel('')
        stat_text = f'β = {row.beta_category_adjusted:.3f}\nP = {row.participant_cluster_t_p:.3f}; q = {row.BH_q_three_panels:.3f}\nρ = {row.spearman_rho_descriptive:.2f} (descriptive)'
        ax.text(0.97, 0.97, stat_text, transform=ax.transAxes, ha='right', va='top', fontsize=7, bbox=dict(facecolor='white', alpha=0.75, edgecolor='gray', linewidth=0.5, boxstyle='round,pad=0.4'))
        ax.grid(alpha=0.2, linestyle=':', linewidth=0.5)
        ax.tick_params(labelsize=7)

def create_multipanel_figure(heatmap_df_tmm, feat_protein_groups, g1, mat1, g2, mat2, merged_all_scan_names, phagescan_data_with_info, category_cols, output_file='Figure_Multipanel_PublicationQuality.png', dpi=300, panel_b_density_percentile=30, panel_b_bandwidth=0.15):
    print('\n' + '=' * 60)
    print('Creating Publication-Quality Multipanel Figure')
    print('FINAL VERSION')
    print('=' * 60)
    set_publication_style()
    fig_width = 183 / 25.4
    fig_height = 11.4
    print(f'\nFigure size: {fig_width:.2f} × {fig_height:.2f} inches')
    print(f'Resolution: {dpi} DPI')
    fig = plt.figure(figsize=(fig_width, fig_height))
    gs_main = gridspec.GridSpec(3, 2, figure=fig, height_ratios=[4.1, 4.0, 2.8], width_ratios=[0.88, 1.12], hspace=0.38, wspace=0.35, left=0.08, right=0.92, top=0.96, bottom=0.085)
    print('\n' + '-' * 60)
    print('PANEL A: Venn Diagram with N counts')
    print('-' * 60)
    ax_A = fig.add_subplot(gs_main[0, 0])
    create_panel_A(heatmap_df_tmm, ax_A)
    ax_A.set_title('Cohort-wide protein-description groups', fontsize=8.5, pad=17)
    ax_A.text(-0.15, 1.12, 'A', transform=ax_A.transAxes, fontsize=12, fontweight='bold', va='top')
    print('✓ Panel A completed (with N counts)')
    print('\n' + '-' * 60)
    print('PANEL B: KDE-Based Scatter (smaller dots, density=30)')
    print(f'  Density percentile: {panel_b_density_percentile}')
    print(f'  KDE bandwidth: {panel_b_bandwidth}')
    print('-' * 60)
    ax_B = fig.add_subplot(gs_main[0, 1])
    scatter = create_panel_B(feat_protein_groups, ax_B, density_percentile=panel_b_density_percentile, bandwidth=panel_b_bandwidth)
    cbar_ax_B = fig.add_axes([0.94, 0.72, 0.015, 0.2])
    cbar_B = plt.colorbar(scatter, cax=cbar_ax_B, orientation='vertical')
    cbar_B.set_label('IgG-recognized peptides\n(mean per participant)', fontsize=8, labelpad=8)
    cbar_B.ax.tick_params(labelsize=7, length=3, width=0.6)
    cbar_B.outline.set_linewidth(0.8)
    ax_B.text(-0.15, 1.05, 'B', transform=ax_B.transAxes, fontsize=12, fontweight='bold', va='top')
    print('✓ Panel B completed (smaller dots, colorbar moved right)')
    print('\n' + '-' * 60)
    print('PANEL C: Heatmap (with tick labels)')
    print('-' * 60)
    create_panel_C(g1, mat1, g2, mat2, fig, gs_main[1, :], cmap='vlag')
    ax_temp_C = fig.add_subplot(gs_main[1, :], frameon=False)
    ax_temp_C.tick_params(labelcolor='none', top=False, bottom=False, left=False, right=False)
    ax_temp_C.set_xticks([])
    ax_temp_C.set_yticks([])
    ax_temp_C.text(-0.05, 1.02, 'C', transform=ax_temp_C.transAxes, fontsize=12, fontweight='bold', va='top')
    print('✓ Panel C completed (tick labels shown)')
    print('\n' + '-' * 60)
    print('PANEL D: IgG-reactivity vs Translocation')
    print('-' * 60)
    gs_D = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=gs_main[2, :], wspace=0.3)
    axes_D = [fig.add_subplot(gs_D[0, i]) for i in range(3)]
    create_panel_D(merged_all_scan_names, phagescan_data_with_info, category_cols, axes_D)
    axes_D[0].text(-0.25, 1.1, 'D', transform=axes_D[0].transAxes, fontsize=12, fontweight='bold', va='top')
    print('✓ Panel D completed')
    print('\n' + '=' * 60)
    print('Saving figure...')
    print('=' * 60)
    plt.savefig(output_file, dpi=dpi, bbox_inches='tight', facecolor='white', edgecolor='none')
    print(f'\n✓ Figure saved successfully!')
    print(f'  Location: {output_file}')
    print(f'  Size: {fig_width:.2f} × {fig_height:.2f} inches')
    print(f'  Resolution: {dpi} DPI')
    print(f'  Format: PNG (high quality)')
    print('\n' + '=' * 60)
    print('\nFINAL FEATURES:')
    print('  ✓ Panel A: N counts in labels')
    print('  ✓ Panel B: Smaller dots, density=30, colorbar at x=0.94')
    print('  ✓ Panel C: X and Y tick labels shown')
    print('  ✓ Panel D: Optimal spacing')
    print('=' * 60)
    return fig
if __name__ == '__main__':
    '\n    Example usage with your data.\n    '
    print('Step 1: Preparing clustermaps for Panel C...')
    g1 = sns.clustermap(mat1, cmap='vlag', figsize=(4, 4))
    g2 = sns.clustermap(mat2, cmap='vlag', figsize=(4, 4))
    print('✓ Clustermaps prepared\n')
    print('Step 2: Creating multipanel figure...\n')
    fig = create_multipanel_figure(heatmap_df_tmm=heatmap_df_tmm, feat_protein_groups=feat_protein_groups, g1=g1, mat1=mat1, g2=g2, mat2=mat2, merged_all_scan_names=merged_all_scan_names, phagescan_data_with_info=phagescan_data_with_info, category_cols=['phage_host_norm2', 'phage_predicted_lifecycle', 'protein_predicted_label'], output_file='Figure_Multipanel_PublicationQuality.png', dpi=300, panel_b_density_percentile=30, panel_b_bandwidth=0.15)
    plt.show()
    print('\nDone! Your publication-quality figure is ready.')
