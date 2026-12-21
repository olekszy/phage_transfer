from figure_common import *
import io

def figureS1():
    style(9)
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.4), gridspec_kw={'width_ratios': [1, 1.5]})
    axs[0].bar(['Women', 'Men'], [21, 16], color=[BLUE, '.6'])
    axs[0].set_ylabel('Participants')
    axs[0].set_ylim(0, 26)
    for j, n in enumerate([21, 16]):
        axs[0].text(j, n + 0.5, str(n), ha='center', fontsize=10)
    axs[0].set_title('Cohort totals', loc='left')
    axs[1].axis('off')
    axs[1].text(0, 0.98, '37 symptomatic adults\nMean age: 61 years\n\n37 matched shotgun pairs\n30 participants with duplicate\nPhageScan immunoprecipitations\n7 participants without available\nPhageScan libraries\n\nNo healthy comparison cohort', va='top', fontsize=9, linespacing=1.35)
    fig.subplots_adjust(left=0.09, right=0.98, bottom=0.13, top=0.9, wspace=0.32)
    save(fig, 'Figure_S1')

def figureS6():
    style(9)
    b = read('controls', 'background_representation.tsv.gz')
    b = b[b.alignment.eq('strict')]
    flow = read('controls', 'participant_flow.tsv')
    cv = read('controls', 'heldout_input_calibration.tsv')
    s = json.loads((DATA / 'controls/summary.json').read_text())
    q = read('controls', 'library_qc.tsv')
    eligible = b.genomed_eligible & b.PS3_eligible
    fig, axs = plt.subplots(2, 2, figsize=(8.8, 7.1), gridspec_kw={'hspace': 0.55, 'wspace': 0.42})
    a = axs[0, 0]
    a.scatter(b.loc[eligible, 'genomed_frequency'] * 1000000.0, b.loc[eligible, 'PS3_frequency'] * 1000000.0, s=3, alpha=0.25, color=BLUE, rasterized=True)
    a.plot([1, 10000.0], [1, 10000.0], color='.5', lw=0.8)
    a.set(xscale='log', yscale='log', xlabel='Control pool 1 (13 libraries)\nFrequency per million assignments', ylabel='Control pool 2 (6 libraries)\nFrequency per million assignments')
    panel(a, 'A', f'Input-library profiles (ρ = {s['background_frequency_spearman']:.3f})')
    a = axs[0, 1]
    for flag, d in flow.groupby('low_support_replicate'):
        a.scatter(d.nonP_strict_fragments, d.P_strict_fragments, c=RED if flag else BLUE, s=25)
    a.plot([50, 100000.0], [50, 100000.0], color='.5', lw=0.8)
    for row in flow[flow.low_support_replicate].itertuples():
        a.annotate(str(row.participant_id), (row.nonP_strict_fragments, row.P_strict_fragments), xytext=(3, 3), textcoords='offset points', fontsize=8)
    a.set(xscale='log', yscale='log', xlabel='Replicate 1: strict fragments', ylabel='Replicate 2: strict fragments')
    panel(a, 'B', 'Immunoprecipitation replicate depth')
    a = axs[1, 0]
    x = np.arange(len(flow))
    for dx, key, color, label in [(-0.24, 'genomed', BLUE, 'Control pool 1'), (0, 'PS3', GREEN, 'Control pool 2'), (0.24, 'both_batches', RED, 'Each control pool')]:
        bars = a.bar(x + dx, flow[f'candidate_groups_{key}'], width=0.24, color=color, label=label)
        np.testing.assert_allclose([v.get_height() for v in bars], flow[f'candidate_groups_{key}'])
    a.set(xticks=x, xticklabels=flow.participant_id.astype(str), ylabel='Peptides meeting thresholds', xlabel='Participant (internal code)')
    a.tick_params(axis='x', labelrotation=90, labelsize=7)
    a.legend(fontsize=7, frameon=False, loc='upper left')
    panel(a, 'C', '≥5 fragments and ≥5-fold in each replicate')
    cal = cv[cv.scenario.eq('IP_depth_matched')].candidate_groups_both_backgrounds
    observed = flow.candidate_groups_both_batches
    rng = np.random.default_rng(20261110)
    a = axs[1, 1]
    a.scatter(rng.normal(0, 0.035, len(cal)), cal, s=9, alpha=0.4, c='.4')
    a.scatter(1 + rng.normal(0, 0.035, len(observed)), observed, s=16, alpha=0.8, c=RED)
    a.set(xticks=[0, 1], xticklabels=['Held-out\ncontrol pairs', 'Participant\nimmunoprecipitations'], ylabel='Peptides meeting thresholds')
    panel(a, 'D', 'Comparison with held-out controls')
    a.text(0.02, 0.96, f'{len(cal)} overlapping control pairs\n30 participant replicate pairs', transform=a.transAxes, va='top', fontsize=8)
    assert len(flow) == 30 and observed.sum() == 461 and (observed.gt(0).sum() == 29)
    assert len(cal) == 93
    fig.subplots_adjust(left=0.1, right=0.98, bottom=0.11, top=0.92)
    dump('Figure_S6_data.json', {'control_pools': {'pool_1_Genomed': 13, 'pool_2_PS3': 6}, 'participant_detections': flow[['participant_id', 'candidate_groups_both_batches']].to_dict('records'), 'held_out_pairs': 93, 'pool_frequencies_changed': False})
    save(fig, 'Figure_S6')

def figureS7():
    style(9)
    sens = read('controls', 'enrichment_sensitivity.tsv')
    fig, axs = plt.subplots(1, 2, figsize=(8.1, 4.2), layout='constrained')
    matrices = {}
    for ax, mode, letter in zip(axs, ['strict', 'all'], 'AB'):
        d = sens[sens.control_set.eq('19_candidate') & sens.alignment.eq(mode) & sens.background.eq('both_batches')]
        mat = d.pivot(index='minimum_fragments_per_replicate', columns='minimum_fold', values='candidate_group_participant_pairs').sort_index()
        im = ax.imshow(mat, cmap='Blues', vmin=0)
        for i in range(3):
            for j in range(3):
                ax.text(j, i, str(mat.iloc[i, j]), ha='center', va='center', fontsize=10, color='white' if mat.iloc[i, j] > mat.to_numpy().max() * 0.65 else 'black')
        ax.set(xticks=range(3), xticklabels=mat.columns, yticks=range(3), yticklabels=mat.index, xlabel='Minimum fold enrichment', ylabel='Minimum fragments\nper immunoprecipitation')
        ax.set_title(letter + '  ' + ('Strict alignment' if mode == 'strict' else 'Broad alignment'), loc='left')
        fig.colorbar(im, ax=ax, shrink=0.65, label='Peptide–participant detections')
        matrices[mode] = mat.to_dict()
    assert matrices['strict'][5][5] == 461
    dump('Figure_S7_data.json', {'matrices': matrices, 'primary_detections': 461, 'control_libraries': 19, 'control_pool_requirement': 'Each of two separately pooled control sets'})
    save(fig, 'Figure_S7')

def figureS11():
    style(9)
    attr = read('controls', 'overlap_attrition.tsv')
    flow = read('controls', 'participant_flow.tsv').sort_values('participant_id')
    cand = read('controls', 'candidate_enrichments.tsv')
    support = read('controls', 'mapped_input_support.tsv').set_index('alignment').loc['strict']
    coverage = [int(support.metagenome_mapped_groups_total), int(support.mapped_supported_both)]
    assert coverage == [1904, 53] and len(cand) == 461 and (cand.peptide_group.nunique() == 264)
    fig = plt.figure(figsize=(7.5, 6.7))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.1], left=0.12, right=0.96, top=0.9, bottom=0.12, hspace=0.82, wspace=0.85)
    a = fig.add_subplot(gs[0, 0])
    b = fig.add_subplot(gs[0, 1])
    c = fig.add_subplot(gs[1, :])
    for col, label, color in [('unique_groups', 'All peptides', '#1f77b4'), ('unique_groups_with_metagenome_map', 'Metagenome-linked', '#d62728')]:
        a.plot(range(5), attr[col], 'o-', color=color, markersize=4, label=label)
        a.annotate(f'{attr[col].iloc[-1]:,}', (4, attr[col].iloc[-1]), xytext=(5, 0), textcoords='offset points', va='center', fontsize=8, color=color)
    a.set_yscale('log')
    a.set_ylim(0.6, 400000.0)
    a.set_yticks([1, 100, 10000, 100000])
    a.set_xticks(range(5), ['Either\nreplicate', 'Both\nreplicates', 'Strict\nalignment', 'Control\nsupport', 'IgG\nrecognition'], rotation=30, ha='right', fontsize=8)
    a.set_xlim(-0.2, 4.9)
    a.set_ylabel('Unique peptide sequences')
    a.legend(frameon=False, fontsize=7, loc='upper right', handlelength=1)
    panel(a, 'A', 'Peptide identification')
    b.barh([1, 0], coverage, height=0.46, color=['#8cc9f4', '#97d397'], edgecolor='.4', lw=0.5)
    b.set_yticks([1, 0], ['Metagenome-\nlinked', 'Supported by\neach control pool'], fontsize=8)
    b.set_xlim(0, 2360)
    b.set_xticks([0, 1000, 2000])
    b.set_xlabel('Unique peptide sequences')
    for y, v in zip([1, 0], coverage):
        b.text(v + 40, y, f'{v:,}', va='center', fontsize=9)
    panel(b, 'B', 'Coverage of linked sequences')
    x = np.arange(30)
    y = flow.candidate_groups_both_batches.to_numpy()
    c.bar(x, y, width=0.72, color='#1f77b4', edgecolor='.3', lw=0.3, zorder=3)
    c.scatter(x[y == 0], y[y == 0], s=22, facecolor='white', edgecolor='#1f77b4', zorder=4, clip_on=False)
    c.set_xticks(x, flow.participant_id.astype(str), rotation=90, fontsize=8)
    c.set_xlim(-0.8, 29.8)
    c.set_ylim(0, 36)
    c.set_ylabel('IgG-recognized peptides')
    c.set_xlabel('Participant (internal code)')
    c.set_title('Phage-specific IgG recognition across 30 participants', fontsize=10, pad=27)
    c.text(-0.06, 1.15, 'C', transform=c.transAxes, fontsize=12, fontweight='bold')
    c.text(0.5, 1.04, '461 peptide–participant detections · 264 distinct peptides', transform=c.transAxes, ha='center', fontsize=9, color='.35')
    for ax in [a, b, c]:
        ax.grid(alpha=0.2, ls=':', lw=0.5)
        ax.set_axisbelow(True)
    np.testing.assert_array_equal(cand.groupby('participant_id').size().reindex(flow.participant_id, fill_value=0), y)
    dump('Figure_S11_data.json', {'attrition': attr.to_dict('records'), 'coverage': coverage, 'unique_peptides': 264, 'peptide_participant_detections': 461, 'participants_tested': 30, 'participants_positive': int((y > 0).sum())})
    save(fig, 'Figure_S11')

def figureS12():
    style(9)
    obs = read('full_data', 'observations.tsv')
    stats = read('full_data', 'model_statistics.tsv').set_index('category_axis')
    fig, axs = plt.subplots(1, 3, figsize=(10.2, 4.3))
    checks = []
    for i, (ax, cat, title) in enumerate(zip(axs, CATEGORIES, CAT_TITLES)):
        d = obs[obs.category_axis.eq(cat)]
        row = stats.loc[cat]
        trend = read('full_data', f'Figure6D_{cat}_trend.tsv')
        checks.append(model_panel(ax, d, row, trend, title, positive=False, first=i == 0, footer=f'{len(d):,} observations; 30 participants\n{int(row.zero_score_observations):,} zero IgG scores included'))
        ax.text(-0.14, 1.06, 'ABC'[i], transform=ax.transAxes, fontsize=12, fontweight='bold')
        assert d.participant_id.nunique() == 30
    fig.subplots_adjust(left=0.085, right=0.98, top=0.86, bottom=0.27, wspace=0.32)
    dump('Figure_S12_data.json', {'models': checks, 'confidence_intervals': 'Preserved 2000-participant-cluster-bootstrap bands', 'models_refitted': False})
    save(fig, 'Figure_S12')

def figureS13():
    style(9)
    statistics = read('sensitivity', 'Figure6D_sensitivity_statistics.tsv')
    one = statistics[statistics.scenario.eq('DNA_detected_p1')].set_index('category_axis')
    fig = plt.figure(figsize=(10.2, 7.5))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.12, 1], left=0.085, right=0.98, top=0.87, bottom=0.06, hspace=0.53, wspace=0.32)
    checks = []
    for i, (cat, title) in enumerate(zip(CATEGORIES, CAT_TITLES)):
        ax = fig.add_subplot(gs[0, i])
        d = read('sensitivity', f'FigureS13_{cat}_observations.tsv')
        trend = read('sensitivity', f'FigureS13_{cat}_trend.tsv')
        row = one.loc[cat]
        checks.append(model_panel(ax, d, row, trend, title, positive=True, first=i == 0, footer=f'{int(row.DNA_nondetects_excluded)} DNA nondetections excluded; n = {len(d)}'))
        ax.text(-0.14, 1.06, 'ABC'[i], transform=ax.transAxes, fontsize=12, fontweight='bold')
        assert d.participant_id.nunique() == 29 and (not (d.mucosa_CPM.eq(0) & d.serum_CPM.eq(0)).any())
    fig.text(0.53, 0.976, 'Positive-score associations after excluding two-compartment DNA nondetection', ha='center', fontsize=11, fontweight='bold')
    fig.text(0.53, 0.945, 'Plots A–C use a 1-CPM pseudocount; all three pseudocount settings are compared below.', ha='center', fontsize=9)
    ax = fig.add_subplot(gs[1, :])
    ax.axis('off')
    ax.text(-0.05, 1.02, 'D', transform=ax.transAxes, fontsize=12, fontweight='bold')
    ax.set_title('Sensitivity to the abundance-ratio pseudocount', fontsize=10, pad=9)
    rows = []
    data = []
    for cat, title in zip(CATEGORIES, CAT_TITLES):
        for p in [0.1, 1, 10]:
            r = statistics[statistics.category_axis.eq(cat) & statistics.scenario.str.startswith('DNA_detected') & statistics.pseudocount_CPM.eq(p)].iloc[0]
            rows.append([title, f'{p:g}', str(int(r.observations)), f'{r.beta_category_adjusted:.3f}', f'{r.participant_cluster_t_p:.3f}', f'{r.BH_q_three_panels:.3f}'])
            data.append(r.to_dict())
    table = ax.table(cellText=rows, colLabels=['Category', 'Pseudocount (CPM)', 'Observations', 'β', 'P', 'q'], cellLoc='center', colLoc='center', colWidths=[0.24, 0.23, 0.16, 0.12, 0.12, 0.13], bbox=[0, 0.09, 1, 0.87])
    table.auto_set_font_size(False)
    table.set_fontsize(9)
    for (r, c), cell in table.get_celld().items():
        cell.set_linewidth(0.45)
        cell.set_edgecolor('#D7DDE2')
        if r == 0:
            cell.set_facecolor('#E7EEF3')
            cell.set_text_props(fontweight='bold')
        elif (r - 1) // 3 % 2 == 0:
            cell.set_facecolor('#F5F7F9')
    ax.text(0.5, 0.0, 'q: Benjamini–Hochberg adjustment across the three category slopes within each pseudocount setting.', ha='center', transform=ax.transAxes, fontsize=8, color='.3')
    p01 = next((r for r in data if r['category_axis'] == 'phage_predicted_lifecycle' and r['pseudocount_CPM'] == 0.1))
    assert round(p01['participant_cluster_t_p'], 3) == 0.035 and round(p01['BH_q_three_panels'], 3) == 0.106
    assert len(data) == 9
    dump('Figure_S13_data.json', {'plotted_models': checks, 'table_models': data, 'pseudocounts': [0.1, 1, 10], 'nominal_P_0035_setting': 'Lifestyle, DNA_detected_p0.1', 'models_refitted': False})
    save(fig, 'Figure_S13')
