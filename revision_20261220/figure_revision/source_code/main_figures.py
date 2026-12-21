from figure_common import *
from matplotlib.patches import Rectangle, FancyBboxPatch, FancyArrowPatch
import shutil, textwrap

def source_image(n):
    with Image.open(DATA / f'artwork/Figure_{n}.webp') as a:
        rgba = a.convert('RGBA')
        bg = Image.new('RGBA', a.size, 'white')
        bg.alpha_composite(rgba)
        return bg.convert('RGB')

def image_ax(fig, im, rect):
    ax = fig.add_axes(rect)
    ax.imshow(im, interpolation='none')
    ax.set(xlim=(0, im.width), ylim=(im.height, 0))
    ax.axis('off')
    return ax

def overlay(ax, rect, text, size=8.4, color='#303B45'):
    x, y, w, h = rect
    ax.add_patch(Rectangle((x, y), w, h, facecolor='white', edgecolor='none', zorder=5))
    ax.text(x + w / 2, y + h / 2, text, ha='center', va='center', fontsize=size, color=color, zorder=6, linespacing=1.3)

def figure1():
    style(8.5)
    im = source_image(1)
    fig = plt.figure(figsize=(7.1, 4.3))
    ax = image_ax(fig, im, [0.015, 0.08, 0.97, 0.85])
    overlay(ax, (50, 1880, 1350, 240), '37 participants', 8.5)
    overlay(ax, (4670, 360, 1300, 350), 'Mucosal phage DNA\n37 libraries', 8.5, BLUE)
    overlay(ax, (4670, 1290, 1300, 350), 'Serum phage DNA\n37 libraries', 8.5, GREEN)
    overlay(ax, (3970, 2600, 2040, 510), 'Phage-specific IgG profiling\n30 participants\nTwo immunoprecipitation libraries each', 7.8, '#D55E00')
    ax.text(3260, 1040, 'Mucosal VLP enrichment\nDNase · WGA', ha='center', va='center', fontsize=7.7, zorder=7)
    ax.text(3260, 1900, 'Serum total DNA · WGA', ha='center', va='center', fontsize=7.7, zorder=7)
    ax.text(3260, 2940, 'Peptide-display\nimmunoprecipitation', ha='center', va='center', fontsize=7.7, zorder=7)
    fig.text(0.5, 0.035, 'Cross-sectional sampling during diagnostic colonoscopy', ha='center', fontsize=8, color='.35')
    save(fig, 'Figure_1', True)

def figure2():
    style(8.5)
    im = source_image(2)
    fig = plt.figure(figsize=(7.1, 6.15))
    ax = image_ax(fig, im, [0.01, 0.24, 0.98, 0.75])
    for rect, txt in [((20, 350, 300, 120), 'Tile structural proteins\n56-aa peptides; 28-aa offset'), ((445, 380, 350, 110), 'Synthesize the\noligonucleotide library'), ((890, 350, 420, 130), 'Construct the T7\npeptide-display library'), ((185, 872, 285, 130), 'Incubate with\nhuman serum'), ((625, 920, 310, 82), 'Immunoprecipitate with\nProtein A/G beads'), ((1130, 916, 285, 86), 'Sequence inserts\nand identify peptides')]:
        overlay(ax, rect, txt, 8.4)
    flow = fig.add_axes([0.025, 0.018, 0.95, 0.21])
    flow.axis('off')
    flow.set(xlim=(0, 1), ylim=(0, 1))
    for x, y, w, h, col, txt in [(0.025, 0.35, 0.325, 0.48, BLUE, '19 QC-qualified\ninput-library controls\n(non-immunoprecipitated)'), (0.53, 0.35, 0.45, 0.48, '#D55E00', 'Phage-specific IgG recognition\nReplicate agreement and enrichment\nrelative to input-library controls')]:
        flow.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=.012', facecolor='white', edgecolor=col, lw=1.2))
        flow.text(x + w / 2, y + h / 2, txt, ha='center', va='center', fontsize=8, linespacing=1.35)
    flow.annotate('', xy=(0.52, 0.59), xytext=(0.365, 0.59), arrowprops=dict(arrowstyle='->', color=BLUE, lw=1.2))
    flow.text(0.442, 0.72, 'Compare\npeptide frequencies', ha='center', va='bottom', fontsize=7.2)
    flow.annotate('', xy=(0.83, 0.84), xytext=(0.83, 1.14), arrowprops=dict(arrowstyle='->', color='#D55E00', lw=1.2), annotation_clip=False)
    flow.text(0.5, 0.07, 'Controls provide the input-library background for the sequencing readout.', ha='center', fontsize=8, color='.35')
    save(fig, 'Figure_2', True)

def figure7():
    style(9)
    d = read('figure7', 'Figure7BC_plotted_features.tsv')
    summary = json.loads((DATA / 'figure7/Figure7_summary.json').read_text())
    fam = read('figure7', 'Figure7D_family_counts.tsv')
    groups = [d[d.detection_group.eq(v)] for v in ['Mucosa only', 'Within-person co-detected']]
    assert list(map(len, groups)) == [3121, 514]
    assert summary['complete_test_family'] == 105768 and summary['qualifying_edges'] == 0 and (len(fam) == 16)
    assert fam.n_unknown_partners.eq(0).all() and fam.n_edges.eq(0).all()
    fig = plt.figure(figsize=(7.2, 8.5))
    gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 1.05], left=0.11, right=0.97, top=0.92, bottom=0.1, hspace=0.68, wspace=0.48)
    rng = np.random.default_rng(7)
    metrics = [('log10_len', 'Sequence length (log10 bp)'), ('gc_prop', 'GC fraction'), ('entropy_mono', 'Mononucleotide entropy'), ('orf_prop', 'Plus-strand ORF density')]
    medians = {}
    for i, (col, title) in enumerate(metrics):
        ax = fig.add_subplot(gs[i // 2, i % 2])
        arrs = [g[col].to_numpy() for g in groups]
        for j, (arr, color) in enumerate(zip(arrs, [BLUE, ORANGE])):
            xs = j + rng.normal(0, 0.06, len(arr))
            points = ax.scatter(xs, arr, s=7, alpha=0.22, c=color, edgecolors='none', zorder=1)
            np.testing.assert_allclose(np.asarray(points.get_offsets())[:, 1], arr)
        bp = ax.boxplot(arrs, positions=[0, 1], widths=0.3, patch_artist=True, showfliers=False, medianprops=dict(color='black', lw=1.2), boxprops=dict(lw=0.8), whiskerprops=dict(lw=0.8), capprops=dict(lw=0.8))
        for box, color in zip(bp['boxes'], [BLUE, ORANGE]):
            box.set_facecolor(color)
            box.set_alpha(0.8)
        ax.set_xticks([0, 1], ['Mucosa only\nn = 3,121', 'Within-person shared\nn = 514'], fontsize=8)
        ax.set_title(title, fontsize=9, pad=9)
        ax.grid(axis='y', alpha=0.15, lw=0.5)
        ax.set_axisbelow(True)
        if col == 'log10_len':
            medians['length_bp'] = [float(g.length_bp.median()) for g in groups]
            ax.text(0.5, 0.97, 'Median: 3.28 vs 6.14 kb', transform=ax.transAxes, ha='center', va='top', fontsize=8, bbox=dict(facecolor='white', alpha=0.85, edgecolor='none', pad=2))
        if col == 'gc_prop':
            medians['GC_fraction'] = [float(np.median(x)) for x in arrs]
            ax.text(0.5, 0.97, 'Median: 42.0% vs 45.1%', transform=ax.transAxes, ha='center', va='top', fontsize=8, bbox=dict(facecolor='white', alpha=0.85, edgecolor='none', pad=2))
        if i == 0:
            ax.text(-0.24, 1.2, 'A', transform=ax.transAxes, fontsize=13, fontweight='bold')
    fig.text(0.53, 0.975, 'Sequence characteristics of shared phage-associated representatives', ha='center', fontsize=10.5, fontweight='bold')
    ax = fig.add_subplot(gs[2, 0])
    panel(ax, 'B', 'CpG profiles adjusted for GC and length')
    for g, color in zip(groups, [BLUE, ORANGE]):
        sc = ax.scatter(g.log10_len, g.cpg_resid, s=6, c=color, alpha=0.3, edgecolors='none')
        np.testing.assert_allclose(np.asarray(sc.get_offsets()), g[['log10_len', 'cpg_resid']].to_numpy())
    bound = max(float(np.quantile(np.abs(d.cpg_resid), 0.995)), 0.5)
    ax.set_ylim(-bound, bound)
    nclip = int((d.cpg_resid.abs() > bound).sum())
    assert nclip == 19
    ax.axhline(0, color='.5', lw=0.8)
    ax.set_xlabel('Sequence length (log10 bp)')
    ax.set_ylabel('CpG residual')
    ax.text(0.02, 0.02, '19 points outside displayed y range', transform=ax.transAxes, fontsize=7, color='.35', ha='left')
    ax.grid(alpha=0.15, lw=0.5)
    ax = fig.add_subplot(gs[2, 1])
    ax.axis('off')
    panel(ax, 'C', 'Co-enrichment testing')
    ax.text(0.02, 0.9, '105,768 tested sequence pairs\n16 eligible phage-family categories', va='top', fontsize=9, linespacing=1.6)
    ax.text(0.02, 0.58, '0 links met the adjusted threshold', va='top', fontsize=9.5, fontweight='bold')
    ax.text(0.02, 0.38, f'Minimum q = {summary['minimum_q']:.3f}', va='top', fontsize=9)
    ax.text(0.02, 0.18, 'Criteria: q ≤ 0.05; φ ≥ 0.25;\nco-enrichment in ≥3 participants', va='top', fontsize=8, linespacing=1.4, color='.3')
    np.testing.assert_allclose(medians['length_bp'], [3281, 6139.5])
    dump('Figure_7_data.json', {'n_mucosa_only': 3121, 'n_shared': 514, 'medians': medians, 'CpG_off_scale': nclip, 'network_tests': 105768, 'families': 16, 'qualifying_edges': 0, 'minimum_q': summary['minimum_q'], 'panel_crosswalk': {'old_C': 'new_A', 'old_B': 'new_B', 'old_A_and_D': 'new_C'}, 'new_tests': 0, 'models_refitted': False})
    save(fig, 'Figure_7', True)
