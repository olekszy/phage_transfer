from pathlib import Path
import os, sys, json, hashlib, math, shutil
ROOT = Path(__file__).resolve().parents[1]
os.environ['MPLCONFIGDIR'] = str(ROOT / 'work/.mplconfig')
os.environ['MPLBACKEND'] = 'Agg'
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator, LogFormatterMathtext
from matplotlib.transforms import Bbox
import matplotlib._tight_bbox as tight_bbox
import fitz
from PIL import Image, ImageChops
import figure_common as C
import main_figures as B
OUT = ROOT / 'main'
VAL = ROOT / 'validation'
REVIEW = ROOT / 'review/previews'

def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def dump(name, obj):
    (VAL / name).write_text(json.dumps(obj, indent=2, ensure_ascii=False) + '\n')

def inputs():
    for r in json.loads((VAL / 'input_manifest.json').read_text())['inputs']:
        if str(r['copy']).endswith('.py'):
            continue
        assert sha(ROOT / r['copy']) == r['sha256'], r['copy']

def export(fig, name, bbox=None):
    kwargs = {'facecolor': 'white'}
    if bbox is not None:
        kwargs.update(bbox_inches=bbox, pad_inches=0)
    fig.savefig(OUT / (name + '.pdf'), **kwargs)
    fig.savefig(OUT / (name + '.svg'), **kwargs)
    with fitz.open(OUT / (name + '.pdf')) as pdf:
        assert len(pdf) == 1
        page = pdf[0]
        pix = page.get_pixmap(dpi=600, alpha=False)
        im = Image.frombytes('RGB', (pix.width, pix.height), pix.samples)
        im.save(OUT / (name + '.png'), dpi=(600, 600))
        im.save(OUT / (name + '.tiff'), compression='tiff_lzw', dpi=(600, 600))
        page.get_pixmap(dpi=160, alpha=False).save(REVIEW / (name + '.png'))
        page.get_pixmap(dpi=100, alpha=False).save(REVIEW / (name + '_print_size.png'))
        for block in page.get_text('dict')['blocks']:
            for line in block.get('lines', []):
                for span in line['spans']:
                    if span['text'].strip():
                        assert (page.rect + (-0.1, -0.1, 0.1, 0.1)).contains(fitz.Rect(span['bbox'])), (name, span['text'])
        record = {'page_inches': [page.rect.width / 72, page.rect.height / 72], 'pixels': [im.width, im.height], 'dpi': 600, 'no_text_outside_canvas': True}
    with Image.open(OUT / (name + '.tiff')) as tif:
        assert tif.size == im.size and tif.mode == 'RGB' and (tif.tobytes() == im.tobytes())
    record['PNG_and_TIFF_pixels_identical'] = True
    C.make_eps(OUT / (name + '.png'), OUT / (name + '.pdf'), OUT / (name + '.eps'))
    dump(name + '_export.json', record)
    print('EXPORTED', name, record['pixels'], flush=True)
    return record

def figure3():
    C.style(9)
    data = pd.read_csv(ROOT / 'inputs/baseline/Figure3_reported_means.csv')
    expected = [240000000.0, 24000000.0, 870.0, 270.0]
    assert data.reported_mean.tolist() == expected
    fig, ax = plt.subplots(figsize=(7, 4.6))
    fig.subplots_adjust(left=0.12, right=0.975, bottom=0.195, top=0.9)
    colors = ['#69A7B6'] * 3 + ['#CE8E67']
    bars = ax.bar(np.arange(4), expected, width=0.46, color=colors, edgecolor='#34454B', linewidth=0.5, zorder=3)
    ax.set(yscale='log', ylim=(1, 1000000000.0), xlim=(-0.6, 4.5))
    ax.set_ylabel('Mean T4 titre', fontsize=10, labelpad=8)
    ax.set_xticks(range(4), [f'{r.compartment}\n({r.unit})' for r in data.itertuples()], fontsize=9)
    ax.tick_params(axis='x', length=0, pad=8)
    ax.tick_params(axis='y', labelsize=8, length=3, width=0.6)
    ax.set_yticks([1, 100.0, 10000.0, 1000000.0, 100000000.0])
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(LogFormatterMathtext())
    ax.grid(axis='y', which='major', color='#DEE3E6', lw=0.55, zorder=0)
    ax.set_axisbelow(True)
    for spine in ['left', 'bottom']:
        ax.spines[spine].set_linewidth(0.65)
        ax.spines[spine].set_color('#52616A')
    fig.text(0.12, 0.958, 'Recovery of infectious T4 after oral exposure', fontsize=11, fontweight='bold', ha='left', va='top')
    labels = ['$2.4\\times10^{8}$', '$2.4\\times10^{7}$', '870', '270']
    value_text = []
    for i, (v, label) in enumerate(zip(expected, labels)):
        value_text.append(ax.annotate(label, (i, v), xytext=(0, 5), textcoords='offset points', ha='center', va='bottom', fontsize=9, fontweight='medium', color='#263942'))
    limit_line, = ax.plot([3.29, 3.54], [20, 20], color='#59646B', ls=(0, (3, 2)), lw=0.9, zorder=4)
    limit_text = ax.text(3.61, 20, 'Blood detection limit\n20 PFU/mL', ha='left', va='center', fontsize=8.1, color='#47535B', linespacing=1.35)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    tb = limit_text.get_window_extent(renderer).expanded(1.03, 1.06)
    assert not any((tb.overlaps(bar.get_window_extent(renderer)) for bar in bars)), 'Detection-limit text overlaps a bar'
    assert fig.bbox.contains(tb.x0, tb.y0) and fig.bbox.contains(tb.x1, tb.y1), 'Detection-limit text outside canvas'
    for t, bar in zip(value_text, bars):
        assert not t.get_window_extent(renderer).overlaps(bar.get_window_extent(renderer))
    for bar, v in zip(bars, expected):
        assert bar.get_height() == v
    assert np.array_equal(limit_line.get_ydata(), [20, 20])
    record = {'reported_means': data.to_dict('records'), 'blood_detection_limit_PFU_per_mL': 20, 'blood_mean_to_limit': 13.5, 'aggregate_means_only': True, 'individual_values_added': False, 'error_bars_added': False, 'detection_limit_text_intersects_bars': False, 'value_labels_intersect_bars': False, 'canvas_inches': [7, 4.6]}
    export(fig, 'Figure_3')
    dump('Figure_3_data.json', record)
    plt.close(fig)
    return record

def capture_baseline_figure7():
    captured = {}
    original_save = B.save
    original_dump = B.dump
    B.save = lambda fig, name, main=False: captured.update(figure=fig)
    B.dump = lambda name, value: captured.update(data=value)
    try:
        B.figure7()
    finally:
        B.save = original_save
        B.dump = original_dump
    fig = captured['figure']
    boxes = []
    original_adjust = tight_bbox.adjust_bbox

    def record_bbox(*args, **kwargs):
        boxes.append(args[1].frozen())
        return original_adjust(*args, **kwargs)
    tight_bbox.adjust_bbox = record_bbox
    try:
        fig.savefig(VAL / 'Figure_7_baseline_reproduced.pdf', bbox_inches='tight', pad_inches=0.09, facecolor='white')
    finally:
        tight_bbox.adjust_bbox = original_adjust
    assert boxes
    bbox = boxes[0]
    with fitz.open(ROOT / 'inputs/reference/Figure_7.pdf') as original, fitz.open(VAL / 'Figure_7_baseline_reproduced.pdf') as repeat:
        assert original[0].rect == repeat[0].rect, ('Original canvas changed', original[0].rect, repeat[0].rect)
        assert original[0].get_pixmap(dpi=160).samples == repeat[0].get_pixmap(dpi=160).samples, 'Baseline Figure 7 does not reproduce'
    return (fig, bbox, captured['data'])

def figure7():
    fig, bbox, baseline_data = capture_baseline_figure7()
    assert len(fig.axes) == 6
    saved_positions = [list(a.get_position().bounds) for a in fig.axes[:5]]
    pairs = pd.read_csv(ROOT / 'inputs/figure7/Figure7_complete_network_tests.tsv.gz', sep='\t')
    assert len(pairs) == 105768 and pairs[['unknown_id', 'known_id']].duplicated().sum() == 0
    assert not pairs.isna().any().any()
    assert pairs.q_value.gt(0).all() and pairs.q_value.le(1).all()
    support = pairs.overlap.ge(3)
    assert int(support.sum()) == 1629 and int((~support).sum()) == 104139
    minimum = float(pairs.q_value.min())
    assert math.isclose(minimum, 0.12132223896929781, rel_tol=1e-14)
    passing = pairs.q_value.le(0.05) & pairs.phi.ge(0.25) & support
    assert not passing.any() and (not pairs.qualifies.any())
    ax = fig.axes[5]
    ax.clear()
    ax.set(xlim=(-0.45, 1.1), ylim=(-0.05, 1.5))
    ax.set_title('Co-enrichment associations', fontsize=9, pad=12)
    ax.text(-0.15, 1.06, 'C', transform=ax.transAxes, fontsize=12, fontweight='bold', va='bottom')
    ax.set_xlabel('Association (φ)', fontsize=8, labelpad=4)
    ax.set_ylabel('$-\\log_{10}$(BH-adjusted q)', fontsize=7.7, labelpad=5)
    ax.set_xticks([-0.25, 0, 0.25, 0.5, 0.75, 1.0], ['−0.25', '0', '0.25', '0.50', '0.75', '1.0'])
    ax.set_yticks([0, 0.5, 1, 1.5])
    ax.tick_params(axis='both', labelsize=7, length=3, width=0.6)
    ax.grid(axis='y', color='#E7EBED', lw=0.45, zorder=0)
    traces = []
    for mask, color, size, alpha in [(~support, '#C8CED3', 5, 0.25), (support, '#227C83', 8, 0.72)]:
        arr = np.column_stack((pairs.loc[mask, 'phi'], -np.log10(pairs.loc[mask, 'q_value'])))
        sc = ax.scatter(arr[:, 0], arr[:, 1], s=size, color=color, alpha=alpha, edgecolors='none', rasterized=False, zorder=2 if mask is support else 1)
        np.testing.assert_array_equal(np.asarray(sc.get_offsets()), arr)
        traces.append((sc, arr))
    q_y = -math.log10(0.05)
    ax.axhline(q_y, color='#9B6666', lw=0.75, ls=(0, (4, 3)), zorder=3)
    ax.axvline(0.25, color='#8D989F', lw=0.7, ls=(0, (3, 3)), zorder=0)
    ax.text(0.99, q_y + 0.035, 'q = 0.05', ha='right', va='bottom', fontsize=7, color='#855252')
    ax.text(0.28, 1.065, 'φ = 0.25', ha='left', va='center', fontsize=7, color='#65727B')
    count = ax.text(0.02, 0.985, '105,768 pairs', transform=ax.transAxes, ha='left', va='top', fontsize=7, color='#45535C')
    note = ax.text(0.02, 0.66, 'Minimum q = 0.121\nNo pairs pass all criteria', transform=ax.transAxes, ha='left', va='top', fontsize=7.1, color='#263942', linespacing=1.35, bbox=dict(facecolor='white', edgecolor='none', alpha=0.95, pad=1))
    handles = [Line2D([], [], ls='', marker='o', markersize=3.8, markerfacecolor=c, markeredgewidth=0) for c in ['#C8CED3', '#227C83']]
    legend = ax.legend(handles, ['<3 participants', '≥3 participants'], title='Co-enrichment support', loc='upper left', bbox_to_anchor=(0.005, 0.43), fontsize=7, title_fontsize=7, frameon=True, facecolor='white', edgecolor='none', framealpha=0.95, borderpad=0.2, labelspacing=0.3, handletextpad=0.4, handlelength=0.8)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for obj in [note, legend, count]:
        box = obj.get_window_extent(renderer)
        for _, arr in traces:
            xy = ax.transData.transform(arr)
            collision = (xy[:, 0] >= box.x0) & (xy[:, 0] <= box.x1) & (xy[:, 1] >= box.y0) & (xy[:, 1] <= box.y1)
            assert not collision.any(), ('Panel C text covers a data point', type(obj).__name__, int(collision.sum()))
    assert saved_positions == [list(a.get_position().bounds) for a in fig.axes[:5]]
    export(fig, 'Figure_7', bbox=bbox)
    with fitz.open(ROOT / 'inputs/reference/Figure_7.pdf') as old, fitz.open(OUT / 'Figure_7.pdf') as new:
        assert old[0].rect == new[0].rect
        oldpix = old[0].get_pixmap(dpi=160, alpha=False)
        newpix = new[0].get_pixmap(dpi=160, alpha=False)
        a = np.frombuffer(oldpix.samples, dtype=np.uint8).reshape(oldpix.height, oldpix.width, 3)
        b = np.frombuffer(newpix.samples, dtype=np.uint8).reshape(newpix.height, newpix.width, 3)
        changed = np.any(a != b, axis=2)
        allowed = np.zeros(changed.shape, dtype=bool)
        allowed[int(oldpix.height * 0.655):, int(oldpix.width * 0.53):] = True
        forbidden = changed & ~allowed
        assert not forbidden.any(), ('Change outside panel C', int(forbidden.sum()))
        ys, xs = np.where(changed)
        change_bbox = [int(xs.min()), int(ys.min()), int(xs.max() + 1), int(ys.max() + 1)]
    record = baseline_data | {'all_tested_pairs_plotted': len(pairs), 'coenriched_lt3': 104139, 'coenriched_ge3': 1629, 'x': 'phi', 'y': '-log10(BH q)', 'x_limits': [-0.45, 1.1], 'y_limits': [-0.05, 1.5], 'q_threshold': 0.05, 'phi_threshold': 0.25, 'minimum_q': minimum, 'qualifying_pairs': 0, 'jitter_added': False, 'tests_recomputed': False, 'models_refitted': False, 'panels_A_B_layout_and_pixels_unchanged': True, 'changed_pixel_bbox_160dpi': change_bbox, 'new_canvas_inches': [bbox.width, bbox.height]}
    dump('Figure_7_data.json', record)
    plt.close(fig)
    return record

def preview():
    out = fitz.open()
    for n in [3, 7]:
        with fitz.open(OUT / f'Figure_{n}.pdf') as pdf:
            out.insert_pdf(pdf)
    out.set_toc([[1, 'Figure 3', 1], [1, 'Figure 7', 2]])
    out.save(REVIEW / 'Figures_3_and_7_preview.pdf', garbage=4, deflate=True)
    out.close()

def main():
    inputs()
    choice = sys.argv[1:] or ['3', '7']
    results = {}
    for n in choice:
        results[n] = {'3': figure3, '7': figure7}[n]()
    if all(((OUT / f'Figure_{n}.pdf').exists() for n in [3, 7])):
        preview()
    dump('latest_render_checks.json', {'status': 'PASS', 'figures': results, 'source_package_modified': False})
    print('PASS requested figure rendering checks', flush=True)
if __name__ == '__main__':
    main()
