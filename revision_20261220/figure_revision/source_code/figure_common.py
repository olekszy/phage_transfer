from pathlib import Path
import os, json, hashlib, math, base64, zlib, importlib.util
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'inputs'
os.environ['MPLCONFIGDIR'] = str(ROOT / 'work/.mplconfig')
os.environ['MPLBACKEND'] = 'Agg'
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import fitz
from PIL import Image
CATEGORIES = ['phage_host_norm2', 'phage_predicted_lifecycle', 'protein_predicted_label']
CAT_TITLES = ['Phage host', 'Phage lifestyle', 'Protein function']
BLUE = '#0072B2'
ORANGE = '#E69F00'
GREEN = '#009E73'
RED = '#CC6677'

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def read(folder, name, index_col=None):
    return pd.read_csv(DATA / folder / name, sep='\t', index_col=index_col)

def dump(name, value):
    (ROOT / 'validation' / name).write_text(json.dumps(value, indent=2, default=lambda x: x.item() if hasattr(x, 'item') else str(x)) + '\n')

def style(font=9):
    plt.rcdefaults()
    plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'DejaVu Sans'], 'font.size': font, 'axes.labelsize': font, 'axes.titlesize': font + 1, 'xtick.labelsize': font - 1, 'ytick.labelsize': font - 1, 'legend.fontsize': font - 1, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none', 'axes.linewidth': 0.8, 'figure.facecolor': 'white', 'savefig.facecolor': 'white'})

def load_module(name, p):
    spec = importlib.util.spec_from_file_location(name, p)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def make_eps(png, pdf, eps):
    with fitz.open(pdf) as doc:
        wp, hp = (doc[0].rect.width, doc[0].rect.height)
    with Image.open(png) as im:
        rgb = im.convert('RGB')
        width, height = rgb.size
        pixels = rgb.tobytes()
    enc = base64.a85encode(zlib.compress(pixels, 9), wrapcol=100)
    assert zlib.decompress(base64.a85decode(enc)) == pixels
    header = f'%!PS-Adobe-3.0 EPSF-3.0\n%%BoundingBox: 0 0 {math.ceil(wp)} {math.ceil(hp)}\n%%HiResBoundingBox: 0 0 {wp:.6f} {hp:.6f}\n%%LanguageLevel: 3\n%%EndComments\ngsave\n{wp:.6f} {hp:.6f} scale\n/DeviceRGB setcolorspace\n<< /ImageType 1 /Width {width} /Height {height} /BitsPerComponent 8\n/Decode [0 1 0 1 0 1] /ImageMatrix [{width} 0 0 -{height} 0 {height}]\n/DataSource currentfile /ASCII85Decode filter /FlateDecode filter >> image\n'.encode()
    eps.write_bytes(header + enc + b'\n~>\ngrestore\nshowpage\n%%EOF\n')

def exports_from_pdf(name, main=False):
    folder = ROOT / ('main' if main else 'supplementary')
    pdf = folder / (name + '.pdf')
    with fitz.open(pdf) as d:
        assert len(d) == 1
        page = d[0]
        pix = page.get_pixmap(dpi=600, alpha=False)
        im = Image.frombytes('RGB', (pix.width, pix.height), pix.samples)
        im.save(folder / (name + '.png'), dpi=(600, 600))
        page.get_pixmap(dpi=135, alpha=False).save(ROOT / 'review/previews' / (name + '.png'))
        spans = [s for b in page.get_text('dict')['blocks'] if 'lines' in b for l in b['lines'] for s in l['spans']]
        outside = [s['text'] for s in spans if s['text'].strip() and (not page.rect.contains(fitz.Rect(s['bbox'])))]
        assert not outside, (name, outside)
        dump(name + '_export.json', {'pdf_page_inches': [page.rect.width / 72, page.rect.height / 72], 'png_dimensions': [pix.width, pix.height], 'png_dpi': 600, 'text_inside_canvas': True, 'native_vector_text': bool(spans), 'EPS': 'Lossless raster, 600 dpi' if main else None})
    if main:
        make_eps(folder / (name + '.png'), pdf, folder / (name + '.eps'))
    print('EXPORTED', name, flush=True)

def save(fig, name, main=False):
    folder = ROOT / ('main' if main else 'supplementary')
    fig.savefig(folder / (name + '.pdf'), bbox_inches='tight', pad_inches=0.09, facecolor='white')
    fig.savefig(folder / (name + '.svg'), bbox_inches='tight', pad_inches=0.09, facecolor='white')
    plt.close(fig)
    exports_from_pdf(name, main)

def panel(ax, letter, title=None):
    ax.text(-0.15, 1.06, letter, transform=ax.transAxes, fontsize=12, fontweight='bold', va='bottom')
    if title:
        ax.set_title(title, pad=12)

def model_panel(ax, obs, row, trend, title, positive=True, first=False, footer=None):
    coords = obs[['igg_enrichment_score', 'relative_abundance_contrast']].to_numpy(float)
    points = ax.scatter(coords[:, 0], coords[:, 1], s=18, alpha=0.6, c='#1f77b4', edgecolors='none', zorder=2)
    band = ax.fill_between(trend.igg_enrichment_score, trend.ci_lower, trend.ci_upper, color='crimson', alpha=0.15, lw=0, zorder=1)
    line, = ax.plot(trend.igg_enrichment_score, trend.fitted, color='crimson', lw=1.5, zorder=3)
    ax.axhline(0, color='.4', ls='--', lw=0.8, zorder=0)
    ax.set_title(title, fontsize=10, pad=10)
    ax.set_xlabel('Phage-specific IgG\nreactivity score' + (' (>0)' if positive else ''), fontsize=9)
    if first:
        ax.set_ylabel('Relative abundance contrast\n' + '$\\log_2$[(mucosa CPM+1)/(serum CPM+1)]', fontsize=9)
    text = f'β = {row.beta_category_adjusted:.3f}\nP = {row.participant_cluster_t_p:.3f}; q = {row.BH_q_three_panels:.3f}\nρ = {row.spearman_rho_descriptive:.2f} (descriptive)'
    ax.text(0.97, 0.97, text, transform=ax.transAxes, ha='right', va='top', fontsize=8, bbox=dict(facecolor='white', edgecolor='.65', alpha=0.85, boxstyle='round,pad=.35', lw=0.5))
    if footer:
        ax.text(0.5, -0.28, footer, ha='center', va='top', transform=ax.transAxes, fontsize=8)
    ax.grid(alpha=0.2, linestyle=':', linewidth=0.5)
    np.testing.assert_allclose(np.asarray(points.get_offsets()), coords)
    np.testing.assert_allclose(line.get_ydata(), trend.fitted)
    np.testing.assert_allclose(line.get_xdata(), trend.igg_enrichment_score)
    assert len(obs) == int(row.observations)
    return {'observations': len(obs), 'participants': int(obs.participant_id.nunique()), 'positive_scores': int(obs.igg_enrichment_score.gt(0).sum()), 'zero_scores': int(obs.igg_enrichment_score.eq(0).sum()), 'beta': float(row.beta_category_adjusted), 'P': float(row.participant_cluster_t_p), 'q': float(row.BH_q_three_panels), 'points_and_fitted_line_equal_saved_data': True, 'confidence_limits_source': 'Saved ci_lower and ci_upper, no refitting'}
