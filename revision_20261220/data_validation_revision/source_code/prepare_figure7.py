from pathlib import Path
from collections import Counter
import importlib.util, json, re
import numpy as np
import pandas as pd
from scipy.stats import hypergeom, fisher_exact
from statsmodels.stats.multitest import multipletests
ROOT = Path(__file__).resolve().parents[1]
INP = ROOT / 'inputs'
OUT = ROOT / 'tables'

def load(name):
    return pd.read_csv(INP / name, sep='\t', low_memory=False)

def save(name, df):
    df.to_csv(OUT / (name + '.tsv'), sep='\t', index=False)
spec = importlib.util.spec_from_file_location('original_panel4', ROOT / 'source_code/sequence_helpers.py')
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
raw = load('retained_vOTU_counts.tsv').set_index('genome_id')
tax = load('tidy_all_sequences_with_translocated.tsv')
assert tax.genome_id.is_unique and set(tax.genome_id) == set(raw.index) and (len(tax) == 4929)
subjects, serum, mucosa = m.infer_subject_columns(tax)
cpm = load('vOTU_TMM_CPM.tsv').set_index('Contig')
cross = load('library_crosswalk.tsv')
cpm = cpm.rename(columns=dict(zip(cross.source_column, cross.canonical_column)))
np.testing.assert_allclose(tax.set_index('genome_id')[serum + mucosa], cpm.loc[tax.genome_id, serum + mucosa], rtol=1e-12, atol=1e-09)
assert (raw.to_numpy() == np.round(raw.to_numpy())).all() and (raw.to_numpy() >= 0).all()
ids, enriched = m.compute_enriched_matrix(tax, serum, mucosa)
enriched &= raw.loc[ids, serum].to_numpy() >= 5
unknown, known = m.classify_unknown_known(tax)
u = enriched[unknown]
k = enriched[known]
keep = u.mean(axis=1) >= 0.1
uid = ids[unknown][keep]
kid = ids[known]
u = u[keep]
uc = u.sum(axis=1)[:, None]
kc = k.sum(axis=1)[None, :]
a = u.astype(np.int32) @ k.astype(np.int32).T
b = uc - a
c = kc - a
d = len(subjects) - a - b - c
den = np.sqrt((a + b) * (c + d) * (a + c) * (b + d))
phi = np.divide(a * d - b * c, den, out=np.zeros(a.shape, dtype=float), where=den > 0)
p = hypergeom.sf(a - 1, len(subjects), uc, kc)
q = multipletests(p.ravel(), method='fdr_bh')[1].reshape(p.shape)
passing = (q <= 0.05) & (phi >= 0.25) & (a >= 3)
assert p.size == 105768 and passing.sum() == 0
flat = p.ravel()
order = np.argsort(flat)
n = len(flat)
q_sorted = np.minimum.accumulate((flat[order] * n / np.arange(1, n + 1))[::-1])[::-1].clip(max=1)
q_independent = np.empty(n)
q_independent[order] = q_sorted
np.testing.assert_allclose(q.ravel(), q_independent, atol=1e-14)
check_indices = set(order[:25]) | set(np.linspace(0, n - 1, 25, dtype=int))
for flat_i in check_indices:
    i, j = np.unravel_index(flat_i, a.shape)
    np.testing.assert_allclose(p[i, j], fisher_exact([[a[i, j], b[i, j]], [c[i, j], d[i, j]]], alternative='greater').pvalue, atol=1e-12)
pairs = pd.DataFrame({'unknown_id': np.repeat(uid, len(kid)), 'known_id': np.tile(kid, len(uid)), 'overlap': a.ravel(), 'phi': phi.ravel(), 'p_value': p.ravel(), 'q_value': q.ravel(), 'qualifies': passing.ravel()})
pairs.to_csv(OUT / 'Figure7_complete_network_tests.tsv.gz', sep='\t', index=False, compression={'method': 'gzip', 'mtime': 0})
save('Figure7_qualifying_edges', pairs.loc[pairs.qualifies])
family = tax.loc[known].groupby('ictv_family').size().rename('eligible_known_representatives').reset_index().rename(columns={'ictv_family': 'family'})
family['n_unknown_partners'] = 0
family['n_edges'] = 0
save('Figure7D_family_counts', family)
save('Figure7_network_enrichment', pd.DataFrame(enriched, index=ids, columns=subjects).rename_axis('genome_id').reset_index())
g = raw[mucosa].to_numpy() >= 5
s = raw[serum].to_numpy() >= 5
co = (g & s).any(axis=1)
g_any = g.any(axis=1)
s_any = s.any(axis=1)
labels = np.select([co, g_any & ~s_any, g_any & s_any, ~g_any & s_any], ['Within-person co-detected', 'Mucosa only', 'Both cohort-wide; no within-person overlap', 'Serum only'], default='Not detected')
groups = pd.DataFrame({'genome_id': raw.index, 'detection_group': labels})
assert groups.detection_group.value_counts().to_dict() == {'Mucosa only': 3121, 'Both cohort-wide; no within-person overlap': 1183, 'Within-person co-detected': 514, 'Serum only': 111}
seqs = {}
gid = None
with (INP / 'representatives.fna').open() as handle:
    for line in handle:
        if line.startswith('>'):
            gid = line[1:].split()[0]
            assert gid not in seqs
            seqs[gid] = []
        else:
            seqs[gid].append(line.strip().upper())
seqs = {gid: ''.join(parts) for gid, parts in seqs.items()}
assert set(raw.index) <= set(seqs)
seqs = {gid: seqs[gid] for gid in raw.index}
features = []
for gid, seq in seqs.items():
    length = len(seq)
    cnt = Counter(seq)
    freq = np.array([cnt[b] for b in 'ACGT'], float)
    freq /= freq.sum()
    entropy = -sum((v * np.log2(v) for v in freq if v > 0))
    expect = cnt['C'] * cnt['G'] * (length - 1) / length ** 2
    orf_bp = 0
    for offset in range(3):
        codons = [seq[i:i + 3] for i in range(offset, length - 2, 3)]
        segment = []
        for codon in codons:
            if codon in {'TAA', 'TAG', 'TGA'}:
                if 'ATG' in segment:
                    size = (len(segment) - segment.index('ATG') + 1) * 3
                    if size >= 90:
                        orf_bp += size
                segment = []
            else:
                segment.append(codon)
    features.append({'genome_id': gid, 'length_bp': length, 'log10_len': np.log10(length), 'gc_prop': (cnt['G'] + cnt['C']) / length, 'cpg_oe': seq.count('CG') / expect if expect > 0 else np.nan, 'entropy_mono': entropy, 'orf_prop': orf_bp / length})
f = pd.DataFrame(features).merge(groups, on='genome_id', validate='one_to_one')
old = load('sequence_features_and_groups.tsv')
old = old.loc[old.minimum_mapped_reads.eq(5)].set_index('genome_id')
assert len(old) == 4929
for col in ['length_bp', 'gc_prop', 'cpg_oe', 'entropy_mono', 'orf_prop']:
    np.testing.assert_allclose(f.set_index('genome_id').loc[old.index, col], old[col], rtol=1e-12, atol=1e-12)
assert f.set_index('genome_id').loc[old.index, 'detection_group'].equals(old.detection_group)
save('Figure7_all_sequence_features', f)
shown = f.loc[f.detection_group.isin(['Mucosa only', 'Within-person co-detected'])].copy()
shown['translocated'] = shown.detection_group.eq('Within-person co-detected')
shown, fit = m.add_cpg_residuals(shown)
save('Figure7BC_plotted_features', shown)
bound = max(float(np.quantile(abs(shown.cpg_resid), 0.995)), 0.5)
save('Figure7B_off_scale_points', shown.loc[abs(shown.cpg_resid) > bound])
summary = {'participants': len(subjects), 'retained_vOTUs': len(tax), 'eligible_unknown_vOTUs': len(uid), 'known_vOTUs': len(kid), 'complete_test_family': int(p.size), 'minimum_q': float(q.min()), 'qualifying_edges': int(passing.sum()), 'known_families': len(family), 'group_counts': groups.detection_group.value_counts().to_dict(), 'sequence_features_independently_recomputed': len(f), 'CpG_residual_model': fit, 'CpG_off_scale_points': int((abs(shown.cpg_resid) > bound).sum()), 'enrichment_definition': 'serum CPM >=1, log2((serum CPM+0.5)/(mucosa CPM+0.5)) >=1, serum raw reads >=5', 'network_tests': 'Unknown prevalence >=10%; known family confidence >=70; one-sided Fisher/hypergeometric; BH across all eligible unknown-known pairs before overlap or effect-size filtering; q<=0.05, phi>=0.25, overlap>=3.'}
(OUT / 'Figure7_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
print(json.dumps(summary, indent=2))
