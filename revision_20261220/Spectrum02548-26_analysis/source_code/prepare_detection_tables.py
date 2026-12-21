from pathlib import Path
import os, sys, json, hashlib, shutil, re, platform
ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT.parent
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / 'support/mplconfig'))
import numpy as np
import pandas as pd
import scipy
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from zipfile import ZipFile
for d in ['source_code', 'inputs', 'tables', 'figures', 'supplements', 'support', 'archive']:
    (ROOT / d).mkdir(parents=True, exist_ok=True)

def dump(path, x):
    path.write_text(json.dumps(x, indent=2, ensure_ascii=False, default=lambda v: v.item() if hasattr(v, 'item') else str(v)) + '\n')

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
manifest = []

def source(rel, name=None):
    p = PROJECT / rel
    dest = ROOT / 'inputs' / (name or p.name)
    if not p.exists():
        assert dest.exists(), str(p)
        manifest.append({'original': str(p), 'snapshot': str(dest.relative_to(ROOT)), 'sha256': sha(dest), 'bytes': dest.stat().st_size, 'reused_snapshot': True})
        return dest
    if dest.exists():
        assert sha(dest) == sha(p), (dest, 'source changed')
    else:
        shutil.copy2(p, dest)
    manifest.append({'original': str(p), 'snapshot': str(dest.relative_to(ROOT)), 'sha256': sha(p), 'bytes': p.stat().st_size})
    return dest

def read(rel, name=None, **kw):
    return pd.read_csv(source(rel, name), sep='\t', **kw)

def save(name, d):
    d.to_csv(ROOT / 'tables' / (name + '.tsv'), sep='\t', index=False)
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10, 'axes.titlesize': 11, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42, 'svg.fonttype': 'none', 'savefig.facecolor': 'white'})
BLUE = '#236a95'
RED = '#b45343'
GREEN = '#408776'
GRAY = '#64748b'

def figure(name, fig):
    for ext in ['svg', 'pdf', 'png']:
        fig.savefig(ROOT / 'figures' / (name + '.' + ext), bbox_inches='tight', dpi=300)
    plt.close(fig)

def panel(ax, letter, title):
    ax.set_title(letter + '  ' + title, loc='left', fontweight='bold', pad=12)
counts = read('vOTU/coverm_vOTU/vOTU_coverm_counts.tsv').set_index('Contig')
tax = read('vOTU/tidy_all_sequences_with_translocated.tsv').drop(columns=['Unnamed: 0'], errors='ignore').set_index('genome_id')
cw = read('Spectrum02548-26_revision_20261110/support/evidence/co_detection_column_crosswalk.tsv')
depth = read('vOTU/2026_manuskrypt/data_raw/supp_sequencing_depth/supp_table_sequencing_depth_post_host_depletion.tsv')
seqkit = read('vOTU/2026_manuskrypt/data_raw/supp_sequencing_depth/seqkit_stats_R1.tsv')
assert counts.index.is_unique and tax.index.is_unique and (len(tax) == 4929)
assert len(cw) == 74 and (not cw.duplicated(['participant_id', 'compartment']).any())
assert len(depth) == 74 and (not depth.duplicated(['subject', 'compartment']).any())
assert depth.set_index('file').read_pairs.sort_index().equals(seqkit.set_index('file').num_seqs.sort_index())
participants = sorted(cw.participant_id.unique().tolist())
assert len(participants) == 37
cols = {(int(r.participant_id), r.compartment): r.source_column for r in cw.itertuples()}
ordered = [cols[p, c] for c in ['intestine', 'serum'] for p in participants]
x = counts.loc[tax.index, ordered].to_numpy()
assert np.isfinite(x).all() and (x >= 0).all() and (x == np.floor(x)).all()
x = x.astype(np.int64)
g = x[:, :37]
s = x[:, 37:]
for j, p in enumerate(participants):
    assert np.array_equal(g[:, j] > 0, tax[f'{p}_intestine'].to_numpy() > 0)
    assert np.array_equal(s[:, j] > 0, tax[f'{p}_serum'].to_numpy() > 0)
cw['canonical_column'] = [f'{p}_{c}' for p, c in zip(cw.participant_id, cw.compartment)]
dp = cw.merge(depth, left_on=['participant_id', 'compartment'], right_on=['subject', 'compartment'], validate='one_to_one')
dp['R1_reads_post_host_depletion'] = dp['read_pairs']
dp['mapped_observations_all_representatives'] = dp.source_column.map(counts.sum(0))
dp['mapped_observations_retained'] = dp.source_column.map(counts.loc[tax.index].sum(0))
dp['depth_unit_note'] = 'R1 count; paired-end library proxy, not verified surviving complete pairs'
dp['mapped_unit_note'] = 'CoverM count observations; not unique molecules'
save('library_depth_and_crosswalk', dp.drop(columns=['subject', 'read_pairs']))
clean_counts = pd.DataFrame(x, index=tax.index, columns=[f'{p}_{c}' for c in ['intestine', 'serum'] for p in participants])
save('retained_vOTU_counts', clean_counts.reset_index())
metadata = tax[[c for c in tax if c.startswith(('ictv_', 'host_'))]].reset_index()
save('retained_vOTU_taxonomy', metadata)
tpm = read('vOTU/coverm_vOTU/vOTU_coverm_TPM.tsv').set_index('Contig')
cpm = read('vOTU/coverm_vOTU/taxonomy_counts_vOTU.normalized_counts_cpm_tmm.tsv').set_index('Contig')
save('source_true_TPM', tpm.reset_index())
save('source_TMM_CPM', cpm.reset_index())
subsets = {'All retained': np.ones(len(tax), bool), 'Excluding Microviridae/Tubulavirales': ~((tax.ictv_family == 'Microviridae') | (tax.ictv_order == 'Tubulavirales')).to_numpy(), 'Caudoviricetes-assigned': (tax.ictv_class == 'Caudoviricetes').to_numpy()}
assert sum(~subsets['Excluding Microviridae/Tubulavirales']) == 116
assert subsets['Caudoviricetes-assigned'].sum() == 3175

def metrics(a, b):
    return dict(any_mucosa=int(a.any(1).sum()), any_serum=int(b.any(1).sum()), both_anywhere=int((a.any(1) & b.any(1)).sum()), both_same_participant=int((a & b).any(1).sum()))
rows = []
person = []
states = []
for subset, mask in subsets.items():
    for k in [1, 5, 10]:
        a = g[mask] >= k
        b = s[mask] >= k
        rows.append(dict(subset=subset, retained_vOTUs=int(mask.sum()), minimum_mapped_reads=k, **metrics(a, b)))
        for j, p in enumerate(participants):
            union = int((a[:, j] | b[:, j]).sum())
            inter = int((a[:, j] & b[:, j]).sum())
            person.append(dict(subset=subset, minimum_mapped_reads=k, participant_id=p, mucosa_vOTUs=int(a[:, j].sum()), serum_vOTUs=int(b[:, j].sum()), shared_vOTUs=inter, union_vOTUs=union, jaccard=inter / union if union else np.nan))
for k in [1, 5, 10]:
    a = g >= k
    b = s >= k
    shared = (a & b).any(1)
    gut = a.any(1)
    ser = b.any(1)
    label = np.select([shared, gut & ~ser, ~gut & ser, gut & ser & ~shared], ['Within-person co-detected', 'Mucosa only', 'Serum only', 'Both cohort-wide; no within-person overlap'], default='Neither at threshold')
    states.append(pd.DataFrame({'genome_id': tax.index, 'minimum_mapped_reads': k, 'detection_group': label, 'mucosa_participants': a.sum(1), 'serum_participants': b.sum(1), 'shared_participants': (a & b).sum(1)}))
det = pd.DataFrame(rows)
per = pd.DataFrame(person)
state = pd.concat(states, ignore_index=True)
baseline = det[det.subset == 'All retained']
assert baseline[['any_serum', 'both_anywhere', 'both_same_participant']].values.tolist() == [[2488, 2436, 1295], [1808, 1697, 514], [1555, 1391, 340]]
save('detection_sensitivity', det)
save('participant_detection', per)
save('vOTU_detection_groups', state)
print('Detection definitions and all 37 pairs verified.', flush=True)
rng = np.random.default_rng(20261118)
draws = 1000
target = int(x.sum(0).min())
assert target == 830
rare = []
rare_person = []
nonzero = [np.flatnonzero(x[:, j]) for j in range(74)]
for block in range(0, draws, 25):
    bsize = min(25, draws - block)
    y = np.zeros((bsize, len(tax), 74), dtype=np.uint16)
    for j, ix in enumerate(nonzero):
        draw = rng.multivariate_hypergeometric(x[ix, j], target, size=bsize, method='marginals')
        y[:, ix, j] = draw
    assert (y.sum(1) == target).all() and (y <= x[None, :, :]).all()
    for k in [1, 5, 10]:
        a = y[:, :, :37] >= k
        b = y[:, :, 37:] >= k
        for label, mask in subsets.items():
            aa = a[:, mask, :]
            bb = b[:, mask, :]
            vals = {'any_serum': bb.any(2).sum(1), 'both_anywhere': (aa.any(2) & bb.any(2)).sum(1), 'both_same_participant': (aa & bb).any(2).sum(1)}
            for z in range(bsize):
                rare.append(dict(draw=block + z, subset=label, minimum_mapped_reads=k, **{n: int(v[z]) for n, v in vals.items()}))
        shared = (a & b).sum(1)
        for z in range(bsize):
            for j, p in enumerate(participants):
                rare_person.append({'draw': block + z, 'minimum_mapped_reads': k, 'participant_id': p, 'shared_vOTUs': int(shared[z, j])})
    if block % 250 == 0:
        print('Rarefaction draws', block + bsize, '/', draws, flush=True)
rare = pd.DataFrame(rare)
rp = pd.DataFrame(rare_person)
save('rarefaction_draws', rare)
rsummary = []
for (subset, k), d in rare.groupby(['subset', 'minimum_mapped_reads'], sort=False):
    for metric in ['any_serum', 'both_anywhere', 'both_same_participant']:
        rsummary.append(dict(subset=subset, minimum_mapped_reads=k, metric=metric, target=target, draws=draws, median=float(d[metric].median()), lower_simulation_quantile=float(d[metric].quantile(0.025)), upper_simulation_quantile=float(d[metric].quantile(0.975))))
rs = pd.DataFrame(rsummary)
save('rarefaction_summary', rs)
rps = rp.groupby(['participant_id', 'minimum_mapped_reads']).shared_vOTUs.agg(median='median', mean='mean', minimum='min', maximum='max').reset_index()
save('participant_rarefaction_summary', rps)
cor = []
for k in [1, 5, 10]:
    pp = per[(per.subset == 'All retained') & (per.minimum_mapped_reads == k)].set_index('participant_id')
    for compartment in ['intestine', 'serum']:
        dd = dp[dp.compartment == compartment].set_index('participant_id').loc[participants]
        rho, pval = spearmanr(dd.R1_reads_post_host_depletion, pp.loc[participants].shared_vOTUs)
        cor.append(dict(minimum_mapped_reads=k, compartment=compartment, n=37, Spearman_rho=float(rho), two_sided_P=float(pval), interpretation='Exploratory depth association; non-significance does not establish absence of depth effects'))
save('depth_associations', pd.DataFrame(cor))
ann = read('vOTU/merged_tpm_pharokka_tax.tsv', usecols=['Contig', 'category', 'Region', 'annot', 'phrog', 'protein_group'])
assert len(ann) == 35582 and ann.Contig.nunique() == 32113
assert not (ann.groupby('Contig').category.nunique() > 1).any()
genes = ann[['Contig', 'category', 'Region', 'annot', 'phrog']].drop_duplicates('Contig').rename(columns={'Contig': 'CDS_id'})
genes['genome_id'] = genes.CDS_id.str.replace('_CDS_\\d+$', '', regex=True)
genes['retained_parent'] = genes.genome_id.isin(tax.index)
for k in [1, 5, 10]:
    m = state[state.minimum_mapped_reads == k].set_index('genome_id').detection_group
    genes[f'parent_group_{k}'] = genes.genome_id.map(m).fillna('Outside retained universe')
save('unique_CDS_annotations', genes)
amr = read('vOTU/cleaned_vOTU_reps_genes_CDS_amr.txt')
key = {s.replace('|', '_'): s for s in counts.index}
assert len(key) == len(counts)

def amr_key(v):
    m = re.fullmatch('(.+_cov_[\\d.]+)_(\\d+)ID=.*', v)
    return (m.group(1), m.group(1) + '_' + m.group(2)) if m else (None, None)
parsed = amr['Contig id'].map(amr_key)
amr['source_CDS_id'] = [p[1] for p in parsed]
amr['genome_id'] = [key.get(p[0]) for p in parsed]
amr['parent_mapping_status'] = np.where(amr.genome_id.isna(), 'Not mapped to representative ID', 'Exact normalized parent match')
amr['retained_parent'] = amr.genome_id.isin(tax.index)
amr['call_class'] = np.where(amr.Type.eq('AMR'), 'AMR-labelled', np.where(amr.Type.eq('STRESS'), 'Stress-response', 'Other'))
dedup_cols = ['source_CDS_id', 'Start', 'Stop', 'Element symbol', 'Type', 'Subtype', 'Closest reference accession', 'Method']
amr = amr.drop_duplicates(dedup_cols)
for k in [1, 5, 10]:
    m = state[state.minimum_mapped_reads == k].set_index('genome_id').detection_group
    amr[f'parent_group_{k}'] = amr.genome_id.map(m).fillna('Outside retained universe')
save('AMR_and_stress_source_calls', amr)
defense = read('vOTU/2026_manuskrypt/data_raw/vOTU_reps_defense_finder_genes.tsv')
defense['genome_id'] = defense.replicon
defense['retained_parent'] = defense.genome_id.isin(tax.index)
for k in [1, 5, 10]:
    m = state[state.minimum_mapped_reads == k].set_index('genome_id').detection_group
    defense[f'parent_group_{k}'] = defense.genome_id.map(m).fillna('Outside retained universe')
defense = defense.drop_duplicates(['replicon', 'sys_id', 'hit_id', 'gene_name'])
loci = defense.drop_duplicates(['replicon', 'sys_id'])
save('defense_gene_hits', defense)
save('defense_candidate_loci', loci)
func = []
for k in [1, 5, 10]:
    for label, frame, unit in [('AMR-labelled', amr[amr.Type.eq('AMR')], 'source calls'), ('Stress-response', amr[amr.Type.eq('STRESS')], 'source calls'), ('Defense/antidefense', loci, 'candidate loci')]:
        for scope in ['All source calls', 'Retained representatives', 'Within-person co-detected']:
            mask = np.ones(len(frame), bool) if scope == 'All source calls' else frame.retained_parent.to_numpy() if scope == 'Retained representatives' else frame[f'parent_group_{k}'].eq('Within-person co-detected').to_numpy()
            ss = frame.loc[mask]
            func.append(dict(minimum_mapped_reads=k, annotation_class=label, scope=scope, counting_unit=unit, units=len(ss), unique_parent_contigs=ss.genome_id.nunique(), unique_source_CDS=ss.source_CDS_id.nunique() if 'source_CDS_id' in ss else ss.hit_id.nunique()))
fs = pd.DataFrame(func)
save('functional_call_summary', fs)
feat = read('vOTU/figure_translocation_panel.sequence_features.tsv').drop(columns=['translocated', 'cpg_resid', 'cpg_log_oe', 'log10_len'])
assert feat.genome_id.is_unique
feat = feat.set_index('genome_id').loc[tax.index].reset_index()
assert not feat.isna().any().any()
sf = state.merge(feat, on='genome_id', validate='many_to_one')
save('sequence_features_and_groups', sf)
features = ['length_bp', 'gc_prop', 'cpg_oe', 'entropy_mono', 'orf_prop']
frows = []
for (k, label), dd in sf.groupby(['minimum_mapped_reads', 'detection_group']):
    for f in features:
        frows.append(dict(minimum_mapped_reads=k, detection_group=label, feature=f, n=len(dd), median=dd[f].median(), q25=dd[f].quantile(0.25), q75=dd[f].quantile(0.75)))
save('sequence_feature_descriptions', pd.DataFrame(frows))
phage = {}
for name in ['overlap_attrition', 'mapped_input_support', 'candidate_enrichments', 'candidate_metagenome_links', 'participant_flow', 'library_qc', 'enrichment_sensitivity', 'overlap_permutation_summary', 'depth_sensitivity', 'participant_overlap', 'metagenome_map_summary']:
    phage[name] = read('phagescan_reanalysis_20261109/review/tables/' + name + '.tsv', 'phagescan_' + name + '.tsv')
    save('phagescan_' + name, phage[name])
summary = json.loads(source('phagescan_reanalysis_20261109/review/summary.json', 'phagescan_summary.json').read_text())
oldsum = json.loads(source('phagescan_reanalysis_20261109/review/old_vs_new/summary.json', 'old_vs_new_summary.json').read_text())
assert len(phage['candidate_enrichments']) == 461
for name in ['original_call_flags.tsv', 'original_overlap_calls_trace.tsv', 'definition_sensitivity.tsv']:
    pp = source('Spectrum02548-26_revision_20261110/support/evidence/' + name)
    save('old_vs_new_' + pp.stem, pd.read_csv(pp, sep='\t'))
print('Detection, annotation and sequence tables prepared; use the current figure entrypoint for displays.')
