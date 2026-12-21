from pathlib import Path
import json, re
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests
ROOT = Path(__file__).resolve().parents[1]
INP = ROOT / 'inputs'
OUT = ROOT / 'tables'

def read(name, **kwargs):
    return pd.read_csv(INP / name, sep='\t', low_memory=False, **kwargs)

def save(name, df, index=False):
    df.to_csv(OUT / (name + '.tsv'), sep='\t', index=index)
raw = read('CDS_raw_counts.tsv', index_col=0)
cpm = read('CDS_TMM_CPM.tsv', index_col=0)
log = read('CDS_log2_CPM_plus1.tsv', index_col=0)
assert raw.index.is_unique and raw.index.equals(cpm.index) and raw.columns.equals(cpm.columns)
np.testing.assert_allclose(log, np.log2(cpm + 1), atol=1e-12)
assert (raw.to_numpy() >= 0).all() and np.array_equal(raw.to_numpy() > 0, cpm.to_numpy() > 0)
cross = read('library_crosswalk.tsv')
rename = dict(zip(cross.source_column, cross.canonical_column))
assert set(raw.columns) <= set(rename) and len(set((rename[c] for c in raw))) == 74
raw = raw.rename(columns=rename)
cpm = cpm.rename(columns=rename)
parents = read('retained_vOTU_counts.tsv', index_col=0)
tax = read('tidy_all_sequences_with_translocated.tsv').set_index('genome_id')
people = sorted((int(c.split('_')[0]) for c in parents if c.endswith('_intestine')))
assert len(people) == 37
gcols = [f'{p}_intestine' for p in people]
scols = [f'{p}_serum' for p in people]
co = pd.Series(((parents[gcols].to_numpy() >= 5) & (parents[scols].to_numpy() >= 5)).any(axis=1), index=parents.index)
assert co.sum() == 514
ann = read('merged_tpm_pharokka_tax.tsv')
ann['protein_group'] = ann.protein_group.str.strip()
groups = ann.groupby('Contig').protein_group.agg(lambda x: sorted(set(x.dropna()) - {'', 'Unknown', 'Unassigned'}))
genes = pd.DataFrame({'CDS_id': raw.index})
genes['genome_id'] = genes.CDS_id.str.replace('_CDS_\\d+$', '', regex=True)
genes['annotation_groups'] = genes.CDS_id.map(groups).map(lambda x: '; '.join(x))
genes['distinct_group_labels'] = genes.CDS_id.map(groups).str.len()
genes['protein_group'] = genes.CDS_id.map(groups).map(lambda x: x[0] if len(x) == 1 else None)
genes['retained_parent'] = genes.genome_id.isin(parents.index)

def module(label):
    if not isinstance(label, str):
        return None
    n = label.lower()
    if 'nonstructural' in n or 'non-structural' in n:
        return None
    if any((k in n for k in ['baseplate', 'wedge', 'tail pin'])):
        return 'Baseplate'
    if any((k in n for k in ['tail', 'fiber', 'sheath', 'tube', 'tape measure'])):
        return 'Tail'
    if any((k in n for k in ['capsid', 'head', 'portal'])):
        return 'Capsid'
    if any((k in n for k in ['lys', 'endolysin', 'lysozyme'])):
        return 'Lysis'
    if any((k in n for k in ['structural', 'virion'])):
        return 'Structural'
    return None
genes['category'] = genes.protein_group.map(module)
genes['A_annotation_eligible'] = genes.retained_parent & genes.category.notna() & genes.distinct_group_labels.eq(1)
save('Figure5_CDS_annotation_audit', genes)
eligible = genes.loc[genes.A_annotation_eligible].set_index('CDS_id')
observations = []
for pid in people:
    g = f'{pid}_intestine'
    s = f'{pid}_serum'
    keep = (raw.loc[eligible.index, g] >= 5).to_numpy() & (parents.loc[eligible.genome_id, g].to_numpy() >= 5)
    sub = eligible.loc[keep].copy()
    sub['sample'] = pid
    sub['intestine_value'] = cpm.loc[sub.index, g]
    sub['CDS_mucosal_reads'] = raw.loc[sub.index, g]
    sub['parent_mucosal_reads'] = parents.loc[sub.genome_id, g].to_numpy()
    sub['parent_serum_reads'] = parents.loc[sub.genome_id, s].to_numpy()
    sub['status'] = np.where(sub.parent_serum_reads >= 5, 'Both compartments', 'Mucosa only')
    sub['log10_intestine'] = np.log10(1 + sub.intestine_value)
    observations.append(sub.reset_index())
obs = pd.concat(observations, ignore_index=True)
assert not obs.duplicated(['CDS_id', 'sample']).any()
save('Figure5A_observations', obs)
med = obs.groupby(['protein_group', 'category', 'sample', 'status'], as_index=False).log10_intestine.median()
save('Figure5A_participant_medians', med)
tests = []
for group, frame in med.groupby('protein_group'):
    pivot = frame.pivot(index='sample', columns='status', values='log10_intestine').reindex(columns=['Mucosa only', 'Both compartments']).dropna()
    n = len(pivot)
    pval = np.nan
    stat = np.nan
    if n >= 2:
        delta = pivot['Both compartments'] - pivot['Mucosa only']
        if np.allclose(delta, 0):
            stat, pval = (0.0, 1.0)
        else:
            result = wilcoxon(delta, zero_method='wilcox', alternative='two-sided', method='auto')
            stat, pval = (float(result.statistic), float(result.pvalue))
    tests.append({'protein_group': group, 'n_paired': n, 'statistic': stat, 'p_raw': pval, 'median_paired_difference': float((pivot['Both compartments'] - pivot['Mucosa only']).median()) if n else np.nan})
tests = pd.DataFrame(tests)
valid = tests.p_raw.notna()
tests['p_adj'] = np.nan
tests.loc[valid, 'p_adj'] = multipletests(tests.loc[valid, 'p_raw'], method='fdr_bh')[1]
tests['stars'] = tests.p_adj.map(lambda p: '' if pd.isna(p) or p >= 0.05 else '****' if p < 0.0001 else '***' if p < 0.001 else '**' if p < 0.01 else '*')
save('Figure5A_paired_tests', tests)
order = ['Tail', 'Capsid', 'Baseplate', 'Lysis', 'Structural']
alluvial = pd.DataFrame({'category': order})
alluvial['mucosa_supported_CDS'] = alluvial.category.map(obs.drop_duplicates('CDS_id').category.value_counts()).fillna(0).astype(int)
alluvial['CDS_on_codetected_parents'] = alluvial.category.map(obs.loc[obs.status.eq('Both compartments')].drop_duplicates('CDS_id').category.value_counts()).fillna(0).astype(int)
assert alluvial.CDS_on_codetected_parents.le(alluvial.mucosa_supported_CDS).all()
save('Figure5A_alluvial_counts', alluvial)
with (INP / 'eggNOG_annotations.tsv').open() as h:
    header = next((line.rstrip('\n').lstrip('#').split('\t') for line in h if line.startswith('#query\t')))
egg = pd.read_csv(INP / 'eggNOG_annotations.tsv', sep='\t', comment='#', names=header, low_memory=False).rename(columns={'query': 'CDS_id'})
assert egg.CDS_id.is_unique
egg['genome_id'] = egg.CDS_id.str.replace('_CDS_\\d+$', '', regex=True)
egg['retained_parent'] = egg.genome_id.isin(parents.index)
egg['parent_codetected'] = egg.genome_id.map(co).fillna(False).astype(bool)
egg['pathways'] = egg.KEGG_Pathway.map(lambda v: sorted(set(re.findall('(?<!\\w)ko\\d{5}(?!\\d)', str(v)))))
save('Figure5B_annotation_coverage', egg[['CDS_id', 'genome_id', 'retained_parent', 'parent_codetected', 'KEGG_Pathway', 'COG_category']])
bp = egg.loc[egg.parent_codetected & egg.pathways.str.len().gt(0) & egg.CDS_id.isin(raw.index)].copy()
bp['ictv_family'] = bp.genome_id.map(tax.ictv_family).fillna('Unassigned')
bp['host_phylum'] = bp.genome_id.map(tax.host_phylum).fillna('Unassigned')
bp['COG_category'] = bp.COG_category.replace('-', np.nan).fillna('Unassigned')
by_gene = []
for pid in people:
    g = f'{pid}_intestine'
    ids = bp.CDS_id
    keep = (raw.loc[ids, g].to_numpy() >= 5) & (parents.loc[bp.genome_id, g].to_numpy() >= 5)
    by_gene.append(np.where(keep, cpm.loc[ids, g], 0.0))
bp['mean_mucosal_CPM'] = np.column_stack(by_gene).mean(axis=1)
bp = bp.loc[bp.mean_mucosal_CPM.gt(0)].copy()
membership = bp.explode('pathways').rename(columns={'pathways': 'KEGG_pathway'})
assert not membership.duplicated(['CDS_id', 'KEGG_pathway']).any()
save('Figure5B_CDS_pathway_membership', membership[['CDS_id', 'genome_id', 'KEGG_pathway', 'ictv_family', 'COG_category', 'host_phylum', 'mean_mucosal_CPM']])
matrix = membership.pivot_table(index='KEGG_pathway', columns='ictv_family', values='mean_mucosal_CPM', aggfunc='sum', fill_value=0).sort_index().sort_index(axis=1)
logs = np.log1p(matrix)
z = logs.sub(logs.mean(axis=1), axis=0).div(logs.std(axis=1, ddof=1).replace(0, np.nan), axis=0).fillna(0)
save('Figure5B_mean_CPM', matrix, index=True)
save('Figure5B_row_zscore', z, index=True)
ranking = matrix.sum(axis=1).rename('total_mean_mucosal_CPM').reset_index().sort_values(['total_mean_mucosal_CPM', 'KEGG_pathway'], ascending=[False, True])
ranking['displayed'] = np.arange(len(ranking)) < 20
save('Figure5B_pathway_display_selection', ranking)
mode = lambda x: sorted(x.mode().astype(str))[0]
save('Figure5B_row_metadata', membership.groupby('KEGG_pathway').COG_category.agg(mode).reset_index())
save('Figure5B_column_metadata', membership[['genome_id', 'ictv_family', 'host_phylum']].drop_duplicates().groupby('ictv_family').host_phylum.agg(mode).reset_index())
defense = read('vOTU_reps_defense_finder_genes.tsv')
assert not (defense.groupby(['replicon', 'sys_id'])[['type', 'activity']].nunique() > 1).any().any()
loci = defense.drop_duplicates(['replicon', 'sys_id']).copy()
loci['genome_id'] = loci.replicon
loci = loci.loc[loci.genome_id.map(co).fillna(False)].copy()
save('Figure5C_defense_loci', loci)
amr = read('AMR_source_calls.tsv')
normalized = {name.replace('|', '_'): name for name in parents.index}
assert len(normalized) == len(parents)

def parse(v):
    match = re.fullmatch('(.+_cov_[\\d.]+)_(\\d+)ID=.*', v)
    assert match, v
    return (normalized.get(match.group(1)), match.group(1) + '_' + match.group(2))
keys = amr['Contig id'].map(parse)
amr['genome_id'] = [x[0] for x in keys]
amr['source_CDS_id'] = [x[1] for x in keys]
dedup = ['source_CDS_id', 'Start', 'Stop', 'Element symbol', 'Type', 'Subtype', 'Closest reference accession', 'Method']
amr = amr.drop_duplicates(dedup)
amr = amr.loc[amr.Type.eq('AMR') & amr.genome_id.map(co).fillna(False)].copy()
assert len(amr) == 30 and amr.genome_id.nunique() == 28 and (len(loci) == 20) and (loci.genome_id.nunique() == 16)
save('Figure5C_AMR_source_calls', amr)
save('Figure5C_defense_activity_counts', loci.groupby('activity').size().rename('candidate_loci').reset_index())
save('Figure5C_defense_type_counts', loci.groupby(['type', 'activity']).size().rename('candidate_loci').reset_index())
save('Figure5C_AMR_subclass_counts', amr.groupby('Subclass').size().rename('source_calls').reset_index())
summary = {'CDS_total': len(raw), 'retained_CDS': int(genes.retained_parent.sum()), 'ambiguous_group_CDS': int((genes.retained_parent & genes.distinct_group_labels.gt(1)).sum()), 'A_unique_CDS': obs.CDS_id.nunique(), 'A_CDS_participant_observations': len(obs), 'A_protein_groups': obs.protein_group.nunique(), 'A_paired_tests': int(valid.sum()), 'A_significant_q_005': int(tests.p_adj.lt(0.05).sum()), 'A_alluvial_total_CDS': int(alluvial.mucosa_supported_CDS.sum()), 'A_alluvial_codetected_parent_CDS': int(alluvial.CDS_on_codetected_parents.sum()), 'B_source_annotated_CDS': len(egg), 'B_included_unique_CDS': membership.CDS_id.nunique(), 'B_CDS_pathway_memberships': len(membership), 'B_shape': list(matrix.shape), 'B_participant_denominator': 37, 'C_AMR_calls': len(amr), 'C_AMR_parents': amr.genome_id.nunique(), 'C_defense_loci': len(loci), 'C_defense_parents': loci.genome_id.nunique(), 'normalization': 'Original gene-level linear TMM CPM; one log10(1+CPM) display transform in A; linear aggregation then log1p and row z in B.', 'A_test': 'Two-sided participant-paired Wilcoxon on group/status medians; BH across eligible groups, n_paired>=2.', 'gene_detection': 'At least 5 CDS reads and at least 5 parent-vOTU mucosal reads; group by parent serum support >=5 in same participant.', 'ambiguous_annotations': 'More than one distinct protein-description group per CDS excluded from A; all exclusions counted in audit.', 'eggNOG_version_from_source_header': '2.1.12'}
(OUT / 'Figure5_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
print(json.dumps(summary, indent=2))
