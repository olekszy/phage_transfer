from pathlib import Path
from itertools import product
import json
import numpy as np
import pandas as pd
from scipy.stats import rankdata
ROOT = Path(__file__).resolve().parents[1]

def inp(name):
    return pd.read_csv(ROOT / 'inputs' / name, sep='\t', low_memory=False)

def tab(name):
    return pd.read_csv(ROOT / f'tables/{name}.tsv', sep='\t')
raw = inp('CDS_raw_counts.tsv').set_index('Contig')
cpm = inp('CDS_TMM_CPM.tsv').set_index('Contig')
cross = inp('library_crosswalk.tsv').set_index('canonical_column').source_column
assert raw.shape == cpm.shape == (32113, 74) and np.isfinite(cpm).all().all()
normalization = []
for col in raw:
    keep = raw[col] > 0
    ratios = cpm.loc[keep, col] / raw.loc[keep, col]
    np.testing.assert_allclose(ratios, ratios.iloc[0], rtol=1e-10, atol=1e-12)
    assert cpm.loc[~keep, col].eq(0).all()
    normalization.append({'source_library': col, 'linear_CPM_per_raw_read': float(ratios.iloc[0])})
pd.DataFrame(normalization).to_csv(ROOT / 'validation/CDS_linear_normalization_check.tsv', sep='\t', index=False)
parents = inp('retained_vOTU_counts.tsv').set_index('genome_id')
obs = tab('Figure5A_observations')
tests = tab('Figure5A_paired_tests')
assert len(obs) == 1196 and obs.CDS_id.nunique() == 260 and (not obs.duplicated(['CDS_id', 'sample']).any())
for r in obs.itertuples():
    g = f'{r.sample}_intestine'
    s = f'{r.sample}_serum'
    original = cross.loc[g]
    assert r.CDS_id.rsplit('_CDS_', 1)[0] == r.genome_id
    assert raw.loc[r.CDS_id, original] >= 5 and parents.loc[r.genome_id, g] >= 5
    np.testing.assert_allclose([r.intestine_value, r.log10_intestine], [cpm.loc[r.CDS_id, original], np.log10(1 + cpm.loc[r.CDS_id, original])], atol=1e-12)
    assert r.status == ('Both compartments' if parents.loc[r.genome_id, s] >= 5 else 'Mucosa only')
    assert r.CDS_mucosal_reads == raw.loc[r.CDS_id, original]
for row in tests.loc[tests.p_raw.notna()].itertuples():
    sub = obs.loc[obs.protein_group.eq(row.protein_group)]
    pairs = sub.pivot_table(index='sample', columns='status', values='log10_intestine', aggfunc='median').dropna()
    delta = pairs['Both compartments'] - pairs['Mucosa only']
    delta = delta[delta != 0]
    ranks = rankdata(abs(delta))
    observed = float(ranks[delta > 0].sum())
    total = ranks.sum()
    distribution = np.array([ranks @ np.array(signs) for signs in product([0, 1], repeat=len(delta))])
    exact_p = min(1.0, 2 * min(float((distribution <= observed).mean()), float((distribution >= observed).mean())))
    assert len(pairs) == row.n_paired
    np.testing.assert_allclose([row.p_raw, row.statistic], [exact_p, min(observed, total - observed)], atol=1e-12)
valid = tests.loc[tests.p_raw.notna()].sort_values('p_raw')
n = len(valid)
expected = np.minimum.accumulate((valid.p_raw.to_numpy() * n / np.arange(1, n + 1))[::-1])[::-1].clip(max=1)
np.testing.assert_allclose(valid.p_adj, expected, atol=1e-12)
alluvial = tab('Figure5A_alluvial_counts').set_index('category')
for category, row in alluvial.iterrows():
    sub = obs.loc[obs.category.eq(category)]
    assert sub.CDS_id.nunique() == row.mucosa_supported_CDS
    assert sub.loc[sub.status.eq('Both compartments')].CDS_id.nunique() == row.CDS_on_codetected_parents
membership = tab('Figure5B_CDS_pathway_membership')
genes = membership.drop_duplicates('CDS_id')
assert len(membership) == 3106 and len(genes) == 991 and (not membership.duplicated(['CDS_id', 'KEGG_pathway']).any())
people = sorted((int(c.split('_')[0]) for c in parents if c.endswith('_intestine')))
for r in genes.itertuples():
    values = []
    for pid in people:
        col = f'{pid}_intestine'
        src = cross.loc[col]
        values.append(float(cpm.loc[r.CDS_id, src]) if raw.loc[r.CDS_id, src] >= 5 and parents.loc[r.genome_id, col] >= 5 else 0.0)
    np.testing.assert_allclose(r.mean_mucosal_CPM, np.mean(values), atol=1e-10)
matrix = tab('Figure5B_mean_CPM').set_index('KEGG_pathway')
independent = pd.DataFrame(0.0, index=matrix.index, columns=matrix.columns)
for r in membership.itertuples():
    independent.loc[r.KEGG_pathway, r.ictv_family] += r.mean_mucosal_CPM
np.testing.assert_allclose(matrix, independent, atol=1e-09)
values = np.log1p(independent.to_numpy())
z = (values - values.mean(axis=1, keepdims=True)) / values.std(axis=1, ddof=1, keepdims=True)
np.testing.assert_allclose(tab('Figure5B_row_zscore').set_index('KEGG_pathway'), z, atol=1e-12)
selection = tab('Figure5B_pathway_display_selection').set_index('KEGG_pathway')
assert selection.displayed.sum() == 20 and set(selection.index[selection.displayed]) == set(independent.sum(axis=1).nlargest(20).index)
loci = tab('Figure5C_defense_loci')
amr = tab('Figure5C_AMR_source_calls')
assert len(loci) == 20 and (not loci.duplicated(['replicon', 'sys_id']).any())
assert len(amr) == 30 and amr.Type.eq('AMR').all() and (not amr.duplicated(['source_CDS_id', 'Start', 'Stop', 'Element symbol', 'Type', 'Subtype', 'Closest reference accession', 'Method']).any())
assert loci.groupby('activity').size().to_dict() == {'Antidefense': 4, 'Defense': 16}
for frame in [loci, amr]:
    for gid in frame.genome_id:
        assert any((parents.loc[gid, f'{pid}_intestine'] >= 5 and parents.loc[gid, f'{pid}_serum'] >= 5 for pid in people))
report = {'status': 'PASS', '74_linear_CPM_normalization_factors_constant_per_library': True, 'A_all_1196_observations_verified_against_raw_and_linear_inputs': True, 'A_three_paired_tests_verified_by_exact_sign_enumeration': True, 'A_BH_independently_recalculated': True, 'A_unique_CDS_alluvial_counts_verified': True, 'B_all_991_gene_means_recomputed_from_37_libraries': True, 'B_all_3106_memberships_aggregated_independently': True, 'B_log_then_sample_SD_zscores_verified': True, 'B_top20_selection_verified': True, 'C_20_loci_and_30_AMR_calls_unique_and_co_detected': True}
(ROOT / 'validation/Figure5_independent_checks.json').write_text(json.dumps(report, indent=2) + '\n')
print(json.dumps(report, indent=2))
