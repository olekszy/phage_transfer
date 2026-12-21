import hashlib
import json
import numpy as np
import pandas as pd
from scipy.stats import t, spearmanr

def validate_conditional(ROOT, called, people, totals):

    def read(name):
        return pd.read_csv(ROOT / f'tables/{name}.tsv', sep='\t')

    def sha(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()
    for name, digest in json.loads((ROOT / 'inputs/previous_corrected_table_hashes.json').read_text()).items():
        assert sha(ROOT / 'tables' / name) == digest, ('Unchanged table differs', name)
    for record in json.loads((ROOT / 'validation/full_data_reference.json').read_text()):
        assert sha(ROOT / record['file']) == record['sha256'], record['file']
    full = read('Figure6D_full_data_observations')
    previous = pd.read_csv(ROOT / 'reference/full_data/observations.tsv', sep='\t')
    positive = read('Figure6D_positive_observations')
    zeros = read('Figure6D_zero_score_observations')
    selection = read('Figure6D_observation_selection')
    support = read('Figure6D_positive_category_support')
    key = ['category_axis', 'category', 'participant_id']
    ordered = lambda frame: frame.sort_values(key).reset_index(drop=True)
    pd.testing.assert_frame_equal(ordered(full), ordered(previous), check_dtype=False, check_exact=True)
    pd.testing.assert_frame_equal(ordered(positive), ordered(full.loc[full.igg_enrichment_score.gt(0)]), check_dtype=False, check_exact=True)
    pd.testing.assert_frame_equal(ordered(zeros), ordered(full.loc[full.igg_enrichment_score.eq(0)]), check_dtype=False, check_exact=True)
    combined = pd.concat([positive, zeros])
    assert not combined.duplicated(key).any() and len(combined) == len(full) == 1710
    pd.testing.assert_frame_equal(ordered(combined), ordered(full), check_dtype=False, check_exact=True)
    assert len(positive) == 377 and len(zeros) == 1333
    assert positive.igg_enrichment_score.gt(0).all() and zeros.igg_enrichment_score.eq(0).all()
    assert selection.plotted.eq(selection.igg_enrichment_score.gt(0)).all()
    assert set(map(tuple, selection.loc[selection.plotted, key].to_numpy())) == set(map(tuple, positive[key].to_numpy()))
    assert set(full.participant_id) == set(people) and len(people) == 30
    assert set(positive.participant_id) == set(people) - {150}
    models = read('Figure6D_conditional_model_statistics').set_index('category_axis')
    audited = []
    specifications = [('phage_host_norm2', 44, 184, 1136, 14, 30), ('phage_predicted_lifecycle', 2, 57, 3, 0, 2), ('protein_predicted_label', 11, 136, 194, 1, 10)]
    for axis, k, n, zero_n, singletons, variable_categories in specifications:
        obs = read(f'Figure6D_{axis}_positive_observations')
        original = full.loc[full.category_axis.eq(axis)]
        record = models.loc[axis]
        assert len(obs) == n and obs.category.nunique() == k
        assert set(obs.category) == set(original.category)
        assert set(obs.participant_id) == set(people) - {150}
        assert obs.igg_enrichment_score.gt(0).all() and (not obs.duplicated(['participant_id', 'category']).any())
        pd.testing.assert_frame_equal(ordered(obs), ordered(original.loc[original.igg_enrichment_score.gt(0)]), check_dtype=False, check_exact=True)
        assert record.observations == n and record.participants == 29 and (record.full_data_participants == 30)
        assert record.zeros_not_plotted == zero_n and record.full_data_observations == n + zero_n == 30 * k
        assert record.cluster_df == 28 and record.participant_bootstraps == 0
        assert record.zero_score_observations == record.zero_candidate_observations == 0
        assert record.singleton_positive_categories == singletons and record.categories_with_positive_score_variation == variable_categories
        ss = support.loc[support.category_axis.eq(axis)].set_index('category')
        assert ss.positive_observations.to_dict() == obs.groupby('category').size().to_dict()
        assert ss.unique_scores.to_dict() == obs.groupby('category').igg_enrichment_score.nunique().to_dict()
        member = read(f'Figure6D_{axis}_vOTU_membership')
        assert not member.duplicated(['vOTU_id', axis]).any()
        contributions = read(f'Figure6D_{axis}_score_contributions')
        keys = ['peptide_group', 'participant_id', axis]
        expected = called.loc[called[axis].isin(obs.category)]
        assert not contributions.duplicated(keys).any()
        assert set(map(tuple, contributions[keys].to_numpy())) == set(map(tuple, expected[keys].to_numpy()))
        for value, rows in obs.groupby('category'):
            abundance, candidates = totals(axis, value)
            score = called.loc[called[axis].eq(value)].groupby('participant_id').independent_score.sum().reindex(people, fill_value=0)
            for row in rows.itertuples():
                np.testing.assert_allclose([row.mucosa_CPM, row.serum_CPM, row.candidate_groups], [abundance[f'{row.participant_id}_intestine'], abundance[f'{row.participant_id}_serum'], candidates.loc[row.participant_id]])
                np.testing.assert_allclose(row.igg_enrichment_score, score.loc[row.participant_id], rtol=1e-07)
        np.testing.assert_allclose(obs.relative_abundance_contrast, np.log2((obs.mucosa_CPM + 1) / (obs.serum_CPM + 1)), atol=1e-12)
        category_design = pd.get_dummies(obs.category, dtype=float).to_numpy()
        x = obs.igg_enrichment_score.to_numpy()
        y = obs.relative_abundance_contrast.to_numpy()
        A = np.column_stack([category_design, x])
        coefficients, _, rank, _ = np.linalg.lstsq(A, y, rcond=None)
        assert rank == k + 1
        residual = y - A @ coefficients
        bread = np.linalg.inv(A.T @ A)
        participant = obs.participant_id.to_numpy()
        cluster_scores = np.array([A[participant == pid].T @ residual[participant == pid] for pid in sorted(set(participant))])
        g = len(cluster_scores)
        covariance = bread @ (cluster_scores.T @ cluster_scores) @ bread * g / (g - 1) * (n - 1) / (n - k - 1)
        beta = float(coefficients[-1])
        se = float(np.sqrt(covariance[-1, -1]))
        p = float(2 * t.sf(abs(beta / se), g - 1))
        rho = float(spearmanr(x, y).statistic)
        np.testing.assert_allclose([beta, se, p, rho, coefficients[:-1].mean()], [record.beta_category_adjusted, record.participant_cluster_SE, record.participant_cluster_t_p, record.spearman_rho_descriptive, record.marginal_intercept], atol=1e-10)
        trend = read(f'Figure6D_{axis}_conditional_trend')
        assert trend.igg_enrichment_score.min() == x.min() and trend.igg_enrichment_score.max() == x.max()
        L = np.full((len(trend), k + 1), 1 / k)
        L[:, -1] = trend.igg_enrichment_score.to_numpy()
        fitted = L @ coefficients
        variance = np.einsum('ij,jk,ik->i', L, covariance, L)
        assert np.isfinite(variance).all() and variance.min() >= -1e-10
        mean_se = np.sqrt(np.maximum(variance, 0))
        critical = t.ppf(0.975, 28)
        np.testing.assert_allclose(trend.fitted, fitted, atol=1e-09)
        np.testing.assert_allclose(trend.cluster_mean_SE, mean_se, atol=1e-09)
        np.testing.assert_allclose(trend.ci_lower, fitted - critical * mean_se, atol=1e-09)
        np.testing.assert_allclose(trend.ci_upper, fitted + critical * mean_se, atol=1e-09)
        assert trend.ci_lower.le(trend.fitted).all() and trend.fitted.le(trend.ci_upper).all()
        audited.append({'category': axis, 'positive_observations': n, 'omitted_zeros': zero_n, 'participants': g, 'categories': k, 'singleton_categories': singletons, 'beta': beta, 'independent_cluster_SE': se, 'p': p, 'q': float(record.BH_q_three_panels), 'independent_mean_band_verified': True})
    pvalues = models.participant_cluster_t_p.to_numpy()
    order = np.argsort(pvalues)
    q = np.minimum.accumulate((pvalues[order] * 3 / np.arange(1, 4))[::-1])[::-1].clip(0, 1)
    np.testing.assert_allclose(models.BH_q_three_panels.to_numpy()[order], q)
    return (models, audited)
