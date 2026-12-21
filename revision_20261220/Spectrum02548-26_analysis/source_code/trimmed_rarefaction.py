from pathlib import Path
import os, json, hashlib
ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / 'support/mplconfig'))
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from openpyxl import load_workbook
from openpyxl.utils.dataframe import dataframe_to_rows

def read(n):
    return pd.read_csv(ROOT / 'tables' / (n + '.tsv'), sep='\t')

def save(n, x):
    x.to_csv(ROOT / 'tables' / (n + '.tsv'), sep='\t', index=False)

def dump(p, x):
    p.write_text(json.dumps(x, indent=2, default=lambda v: v.item() if hasattr(v, 'item') else str(v)) + '\n')
counts = read('retained_vOTU_counts').set_index('genome_id')
depth = read('library_depth_and_crosswalk')
tax = read('retained_vOTU_taxonomy').set_index('genome_id').loc[counts.index]
subjects = sorted((int(c.split('_')[0]) for c in counts if c.endswith('_intestine')))
assert len(subjects) == 37 and counts.shape == (4929, 74) and counts.index.is_unique
assert counts.notna().all().all() and counts.ge(0).all().all() and np.equal(counts, np.floor(counts)).all().all()
pair_depth = depth.pivot(index='participant_id', columns='compartment', values='mapped_observations_retained')
pair_depth['pair_minimum'] = pair_depth.min(axis=1)
rank = pair_depth.reset_index().sort_values(['pair_minimum', 'participant_id']).reset_index(drop=True)
rank['depth_rank'] = np.arange(1, 38)
for r in depth.itertuples():
    assert counts[f'{r.participant_id}_{r.compartment}'].sum() == r.mapped_observations_retained
subsets = {'All retained': np.ones(len(counts), bool), 'Excluding Microviridae/Tubulavirales': ~(tax.ictv_family.eq('Microviridae') | tax.ictv_order.eq('Tubulavirales')).values, 'Caudoviricetes-assigned': tax.ictv_class.eq('Caudoviricetes').values}
cohorts = []
baselines = []
draw_frames = []
person_rows = []
scenarios = []

def endpoints(a, b):
    return {'any_serum': b.any(-1).sum(-1), 'both_anywhere': (a.any(-1) & b.any(-1)).sum(-1), 'both_same_participant': (a & b).any(-1).sum(-1), 'mean_shared_per_participant': (a & b).sum(-2).mean(-1), 'median_shared_per_participant': np.median((a & b).sum(-2), axis=-1)}
for removed, expected_target in zip([0, 1, 2, 3, 5], [830, 1152, 11123, 18792, 19914]):
    ids = sorted(rank.iloc[removed:].participant_id.astype(int).tolist())
    n = len(ids)
    floor = int(rank.iloc[removed:].pair_minimum.min())
    assert floor == expected_target
    included = rank.copy()
    included['excluded_pairs'] = removed
    included['included'] = included.participant_id.isin(ids)
    included['retained_pairs'] = n
    included['higher_target'] = floor
    cohorts.append(included)
    x = counts[[f'{p}_{c}' for c in ['intestine', 'serum'] for p in ids]].to_numpy(dtype=np.int64)
    for sub, mask in subsets.items():
        for threshold in [1, 5, 10]:
            m = endpoints(x[mask, :n] >= threshold, x[mask, n:] >= threshold)
            baselines.append(dict(excluded_pairs=removed, retained_pairs=n, subset=sub, minimum_mapped_reads=threshold, **m))
    for target in sorted(set([830, floor])):
        legacy = removed == 0 and target == 830
        rng = np.random.default_rng(20261118 if legacy else np.random.SeedSequence([20261118, removed, target]))
        seed = [20261118] if legacy else [20261118, removed, target]
        scenarios.append(dict(excluded_pairs=removed, retained_pairs=n, target=target, draws=1000, seed_entropy=seed, legacy_stream=legacy, included_participants=ids))
        person_data = {(sub, t): [] for sub in subsets for t in [1, 5, 10]}
        nz = [np.flatnonzero(x[:, j]) for j in range(2 * n)]
        for block in range(0, 1000, 25):
            y = np.zeros((25, len(counts), 2 * n), dtype=np.uint32)
            for j, ix in enumerate(nz):
                y[:, ix, j] = rng.multivariate_hypergeometric(x[ix, j], target, size=25, method='marginals')
            assert (y.sum(1) == target).all() and (y <= x[None, :, :]).all()
            for threshold in [1, 5, 10]:
                a = y[:, :, :n] >= threshold
                b = y[:, :, n:] >= threshold
                for sub, mask in subsets.items():
                    aa = a[:, mask, :]
                    bb = b[:, mask, :]
                    metrics = endpoints(aa, bb)
                    frame = pd.DataFrame(dict(draw=np.arange(block, block + 25), **metrics))
                    frame['excluded_pairs'] = removed
                    frame['retained_pairs'] = n
                    frame['target'] = target
                    frame['subset'] = sub
                    frame['minimum_mapped_reads'] = threshold
                    draw_frames.append(frame)
                    person_data[sub, threshold].append((aa & bb).sum(1))
            if block in [0, 250, 500, 750]:
                print(f'Excluded {removed}; target {target}: {block + 25}/1000 draws', flush=True)
        for (sub, threshold), chunks in person_data.items():
            a = np.concatenate(chunks)
            for j, p in enumerate(ids):
                v = a[:, j]
                person_rows.append(dict(excluded_pairs=removed, retained_pairs=n, target=target, subset=sub, minimum_mapped_reads=threshold, participant_id=p, mean=v.mean(), median=np.median(v), lower_simulation_quantile=np.quantile(v, 0.025), upper_simulation_quantile=np.quantile(v, 0.975)))
draws = pd.concat(draw_frames, ignore_index=True)
base = pd.DataFrame(baselines)
cohort = pd.concat(cohorts, ignore_index=True)
assert base[(base.subset == 'All retained') & (base.minimum_mapped_reads == 5)].both_same_participant.tolist() == [514, 514, 514, 512, 509]
old = read('rarefaction_draws')
fresh = draws[(draws.excluded_pairs == 0) & (draws.target == 830)]
m = fresh.merge(old, on=['draw', 'subset', 'minimum_mapped_reads'], suffixes=('_new', '_old'), validate='one_to_one')
for metric in ['any_serum', 'both_anywhere', 'both_same_participant']:
    assert np.array_equal(m[metric + '_new'], m[metric + '_old'])
summary = []
for keys, d in draws.groupby(['excluded_pairs', 'retained_pairs', 'target', 'subset', 'minimum_mapped_reads'], sort=False):
    for metric in ['any_serum', 'both_anywhere', 'both_same_participant', 'mean_shared_per_participant', 'median_shared_per_participant']:
        summary.append(dict(zip(['excluded_pairs', 'retained_pairs', 'target', 'subset', 'minimum_mapped_reads'], keys), metric=metric, draws=1000, median=d[metric].median(), mean=d[metric].mean(), lower_simulation_quantile=d[metric].quantile(0.025), upper_simulation_quantile=d[metric].quantile(0.975)))
summary = pd.DataFrame(summary)
persons = pd.DataFrame(person_rows)
save('trimmed_pair_cohorts', cohort)
save('trimmed_detection_baselines', base)
save('trimmed_rarefaction_summary', summary)
save('trimmed_participant_summary', persons)
draws.to_csv(ROOT / 'tables/trimmed_rarefaction_draws.tsv.gz', sep='\t', index=False, compression={'method': 'gzip', 'mtime': 0})
qcs = depth.groupby('compartment').R1_reads_post_host_depletion.agg(libraries='count', minimum='min', median='median', mean='mean', maximum='max').reset_index()
qcs['unit'] = 'Post-host-depletion R1 observations; complete surviving pairs not independently verified'
save('sequencing_QC_summary', qcs)
qcc = pd.DataFrame({'check': ['R1 files with parsed seqkit counts', 'Libraries with depth and matched internal key', 'Participants with both compartments', 'Missing depth values', 'Duplicate participant-compartment records', 'Retained mapped totals agreeing with source counts'], 'observed': [74, 74, 37, int(depth.R1_reads_post_host_depletion.isna().sum()), int(depth.duplicated(['participant_id', 'compartment']).sum()), 74], 'expected': [74, 74, 37, 0, 0, 74]})
assert qcc.observed.equals(qcc.expected)
save('sequencing_QC_checks', qcc)
print('Paired-depth sensitivity tables and complete draws prepared.')
