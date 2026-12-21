"""Corrected Figure 6 inputs, preserving the original four-panel scientific structure.

A uses cohort-wide protein-description groups in the 30 matched participants.
B uses shared protein-description annotations; C and D use predicted categories.
D uses an IgG-associated peptide enrichment score: sum of log2 conservative
fold enrichment over qualifying peptide groups per participant/category.
Categories retain the preceding cohort-level candidate-presence filter.
The new D plots and models use strictly positive scores only (29 participants).
Full-data observations, including all 30 people and zeros, remain available.
It is exploratory, not sequence-specific recognition or a transport-rate estimate.
"""
from pathlib import Path
import ast
import json
import re
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import spearmanr, t
from statsmodels.stats.multitest import multipletests

ROOT=Path(__file__).resolve().parents[1]
INP=ROOT/'inputs'; OUT=ROOT/'tables'; OUT.mkdir(exist_ok=True)
SEED=20261120
MIN_READS=5
PSEUDOCOUNT_CPM=1.0
CATEGORY_COLS=['phage_host_norm2','phage_predicted_lifecycle','protein_predicted_label']

def save(name,d,index=False):d.to_csv(OUT/f'{name}.tsv',sep='\t',index=index)
def dump(name,data):(OUT/f'{name}.json').write_text(json.dumps(data,indent=2,ensure_ascii=False,default=lambda x:x.item() if hasattr(x,'item') else str(x))+'\n')
def valid_category(x):
    return pd.notna(x) and not re.fullmatch(r'\d+(?:\.\d+)?', str(x).strip()) and str(x).strip().lower() not in {'','na','nan','none','unknown','unassigned','ambiguous','-'}

flow=pd.read_csv(INP/'phagescan_participant_flow.tsv',sep='\t')
subjects=sorted(flow.participant_id.astype(int).tolist())
assert len(subjects)==len(set(subjects))==30
calls=pd.read_csv(INP/'phagescan_candidate_enrichments.tsv',sep='\t')
assert len(calls)==461 and calls.peptide_group.nunique()==264
assert not calls.duplicated(['peptide_group','participant_id']).any()
assert calls.candidate_both_batches.all()
assert calls[['nonP_fragments','P_fragments']].ge(5).all().all()
assert calls[['minimum_fold_vs_genomed','minimum_fold_vs_PS3']].ge(5).all().all()
assert calls.participant_id.nunique()==29
# Both batch-specific folds already use the minimum across the two IP
# replicates. Taking their minimum gives the minimum of all four comparisons.
calls['conservative_fold_enrichment']=calls[['minimum_fold_vs_genomed','minimum_fold_vs_PS3']].min(axis=1)
assert np.isfinite(calls.conservative_fold_enrichment).all() and calls.conservative_fold_enrichment.ge(5).all()
calls['log2_enrichment_contribution']=np.log2(calls.conservative_fold_enrichment)
save('IgG_candidate_enrichment_contributions',calls)

raw=pd.read_csv(INP/'retained_vOTU_counts.tsv',sep='\t').set_index('genome_id')
cpm=pd.read_csv(INP/'source_TMM_CPM.tsv',sep='\t').set_index('Contig')
crosswalk=pd.read_csv(INP/'library_depth_and_crosswalk.tsv',sep='\t')
canonical={}
for pid in subjects:
    for tissue in ['intestine','serum']:
        pattern=rf'^{pid}{"S" if tissue=="serum" else ""}_S\d+(?:_L\d+)?\.sorted Read Count$'
        found=[c for c in cpm if re.match(pattern,c)]
        assert len(found)==1,(pid,tissue,found)
        canonical[f'{pid}_{tissue}']=found[0]
cpm=cpm.loc[raw.index,list(canonical.values())].copy()
cpm.columns=list(canonical)
assert cpm.index.is_unique and np.isfinite(cpm.to_numpy()).all() and (cpm.to_numpy()>=0).all()
assert np.array_equal(cpm.to_numpy()>0,raw[cpm.columns].to_numpy()>0)
# The detection gate uses raw reads, never normalized abundance.
cpm5=cpm.where(raw[cpm.columns]>=MIN_READS,0.0)
save('canonical_TMM_CPM',cpm.reset_index())
save('canonical_TMM_CPM_at_5_reads',cpm5.reset_index())
save('participant_order',pd.DataFrame({'participant_id':subjects}))

groups=pd.read_csv(INP/'peptide_groups.tsv',sep='\t')
metadata=pd.read_csv(INP/'peptide_metadata.tsv',sep='\t')
assert metadata.olgnname.is_unique
aliases=groups[['peptide_group','peptide_ids']].assign(olgnname=lambda d:d.peptide_ids.str.split(';')).explode('olgnname')
alias_metadata=aliases.merge(metadata,on='olgnname',how='left',validate='many_to_one')
fields=['protein_description','protein_predicted_label','phage_host_norm2','phage_predicted_lifecycle','phage_taxonomy']
def unambiguous(values):
    unique=sorted(set(str(v).strip() for v in values if pd.notna(v) and str(v).strip()))
    return unique[0] if len(unique)==1 else ('Ambiguous' if len(unique)>1 else np.nan)
annotation=alias_metadata.groupby('peptide_group',sort=True)[fields].agg(unambiguous).reset_index()
annotation['protein_group']=annotation.protein_description.str.split('[',n=1,regex=False).str[0].str.strip()
# Original taxonomy parsing routine; no online taxonomy substitution.
path=ROOT/'source_code/originals/notebook_cell_113.py'
tree=ast.parse(path.read_text());tree.body=[n for n in tree.body if isinstance(n,(ast.Import,ast.ImportFrom,ast.FunctionDef))]
ns={};exec(compile(tree,str(path),'exec'),ns)
annotation=ns['tidy_phage_taxonomy'](annotation)
save('sequence_group_annotations',annotation)

align=pd.read_csv(INP/'peptide_metagenome_alignment_audit.tsv.gz',sep='\t')
align=align.loc[align.retained_vOTU & align.vOTU_id.isin(raw.index)].copy()
edges=align[['peptide_group','vOTU_id']].drop_duplicates()
assert edges.peptide_group.nunique()==1904 and edges.vOTU_id.nunique()==326
save('sequence_group_vOTU_edges',edges)

# A: restore the original protein-description counting unit. Retain the
# sequence-group sets as a separate coverage audit, not the plotted Venn.
gcols=[f'{p}_intestine' for p in subjects];scols=[f'{p}_serum' for p in subjects]
parent_g=raw[gcols].ge(MIN_READS).any(axis=1)
parent_s=raw[scols].ge(MIN_READS).any(axis=1)
eg=edges.assign(gut=edges.vOTU_id.map(parent_g),serum=edges.vOTU_id.map(parent_s))
sets={'original_intestine':set(eg.loc[eg.gut,'peptide_group']),
      'phagescan_data':set(calls.peptide_group),
      'original_serum':set(eg.loc[eg.serum,'peptide_group'])}
universe=sorted(set.union(*sets.values()))
venn=pd.DataFrame({name:[int(g in values) for g in universe] for name,values in sets.items()},index=universe)
venn.index.name='peptide_group';save('audit_sequence_group_sets',venn,index=True)
annotated=annotation.set_index('peptide_group')
protein_sets={};coverage_rows=[];member_rows=[];missing_rows=[]
for name,values in sets.items():
    labels=annotated.loc[sorted(values),'protein_group']
    valid=labels.map(valid_category)
    protein_sets[name]=set(labels[valid])
    coverage_rows.append({'set':name,'sequence_groups':len(values),
        'with_protein_description':int(valid.sum()),'without_protein_description':int((~valid).sum()),
        'protein_description_groups':len(protein_sets[name])})
    for group,label in labels[valid].items():
        member_rows.append({'set':name,'peptide_group':group,'protein_group':label})
    for group in labels.index[~valid]:
        missing_rows.append({'set':name,'peptide_group':group,'reason':'Missing or invalid protein description'})
protein_universe=sorted(set.union(*protein_sets.values()))
protein_venn=pd.DataFrame({name:[int(g in values) for g in protein_universe]
    for name,values in protein_sets.items()},index=protein_universe)
protein_venn.index.name='protein_group'
assert protein_venn.sum().to_dict()=={'original_intestine':152,'phagescan_data':98,'original_serum':101}
assert protein_venn.eq(1).all(axis=1).sum()==31
save('Figure6A_protein_description_sets',protein_venn,index=True)
save('Figure6A_annotation_coverage',pd.DataFrame(coverage_rows))
save('Figure6A_sequence_to_protein_description',pd.DataFrame(member_rows))
save('Figure6A_missing_protein_description',pd.DataFrame(missing_rows))

# Candidate-linked participant-matched DNA overlap remains a separate endpoint.
links=calls[['peptide_group','participant_id']].merge(edges,on='peptide_group',how='inner')
links['mucosa_reads']=[raw.loc[v,f'{p}_intestine'] for v,p in zip(links.vOTU_id,links.participant_id)]
links['serum_reads']=[raw.loc[v,f'{p}_serum'] for v,p in zip(links.vOTU_id,links.participant_id)]
assert len(links)==2 and ((links.mucosa_reads>=5)&(links.serum_reads>=5)).sum()==0
save('exact_candidate_metagenome_links',links)

mapped=edges.merge(annotation,on='peptide_group',how='left',validate='many_to_one')
called=calls.merge(annotation,on='peptide_group',how='left',validate='many_to_one')
save('IgG_candidate_enrichment_annotated',called)
candidate_wide=(calls.assign(candidate=1).pivot(index='peptide_group',columns='participant_id',values='candidate')
                .reindex(columns=subjects).fillna(0).astype(int))
candidate_wide.columns=candidate_wide.columns.astype(str)
candidate_table=annotation.merge(candidate_wide,left_on='peptide_group',right_index=True,how='right',validate='one_to_one')
save('corrected_candidate_matrix',candidate_table)

def category_matrices(category, edge_table=mapped):
    membership=edge_table.loc[edge_table[category].map(valid_category),['vOTU_id',category]].drop_duplicates()
    # Base universe: every annotated category with DNA support. D then applies
    # its explicit cohort-level candidate-presence filter; B/C are unchanged.
    membership=membership[membership.vOTU_id.map((raw[gcols+scols]>=MIN_READS).any(axis=1))]
    counts=(membership.merge(cpm5,left_on='vOTU_id',right_index=True,validate='many_to_one')
            .groupby(category,sort=True)[cpm5.columns].sum())
    cand=called.loc[called[category].map(valid_category)].drop_duplicates(['peptide_group','participant_id',category])
    x=(cand.groupby([category,'participant_id']).size().unstack(fill_value=0)
       .reindex(index=counts.index,columns=subjects,fill_value=0))
    x=x.fillna(0).astype(int)
    gut=counts[gcols].copy();gut.columns=subjects
    serum=counts[scols].copy();serum.columns=subjects
    return membership,counts,x,gut,serum

# B: retain the original protein-description scatter. One point is an annotated
# protein-description group shared by detected DNA and corrected candidates.
member,counts,x,gut,serum=category_matrices('protein_group')
keep=x.sum(axis=1)>0
b=pd.DataFrame({'protein_group':counts.index,
    'mean_intestine':np.log10(gut+1).mean(axis=1).to_numpy(),
    'mean_serum':np.log10(serum+1).mean(axis=1).to_numpy(),
    'mean_immunogenicity':x.mean(axis=1).to_numpy(),
    'total_immunogenicity':x.sum(axis=1).to_numpy(),
    'total_immunogenicity_log10':np.log10(x.sum(axis=1)+1).to_numpy()})
b=b.loc[keep.to_numpy()].copy();assert len(b)>=3
save('Figure6B_protein_group_scatter',b)

# C: unique candidate group-participant counts, not raw IP reads. Missing
# annotations have an explicit Unassigned category so all 461 calls are retained.
heatmaps={};raw_heatmaps={}
for target in ['phage_predicted_lifecycle','Family']:
    cc=called.copy()
    for col in ['protein_predicted_label',target]:
        cc[col]=cc[col].where(cc[col].map(valid_category),'Unassigned')
    cc=cc.drop_duplicates(['peptide_group','participant_id','protein_predicted_label',target])
    mat=cc.groupby(['protein_predicted_label',target]).size().unstack(fill_value=0)
    assert mat.to_numpy().sum()==461
    transformed=np.log1p(mat.astype(float))
    # Match the original clustermap function's sample-SD row-z transformation.
    sd=transformed.std(axis=1,ddof=1).replace(0,np.nan)
    z=transformed.sub(transformed.mean(axis=1),axis=0).div(sd,axis=0).fillna(0)
    raw_heatmaps[target]=mat;heatmaps[target]=z
    save(f'Figure6C_{target}_counts',mat,index=True)
    save(f'Figure6C_{target}_row_zscore',z,index=True)

# D: positive-score conditional fits. Keep the preceding full observations and
# omitted zero rows separately. Do not change any score, category or response.
# Trend bands use the participant-clustered covariance and t(G-1), not a
# participant bootstrap that can lose singleton positive-score categories.
stats=[];observations=[];selections=[];excluded_observations=[];filter_summaries=[]
full_observations=[];omitted_zeros=[];observation_selection=[];positive_support=[]
for category in CATEGORY_COLS:
    member,counts,x,gut,serum=category_matrices(category)
    categories=counts.index.tolist();K=len(categories)
    contributions=called.loc[called[category].isin(categories)].drop_duplicates(['peptide_group','participant_id',category])
    score=(contributions.groupby([category,'participant_id']).log2_enrichment_contribution.sum()
        .unstack(fill_value=0).reindex(index=categories,columns=subjects,fill_value=0).fillna(0))
    assert (score.to_numpy()>=0).all() and np.array_equal(score.to_numpy()==0,x.to_numpy()==0)
    # Keep a category iff at least one participant has a qualifying candidate.
    # This rule uses the predictor alone, never the DNA contrast or a P value.
    selected=score.gt(0).any(axis=1)
    selection=pd.DataFrame({'category_axis':category,'category':categories,
        'participants_with_positive_score':score.gt(0).sum(axis=1).to_numpy(),
        'total_enrichment_score':score.sum(axis=1).to_numpy(),
        'retained':selected.to_numpy()})
    selection['reason']=np.where(selection.retained,'At least one qualifying candidate in cohort',
                                'No qualifying candidate in any participant')
    selections.append(selection)
    excluded_categories=score.index[~selected].tolist()
    if excluded_categories:
        excluded_observations.append(pd.DataFrame({'participant_id':np.repeat(subjects,len(excluded_categories)),
            'category':np.tile(excluded_categories,30),'candidate_groups':x.loc[~selected].T.to_numpy().ravel(),
            'igg_enrichment_score':score.loc[~selected].T.to_numpy().ravel(),
            'relative_abundance_contrast':np.log2((gut.loc[~selected].T.to_numpy()+PSEUDOCOUNT_CPM)/(serum.loc[~selected].T.to_numpy()+PSEUDOCOUNT_CPM)).ravel(),
            'mucosa_CPM':gut.loc[~selected].T.to_numpy().ravel(),'serum_CPM':serum.loc[~selected].T.to_numpy().ravel(),
            'category_axis':category}))
    filter_summaries.append({'category_axis':category,'categories_before':K,'categories_removed':int((~selected).sum()),
        'categories_retained':int(selected.sum()),'observations_before':30*K,'observations_removed':30*int((~selected).sum()),
        'observations_retained':30*int(selected.sum()),'zeros_before':int(score.eq(0).to_numpy().sum()),
        'zeros_retained':int(score.loc[selected].eq(0).to_numpy().sum()),
        'positive_observations_before':int(score.gt(0).to_numpy().sum()),
        'positive_observations_retained':int(score.loc[selected].gt(0).to_numpy().sum())})
    categories=score.index[selected].tolist();K=len(categories)
    assert K>0
    score=score.loc[categories];x=x.loc[categories];gut=gut.loc[categories];serum=serum.loc[categories]
    member=member.loc[member[category].isin(categories)].copy()
    contributions=contributions.loc[contributions[category].isin(categories)].copy()
    save(f'Figure6D_{category}_score_contributions',contributions[['peptide_group','participant_id',category,
        'conservative_fold_enrichment','log2_enrichment_contribution']])
    X=score.T.to_numpy(dtype=float)
    Y=np.log2((gut.T.to_numpy()+PSEUDOCOUNT_CPM)/(serum.T.to_numpy()+PSEUDOCOUNT_CPM))
    obs=pd.DataFrame({'participant_id':np.repeat(subjects,K),'category':np.tile(categories,30),
         'candidate_groups':x.T.to_numpy().ravel(),'igg_enrichment_score':X.ravel(),
         'relative_abundance_contrast':Y.ravel(),
         'mucosa_CPM':gut.T.to_numpy().ravel(),'serum_CPM':serum.T.to_numpy().ravel(),
         'category_axis':category})
    assert len(obs)==30*K and obs.participant_id.nunique()==30 and not obs.duplicated(['participant_id','category']).any()
    full_observations.append(obs.copy())
    selection_rows=obs[['category_axis','category','participant_id','igg_enrichment_score']].copy()
    selection_rows['plotted']=obs.igg_enrichment_score.gt(0)
    selection_rows['reason']=np.where(selection_rows.plotted,'Positive score: plotted and fitted','Zero score: retained in full-data reference')
    observation_selection.append(selection_rows)
    zero_rows=obs.loc[obs.igg_enrichment_score.eq(0)].copy()
    omitted_zeros.append(zero_rows)
    obs=obs.loc[obs.igg_enrichment_score.gt(0)].reset_index(drop=True)
    G=obs.participant_id.nunique();N=len(obs)
    assert G==29 and obs.category.nunique()==K and 150 not in set(obs.participant_id)
    support=obs.groupby('category').agg(positive_observations=('participant_id','size'),
        positive_participants=('participant_id','nunique'),unique_scores=('igg_enrichment_score','nunique')).reset_index()
    support.insert(0,'category_axis',category);positive_support.append(support)
    design=pd.concat([pd.Series(1.,index=obs.index,name='const'),
        obs[['igg_enrichment_score']].astype(float),pd.get_dummies(obs.category,drop_first=True,dtype=float)],axis=1)
    assert np.linalg.matrix_rank(design)==K+1
    model=sm.OLS(obs.relative_abundance_contrast,design).fit(cov_type='cluster',
        cov_kwds={'groups':obs.participant_id,'use_correction':True,'df_correction':True},use_t=True)
    assert model.df_resid_inference==G-1==28
    beta=float(model.params['igg_enrichment_score']);pvalue=float(model.pvalues['igg_enrichment_score'])
    xc=obs.igg_enrichment_score-obs.groupby('category').igg_enrichment_score.transform('mean')
    yc=obs.relative_abundance_contrast-obs.groupby('category').relative_abundance_contrast.transform('mean')
    assert np.isclose(beta,(xc*yc).sum()/(xc*xc).sum())
    means=obs.groupby('category')[['igg_enrichment_score','relative_abundance_contrast']].mean()
    intercept=float((means.relative_abundance_contrast-beta*means.igg_enrichment_score).mean())
    grid=np.linspace(float(obs.igg_enrichment_score.min()),float(obs.igg_enrichment_score.max()),150)
    # Average category intercepts equally: one constant, one score, and 1/K
    # in each of the K-1 category-indicator columns.
    L=np.full((len(grid),design.shape[1]),1/K,dtype=float)
    L[:,0]=1;L[:,1]=grid
    fitted=L@model.params.to_numpy()
    covariance=model.cov_params().to_numpy()
    prediction_variance=np.einsum('ij,jk,ik->i',L,covariance,L)
    assert np.isfinite(prediction_variance).all() and prediction_variance.min()>=-1e-10
    prediction_se=np.sqrt(np.maximum(prediction_variance,0))
    critical=float(t.ppf(.975,G-1))
    np.testing.assert_allclose(fitted,intercept+beta*grid,atol=1e-10)
    trend=pd.DataFrame({'igg_enrichment_score':grid,'fitted':fitted,'cluster_mean_SE':prediction_se,
        'ci_lower':fitted-critical*prediction_se,'ci_upper':fitted+critical*prediction_se})
    save(f'Figure6D_{category}_conditional_trend',trend)
    save(f'Figure6D_{category}_positive_observations',obs)
    save(f'Figure6D_{category}_model_coefficients',model.params.rename('coefficient').rename_axis('term').reset_index())
    save(f'Figure6D_{category}_cluster_covariance',model.cov_params().rename_axis('term').reset_index())
    save(f'Figure6D_{category}_vOTU_membership',member)
    rho=float(spearmanr(obs.igg_enrichment_score,obs.relative_abundance_contrast).statistic)
    stats.append({'category_axis':category,'participants':G,'full_data_participants':30,'categories':K,'observations':N,
        'full_data_observations':30*K,'zeros_not_plotted':len(zero_rows),'zero_only_participant_not_plotted':150,
        'zero_candidate_observations':int(obs.candidate_groups.eq(0).sum()),
        'zero_score_observations':int(obs.igg_enrichment_score.eq(0).sum()),
        'both_DNA_compartments_zero':int((obs.mucosa_CPM.eq(0)&obs.serum_CPM.eq(0)).sum()),
        'spearman_rho_descriptive':rho,'beta_category_adjusted':beta,
        'participant_cluster_SE':float(model.bse['igg_enrichment_score']),
        'participant_cluster_t_p':pvalue,'cluster_df':G-1,'marginal_intercept':intercept,
        'singleton_positive_categories':int(support.positive_observations.eq(1).sum()),
        'categories_with_positive_score_variation':int(support.unique_scores.gt(1).sum()),
        'participant_bootstraps':0,'ci_method':'Pointwise participant-clustered covariance, t(28)',
        'inference_scope':'Conditional on positive qualifying enrichment'})
    observations.append(obs)
stats=pd.DataFrame(stats)
stats['BH_q_three_panels']=multipletests(stats.participant_cluster_t_p,method='fdr_bh')[1]
save('Figure6D_conditional_model_statistics',stats);save('Figure6D_positive_observations',pd.concat(observations,ignore_index=True))
save('Figure6D_full_data_observations',pd.concat(full_observations,ignore_index=True))
save('Figure6D_zero_score_observations',pd.concat(omitted_zeros,ignore_index=True))
save('Figure6D_observation_selection',pd.concat(observation_selection,ignore_index=True))
save('Figure6D_positive_category_support',pd.concat(positive_support,ignore_index=True))
save('Figure6D_category_selection',pd.concat(selections,ignore_index=True))
save('Figure6D_category_filter_summary',pd.DataFrame(filter_summaries))
save('Figure6D_excluded_category_observations',pd.concat(excluded_observations,ignore_index=True))

coverage={'participants':30,'nonzero_candidate_participants':29,'candidate_group_participant_calls':461,
    'candidate_sequence_groups':264,'candidate_groups_without_metadata':int((~calls.peptide_group.drop_duplicates().isin(metadata.olgnname)).sum()),
    'candidate_calls_without_metadata':int((~calls.peptide_group.isin(metadata.olgnname)).sum()),
    'mapped_vOTUs_in_alignment_catalogue':326,'mapped_sequence_groups_in_alignment_catalogue':1904,
    'Figure6A_counting_unit':'Protein-description annotation groups (not individual peptide sequences or independent proteins)',
    'Figure6A_set_sizes':{k:len(v) for k,v in protein_sets.items()},
    'Figure6A_all_three_annotation_intersection':len(set.intersection(*protein_sets.values())),
    'Figure6A_annotation_coverage':coverage_rows,
    'audit_sequence_group_set_sizes':{k:len(v) for k,v in sets.items()},
    'audit_sequence_group_all_three_cohort_intersection':len(set.intersection(*sets.values())),
    'exact_matched_same_vOTU_overlap':0,'Figure6B_shared_protein_description_groups':len(b),
    'Figure6C_counts_per_heatmap':461,'minimum_raw_reads_for_DNA':MIN_READS,
    'abundance_source':'Original TMM CPM, once per unique vOTU within each category; no renormalization of selected parents.',
    'D_response':'log2((summed detected mucosal CPM + 1)/(summed detected serum CPM + 1))',
    'D_predictor':'IgG-associated peptide enrichment score: sum log2(minimum fold over both IP replicates and both input batches), qualifying sequence groups only',
    'D_score_zero':'No qualifying annotated candidate peptide in this participant-category; not proof of absent antibody binding',
    'D_category_inclusion':'Unchanged: DNA-supported category with at least one qualifying candidate peptide in the 30-person cohort',
    'D_category_filter':filter_summaries,
    'D_observation_inclusion':'Score strictly greater than zero; every positive observation retained with original score and response',
    'D_plot_counts':stats[['category_axis','observations','zeros_not_plotted','full_data_observations','participants']].to_dict('records'),
    'D_inference_scope':'Conditional on positive qualifying enrichment; 29 participant clusters, t(28), pointwise cluster-covariance bands',
    'D_full_data_reference':'All 30 participants and zero scores retained in tables/Figure6D_full_data_observations.tsv and reference/full_data',
    'D_interpretation':'Exploratory category-level relative-abundance association, not matched peptide recognition, transport rate, absolute load, or antibody-mediated clearance.'}
dump('analysis_summary',coverage)
print(json.dumps(coverage,indent=2))
print(stats.to_string(index=False))
