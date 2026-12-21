"""Sensitivity of the approved positive-score models to DNA non-detection.

The main figure is preserved. This analysis excludes rows with zero detected
DNA in both compartments and tests fixed pseudocounts 0.1, 1 and 10 CPM.
All results are reported; no preferred model is selected by significance.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import t,spearmanr
from statsmodels.stats.multitest import multipletests
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'tables'
obs=pd.read_csv(ROOT/'inputs/Figure6D_approved_positive_observations.tsv',sep='\t')
primary=pd.read_csv(ROOT/'inputs/Figure6D_approved_model_statistics.tsv',sep='\t').set_index('category_axis')
assert len(obs)==377 and obs.igg_enrichment_score.gt(0).all()
assert not obs.duplicated(['category_axis','category','participant_id']).any()
obs['both_DNA_nondetected']=obs.mucosa_CPM.eq(0)&obs.serum_CPM.eq(0)
obs.to_csv(OUT/'Figure6D_DNA_detection_audit.tsv',sep='\t',index=False)
obs.loc[obs.both_DNA_nondetected].to_csv(OUT/'Figure6D_both_DNA_nondetected.tsv',sep='\t',index=False)
records=[];audit=[]
axes=['phage_host_norm2','phage_predicted_lifecycle','protein_predicted_label']
for scenario,exclude,pseudo in [('approved_primary',False,1),('DNA_detected_p0.1',True,.1),('DNA_detected_p1',True,1),('DNA_detected_p10',True,10)]:
    for axis in axes:
        source=obs.loc[obs.category_axis.eq(axis)]
        d=source.loc[~source.both_DNA_nondetected].copy() if exclude else source.copy()
        d['relative_abundance_contrast']=np.log2((d.mucosa_CPM+pseudo)/(d.serum_CPM+pseudo))
        d['pseudocount_CPM']=pseudo;d['scenario']=scenario
        cats=sorted(d.category.unique());n=len(d);g=d.participant_id.nunique();k=len(cats)+1
        # Preparation uses intercept + K-1 category indicators.
        X=pd.concat([pd.Series(1.,index=d.index,name='intercept'),pd.get_dummies(d.category,dtype=float).iloc[:,1:],d.igg_enrichment_score],axis=1)
        assert np.linalg.matrix_rank(X)==k and n>k and g>1
        fit=sm.OLS(d.relative_abundance_contrast,X).fit(cov_type='cluster',cov_kwds={'groups':d.participant_id,'use_correction':True},use_t=True)
        beta=float(fit.params.iloc[-1]);se=float(fit.bse.iloc[-1]);p=float(2*t.sf(abs(beta/se),g-1))
        # Independently reconstruct cluster covariance using all category indicators.
        A=np.column_stack([pd.get_dummies(d.category,dtype=float).to_numpy(),d.igg_enrichment_score])
        y=d.relative_abundance_contrast.to_numpy();coef=np.linalg.lstsq(A,y,rcond=None)[0];resid=y-A@coef
        bread=np.linalg.inv(A.T@A);pid=d.participant_id.to_numpy()
        scores=np.stack([A[pid==v].T@resid[pid==v] for v in sorted(set(pid))])
        covariance=bread@(scores.T@scores)@bread*g/(g-1)*(n-1)/(n-k)
        np.testing.assert_allclose([beta,se],[coef[-1],np.sqrt(covariance[-1,-1])],atol=1e-9)
        if scenario=='approved_primary':
            np.testing.assert_allclose([beta,se,p],primary.loc[axis,['beta_category_adjusted','participant_cluster_SE','participant_cluster_t_p']].astype(float),atol=1e-9)
        x=np.linspace(d.igg_enrichment_score.min(),d.igg_enrichment_score.max(),200)
        L=np.full((len(x),k),1/len(cats));L[:,-1]=x;fitted=L@coef
        se_mean=np.sqrt(np.maximum(np.einsum('ij,jk,ik->i',L,covariance,L),0));critical=t.ppf(.975,g-1)
        trend=pd.DataFrame({'igg_enrichment_score':x,'fitted':fitted,'cluster_mean_SE':se_mean,'ci_lower':fitted-critical*se_mean,'ci_upper':fitted+critical*se_mean})
        record={'scenario':scenario,'category_axis':axis,'pseudocount_CPM':pseudo,'observations':n,'categories':len(cats),'participants':g,'cluster_df':g-1,
          'DNA_nondetects_excluded':int(source.both_DNA_nondetected.sum()) if exclude else 0,'categories_lost':'; '.join(sorted(set(source.category)-set(cats))),
          'beta_category_adjusted':beta,'participant_cluster_SE':se,'participant_cluster_t_p':p,'slope_CI_low':beta-critical*se,'slope_CI_high':beta+critical*se,
          'spearman_rho_descriptive':float(spearmanr(d.igg_enrichment_score,y).statistic)}
        records.append(record)
        audit.append({'scenario':scenario,'axis':axis,'rank':k,'independent_cluster_covariance_agrees':True,'primary_reproduced':scenario=='approved_primary'})
        if scenario=='DNA_detected_p1':
            d.to_csv(OUT/f'FigureS13_{axis}_observations.tsv',sep='\t',index=False)
            trend.to_csv(OUT/f'FigureS13_{axis}_trend.tsv',sep='\t',index=False)
            pd.DataFrame(covariance).to_csv(OUT/f'FigureS13_{axis}_covariance.tsv',sep='\t',index=False)
            pd.DataFrame({'term':cats+['score'],'coefficient':coef}).to_csv(OUT/f'FigureS13_{axis}_coefficients.tsv',sep='\t',index=False)
records=pd.DataFrame(records)
records['BH_q_three_panels']=records.groupby('scenario').participant_cluster_t_p.transform(lambda v:multipletests(v,method='fdr_bh')[1])
records.to_csv(OUT/'Figure6D_sensitivity_statistics.tsv',sep='\t',index=False)
summary={'approved_main_figure_unchanged':True,'neither_DNA_detected_by_axis':obs.groupby('category_axis').both_DNA_nondetected.sum().to_dict(),
 'model_results':records.to_dict('records'),'independent_checks':audit}
(ROOT/'validation/Figure6D_sensitivity_validation.json').write_text(json.dumps(summary,indent=2)+'\n')
print(records[['scenario','category_axis','observations','categories','participants','DNA_nondetects_excluded','beta_category_adjusted','BH_q_three_panels']].to_string(index=False))
