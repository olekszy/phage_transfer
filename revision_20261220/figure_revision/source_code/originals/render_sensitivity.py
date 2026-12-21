"""Figure S13 reuses the approved Figure 6D scatter and trend drawing function."""
from pathlib import Path
import importlib.util
import pandas as pd
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('sensitivity_renderer',ROOT/'source_code/working/Panel3_sensitivity.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
categories=['phage_host_norm2','phage_predicted_lifecycle','protein_predicted_label']
obs=pd.concat([pd.read_csv(ROOT/f'tables/FigureS13_{c}_observations.tsv',sep='\t') for c in categories])
statistics=pd.read_csv(ROOT/'tables/Figure6D_sensitivity_statistics.tsv',sep='\t')
statistics=statistics.loc[statistics.scenario.eq('DNA_detected_p1')]
models={'statistics':statistics,'trends':{c:pd.read_csv(ROOT/f'tables/FigureS13_{c}_trend.tsv',sep='\t') for c in categories}}
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],'pdf.fonttype':42,'ps.fonttype':42})
fig,axes=plt.subplots(1,3,figsize=(10.5,3.5))
m.create_panel_D(obs,models,categories,axes)
for ax in axes:
    ax.tick_params(labelsize=10)
    ax.xaxis.label.set_fontsize(11);ax.yaxis.label.set_fontsize(11)
    ax.title.set_fontsize(12)
    for text in ax.texts:
        text.set_fontsize(10)
        if text.get_position()[1]<0:text.set_position((.5,-.43))
for ax,letter in zip(axes,'ABC'):ax.text(-.12,1.08,letter,transform=ax.transAxes,fontsize=13,fontweight='bold')
fig.subplots_adjust(left=.085,right=.985,bottom=.30,top=.88,wspace=.3)
for ext in ['pdf','png','svg']:fig.savefig(ROOT/f'supplements/Figure_S13_DNA_detection_sensitivity.{ext}',dpi=600,bbox_inches='tight')
plt.close(fig)
print('Figure S13 rendered with approved Figure 6D drawing code.')
