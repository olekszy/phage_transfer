#!/usr/bin/env python3
"""Adapted from Panel3_code.py: original publication setup and GridSpec composition.
Only frozen attrition, coverage and participant counts are drawn. No regression is enabled.
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

def set_publication_style():
    """
    Set consistent style for all panels following Nature journal guidelines.
    Uses Arial/Helvetica fonts at 8-10pt range.
    Removes top and right spines for cleaner look.
    """
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
        'font.size': 8,
        'axes.labelsize': 9,
        'axes.titlesize': 10,
        'xtick.labelsize': 8,
        'ytick.labelsize': 8,
        'legend.fontsize': 8,
        'figure.titlesize': 10,
        'axes.linewidth': 0.8,
        'xtick.major.width': 0.8,
        'ytick.major.width': 0.8,
        'xtick.major.size': 3,
        'ytick.major.size': 3,
        'lines.linewidth': 1.0,
        'patch.linewidth': 0.8,
        'axes.spines.top': False,
        'axes.spines.right': False,
        'pdf.fonttype': 42,  # TrueType fonts for editability
        'ps.fonttype': 42,
    })

def create_multipanel_figure(read):
    set_publication_style()
    plt.rcParams.update({'font.family':'Arial','svg.fonttype':'none','savefig.bbox':None})
    attr = read('phagescan_overlap_attrition')
    flow = read('phagescan_participant_flow').sort_values('participant_id')
    cand = read('phagescan_candidate_enrichments')
    support = read('phagescan_mapped_input_support').set_index('alignment').loc['strict']
    coverage = [int(support.metagenome_mapped_groups_total), int(support.mapped_supported_both)]
    assert coverage == [1904,53]
    assert len(flow)==30 and (flow.candidate_groups_both_batches==0).sum()==1
    assert np.array_equal(cand.groupby('participant_id').size().reindex(flow.participant_id,fill_value=0),flow.candidate_groups_both_batches)
    assert len(cand)==461 and cand.peptide_group.nunique()==264
    fig_width,fig_height = 183/25.4,6.2
    fig = plt.figure(figsize=(fig_width,fig_height))
    # Original GridSpec top A/B and full-width C; withdrawn regression row removed.
    gs_main = gridspec.GridSpec(2,2,figure=fig,height_ratios=[3.5,4.0],width_ratios=[1,1],
                               hspace=.85,wspace=.75,left=.10,right=.94,top=.91,bottom=.14)
    ax_A = fig.add_subplot(gs_main[0,0])
    ax_B = fig.add_subplot(gs_main[0,1])
    ax_C = fig.add_subplot(gs_main[1,:])
    # Original blue/green/red visual vocabulary and fine dotted grids.
    for col,label,color in [('unique_groups','All groups','#1f77b4'),
                             ('unique_groups_with_metagenome_map','Metagenome-linked','#d62728')]:
        ax_A.plot(range(5),attr[col],'o-',color=color,markersize=4,label=label)
        ax_A.annotate(f'{attr[col].iloc[-1]:,}',(4,attr[col].iloc[-1]),xytext=(5,0),
                      textcoords='offset points',va='center',fontsize=8,color=color)
    ax_A.set_yscale('log');ax_A.set_ylim(.6,4e5);ax_A.set_yticks([1,100,10000,100000])
    ax_A.set_xticks(range(5),['Any IP','Both IPs','Strict','Input\nsupport','Enriched'],rotation=30,ha='right',fontsize=7.5)
    ax_A.set_xlim(-.2,4.9);ax_A.set_ylabel('Unique sequence groups')
    ax_A.legend(frameon=False,fontsize=7,loc='upper right',handlelength=1,labelspacing=.3)
    ax_B.barh([1,0],coverage,height=.46,color=['#8cc9f4','#97d397'],edgecolor='#555555',linewidth=.5)
    ax_B.set_yticks([1,0],['Metagenome-\nlinked','Input-supported\nin both batches'],fontsize=8)
    ax_B.set_xlim(0,2360);ax_B.set_xticks([0,1000,2000]);ax_B.set_xlabel('Sequence groups')
    for y,v in zip([1,0],coverage):ax_B.text(v+40,y,f'{v:,}',va='center',fontsize=9)
    xx=np.arange(30);yy=flow.candidate_groups_both_batches.to_numpy()
    ax_C.bar(xx,yy,width=.72,color='#1f77b4',edgecolor='#444444',linewidth=.3,zorder=3)
    ax_C.scatter(xx[yy==0],yy[yy==0],s=22,facecolor='white',edgecolor='#1f77b4',zorder=4,clip_on=False)
    ax_C.set_xticks(xx,flow.participant_id.astype(str),rotation=90,fontsize=8)
    ax_C.set_xlim(-.8,29.8);ax_C.set_ylim(0,36)
    ax_C.set_ylabel('Candidate groups');ax_C.set_xlabel('Participant (internal code)')
    for ax,letter,heading in [(ax_A,'A','Peptide selection'),(ax_B,'B','Effective coverage'),
                              (ax_C,'C','Candidate enrichment across 30 participants')]:
        ax.text(-.15 if letter!='C' else -.05,1.11,letter,transform=ax.transAxes,
                fontsize=12,fontweight='bold',va='top')
        ax.set_title(heading,fontsize=10,pad=14)
        ax.grid(alpha=.2,linestyle=':',linewidth=.5,zorder=1);ax.set_axisbelow(True)
    ax_C.text(.5,1.04,'461 group–participant pairs · 264 groups',transform=ax_C.transAxes,
              ha='center',fontsize=8,color='#555555')
    return fig, {'attrition':attr.to_dict('records'),
                 'participant_counts':flow[['participant_id','candidate_groups_both_batches']].to_dict('records'),
                 'coverage':{'metagenome_linked':coverage[0],'supported_both_inputs':coverage[1]},
                 'matched_overlap':0,'null_draws':10000,'null_overlap_all_draws':0}
