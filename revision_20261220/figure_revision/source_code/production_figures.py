"""Presentation-only production changes. Frozen inputs, scores and model fits are retained."""
from figure_common import *
import seaborn as sns
from scipy.cluster.hierarchy import linkage,dendrogram,leaves_list
from matplotlib.patches import Patch,Rectangle,Polygon
from matplotlib.colors import to_rgba
import matplotlib.gridspec as gridspec
import textwrap,shutil
def fixed_save(fig,name,main=True):
    folder=ROOT/('main' if main else 'supplementary')
    fig.savefig(folder/(name+'.pdf'),facecolor='white')
    fig.savefig(folder/(name+'.svg'),facecolor='white')
    plt.close(fig);exports_from_pdf(name,main)
def letter(fig,label,x,y):fig.text(x,y,label,fontsize=12,fontweight='bold',va='top')
def figure3():
    style(9)
    d=pd.read_csv(DATA/'baseline/Figure3_reported_means.csv')
    assert d.reported_mean.tolist()==[240000000.,24000000.,870.,270.]
    fig,ax=plt.subplots(figsize=(6.5,4.4));fig.subplots_adjust(left=.15,right=.97,bottom=.20,top=.95)
    x=np.arange(4);bars=ax.bar(x,d.reported_mean,color=['#69a7b6','#69a7b6','#69a7b6','#ce8e67'],width=.58,edgecolor='black',linewidth=.7)
    ax.set_yscale('log');ax.set_ylim(1,1e9)
    ax.set_ylabel('T4 titre');ax.set_xticks(x,[f'{r.compartment}\n({r.unit})' for r in d.itertuples()],fontsize=9)
    ax.set_yticks([1,10,100,1e3,1e4,1e5,1e6,1e7,1e8,1e9])
    ax.grid(axis='y',which='major',alpha=.15);ax.set_axisbelow(True)
    ax.plot([2.60,3.40],[20,20],color='.25',ls='--',lw=1.0)
    ax.annotate('Blood detection limit:\n20 PFU/mL',xy=(3,20),xytext=(2.65,2.2),ha='center',fontsize=8,
      arrowprops=dict(arrowstyle='-',color='.3',lw=.6))
    for bar,value in zip(bars,d.reported_mean):assert bar.get_height()==value
    dump('Figure_3_data.json',{'means':d.to_dict('records'),'blood_detection_limit_PFU_per_mL':20,
      'blood_mean_to_limit':13.5,'error_bars_added':False,'individual_values_inferred':False,'limit_applies_to':'main-experiment blood only'})
    fixed_save(fig,'Figure_3')
def figure5():
    style(8);np.random.seed(7)
    m=load_module('f5_provenance',ROOT/'source_code/figure5_adapted.py')
    obs=read('figure5','Figure5A_observations.tsv')
    cats=['Tail','Capsid','Baseplate','Lysis','Structural']
    order=obs[['protein_group','category']].drop_duplicates().assign(rank=lambda x:x.category.map(dict(zip(cats,range(5))))).sort_values(['rank','protein_group']).protein_group.tolist()
    assert len(order)==49 and len(obs)==1196 and obs.CDS_id.nunique()==260
    fig=plt.figure(figsize=(7,9));letter(fig,'A',.015,.99)
    ax=fig.add_axes([.10,.820,.87,.125])
    m.add_category_background(ax,order,obs)
    pal={'Mucosa only':'#F27C7C','Both compartments':'#00AFCB'}
    sns.boxplot(data=obs,x='protein_group',y='log10_intestine',hue='status',order=order,
      hue_order=list(pal),palette=pal,showfliers=False,linewidth=.65,ax=ax)
    sns.stripplot(data=obs,x='protein_group',y='log10_intestine',hue='status',order=order,
      hue_order=list(pal),palette=pal,dodge=True,alpha=.35,s=1.6,ax=ax)
    handles,labels=ax.get_legend_handles_labels()
    ax.legend(handles[:2],labels[:2],loc='upper right',frameon=False,fontsize=7,ncol=2,bbox_to_anchor=(1,1.42))
    ax.set_xlabel('');ax.set_ylabel('Mucosal CDS abundance\n[log10(1 + CPM)]',fontsize=8)
    ax.tick_params(axis='x',labelsize=7,pad=2);plt.setp(ax.get_xticklabels(),rotation=90)
    ax.tick_params(axis='y',labelsize=7);m.add_category_bar(ax,order,obs,fs=7)
    stats=read('figure5','Figure5A_paired_tests.tsv').fillna('')
    assert all(str(v)=='' for v in stats.stars)
    counts=read('figure5','Figure5A_alluvial_counts.tsv').set_index('category').reindex(cats)
    aa=fig.add_axes([.34,.515,.63,.053])
    lefts=[0,0];prev=[]
    for cat,r in counts.iterrows():
        vals=[int(r.mucosa_supported_CDS),int(r.CDS_on_codetected_parents)]
        cc=m.CATEGORY_COLORS[cat]
        spans=[]
        for j,(v,y) in enumerate(zip(vals,[1,0])):
            aa.barh(y,v,left=lefts[j],height=.30,color=cc,edgecolor='black',lw=.4)
            if v>=13:aa.text(lefts[j]+v/2,y,str(v),fontsize=7,ha='center',va='center')
            spans.append((lefts[j],lefts[j]+v));lefts[j]+=v
        aa.add_patch(Polygon([(spans[0][0],.85),(spans[0][1],.85),(spans[1][1],.15),(spans[1][0],.15)],facecolor=cc,alpha=.3))
    aa.set_xlim(0,260);aa.set_ylim(-.28,1.28);aa.set_yticks([1,0],['Mucosa-supported CDSs (n = 260)','CDSs on shared representatives (n = 54)'],fontsize=7)
    aa.set_xticks([0,50,100,150,200,250]);aa.tick_params(axis='x',labelsize=7,pad=1,length=2)
    aa.set_xlabel('Number of unique CDSs',fontsize=7,labelpad=1)
    aa.spines['left'].set_visible(False);aa.tick_params(axis='y',length=0)
    # B: all 20 pathways and nine families; original Euclidean/average ordering and metadata colours.
    letter(fig,'B',.015,.473)
    mat=read('figure5','Figure5B_mean_CPM.tsv',0)
    sel=read('figure5','Figure5B_pathway_display_selection.tsv')
    mat=mat.loc[sel.loc[sel.displayed,'KEGG_pathway']]
    z=read('figure5','Figure5B_row_zscore.tsv',0).loc[mat.index,mat.columns]
    rl=linkage(z.to_numpy(),method='average',metric='euclidean');cl=linkage(z.to_numpy().T,method='average',metric='euclidean')
    ri=leaves_list(rl);ci=leaves_list(cl);Z=z.iloc[ri,ci]
    df=read('figure5','Figure5B_CDS_pathway_membership.tsv')
    cog=df.groupby('KEGG_pathway').COG_category.agg(lambda x:x.dropna().mode().iloc[0]).map(lambda x:m.COG_FULL.get(x,x)).reindex(mat.index)
    host=read('figure5','Figure5B_column_metadata.tsv',0).host_phylum.reindex(mat.columns)
    cg=list(cog.dropna().unique());hg=list(host.dropna().unique())
    cmap=dict(zip(cg,sns.color_palette('tab20',len(cg))));hmap=dict(zip(hg,sns.color_palette('Set2',len(hg))))
    hm=fig.add_axes([.12,.240,.395,.222]);sns.heatmap(Z,ax=hm,cmap='vlag',cbar=False,xticklabels=True,yticklabels=True,linewidths=.10)
    hm.yaxis.tick_right();hm.tick_params(axis='both',labelsize=7,length=0,pad=2)
    plt.setp(hm.get_yticklabels(),rotation=0);plt.setp(hm.get_xticklabels(),rotation=40,ha='right',rotation_mode='anchor')
    hm.set_xlabel('');hm.set_ylabel('')
    rd=fig.add_axes([.045,.240,.055,.222]);dendrogram(rl,orientation='left',no_labels=True,ax=rd);rd.invert_yaxis();rd.axis('off')
    cd=fig.add_axes([.12,.477,.395,.025]);dendrogram(cl,no_labels=True,ax=cd);cd.axis('off')
    rc=fig.add_axes([.102,.240,.012,.222]);rc.imshow(np.array([cmap[x] for x in cog.iloc[ri]])[:,None,:],aspect='auto');rc.axis('off')
    hc=fig.add_axes([.12,.466,.395,.007]);hc.imshow(np.array([hmap[x] for x in host.iloc[ci]])[None,:,:],aspect='auto');hc.axis('off')
    cbax=fig.add_axes([.54,.205,.10,.008]);cb=fig.colorbar(hm.collections[0],cax=cbax,orientation='horizontal')
    cb.ax.tick_params(labelsize=7,pad=1,length=2);cb.set_ticks([-1,0,2]);cb.set_label('Row z-score',fontsize=7,labelpad=1);cb.ax.xaxis.set_label_position('top')
    # Three vertically stacked C donuts, with full count labels outside the wedges.
    letter(fig,'C',.645,.473)
    def donut(y,vals,labels,colors,title,total):
        ax=fig.add_axes([.665,y,.13,.105]);ax.pie(vals,colors=colors,startangle=90,wedgeprops=dict(width=.4,edgecolor='white',linewidth=.6))
        ax.text(0,0,str(total),ha='center',va='center',fontsize=9,fontweight='bold')
        fig.text(.68,y+.115,title,fontsize=7,fontweight='bold',ha='left')
        legax=fig.add_axes([.80,y-.002,.195,.108]);legax.axis('off')
        legax.legend([Patch(facecolor=c) for c in colors],[f'{s}: {v}' for s,v in zip(labels,vals)],
            loc='center left',fontsize=7,frameon=False,handlelength=.8,handletextpad=.4,borderpad=0,labelspacing=.15)
    typ=read('figure5','Figure5C_defense_type_counts.tsv')
    act=typ.groupby('activity').candidate_loci.sum().reindex(['Defense','Antidefense'])
    donut(.348,act.tolist(),act.index.tolist(),['#2166AC','#D6904D'],'1. Candidate loci',20)
    tt=typ.groupby('type',as_index=False).candidate_loci.sum().sort_values('candidate_loci',ascending=False)
    top=tt.head(8);activity=typ.set_index('type').activity.reindex(top.type)
    blues=iter(plt.cm.Blues(np.linspace(.4,.85,int(activity.eq('Defense').sum()))))
    oranges=iter(plt.cm.Oranges(np.linspace(.4,.85,int(activity.eq('Antidefense').sum()))))
    colors=[next(blues) if x=='Defense' else next(oranges) for x in activity]+['#CCCCCC']
    typevals=top.candidate_loci.tolist()+[int(tt.iloc[8:].candidate_loci.sum())]
    donut(.205,typevals,top.type.tolist()+['Other'],colors,'2. Candidate system types',20)
    amr=read('figure5','Figure5C_AMR_subclass_counts.tsv').sort_values('source_calls',ascending=False)
    labels=amr.head(6).Subclass.str.capitalize().tolist()+['Other']
    av=amr.head(6).source_calls.tolist()+[int(amr.iloc[6:].source_calls.sum())]
    donut(.063,av,labels,list(plt.cm.Set2(np.linspace(0,.85,6)))+['#CCCCCC'],'3. Candidate AMR source calls',30)
    # B legend spans the clear bottom-left space; COG names retain their biological meanings.
    fig.text(.025,.163,'B: COG categories',fontsize=7,fontweight='bold')
    for i,(label,col) in enumerate(cmap.items()):
        colidx=i//5;row=i%5;x=.025+colidx*.245;y=.145-row*.027
        fig.patches.append(Rectangle((x,y-.007),.010,.008,transform=fig.transFigure,facecolor=col,edgecolor='none'))
        fig.text(x+.016,y,("Cell wall, membrane and\nenvelope biogenesis" if label=="Cell wall/membrane/envelope biogenesis" else textwrap.fill(label,26)),fontsize=7,va='top',linespacing=.95)
    fig.text(.52,.163,'Host phylum',fontsize=7,fontweight='bold')
    # Compact host labels above the COG legend.
    for i,(label,col) in enumerate(hmap.items()):
        x=.52;y=.143-i*.021
        fig.patches.append(Rectangle((x,y-.007),.010,.008,transform=fig.transFigure,facecolor=col))
        fig.text(x+.016,y,label,fontsize=7,va='top')
    dump('Figure_5_data.json',{'protein_groups':order,'observations':len(obs),'unique_CDS':260,'CDS_on_codetected_parents':54,
      'pathways':Z.index.tolist(),'families':Z.columns.tolist(),'heatmap_values':Z.to_numpy().tolist(),
      'candidate_loci':20,'AMR_source_calls':30,'candidate_system_slices':typevals,'candidate_AMR_slices':av,
      'clustering':'average Euclidean, unchanged frozen z-scores','scientific_tests_recomputed':False,'minimum_font_pt':7})
    fixed_save(fig,'Figure_5')
def figure6():
    style(8);np.random.seed(7)
    m=load_module('f6_provenance',ROOT/'source_code/figure6_adapted.py')
    h=read('figure6','Figure6A_protein_description_sets.tsv',0);feat=read('figure6','Figure6B_protein_group_scatter.tsv')
    a=read('figure6','Figure6C_phage_predicted_lifecycle_row_zscore.tsv',0);b=read('figure6','Figure6C_Family_row_zscore.tsv',0)
    g1=sns.clustermap(a,cmap='vlag',figsize=(4,4));g2=sns.clustermap(b,cmap='vlag',figsize=(4,4))
    fig=plt.figure(figsize=(7,9));letter(fig,'A',.015,.99);letter(fig,'B',.43,.99)
    axa=fig.add_axes([.025,.713,.34,.23]);m.create_panel_A(h,axa)
    for t in axa.texts:
        t.set_fontsize(7)
        if t.get_text().startswith('Mucosa'):
            t.set_transform(axa.transAxes);t.set_position((.02,.97));t.set_ha('left')
    axa.set_title('Cohort-wide protein-description groups',fontsize=7,pad=10)
    axb=fig.add_axes([.505,.723,.365,.225])
    # Preserve complete protein name as two coherent lines. Never drop the terminal D.
    original_fill=m.textwrap.fill
    def coherent(text,*args,**kwargs):
        if text=='internal virion protein D':return 'internal virion\nprotein D'
        return original_fill(text,*args,**kwargs)
    m.textwrap.fill=coherent
    try:scatter=m.create_panel_B(feat,axb)
    finally:m.textwrap.fill=original_fill
    axb.xaxis.label.set_size(7);axb.yaxis.label.set_size(7);axb.tick_params(labelsize=7)
    cax=fig.add_axes([.90,.733,.018,.195]);cb=fig.colorbar(scatter,cax=cax)
    cb.ax.tick_params(labelsize=7,length=2);cb.set_label('IgG-recognized peptides\n(mean per participant)',fontsize=7)
    assert any(t.get_text()=='internal virion\nprotein D' for t in axb.texts)
    assert not any(t.get_text()=='D' for t in axb.texts)
    letter(fig,'C',.015,.655)
    gs=fig.add_gridspec(1,1,left=.06,right=.91,bottom=.433,top=.645)
    (ax1,ax2),caxc=m.create_panel_C(g1,a,g2,b,fig,gs[0])
    for ax in [ax1,ax2]:plt.setp(ax.get_xticklabels(),ha='right',rotation=55,rotation_mode='anchor')
    caxc.yaxis.label.set_size(7)
    letter(fig,'D',.015,.307)
    gd=fig.add_gridspec(1,3,left=.105,right=.98,bottom=.110,top=.285,wspace=.40)
    axes=[fig.add_subplot(gd[0,j]) for j in range(3)]
    obs=read('figure6','Figure6D_positive_observations.tsv');stats=read('figure6','Figure6D_conditional_model_statistics.tsv')
    models={'statistics':stats,'trends':{c:read('figure6',f'Figure6D_{c}_conditional_trend.tsv') for c in CATEGORIES}}
    m.create_panel_D(obs,models,CATEGORIES,axes)
    for ax in axes:
        ax.xaxis.label.set_size(7);ax.yaxis.label.set_size(7);ax.title.set_size(8)
        for txt in ax.texts:
            if txt.get_text().startswith('Zero IgG'):txt.set_position((.5,-.45))
    checks=[]
    for ax,c in zip(axes,CATEGORIES):
        d=obs[obs.category_axis.eq(c)];tr=models['trends'][c]
        np.testing.assert_allclose(np.asarray(ax.collections[0].get_offsets()),d[['igg_enrichment_score','relative_abundance_contrast']].to_numpy())
        np.testing.assert_allclose(ax.lines[0].get_xdata(),tr.igg_enrichment_score)
        np.testing.assert_allclose(ax.lines[0].get_ydata(),tr.fitted)
        assert d.participant_id.nunique()==29 and d.igg_enrichment_score.gt(0).all()
        checks.append({'axis':c,'n':len(d),'points_and_fits_equal_frozen_tables':True})
    np.testing.assert_allclose(np.asarray(scatter.get_offsets()),feat[['mean_intestine','mean_serum']].to_numpy())
    dump('Figure_6_data.json',{'set_sizes':h.sum().to_dict(),'triple_overlap':31,'protein_descriptions':37,
      'conditional_model_statistics':stats.to_dict('records'),'checks':checks,'models_refitted':False,
      'label_corrected':'internal virion\\nprotein D','minimum_font_pt':7})
    fixed_save(fig,'Figure_6');plt.close('all')
def figureS2():
    im=DATA/'baseline/supplementary/Figure_S2.png'
    with Image.open(im) as img:width,height=img.size
    w=7*72;ih=(w-20)*height/width;doc=fitz.open();page=doc.new_page(width=w,height=ih+68)
    page.insert_text((12,13),'Tissue: PFU/g   |   Blood: PFU/mL',fontsize=9)
    page.insert_text((12,28),'Supporting repeat: six female mice; 24 h oral T4 exposure',fontsize=9)
    page.insert_image(fitz.Rect(10,36,w-10,36+ih),filename=str(im))
    page.insert_text((12,ih+54),'Error bars: SD (as defined in the original supplementary caption).',fontsize=8)
    out=ROOT/'supplementary/Figure_S2.pdf';doc.save(out,garbage=4,deflate=True);doc.close()
    with fitz.open(out) as doc:
        embedded=doc.extract_image(doc[0].get_images()[0][0])['image']
    import io
    with Image.open(io.BytesIO(embedded)) as a,Image.open(im) as b:
        assert a.convert('RGB').tobytes()==b.convert('RGB').tobytes()
    dump('Figure_S2_data.json',{'original_plot_pixels_unchanged':True,'header':'Supporting repeat',
      'error_bars':'SD, original supplementary caption','main_experiment_LOD_applied':False})
    exports_from_pdf('Figure_S2',False)
def finalize():
    # Preserve the already approved figures; validate every original input.
    manifest=json.loads((ROOT/'validation/input_manifest.json').read_text())
    for item in manifest['inputs']:assert sha(ROOT/item['copy'])==item['sha256']
    review=fitz.open()
    for n in [str(i) for i in range(1,9)]+['S'+str(i) for i in range(1,14)]:
        folder=ROOT/('supplementary' if n.startswith('S') else 'main')
        png=folder/f'Figure_{n}.png';assert png.is_file()
        page=review.new_page(width=612,height=792);page.insert_text((24,24),'Figure '+n,fontsize=11)
        page.insert_image(fitz.Rect(24,40,588,768),filename=str(png),keep_proportion=True)
    review.save(ROOT/'review/All_figures.pdf',garbage=4,deflate=True);review.close()
    assert sha(ROOT/'main/Figure_4.png')==sha(DATA/'baseline/main/Figure_4.png')
    dump('production_validation.json',{'frozen_inputs':len(manifest['inputs']),'models_refitted':False,
      'figure4_unchanged':True,'updated_figures':['3','5','6','7','S2'],'all_panels_and_numbering_retained':True})
