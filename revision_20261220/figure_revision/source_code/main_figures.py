"""Approved main-figure changes; numerical inputs and models are frozen."""
from figure_common import *
from matplotlib.patches import Rectangle,FancyBboxPatch,FancyArrowPatch
import shutil,textwrap
def source_image(n):
    with Image.open(DATA/f'artwork/Figure_{n}.webp') as a:
        rgba=a.convert('RGBA');bg=Image.new('RGBA',a.size,'white');bg.alpha_composite(rgba);return bg.convert('RGB')
def image_ax(fig,im,rect):
    ax=fig.add_axes(rect);ax.imshow(im,interpolation='none');ax.set(xlim=(0,im.width),ylim=(im.height,0));ax.axis('off');return ax
def overlay(ax,rect,text,size=8.4,color='#303B45'):
    x,y,w,h=rect
    ax.add_patch(Rectangle((x,y),w,h,facecolor='white',edgecolor='none',zorder=5))
    ax.text(x+w/2,y+h/2,text,ha='center',va='center',fontsize=size,color=color,zorder=6,linespacing=1.3)
def figure1():
    style(8.5);im=source_image(1);fig=plt.figure(figsize=(7.1,4.3));ax=image_ax(fig,im,[.015,.08,.97,.85])
    overlay(ax,(50,1880,1350,240),'37 participants',8.5)
    overlay(ax,(4670,360,1300,350),'Mucosal phage DNA\n37 libraries',8.5,BLUE)
    overlay(ax,(4670,1290,1300,350),'Serum phage DNA\n37 libraries',8.5,GREEN)
    overlay(ax,(3970,2600,2040,510),'Phage-specific IgG profiling\n30 participants\nTwo immunoprecipitation libraries each',7.8,'#D55E00')
    ax.text(3260,1040,'Mucosal VLP enrichment\nDNase · WGA',ha='center',va='center',fontsize=7.7,zorder=7)
    ax.text(3260,1900,'Serum total DNA · WGA',ha='center',va='center',fontsize=7.7,zorder=7)
    ax.text(3260,2940,'Peptide-display\nimmunoprecipitation',ha='center',va='center',fontsize=7.7,zorder=7)
    fig.text(.5,.035,'Cross-sectional sampling during diagnostic colonoscopy',ha='center',fontsize=8,color='.35')
    save(fig,'Figure_1',True)
def figure2():
    style(8.5);im=source_image(2);fig=plt.figure(figsize=(7.1,6.15));ax=image_ax(fig,im,[.01,.24,.98,.75])
    for rect,txt in [
      ((20,350,300,120),'Tile structural proteins\n56-aa peptides; 28-aa offset'),
      ((445,380,350,110),'Synthesize the\noligonucleotide library'),
      ((890,350,420,130),'Construct the T7\npeptide-display library'),
      ((185,872,285,130),'Incubate with\nhuman serum'),
      ((625,920,310,82),'Immunoprecipitate with\nProtein A/G beads'),
      ((1130,916,285,86),'Sequence inserts\nand identify peptides')]:overlay(ax,rect,txt,8.4)
    flow=fig.add_axes([.025,.018,.95,.21]);flow.axis('off');flow.set(xlim=(0,1),ylim=(0,1))
    for x,y,w,h,col,txt in [
       (.025,.35,.325,.48,BLUE,'19 QC-qualified\ninput-library controls\n(non-immunoprecipitated)'),
       (.53,.35,.45,.48,'#D55E00','Phage-specific IgG recognition\nReplicate agreement and enrichment\nrelative to input-library controls')]:
        flow.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.012',facecolor='white',edgecolor=col,lw=1.2))
        flow.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=8,linespacing=1.35)
    flow.annotate('',xy=(.52,.59),xytext=(.365,.59),arrowprops=dict(arrowstyle='->',color=BLUE,lw=1.2))
    flow.text(.442,.72,'Compare\npeptide frequencies',ha='center',va='bottom',fontsize=7.2)
    flow.annotate('',xy=(.83,.84),xytext=(.83,1.14),arrowprops=dict(arrowstyle='->',color='#D55E00',lw=1.2),annotation_clip=False)
    flow.text(.5,.07,'Controls provide the input-library background for the sequencing readout.',ha='center',fontsize=8,color='.35')
    save(fig,'Figure_2',True)
def figure5():
    source=(ROOT/'source_code/originals/figure5.py').read_text()
    replacements={
      'REVIEW_ROOT = SCRIPT_DIR.parent.parent':'REVIEW_ROOT = SCRIPT_DIR.parent',
      'OUT_DIR = REVIEW_ROOT / "review" / "Figure5_panels"':'OUT_DIR = REVIEW_ROOT / "work" / "figure5"',
      'TABLES = REVIEW_ROOT / "tables"':'TABLES = REVIEW_ROOT / "inputs" / "figure5"',
      'ax.set_yticklabels(["Mucosa-supported CDSs", "CDSs on co-detected vOTUs"])':
      'ax.set_yticklabels([f"Mucosa-supported CDSs (n={int(all_vals.sum())})", f"CDSs on shared representatives (n={int(trans_vals.sum())})"])',
      'ax_a.set_title("1. Candidate defense loci", fontweight="bold", fontsize=14)':
      'ax_a.text(0,0,"20\\nloci",ha="center",va="center",fontsize=16,fontweight="bold")\n    ax_a.set_title("1. Candidate defense/antidefense loci", fontweight="bold", fontsize=13)',
      'ax_c.set_title("3. Candidate AMR call subclasses", fontweight="bold", fontsize=14, pad=34)':
      'ax_c.text(0,0,"30\\ncalls",ha="center",va="center",fontsize=16,fontweight="bold")\n    ax_c.set_title("3. AMR-like homology calls", fontweight="bold", fontsize=14, pad=34)',
    }
    for old,new in replacements.items():assert old in source,old;source=source.replace(old,new,1)
    p=ROOT/'source_code/figure5_adapted.py';p.write_text(source)
    m=load_module('figure5_adapted',p);m.OUT_DIR.mkdir(parents=True,exist_ok=True)
    np.random.seed(7);m.set_pub_style(base_font=13)
    a=Path(m.render_panel_A(None,out_png=str(m.OUT_DIR/'panel_A.png'),dpi=600))
    defense=read('figure5','Figure5C_defense_loci.tsv');amr=read('figure5','Figure5C_AMR_source_calls.tsv')
    c=Path(m.render_panel_C_donuts(defense,amr,out_png=str(m.OUT_DIR/'panel_C.png'),dpi=600))
    b=DATA/'figure5/panel_B.png'
    paths=[a,b,c];inner=6000;label_margin=360;gap=170;top=140;scale=72/600
    sizes=[]
    for path,target in zip(paths,[inner,round(inner*.8),inner]):
        with Image.open(path) as im:sizes.append((target,round(im.height*target/im.width)))
    ys=[top,top+sizes[0][1]+gap,top+sizes[0][1]+gap+sizes[1][1]+gap]
    xs=[label_margin,label_margin+(inner-sizes[1][0])//2,label_margin]
    width=label_margin+inner+180;height=ys[-1]+sizes[-1][1]+140
    doc=fitz.open();page=doc.new_page(width=width*scale,height=height*scale)
    font='/System/Library/Fonts/Supplemental/Arial Bold.ttf';assert Path(font).exists()
    page.insert_font(fontname='PanelArialBold',fontfile=font)
    for path,x,y,(w,h),letter in zip(paths,xs,ys,sizes,'ABC'):
        with fitz.open(path.with_suffix('.pdf')) as src:page.show_pdf_page(fitz.Rect(x*scale,y*scale,(x+w)*scale,(y+h)*scale),src,0)
        fs=108;page.insert_text(((x-int(fs*.9))*scale,(y+int(fs*.1)+fs)*scale),letter,fontname='PanelArialBold',fontsize=fs*scale)
    doc.save(ROOT/'main/Figure_5.pdf',garbage=4,deflate=True);doc.close()
    counts=read('figure5','Figure5A_alluvial_counts.tsv')
    assert counts.mucosa_supported_CDS.sum()==260 and counts.CDS_on_codetected_parents.sum()==54
    assert len(defense.drop_duplicates(['replicon','sys_id']))==20 and len(amr)==30
    dump('Figure_5_data.json',{'CDS_counts':counts.to_dict('records'),'defense_loci':20,'AMR_like_calls':30,
       'panel_B_preserved':sha(DATA/'figure5/panel_B.pdf'),'new_tests':0,'models_refitted':False})
    exports_from_pdf('Figure_5',True)
def figure6():
    style();source=(ROOT/'source_code/originals/figure6.py').read_text()
    changes={
      "import warnings":"import warnings\nimport textwrap",
      'str(row[label]),':'textwrap.fill(str(row[label]), width=23),',
      'expand=(1.10, 1.25),':'expand=(1.16, 1.35),',
      'iter_lim=500':'iter_lim=2000',
      "cb.set_label('IgG-reactivity calls\\n(row z-score)', fontsize=8, labelpad=8)":
      "cb.set_label('Peptide–participant detections\\n(row z-score)', fontsize=8, labelpad=8)",
      "cbar_B.set_label('Reactive peptide groups\\n(mean per participant)', fontsize=8, labelpad=8)":
      "cbar_B.set_label('IgG-recognized peptides\\n(mean per participant)', fontsize=8, labelpad=8)",
      'zero_label=f"Zeros not plotted: {int(row.zeros_not_plotted):,}/{int(row.full_data_observations):,}"':
      'zero_label=f"Zero IgG scores omitted\\n{int(row.zeros_not_plotted):,} / {int(row.full_data_observations):,}"',
      '''f"ρ={row.spearman_rho_descriptive:.2f} (descriptive)\\n"
            f"β={row.beta_category_adjusted:.2f}, q={row.BH_q_three_panels:.2f}"''':
      '''f"β = {row.beta_category_adjusted:.3f}\\n"
            f"P = {row.participant_cluster_t_p:.3f}; q = {row.BH_q_three_panels:.3f}\\n"
            f"ρ = {row.spearman_rho_descriptive:.2f} (descriptive)"''',
      "['by phage host', 'by phage lifecycle', 'by phage protein function']":
      "['Phage host', 'Phage lifestyle', 'Protein function']",
      "replace('Basepalte', 'Baseplate')":"replace('Basepalte', 'Baseplate').replace('_', ' ')",
      'fig_height = 10.5':'fig_height = 11.4',
      'height_ratios=[3.5, 4.0, 2.8]':'height_ratios=[4.1, 4.0, 2.8]',
      'width_ratios=[1, 1]':'width_ratios=[.88, 1.12]',
      'bottom=0.06':'bottom=0.085',
      "create_panel_A(heatmap_df_tmm, ax_A)":"create_panel_A(heatmap_df_tmm, ax_A)\n    ax_A.set_title('Cohort-wide protein-description groups', fontsize=8.5, pad=17)",
      'ax_A.text(-0.15, 1.05':'ax_A.text(-0.15, 1.12',
      "ax.text(0.5,-0.26,zero_label":"ax.text(0.5,-0.32,zero_label",
    }
    for old,new in changes.items():assert old in source,old;source=source.replace(old,new,1)
    source=source.replace("    # Strong repel for better readability\n","    ax.set_xlim(-.5, 4.5)\n    ax.set_ylim(-.15, 1.65)\n    # Strong repel for better readability\n",1)
    p=ROOT/'source_code/figure6_adapted.py';p.write_text(source);m=load_module('figure6_adapted',p)
    import seaborn as sns
    h=read('figure6','Figure6A_protein_description_sets.tsv',0);feat=read('figure6','Figure6B_protein_group_scatter.tsv')
    a=read('figure6','Figure6C_phage_predicted_lifecycle_row_zscore.tsv',0);b=read('figure6','Figure6C_Family_row_zscore.tsv',0)
    sns.set_theme(context='talk',style='white');g1=sns.clustermap(a,cmap='vlag',figsize=(4,4));g2=sns.clustermap(b,cmap='vlag',figsize=(4,4))
    obs=read('figure6','Figure6D_positive_observations.tsv');stats=read('figure6','Figure6D_conditional_model_statistics.tsv')
    models={'statistics':stats,'trends':{c:read('figure6',f'Figure6D_{c}_conditional_trend.tsv') for c in CATEGORIES}}
    np.random.seed(7)
    fig=m.create_multipanel_figure(h,feat,g1,a,g2,b,obs,models,CATEGORIES,output_file=str(ROOT/'work/Figure_6_draft.pdf'),dpi=600)
    checks=[]
    for ax,c in zip(fig.axes[-3:],CATEGORIES):
        d=obs[obs.category_axis.eq(c)];tr=models['trends'][c]
        np.testing.assert_allclose(np.asarray(ax.collections[0].get_offsets()),d[['igg_enrichment_score','relative_abundance_contrast']].to_numpy())
        np.testing.assert_allclose(ax.lines[0].get_xdata(),tr.igg_enrichment_score)
        np.testing.assert_allclose(ax.lines[0].get_ydata(),tr.fitted)
        assert d.participant_id.nunique()==29 and d.igg_enrichment_score.gt(0).all()
        checks.append({'axis':c,'n':len(d),'points_and_trends_equal_saved_data':True})
    assert list(h.sum())==[152,98,101]
    assert int(h.astype(bool).all(axis=1).sum())==31 and len(feat)==37
    dump('Figure_6_data.json',{'set_sizes':h.sum().to_dict(),'triple_description_overlap':31,'scatter_descriptions':37,
       'conditional_models':stats.to_dict('records'),'checks':checks,'models_refitted':False})
    save(fig,'Figure_6',True);plt.close('all')
def figure7():
    style(9);d=read('figure7','Figure7BC_plotted_features.tsv')
    summary=json.loads((DATA/'figure7/Figure7_summary.json').read_text())
    fam=read('figure7','Figure7D_family_counts.tsv')
    groups=[d[d.detection_group.eq(v)] for v in ['Mucosa only','Within-person co-detected']]
    assert list(map(len,groups))==[3121,514]
    assert summary['complete_test_family']==105768 and summary['qualifying_edges']==0 and len(fam)==16
    assert fam.n_unknown_partners.eq(0).all() and fam.n_edges.eq(0).all()
    fig=plt.figure(figsize=(7.2,8.5));gs=fig.add_gridspec(3,2,height_ratios=[1,1,1.05],left=.11,right=.97,top=.92,bottom=.10,hspace=.68,wspace=.48)
    rng=np.random.default_rng(7);metrics=[('log10_len','Sequence length (log10 bp)'),('gc_prop','GC fraction'),('entropy_mono','Mononucleotide entropy'),('orf_prop','Plus-strand ORF density')]
    medians={}
    for i,(col,title) in enumerate(metrics):
        ax=fig.add_subplot(gs[i//2,i%2]);arrs=[g[col].to_numpy() for g in groups]
        for j,(arr,color) in enumerate(zip(arrs,[BLUE,ORANGE])):
            xs=j+rng.normal(0,.06,len(arr));points=ax.scatter(xs,arr,s=7,alpha=.22,c=color,edgecolors='none',zorder=1)
            np.testing.assert_allclose(np.asarray(points.get_offsets())[:,1],arr)
        bp=ax.boxplot(arrs,positions=[0,1],widths=.30,patch_artist=True,showfliers=False,
             medianprops=dict(color='black',lw=1.2),boxprops=dict(lw=.8),whiskerprops=dict(lw=.8),capprops=dict(lw=.8))
        for box,color in zip(bp['boxes'],[BLUE,ORANGE]):box.set_facecolor(color);box.set_alpha(.8)
        ax.set_xticks([0,1],['Mucosa only\nn = 3,121','Within-person shared\nn = 514'],fontsize=8)
        ax.set_title(title,fontsize=9,pad=9);ax.grid(axis='y',alpha=.15,lw=.5);ax.set_axisbelow(True)
        if col=='log10_len':
            medians['length_bp']=[float(g.length_bp.median()) for g in groups]
            ax.text(.5,.97,'Median: 3.28 vs 6.14 kb',transform=ax.transAxes,ha='center',va='top',fontsize=8,
                    bbox=dict(facecolor='white',alpha=.85,edgecolor='none',pad=2))
        if col=='gc_prop':
            medians['GC_fraction']=[float(np.median(x)) for x in arrs]
            ax.text(.5,.97,'Median: 42.0% vs 45.1%',transform=ax.transAxes,ha='center',va='top',fontsize=8,
                    bbox=dict(facecolor='white',alpha=.85,edgecolor='none',pad=2))
        if i==0:ax.text(-.24,1.2,'A',transform=ax.transAxes,fontsize=13,fontweight='bold')
    fig.text(.53,.975,'Sequence characteristics of shared phage-associated representatives',ha='center',fontsize=10.5,fontweight='bold')
    ax=fig.add_subplot(gs[2,0]);panel(ax,'B','CpG profiles adjusted for GC and length')
    for g,color in zip(groups,[BLUE,ORANGE]):
        sc=ax.scatter(g.log10_len,g.cpg_resid,s=6,c=color,alpha=.30,edgecolors='none')
        np.testing.assert_allclose(np.asarray(sc.get_offsets()),g[['log10_len','cpg_resid']].to_numpy())
    bound=max(float(np.quantile(np.abs(d.cpg_resid),.995)),.5);ax.set_ylim(-bound,bound)
    nclip=int((d.cpg_resid.abs()>bound).sum());assert nclip==19
    ax.axhline(0,color='.5',lw=.8);ax.set_xlabel('Sequence length (log10 bp)');ax.set_ylabel('CpG residual')
    ax.text(.02,.02,'19 points outside displayed y range',transform=ax.transAxes,fontsize=7,color='.35',ha='left')
    ax.grid(alpha=.15,lw=.5)
    ax=fig.add_subplot(gs[2,1]);ax.axis('off');panel(ax,'C','Co-enrichment testing')
    ax.text(.02,.90,'105,768 tested sequence pairs\n16 eligible phage-family categories',va='top',fontsize=9,linespacing=1.6)
    ax.text(.02,.58,'0 links met the adjusted threshold',va='top',fontsize=9.5,fontweight='bold')
    ax.text(.02,.38,f"Minimum q = {summary['minimum_q']:.3f}",va='top',fontsize=9)
    ax.text(.02,.18,'Criteria: q ≤ 0.05; φ ≥ 0.25;\nco-enrichment in ≥3 participants',va='top',fontsize=8,linespacing=1.4,color='.3')
    np.testing.assert_allclose(medians['length_bp'],[3281,6139.5])
    dump('Figure_7_data.json',{'n_mucosa_only':3121,'n_shared':514,'medians':medians,'CpG_off_scale':nclip,
         'network_tests':105768,'families':16,'qualifying_edges':0,'minimum_q':summary['minimum_q'],
         'panel_crosswalk':{'old_C':'new_A','old_B':'new_B','old_A_and_D':'new_C'},'new_tests':0,'models_refitted':False})
    save(fig,'Figure_7',True)
