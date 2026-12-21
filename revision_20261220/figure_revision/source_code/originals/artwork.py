#!/usr/bin/env python3
"""Restore original artwork and plotting style from frozen tables; no scientific reprocessing."""
from pathlib import Path
import argparse,os,json,hashlib,re,zlib,base64,textwrap
ap=argparse.ArgumentParser()
ap.add_argument("--data-dir",type=Path);ap.add_argument("--asset-dir",type=Path);ap.add_argument("--output-dir",type=Path)
args=ap.parse_args();ROOT=Path(__file__).resolve().parents[1]
DATA=args.data_dir or (ROOT if (ROOT/"tables").exists() else ROOT.parent/"Spectrum02548-26_revision_round3_20261118")
ASSETS=args.asset_dir or ROOT/"AUTHOR_REFERENCE/figure_sources/artwork/assets"
OUT=args.output_dir or ROOT/"AUTHOR_REFERENCE/figure_rendering/artwork";OUT.mkdir(parents=True,exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR",str(OUT/".mplconfig"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,Circle
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np,pandas as pd
from PIL import Image
import fitz
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8.5,"axes.labelsize":8.5,"axes.titlesize":10,"xtick.labelsize":8,"ytick.labelsize":8,"legend.fontsize":8,"axes.linewidth":.8,"lines.linewidth":1.3,"axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42,"ps.fonttype":42,"svg.fonttype":"none","savefig.facecolor":"white","figure.facecolor":"white","text.color":"#222222","axes.labelcolor":"#222222","xtick.color":"#333333","ytick.color":"#333333"})
BLUE="#0072B2";GREEN="#009E73";ORANGE="#E69F00";RED="#D55E00";GRAY="#9A9A9A";DARK="#303B45"
inputs={};records={};checks=[];plotted={}
def check(n,ok):
 checks.append({"check":n,"passed":bool(ok)});assert ok,n
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(n):
 p=DATA/"tables"/(n+".tsv");inputs["tables/"+p.name]=sha(p);return pd.read_csv(p,sep="\t")
def source_image(n):
 p=next(ASSETS/f"Figure_{n}.{e}" for e in ["webp","png"] if (ASSETS/f"Figure_{n}.{e}").exists())
 inputs["figure_assets/"+p.name]=sha(p)
 im=Image.open(p).convert("RGBA");bg=Image.new("RGBA",im.size,"white");bg.alpha_composite(im);return bg.convert("RGB")
def title(ax,letter,t):
 ax.text(0,1.055,letter,transform=ax.transAxes,fontsize=12,fontweight="bold",va="bottom")
 ax.annotate(t,xy=(0,1.055),xycoords="axes fraction",xytext=(17,0),textcoords="offset points",fontsize=9.6,va="bottom")
def grid(ax,direction="y"):
 ax.set_axisbelow(True);ax.grid(axis=direction,color="#E7E7E7",lw=.55);ax.tick_params(length=3,width=.7)
def blend(col,frac=.65):
 import matplotlib.colors as mc
 return tuple((1-frac)*np.array(mc.to_rgb(col))+frac)
def compress_eps_images(path):
 """Losslessly compress RGB streams; retain vector marks and text."""
 s=path.read_text();compressed=[]
 pattern=r"/DataString (\d+) string def\n(\d+ \d+ 8 \[ [^\n]+ \])\n\{\ncurrentfile DataString readhexstring pop\n\} bind false 3 colorimage\n([0-9a-f\n]+)\ngrestore"
 def sub(m):
  data=bytes.fromhex(m[3]);enc=base64.a85encode(zlib.compress(data,9),wrapcol=100).decode()+"~>"
  check(path.stem+" EPS image round-trip "+str(len(compressed)),zlib.decompress(base64.a85decode(enc[:-2]))==data);compressed.append(len(data))
  return f"/DataString {m[1]} string def\n/DataFile currentfile /ASCII85Decode filter /FlateDecode filter def\n{m[2]}\n{{DataFile DataString readstring pop}} bind false 3 colorimage\n{enc}\nDataFile closefile\ngrestore"
 s=re.sub(pattern,sub,s)
 if compressed:path.write_text(s.replace("%%LanguageLevel: 2","%%LanguageLevel: 3"))
def finish(n,fig,description,raster=False):
 name=f"Figure_{n}";fig.canvas.draw()
 for ext in ["pdf","svg","eps"]:fig.savefig(OUT/f"{name}.{ext}",dpi=300,facecolor="white")
 compress_eps_images(OUT/f"{name}.eps")
 with fitz.open(OUT/f"{name}.pdf") as d:
  page=d[0];pix=page.get_pixmap(dpi=600,alpha=False)
  Image.frombytes("RGB",(pix.width,pix.height),pix.samples).save(OUT/f"{name}.png",dpi=(600,600))
  check(name+" one-page PDF",len(d)==1)
  spans=[s for b in page.get_text("dict")["blocks"] if "lines" in b for l in b["lines"] for s in l["spans"]]
  outside=[s["text"] for s in spans if s["text"].strip() and (s["bbox"][0]<0 or s["bbox"][1]<0 or s["bbox"][2]>page.rect.width+.1 or s["bbox"][3]>page.rect.height+.1)]
  check(name+" text inside canvas",not outside)
  page.get_pixmap(dpi=125,alpha=False).save(OUT/f"{name}_preview.png");size=[page.rect.width/72,page.rect.height/72]
 check(name+" EPS below 20 MB",(OUT/f"{name}.eps").stat().st_size<20_000_000)
 records[name]={"description":description,"size_inches":size,"artwork":"Original raster illustration with editable vector overlays" if raster else "Vector plots and text","png_dpi":600,"formats":["pdf","png","eps","svg"],"files":{ext:sha(OUT/f"{name}.{ext}") for ext in ["pdf","png","eps","svg"]}}
 plt.close(fig)
 print("Rendered",name,flush=True)
def image_ax(fig,im,rect):
 ax=fig.add_axes(rect);ax.imshow(im,interpolation="none");ax.set(xlim=(0,im.width),ylim=(im.height,0));ax.axis("off");return ax
def overlay(ax,rect,text,size=8.4,color=DARK):
 x,y,w,h=rect;ax.add_patch(Rectangle((x,y),w,h,facecolor="white",edgecolor="none",zorder=5))
 ax.text(x+w/2,y+h/2,text,ha="center",va="center",fontsize=size,color=color,zorder=6,linespacing=1.25)
# Figure 1: original illustration.
im=source_image(1);fig=plt.figure(figsize=(7.1,4.15));ax=image_ax(fig,im,[.015,.08,.97,.85])
overlay(ax,(50,1880,1350,240),"37 participants",8.5)
overlay(ax,(4670,360,1300,350),"Mucosal phage DNA\n37 libraries",8.5,BLUE)
overlay(ax,(4670,1290,1300,350),"Serum phage DNA\n37 libraries",8.5,GREEN)
overlay(ax,(4030,2640,1940,400),"Phage-specific IgG profiling\n30 participants · 2 IP libraries each",8.4,RED)
ax.text(3260,1040,"Mucosal VLP enrichment\nDNase · WGA",ha="center",va="center",fontsize=7.7,zorder=7)
ax.text(3260,1900,"Serum total DNA · WGA",ha="center",va="center",fontsize=7.7,zorder=7)
ax.text(3260,2940,"Peptide-display IP",ha="center",va="center",fontsize=7.7,zorder=7)
fig.text(.5,.035,"Cross-sectional sampling during diagnostic colonoscopy",ha="center",fontsize=8,color="#555555")
finish(1,fig,"Original study illustration; corrected cohort and processing labels.",True)
# Figure 2: original six illustrated assay steps.
im=source_image(2);fig=plt.figure(figsize=(7.1,5.25));ax=image_ax(fig,im,[.01,.08,.98,.91])
for rect,txt in [
 ((20,350,300,120),"Tile structural proteins\n56-aa peptides; 28-aa offset"),
 ((445,380,350,110),"Synthesize the\noligonucleotide library"),
 ((890,350,420,130),"Construct the T7\npeptide-display library"),
 ((185,872,285,130),"Incubate with\nhuman serum"),
 ((625,920,310,82),"Immunoprecipitate with\nProtein A/G beads"),
 ((1130,916,285,86),"Sequence inserts\nand identify peptides")]:overlay(ax,rect,txt,8.4)
fig.text(.5,.035,"Readout: phage-specific IgG reactivity supported by both IP replicates",ha="center",fontsize=8.2,color="#555555")
finish(2,fig,"Original six-step PhageScan illustration with editable labels.",True)
# Figure 8: original anatomical artwork, numbered filters removed.
im=source_image(8);fig=plt.figure(figsize=(7.1,9.0));ax=image_ax(fig,im,[.015,.025,.705,.90])
for x,y,r in [(.043,.348,.024),(.339,.365,.024),(.440,.524,.028),(.754,.631,.028),(.832,.386,.026),(.412,.758,.028)]:
 cx=x*im.width;cy=y*im.height;rr=r*im.width;bg=tuple(v/255 for v in im.getpixel((int(min(im.width-1,cx+rr+8)),int(cy))))
 ax.add_patch(Circle((cx,cy),rr,facecolor=("white" if y>.5 else bg),edgecolor="none",zorder=5))
fig.text(.05,.974,"Phage distribution and host recognition across compartments",fontsize=10.2,fontweight="bold",va="top")
fig.text(.05,.947,"Paired human sequence and IgG profiles; oral T4 experiments in mice.",fontsize=8,color="#555555",va="top")
# Font files are mandatory; no serif substitution is permitted.
from matplotlib.font_manager import FontProperties, findfont
font_regular = Path(findfont(FontProperties(family="Times New Roman",weight="normal"),fallback_to_default=False))
font_bold = Path(findfont(FontProperties(family="Times New Roman",weight="bold"),fallback_to_default=False))
regular = FontProperties(fname=font_regular)
bold = FontProperties(fname=font_bold)
check("Figure 8 real Times New Roman regular",regular.get_name()=="Times New Roman")
check("Figure 8 real Times New Roman bold",bold.get_name()=="Times New Roman" and font_bold!=font_regular)
right_text=[]
def right(y,text,size=8,weight="normal",**kw):
 t=fig.text(.86,y,text,fontsize=size,fontproperties=(bold if weight=="bold" else regular),
            ha="center",multialignment="center",**kw)
 right_text.append(t)
 return t
right(.89,"MEASURED\nREADOUTS",size=8.5,weight="bold",color=DARK,linespacing=1.4)
for y,color,head,body in [(.79,BLUE,"Mucosal phage DNA","Sequences detected\nin colonic biopsies"),(.63,GREEN,"Serum phage DNA","Sequences detected\nin peripheral blood"),(.47,RED,"Phage-specific IgG","Reactivity to\nphage-derived peptides"),(.31,ORANGE,"Infectious T4","Blood recovery after\noral exposure in mice")]:
 fig.lines.append(Line2D([.75,.97],[y+.04,y+.04],transform=fig.transFigure,color=color,lw=2))
 right(y,head,size=8.4,weight="bold",color=color,va="top")
 right(y-.033,body,size=8.1,va="top",linespacing=1.4)
right(.15,"Illustrated routes\nand mechanisms\nremain hypotheses.",size=8,color="#555555",va="top",linespacing=1.5)
fig.canvas.draw()
font_record={"regular":{"path":str(font_regular),"sha256":sha(font_regular)},
             "bold":{"path":str(font_bold),"sha256":sha(font_bold)},"blocks":[]}
for t in right_text:
 bbox=t.get_window_extent(fig.canvas.get_renderer()).transformed(fig.transFigure.inverted())
 check("Figure 8 centered block "+t.get_text().splitlines()[0],abs((bbox.x0+bbox.x1)/2-.86)<1e-9 and t.get_ha()=="center" and t._get_multialignment()=="center")
 font_record["blocks"].append({"text":t.get_text(),"x":t.get_position()[0],"y":t.get_position()[1],
    "ha":t.get_ha(),"multialignment":t._get_multialignment(),"font_file":t.get_fontproperties().get_file(),
    "bbox_center_x":(bbox.x0+bbox.x1)/2})
(OUT/"Figure_8_text_validation.json").write_text(json.dumps(font_record,indent=2)+"\n")
finish(8,fig,"Original anatomical illustration with numbered filters removed and measured readouts distinguished from hypotheses.",True)
(OUT/"artwork_plotted_values.json").write_text(json.dumps(plotted,indent=2,default=lambda x:x.item() if hasattr(x,"item") else str(x))+"\n")
(OUT/"artwork_provenance.json").write_text(json.dumps({"input_sha256":inputs,"figures":records,"checks":checks,"scope":"Restoration of original artwork and presentation; frozen biological results. Original raster artwork embedded with vector overlays; data plots and text remain vector.","jitter_seed":20261120},indent=2)+"\n")
print(json.dumps({"figures":len(records),"checks":len(checks),"output":str(OUT)},indent=2))
