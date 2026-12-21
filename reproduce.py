#!/usr/bin/env python3
"""Materialize verified release inputs into a separate work directory."""
from pathlib import Path
from zipfile import ZipFile
import argparse,hashlib,json,shutil,subprocess,sys
HERE=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
g=p.add_mutually_exclusive_group(required=True)
g.add_argument('--input-archive',type=Path,help='Spectrum02548-26_reproduction_inputs.zip release asset')
g.add_argument('--input-dir',type=Path,help='Extracted release asset containing input_manifest.json and objects/')
p.add_argument('--output-dir',type=Path,required=True,help='A new, empty directory for inputs, working files and generated plots')
p.add_argument('--task',choices=['check','figures'],default='figures')
p.add_argument('--figures',nargs='+',default=['1','2','3','5','6','7','S1','S2','S6','S7','S11','S12','S13'])
a=p.parse_args()
out=a.output_dir.resolve()
if out.exists():raise SystemExit('Choose a new --output-dir; existing results are never overwritten.')
out.mkdir(parents=True)
source=HERE/'revision_20261220'
shutil.copytree(source,out,dirs_exist_ok=True,ignore=shutil.ignore_patterns('__pycache__'))
z=ZipFile(a.input_archive) if a.input_archive else None
def read(n):return z.read(n) if z else (a.input_dir/n).read_bytes()
manifest=json.loads(read('input_manifest.json'))
expected=json.loads((source/'input_manifest.json').read_text())
if manifest!=expected:raise SystemExit('Input archive does not match this code release.')
for r in manifest['files']:
 rel=Path(r['path'])
 if rel.is_absolute() or '..' in rel.parts:raise SystemExit('Invalid input path.')
 data=read('objects/'+r['sha256'])
 if hashlib.sha256(data).hexdigest()!=r['sha256'] or len(data)!=r['bytes']:raise SystemExit('Checksum mismatch: '+r['path'])
 dest=out/rel;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(data)
if z:z.close()
# Preserve the expected workbook locations for optional table scripts.
supp=out/'Spectrum02548-26_analysis/supplements';supp.mkdir(parents=True,exist_ok=True)
for f in (out/'supplements').glob('*.xlsx'):shutil.copy2(f,supp/f.name)
for tree in ['Spectrum02548-26_analysis','data_validation_revision']:
 for folder in ['tables','validation','support','review','figures','supplements','archive']:(out/tree/folder).mkdir(parents=True,exist_ok=True)
fig=out/'figure_revision/source_code/build_figures.py'
subprocess.run([sys.executable,'-B',str(fig),'--check-inputs'],check=True)
print('Verified',len(manifest['files']),'frozen inputs.',flush=True)
if a.task=='figures':
 subprocess.run([sys.executable,'-B',str(fig),'--figures',*a.figures],check=True)
print('Working directory:',out)
