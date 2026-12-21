from pathlib import Path
from zipfile import ZipFile
import argparse, hashlib, json, shutil, subprocess, sys
HERE = Path(__file__).resolve().parent
p = argparse.ArgumentParser()
g = p.add_mutually_exclusive_group(required=True)
g.add_argument('--input-archive', type=Path, help='Spectrum02548-26_reproduction_inputs.zip release asset')
g.add_argument('--input-dir', type=Path, help='Extracted release asset containing input_manifest.json and objects/')
p.add_argument('--output-dir', type=Path, required=True, help='A new, empty directory for inputs, working files and generated plots')
p.add_argument('--task', choices=['check', 'figures', 'analyses'], default='figures')
p.add_argument('--figures', nargs='+', default=['1', '2', '3', '5', '6', '7', 'S1', 'S2', 'S6', 'S7', 'S11', 'S12', 'S13'])
p.add_argument('--analysis-steps', nargs='+', choices=['phagescan', 'detection', 'depth', 'annotations', 'igg', 'igg_sensitivity', 'sequence', 'call_comparison'], default=['phagescan', 'detection', 'depth', 'annotations', 'igg', 'igg_sensitivity', 'sequence', 'call_comparison'])
a = p.parse_args()
out = a.output_dir.resolve()
if out.exists():
    raise SystemExit('Choose a new --output-dir; existing results are never overwritten.')
out.mkdir(parents=True)
source = HERE / 'revision_20261220'
shutil.copytree(source, out, dirs_exist_ok=True, ignore=shutil.ignore_patterns('__pycache__'))
z = ZipFile(a.input_archive) if a.input_archive else None

def read(n):
    return z.read(n) if z else (a.input_dir / n).read_bytes()
manifest = json.loads(read('input_manifest.json'))
expected = json.loads((source / 'input_manifest.json').read_text())
if manifest != expected:
    raise SystemExit('Input archive does not match this code release.')
for r in manifest['files']:
    rel = Path(r['path'])
    if rel.is_absolute() or '..' in rel.parts:
        raise SystemExit('Invalid input path.')
    data = read('objects/' + r['sha256'])
    if hashlib.sha256(data).hexdigest() != r['sha256'] or len(data) != r['bytes']:
        raise SystemExit('Checksum mismatch: ' + r['path'])
    dest = out / rel
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(data)
if z:
    z.close()
supp = out / 'Spectrum02548-26_analysis/supplements'
supp.mkdir(parents=True, exist_ok=True)
for f in (out / 'supplements').glob('*.xlsx'):
    shutil.copy2(f, supp / f.name)
for tree in ['Spectrum02548-26_analysis', 'data_validation_revision']:
    for folder in ['tables', 'validation', 'support', 'review', 'figures', 'supplements', 'archive']:
        (out / tree / folder).mkdir(parents=True, exist_ok=True)
base = out / 'Spectrum02548-26_analysis'
locations = json.loads((base / 'approved_figures/input_locations.json').read_text())
f6 = base / 'approved_figures/figure6'
(f6 / 'inputs').mkdir(parents=True, exist_ok=True)
for name, row in locations['figure6'].items():
    source = base / row['archive_path']
    if hashlib.sha256(source.read_bytes()).hexdigest() != row['sha256']:
        raise SystemExit('Input alias checksum mismatch: ' + name)
    shutil.copy2(source, f6 / 'inputs' / name)
for folder in ['tables', 'validation', 'figures', 'review']:
    (f6 / folder).mkdir(exist_ok=True)
if a.task == 'analyses':
    steps = {'phagescan': [base / 'upstream_phagescan/phagescan_analysis.py'], 'detection': [base / 'source_code/prepare_detection_tables.py'], 'depth': [base / 'source_code/trimmed_rarefaction.py'], 'annotations': [out / 'data_validation_revision/source_code/prepare_figure5.py', out / 'data_validation_revision/source_code/validate_figure5.py'], 'igg': [f6 / 'source_code/prepare_adjusted_data.py', f6 / 'source_code/validate_conditional_models.py'], 'igg_sensitivity': [out / 'data_validation_revision/source_code/prepare_figure6_sensitivity.py'], 'sequence': [out / 'data_validation_revision/source_code/prepare_figure7.py'], 'call_comparison': [base / 'upstream_phagescan/old_vs_new/source_code/compare_calls.py']}
    for step in a.analysis_steps:
        for script in steps[step]:
            print('Running', step, script.name, flush=True)
            subprocess.run([sys.executable, '-B', str(script)], check=True, cwd=out)
fig = out / 'figure_revision/source_code/build_figures.py'
subprocess.run([sys.executable, '-B', str(fig), '--check-inputs'], check=True)
print('Verified', len(manifest['files']), 'frozen inputs.', flush=True)
if a.task == 'figures':
    subprocess.run([sys.executable, '-B', str(fig), '--figures', *a.figures], check=True)
print('Working directory:', out)
