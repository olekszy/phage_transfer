from pathlib import Path
import argparse, json, hashlib, shutil
ROOT = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser()
p.add_argument('--figures', nargs='+', default=['1', '2', '3', '5', '6', '7', 'S1', 'S2', 'S6', 'S7', 'S11', 'S12', 'S13'])
p.add_argument('--finalize', action='store_true')
p.add_argument('--check-inputs', action='store_true')
a = p.parse_args()
m = json.loads((ROOT / 'validation/input_manifest.json').read_text())
checked = [r for r in m['inputs'] if not str(r['copy']).endswith('.py')]
for r in checked:
    f = ROOT / r['copy']
    assert f.is_file() and hashlib.sha256(f.read_bytes()).hexdigest() == r['sha256']
if a.check_inputs:
    print(json.dumps({'status': 'PASS', 'frozen_inputs': len(checked)}))
    raise SystemExit
for d in ['main', 'supplementary', 'work', 'review/previews', 'validation']:
    (ROOT / d).mkdir(parents=True, exist_ok=True)
for n in [4, 8]:
    for ext in ['png', 'pdf', 'eps']:
        shutil.copy2(ROOT / f'inputs/baseline/main/Figure_{n}.{ext}', ROOT / f'main/Figure_{n}.{ext}')
for n in [3, 4, 5, 8, 9, 10]:
    shutil.copy2(ROOT / f'inputs/baseline/supplementary/Figure_S{n}.png', ROOT / f'supplementary/Figure_S{n}.png')
import production_figures as f
if a.finalize:
    f.finalize()
else:
    for n in a.figures:
        if n in ['3', '7']:
            import approved_figures_20261220 as approved
            getattr(approved, 'figure' + n)()
        elif n in ['5', '6', 'S2']:
            getattr(f, 'figure' + n)()
        elif n.startswith('S'):
            import supplementary_figures as s
            getattr(s, 'figure' + n)()
        else:
            import main_figures as g
            getattr(g, 'figure' + n)()
