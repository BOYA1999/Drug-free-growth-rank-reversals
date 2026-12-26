"""Verify the input package, replay the numerical analysis and regenerate the figures."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
STEMS = ('Fig1_imatinib','Fig2_overlap','Fig3_growth','Fig4_reliability','Fig5_L248',
         'Fig6_labels','FigS1_landscape','FigS2_ranks','FigS3_sensitivity')


def check_files(hashes):
    for path, target in hashes.items():
        if hashlib.sha256((ROOT / path).read_bytes()).hexdigest() != target:
            raise ValueError(f'Checksum mismatch for {path}')
    print('Verified', len(hashes), 'files.', flush=True)


def verify():
    entries = (ROOT / 'SHA256SUMS.txt').read_text(encoding='utf8').splitlines()
    check_files({name: digest for digest, name in (row.split('  ', 1) for row in entries)})


def execute(script, *args):
    env = os.environ.copy()
    env.update(PYTHONIOENCODING='utf-8', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1',
               OMP_NUM_THREADS='1')
    print('Running', script, flush=True)
    subprocess.run([sys.executable, '-B', str(ROOT / script), *args], cwd=ROOT,
                   check=True, env=env)


def inspect_figures(proof):
    import fitz
    from PIL import Image
    for stem in STEMS:
        with fitz.open(ROOT / 'figures' / (stem + '.pdf')) as doc:
            assert len(doc) == 1
            assert abs(doc[0].rect.width * 25.4 / 72 - 174) < .01
            assert '\ufffd' not in doc[0].get_text()
        with Image.open(ROOT / 'figures' / (stem + '.png')) as img:
            assert 1396 <= img.width <= 1400
            img.load()
        if not proof:
            with Image.open(ROOT / 'tiff' / (stem + '.tif')) as img:
                assert img.info['dpi'] == (600, 600) and img.mode == 'RGB'
                assert img.info['compression'] == 'tiff_lzw' and 4109 <= img.width <= 4112
                img.load()
    print('Verified all nine figure sets.', flush=True)


def main():
    if not __debug__:
        raise RuntimeError('Please run without -O to retain numerical assertions.')
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--verify', action='store_true', help='Verify the archive contents and exit.')
    mode.add_argument('--tables', action='store_true', help='Run the statistical analysis only.')
    p.add_argument('--proof', action='store_true', help='Generate PDF and PNG only, skipping TIFF export.')
    p.add_argument('--portable', action='store_true',
                   help='Keep input checks and assertions, omit byte checks for regenerated CSV files.')
    args = p.parse_args()
    verify()
    if args.verify:
        return
    execute('run.py', *(['--numeric-only'] if args.portable else []))
    if args.tables:
        return
    execute('src/plot_null.py')
    execute('structure/render.py')
    execute('src/figures.py', *(['--proof'] if args.proof else []))
    if not args.portable:
        check_files(json.loads((ROOT / 'expected_plot_data.json').read_text(encoding='utf8')))
    inspect_figures(args.proof)


if __name__ == '__main__':
    main()
