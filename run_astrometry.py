#!/usr/bin/env python
"""
Run the full ILMT astrometry pipeline on one or more raw TDI frames.

Usage:
    python run_astrometry.py frame1.fits [frame2.fits ...] [--keep-intermediate]

Output folders and the Gaia catalogue path are set in scripts/config.py
(or through the ILMT_* environment variables described there).
"""
import argparse
import glob
import os
import subprocess
import sys
import time

SCRIPTS_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'scripts')

STEPS = [
    'full_gaia_query.py',         # 1. source extraction + Gaia cross-match
    'epoch_conversion.py',        # 2. Gaia positions -> epoch of observation
    'final_transformations.py',   # 3. fit pixel -> sky transformation
    'update_wcs.py',              # 4. write the new WCS into the frame
    'final_gaia_query.py',        # 5. check the result against Gaia (J2000)
]

# Intermediate files removed from the extras folder after each frame
CLEANUP_PATTERNS = ['*.txt', '*.dat', 'chunk*.fits', 'new*.fits', 'chunk*.pdf']


def run_pipeline(fits_file, keep_intermediate=False):
    start = time.time()
    fits_file = os.path.abspath(fits_file)
    print(f'\n=== {os.path.basename(fits_file)} ===')

    for script in STEPS:
        print(f'Running {script} ...')
        subprocess.run([sys.executable, os.path.join(SCRIPTS_DIR, script), fits_file], check=True)

    if not keep_intermediate:
        sys.path.insert(0, SCRIPTS_DIR)
        from config import extras_path
        for pattern in CLEANUP_PATTERNS:
            for f in glob.glob(os.path.join(extras_path, pattern)):
                os.remove(f)

    print(f'Execution time was {int(time.time() - start)} seconds.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='ILMT astrometry pipeline')
    parser.add_argument('fits_files', nargs='+', help='raw ILMT TDI frame(s)')
    parser.add_argument('--keep-intermediate', action='store_true',
                        help='do not delete intermediate files in the extras folder')
    args = parser.parse_args()

    for fits_file in args.fits_files:
        run_pipeline(fits_file, args.keep_intermediate)
