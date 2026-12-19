"""
Paths used by the ILMT astrometry pipeline.

Every path can be overridden with an environment variable, so nothing in the
scripts needs to be edited to run on another machine:

    ILMT_OUTPUT_DIR    base folder for all outputs     (default: <repo>/output)
    ILMT_EXTRAS_DIR    intermediate files              (default: $ILMT_OUTPUT_DIR/extras)
    ILMT_PLOT_DIR      diagnostic plots                (default: $ILMT_OUTPUT_DIR/plots)
    ILMT_OFFSETS_DIR   final Gaia offset catalogues    (default: $ILMT_OUTPUT_DIR/offsets)
    ILMT_GAIA_CATALOG  local Gaia DR3 catalogue (FITS) (default: <repo>/data/GAIA_DR3_ILMT_full.fits)

Example:
    export ILMT_OUTPUT_DIR=/path/to/ILMT_astrometry
    export ILMT_GAIA_CATALOG=/path/to/GAIA_DR3_ILMT_full.fits
"""
import os

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _dir(env_name, default):
    path = os.path.join(os.path.expanduser(os.environ.get(env_name, default)), '')
    os.makedirs(path, exist_ok=True)
    return path


OUTPUT_DIR = _dir('ILMT_OUTPUT_DIR', os.path.join(REPO_DIR, 'output'))
extras_path = _dir('ILMT_EXTRAS_DIR', os.path.join(OUTPUT_DIR, 'extras'))
plot_path = _dir('ILMT_PLOT_DIR', os.path.join(OUTPUT_DIR, 'plots'))
offsets_path = _dir('ILMT_OFFSETS_DIR', os.path.join(OUTPUT_DIR, 'offsets'))

GAIA_CATALOG = os.path.expanduser(os.environ.get(
    'ILMT_GAIA_CATALOG', os.path.join(REPO_DIR, 'data', 'GAIA_DR3_ILMT_full.fits')))
