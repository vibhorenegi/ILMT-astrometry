# ILMT-astrometry

This pipeline performs precise astrometry on International Liquid Mirror Telescope (ILMT) TDI frames and writes the updated WCS information into the files.

## Installation

```bash
git clone https://github.com/Vibhore-ARIES/ILMT-astrometry.git
cd ILMT-astrometry
pip install -r requirements.txt
```

The pipeline cross-matches against a **local Gaia DR3 catalogue** covering the ILMT strip (`GAIA_DR3_ILMT_full.fits`). It is not included in this repository. Either place it at `data/GAIA_DR3_ILMT_full.fits` or point to it with an environment variable (see below).

## Usage

Download a raw TDI frame from the ILMT cloud and run:

```bash
python run_astrometry.py frame.fits
```

or, for several frames:

```bash
sh run_astrometry.sh *.fits
```

Add `--keep-intermediate` to keep the intermediate text files in the `extras` folder.

The calibrated frame is written next to the input frame as `<name>_<filter>_<start RA>.fits`.

## Configuration

All paths are set in [`scripts/config.py`](scripts/config.py). Each can be overridden with an environment variable:

| Variable | Purpose | Default |
|---|---|---|
| `ILMT_OUTPUT_DIR` | base folder for outputs | `output/` in the repo |
| `ILMT_EXTRAS_DIR` | intermediate files | `$ILMT_OUTPUT_DIR/extras` |
| `ILMT_PLOT_DIR` | diagnostic plots | `$ILMT_OUTPUT_DIR/plots` |
| `ILMT_OFFSETS_DIR` | Gaia offset catalogues (CSV / Parquet) | `$ILMT_OUTPUT_DIR/offsets` |
| `ILMT_GAIA_CATALOG` | local Gaia DR3 catalogue | `data/GAIA_DR3_ILMT_full.fits` |

Example:

```bash
export ILMT_GAIA_CATALOG=/path/to/GAIA_DR3_ILMT_full.fits
export ILMT_OUTPUT_DIR=/path/to/ILMT_astrometry
```

## Pipeline steps

`run_astrometry.py` runs these scripts from `scripts/` in order. Each one takes the FITS frame as its argument.

| Step | Script | What it does |
|---|---|---|
| 1 | `full_gaia_query.py` | Extracts sources with `sep` and cross-matches them with Gaia DR3 (1″, no companions), keeping proper motions and parallaxes |
| 2 | `epoch_conversion.py` | Propagates Gaia positions to the epoch of observation (`DATE-OBS`) with proper motion, parallax and precession |
| 3 | `final_transformations.py` | Fits the pixel-to-sky transformation and writes the coefficients to `<name>_ast.fits` |
| 4 | `update_wcs.py` | Converts the fitted relation into a WCS header, checks it against the fit, and saves the calibrated frame |
| 5 | `final_gaia_query.py` | Validates the calibrated frame against Gaia (J2000) and saves offset plots and catalogues |

## Repository layout

```
run_astrometry.py    pipeline runner
run_astrometry.sh    shell wrapper
requirements.txt     Python dependencies
scripts/             current pipeline (steps 1-5) and config.py
legacy/              earlier versions and chunk-based scripts, kept for reference
data/                place the Gaia catalogue here (not tracked)
```
