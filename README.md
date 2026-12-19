# ILMT-astrometry

This pipeline performs precise astrometry on International Liquid Mirror Telescope (ILMT) TDI frames and writes the updated WCS information into the files. It is described in [Negi et al. (2026), PASP 138, 074506](https://doi.org/10.1088/1538-3873/ae863d).

![Astrometric residuals of a calibrated ILMT frame against Gaia DR3](docs/images/astrometric_residuals.png)

*Positions from a calibrated ILMT i-band frame (20240207-0006) compared with ~15,300 Gaia DR3 stars (J2000). Left: offsets in RA and Dec with the 1σ ellipse. Middle: their distributions (robust σ ≈ 0.12″ in RA, 0.10″ in Dec). Right: median offset along the drift scan.*

## Installation

```bash
git clone https://github.com/vibhorenegi/ILMT-astrometry.git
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
docs/images/         figures used in this README
```

## How to cite

If you use this pipeline in your work, please cite:

> Negi, V., Dukiya, N., Mehra, G. S., et al. 2026, *Astrometric Calibration of the 4 m International Liquid Mirror Telescope Observations*, PASP, 138, 074506. [doi:10.1088/1538-3873/ae863d](https://doi.org/10.1088/1538-3873/ae863d) · [ADS](https://ui.adsabs.harvard.edu/abs/2026PASP..138g4506N/abstract)

```bibtex
@article{Negi2026,
  author  = {Negi, Vibhore and Dukiya, Naveen and Mehra, Gokul Singh and Ailawadhi, Bhavya and
             Dubey, Monalisa and Filali, Sara and Hickson, Paul and Kumar, Brajesh and
             Kumari, Priyanshi and Mishra, Sapna and Misra, Kuntal and Pradhan, Bikram and
             Pranshu, Kumar and Surdej, Jean and Yadav, Sarvesh Kumar},
  title   = {Astrometric Calibration of the 4 m International Liquid Mirror Telescope Observations},
  journal = {Publications of the Astronomical Society of the Pacific},
  year    = {2026},
  volume  = {138},
  number  = {7},
  pages   = {074506},
  doi     = {10.1088/1538-3873/ae863d}
}
```
