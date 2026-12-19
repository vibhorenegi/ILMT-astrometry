#!/bin/sh
# Run the ILMT astrometry pipeline on one or more frames.
# Usage: sh run_astrometry.sh frame1.fits [frame2.fits ...]
DIR="$(cd "$(dirname "$0")" && pwd)"
python "$DIR/run_astrometry.py" "$@"
