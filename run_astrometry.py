import subprocess
import time
import glob
import os

def run_astrometry_pipeline(arg):
    start = time.time()

    # Run the Python scripts in order with argument
    scripts = [
        "full_gaia_query.py",
        "epoch_conversion_full_eq_obs.py",
        "final_transformations.py",
        "update_wcs_server.py"
    ]

    for script in scripts:
        print(f"Running {script}...")
        subprocess.run(["python", script, arg], check=True)

    # Remove unwanted files in ../extras/
    patterns = ["*.txt", "*.dat", "chunk*.fits", "new*.fits", "chunk*.pdf"]
    extras_path = os.path.abspath(os.path.join("..", "extras"))

    for pattern in patterns:
        for file in glob.glob(os.path.join(extras_path, pattern)):
            print(f"Removing {file}")
            os.remove(file)

    end = time.time()
    print(f"Execution time was {int(end - start)} seconds.")

import sys
files = sys.argv[1:]
# Example usage
run_astrometry_pipeline(files)
