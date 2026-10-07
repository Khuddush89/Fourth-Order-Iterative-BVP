"""Regenerate computational outputs without touching any manuscript files."""
from pathlib import Path
import argparse
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parent

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures-only", action="store_true", help="Reuse existing results JSON")
    parser.add_argument("--no-motion", action="store_true", help="Skip GIF and branding generation")
    args = parser.parse_args()
    env = os.environ.copy()
    env["PYTHONPATH"] = str(ROOT / "src") + os.pathsep + env.get("PYTHONPATH", "")
    env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", MPLBACKEND="Agg")
    modules = [] if args.figures_only else ["bvp4.experiments", "bvp4.exports"]
    modules += ["bvp4.figures"]
    if not args.no_motion:
        modules += ["bvp4.motion"]
    for module in modules:
        print(f"Running {module}", flush=True)
        subprocess.run([sys.executable, "-m", module], cwd=ROOT, env=env, check=True)
    print("Done: results/, data/processed/, figures/, assets/")

if __name__ == "__main__":
    main()
