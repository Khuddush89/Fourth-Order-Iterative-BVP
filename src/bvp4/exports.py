"""Export machine-readable tables and record the actual execution environment."""
from pathlib import Path
import csv
import importlib.metadata
import json
import platform
import sys

ROOT = Path(__file__).resolve().parents[2]

def main():
    result = json.loads((ROOT / "results/results.json").read_text())
    target = ROOT / "data/processed"
    target.mkdir(parents=True, exist_ok=True)
    tables = {"lambda_study": result["lambda_study"]}
    for load, mesh in result["mesh"].items():
        tables["mesh_lambda_" + load] = mesh["rows"]
    for name, rows in tables.items():
        keys = list(dict.fromkeys(key for row in rows for key in row))
        with (target / (name + ".csv")).open("w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=keys)
            writer.writeheader()
            writer.writerows(rows)
    metadata = {"python": sys.version, "platform": platform.platform(),
                "dependencies": {name: importlib.metadata.version(name) for name in
                                 ["numpy", "scipy", "matplotlib", "Pillow", "PyYAML"]},
                "randomness": "No random numbers used",
                "norm_grid_points": 4001,
                "note": "Numerical comparisons use tolerances, not bitwise equality."}
    (ROOT / "results/environment.json").write_text(json.dumps(metadata, indent=2) + "\n")

if __name__ == "__main__":
    main()
