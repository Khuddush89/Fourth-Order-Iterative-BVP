"""Run from any working directory: python examples/beam_demo.py --load 10."""
from pathlib import Path
import argparse
import json
import sys
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from bvp4 import solve_nystrom

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--load", type=float, default=10.0)
    parser.add_argument("--intervals", type=int, default=400)
    args = parser.parse_args()
    solution = solve_nystrom(1., 2., args.load, N=args.intervals)
    print(json.dumps({"load": args.load, "N": args.intervals,
                      "max_grid_displacement": float(np.max(solution.u)),
                      "iterations": len(solution.history),
                      "last_increment": solution.history[-1],
                      "third_derivative_at_1": float(solution.derivative_k(1., 3)[0])}, indent=2))

if __name__ == "__main__":
    main()
