# Computational data

No external observational dataset is used. `reference/source_results.json` is the unchanged numerical record supplied with the revision archive. `processed/` contains tables exported from regenerated `results/results.json` and `motion_data.npz` produced by `bvp4.motion`.

NPZ keys: `z`, `loads`, `displacement`, `feedback`, `sensing`, `picard_iterates`, `picard_increments`, `sources`, `kernel_sections`. Rows in load-dependent arrays correspond to `loads`; rows in kernel sections correspond to `sources`. Arrays are float64. Spatial coordinates and loads follow the manuscript's normalized mathematical model; animation frame number is not physical time.

Run `python run_all.py` from the repository root to regenerate processed data. Do not modify the reference record when updating computations.
