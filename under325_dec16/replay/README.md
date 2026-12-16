# Rebuild the six certificates from numerical checkpoints

Each file in `seeds/` is a saved point from the search. Each line gives a square center `x y` and an angle in radians. These inputs may contain overlaps. The replay resumes at those coordinates, refines the packing and reconstructs the rational certificate. It omits the earlier search for the layouts.

## Run

Use Python 3.12 in a virtual environment. From this directory, install the tested package versions and replay one count.

```sh
python -m pip install -r requirements.txt
python run.py 306
```

To run all six, omit the count. Give a new output directory to keep the files.

```sh
python run.py --output rebuilt
```

You can also select several counts, for example `python run.py 127 304`. The output directory must be new. Without `--output`, the runner uses a temporary directory and removes the results after comparison. The engine runs in an isolated working directory for each count. It reads the checkpoint in `seeds/N.txt` and the six-row comparison table in `data/base.csv`.

## Check the result

The runner writes the original LF line endings and compares each completed `N.cert` byte for byte with `../certificates/N.cert`, relative to this directory. Use `--reference-dir DIR` to point to another folder of reference certificates. The engine never reads those certificates. The runner prints `MATCH` and the SHA-256 hash for identical bytes. It exits with a nonzero status if any computation or comparison fails.

With `--output`, each count produces three files.

- `N.cert` contains the exact rational witness. The header gives the count and side. The remaining rows give center coordinates and the tangent of half the angle.
- `N.txt` contains the numerical coordinates and angles in radians just before rational conversion.
- `N.log` records refinement progress and any solver diagnostics.

Use the handoff’s exact verifier to check feasibility. The replay checks reproducibility. A change in the numerical environment may change the contact choices or the last digits. Recheck any different witness with exact arithmetic before using it.

## Refinement paths

The table identifies the original checkpoint names from the search logs. The copies in `seeds/` are sufficient to run the replay.

| Count | Original checkpoint | Scripts in order |
| --- | --- | --- |
| 127 | `proofs/alias127/input.txt` | `curve.py` |
| 232 | `proofs/input232s.txt` | `polish.py`, `flatten.py` |
| 271 | `proofs/input271b.txt` | `polish.py`, `flatten.py` |
| 304 | `proofs/stage304/input.txt` | `polish.py`, `flatten.py` |
| 306 | `elbow/lead/first_2.txt` | `curve.py` |
| 308 | `proofs/input308.txt` | `polish.py` |

For 127, the saved copy matches the logged input `aligned/127-11.798204272864654-1-20.txt`. For 306, the checkpoint comes from the hinged-row search based on Evan Daniel’s packing. The separate two-angle reconstruction reaches the same side numerically. The checkpoint shown here preserves the path to the exact certificate bytes.

The `curve.py` path starts with a floating-point search over step sizes and follows it with high-precision refinement. The other four paths begin with `polish.py` and the original radius exponents recorded in `run.py`. For 232, 271 and 304, `flatten.py` tries snapping nearly aligned squares to common angles or to zero and refines the coordinates again. The comparison table contains the earlier upper bounds and Kaggle reference values used for reporting and stopping decisions.

The engine uses 360-bit MPFR arithmetic for the high-precision coordinates. Each step solves a linearized contact problem with Clarabel. The final conversion rounds rational center coordinates and half-angle tangents, applies a common expansion where needed and translates the packing into the enclosing square.

The tested environment used CPython 3.12.16 on Linux x86-64, MPFR 4.2.2 and GMP 6.3.0. The runner sets numerical libraries to one thread.
