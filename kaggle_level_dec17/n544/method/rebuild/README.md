# Constructing the 544-square starting arrangement

This replay reconstructs the arrangement used as input to the final optimization for 544 squares. It selects 75 squares from a 542-square packing and 469 from a 544-square packing. The coordinates in both source files were already public. The selection and subsequent optimization change the geometry near the corner where the two inclined bands meet.

## Sources and credit

Download the following Kaggle dataset versions. Each uses the file named `submission.csv`. Keep the files separate.

| Count | Version and member | Credit recorded with that dataset |
|---|---|---|
| 542 | [Union Register, version 179](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings/versions/179), `submission.csv` | The register maintained by goodpjw2008 credits samanyu1808, windnict, JoeGun for margins, and the register's own search and contact refinements. |
| 544 | [Bank Merge + Hopper, version 77](https://www.kaggle.com/datasets/jinusun/squares-in-squares-bank-merge-hopper/versions/77), `submission.csv` | The source table from jinusun identifies [jonathan1506's notebook](https://www.kaggle.com/code/jonathan1506/91-top-3-4-22-08330-fault-dp-fq-stretch). |

Sunstone North Lab is credited with the Kaggle score used as the target for 544. The script uses the published side length, without assuming access to the team's coordinates.

## Running the reconstruction

Use Linux x86-64, Python 3.12, GCC 14.2 with C++17, and the pinned Python packages. The script checks the two CSV digests and intermediate results. Floating-point results may vary with different CPUs, compilers, solver builds or numerical libraries. Verification of a supplied rational packing uses integers and does not require reconstructing the search.

Run these commands in this directory, replacing the two paths with local CSV files or dataset ZIP archives. The output directory must be new.

```sh
python -m pip install -r requirements.txt
python replay.py --union /path/to/union/submission.csv --bank /path/to/bank/submission.csv --save output
```

If Kaggle permits direct downloads in your environment, the script can request both versioned files.

```sh
python replay.py --fetch --save output
```

## Steps and output

1. Read the two source packings, center each within its enclosing square, and refine each with sequential linear programming. Convert the results to rational witnesses and check the hashes and all separation conditions.
2. Reflect the arrangements to place their elbows at the lower left. Rescale the center coordinates to the 544-square benchmark. All squares remain unit size.
3. Build a bipartite graph. Pairs drawn from different sources receive a penalty equal to the square of their overlap along the most favorable separating axis. A small position-dependent reward favors taking squares from the first source near the elbow. The minimum cut chooses which source squares to keep. The script fixes the parameters of the successful cut.
4. Relax the assembled configuration by minimizing squared overlaps. Then optimize with quadratic contact models followed by a linear correction and an integer verification.

The file `selected.csv` identifies the selected source squares by zero-based row index within each count. The file `mix-mix0-544-0.fine` contains the first numerical correction as floating-point coordinates for the next optimization step. Its SHA-256 is `676e6e1afbdebd5f67b29dcf8ccd828f7391079f3fc10adde4925b66eac5905d`.

The file `intermediate-544.txt` is a checked rational packing at side 23.7941295472328348577359. This intermediate bound still exceeds the Kaggle target by about 1.93 × 10⁻⁹. Use the final witness from the accompanying optimization for the record comparison.
