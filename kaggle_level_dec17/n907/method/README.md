# A diagonal strip for 907 unit squares

The enclosed integer witness proves an upper bound of **30.598801627957971300352**. The earlier Kaggle per-puzzle score by mambo was 30.598801627958384. The difference is about 4.13 × 10⁻¹³ and should be treated as a numerical tie. The best public coordinates in the comparison gave a side of about 30.6024799065313, leaving an improvement of about 0.0036782785733 on that comparison.

## Construction

The search extended a 735-square construction by adding a section of length seven immediately after its central section of length four. Two copies of a 19-square end of a 534-packing sit in opposite corners. The second copy is reflected across the descending diagonal. The intervening staircase has signed lengths **7, 7, 3, 3, 4, −7, −3, −7, −7**. The signs control transverse displacements of the staircase. Each odd length shifts the center by one grid step in its signed direction, bringing the two ends into alignment.

The strip spans 48 diagonals and 34 periods. A junction has four tilted squares and each intervening station has three. The upright grid gives up three positions at a junction and two on the other diagonals. Including the two ends gives 30² + 1 + 3 × 34 − 2 × 48 = 907 squares. The numerical fit adjusted positions and angles, then converted each half-angle tangent to a rational number. The separate integer verifier checks the result independently of floating-point optimization.

## Numerical replay

Run `python3 construct.py rebuilt` with the packages in `requirements.txt` and a C++17 compiler available as `g++` or via the `CXX` environment variable. The script starts from `end534.tsv` and the staircase above. It needs no network access and uses the included 907-square witness only for comparison after writing the reconstructed witness. On Linux x86-64, CPython 3.12.16 and GCC 14.2.0 the output matched the included file byte for byte. Floating-point results may vary across machines.

## Source and credit

[Evgen Dvorkin’s Packing Atlas v55](https://www.kaggle.com/datasets/evgendvorkin/squares-in-squares-dataset-v1/versions/55) supplies the n = 534 layout in `submission_V54.csv`. A public register associates this layout with JoeGun (jonathan1506). Nevska had the earlier per-puzzle score for 534. The exact origin of every coordinate is uncertain. Atlas v55 lists Apache 2.0 and notes uncertainty about upstream rights. Third-party material retains its existing terms.

The optional command `python3 extract.py /path/to/submission_V54.csv` checks the original source hash and compares the extracted 19-square end against `end534.tsv` byte for byte.
