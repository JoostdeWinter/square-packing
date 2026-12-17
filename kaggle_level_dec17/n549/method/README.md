# Recompute the packing for 549 unit squares

The starting coordinates come from the public Kaggle dataset [cosmorin, Squares in Squares Database, version 11](https://www.kaggle.com/datasets/cosmorin/squares-in-squares-database/versions/11), member `chimera_submission.csv`. The source is a compiled dataset. This attribution identifies the copy used and does not establish who first discovered that packing. The Kaggle comparison in `donor.json` credits Sunstone North Lab for the leaderboard score.

Run `python3 replay.py generated.txt` from this directory after installing the dependencies in `requirements.txt`. The replay reads the 549 public rows in `donor.csv`, checks their SHA-256 hash, translates them to a common origin, normalizes their scale and angles, and compares them with the numerical starting point in `basis.flt`. No unpublished team coordinates enter the computation.

The contact changes use zero-based square IDs from the public rows.

1. Reorient square 113 at the bend between the two tilted strips. Refine the layout with two sequences of local quadratic programs.
2. Perturb square 94 and reoptimize. This changes contacts even if the released square returns close to its initial angle.
3. Switch the separating axis for squares 76 and 295. Slide the adjoining upright squares, then use a sequence of linear programs with a penalty on total movement.
4. Force a temporary downward displacement of 0.054 for square 222. Release that constraint and refine all movable squares.
5. The final change comes from testing weak contacts near the end of the tilted strip. Temporarily decrease the angle of square 226 by at least 0.00038 radians, release the constraint, and refine.

The output includes each intermediate rational side length. Numerical optimization can follow a different path across platforms or solver versions. The integer check in `integer.py` is independent of the numerical search. It tests wall containment and separation using the rational half-angle parameterization in the supplied witness.

The exact rational side length is 23.889507234607017534209. It improves on the public starting side by about 0.0000545231. It is smaller than the full comparison score for Sunstone North Lab by only 6.56 × 10⁻¹⁴. These sides agree at 12 decimal places. The comparison does not imply that this is a distinct layout from that team’s private geometry.
