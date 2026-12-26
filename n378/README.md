# A packing of 378 squares

![Packing of 378 squares](n378.png)

**s(378) ≤ 19.919205982213** (rounded up at 12 places). The exact side is 79676823928851476353/4000000000000000000.

| Source | Side | Compared with this packing |
|---|---|---|
| [Squares Project value, 26 December 2026](https://squaremath.org/cases/378.html) | 19.92212260162207 | 0.00291661 longer |
| [Shortest public coordinates found](https://www.kaggle.com/code/seddiktrk/squares-in-squares-best-packings?scriptVersionId=387131550) (alexchilton, shared by Seddik turki; also in [issue 1422](https://github.com/jlevy/squares/issues/1422)) | 19.92012213020469 | 0.00091614 longer |
| [Kaggle per-puzzle leaderboard](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard), December 2026 | 19.916359953516 | 0.00284602 shorter |

New packings in this repository normally reach the best Kaggle score. This one is an exception. It is shorter than every packing of 378 squares with public coordinates that I found, and the Kaggle teams with a better score have not published theirs. No optimality or priority claim is made.

## Construction and credits

Two bands of tilted squares form an L along two walls, and straight squares fill the rest. This shape is known from many public Kaggle packings. Pictures of the public packings of 333, 336, 343, 378, 418, 456 and 460 squares suggested searching for two mirrored bands. Their coordinates were not used as a starting point.

The search chose the rows of both bands together with the straight squares beside them, allowed small overlaps, and then removed the overlaps by moving rows and single squares. A sequence of linear programs made the box smaller. The result has the same general shape as the public packing of 378 squares: 305 of the 378 centres lie within 0.1 of a centre there, and 355 within 0.3.

Claude Opus 5.6 (Anthropic) wrote the search, found the packing and prepared this folder, under the direction of Joost de Winter.

## Check

Run with Python 3 and the standard library:

    python3 verify.py n378.pin
    python3 verify_vertices.py n378.pin

Both use integer arithmetic and test all walls and all 71,253 pairs. `n378.yaml` holds the same packing as a Witness/v2 file, and `verification.log` holds a passing run of the Squares Project verifier.

In `n378.pin` the header gives n, H and D, and the side is H/D. Each line x, y, t gives a center (x/D, y/D) and the tangent t/D of half the rotation angle.

The folder `search` holds the programs of the search (C++17 and Python with numpy and scipy). They run on a clock, so repeated runs differ.
