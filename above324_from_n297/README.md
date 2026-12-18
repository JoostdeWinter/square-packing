# n = 332 and n = 409 from the n = 297 packing

Two packings of n unit squares in a square, each with a smaller side than the best value recorded by the Squares Project for that n on 14 November 2026 (repository `jlevy/squares` at commit 7629f5a).

| n | Side, rounded up | Best recorded value | Improvement |
| ---: | ---: | ---: | ---: |
| 332 | 18.739455558289 | 18.740417287544 | 0.00096 |
| 409 | 20.739455558289 | 20.740417290708 | 0.00096 |

## Construction

Both packings are the packing of 297 squares in [n297](../n297/) plus axis-aligned squares.

- n = 332: the 297 packing moved by (1, 1), 18 squares along the bottom wall and 17 squares along the left wall.
- n = 409: the 297 packing moved by (3, 3), two arms of 3 x 17 squares against the far walls, and 10 squares in the corner. Five of these 10 squares lie in a square of side 2.72. One of them is tilted by about 45 degrees (44.999964 degrees, edge direction (803761/1136689, 803760/1136689)).

The value recorded for 332 before this packing was T-174 plus the same 35 squares. The value recorded for 409 (20.740417290708, Kirill Tymchishin) lies 3.16e-9 above T-174 + 3 and places its squares differently, so the packing for 409 here shares only the idea of extending a packing of 297 squares. The credit stated in [n297](../n297/) applies here as well: the layout is that of T-174 (packing by Francisco Couzo, exact optimum by Evan Daniel, refinement by PingYou Ltd).

## Files

- `n332_exact.json`, `n409_exact.json`: exact rational coordinates (centre and unit edge direction of each square) and the side. The box is [0, side] x [0, side] with the origin at the lower left corner.
- `n332_witness.yaml`, `n409_witness.yaml`: the same packings as Squares Project witness files (Witness/v2, center-basis, rational).
- `build.py`: writes both files from `../n297/n297_exact.json`.
- `verify_exact.py`, `check_area.py`: two exact checkers with separate code. Run `python3 -B verify_exact.py n332_exact.json` and `python3 -B check_area.py n332_exact.json` (Python 3.10 or later, standard library only).
- `SHA256SUMS`: checksums of the files above.

## Registration request

**Credit name.** Joost de Winter.

**Claim.** s(332) <= 18.739455558289 and s(409) <= 20.739455558289 (rounded up at 12 places). The record holds 18.740417287544 and 20.740417290708.

**Certificate.** `n332_exact.json` and `n409_exact.json` in this folder.

**Checking.** `verify_exact.py` (separating-axis test, Python `fractions.Fraction`) reports 332 squares with 729 close pairs and 409 squares with 875 close pairs. `check_area.py` (area of the clipped intersection, Python `fractions.Fraction`) reports the same counts. Each run takes a few seconds.

**What the checkers share.** One author, Python's `Fraction` type and the same input files.

**Not done.** The certificates have not been checked with the tools of the Squares Project.

**Lineage and credit.** The packing of 297 squares in this repository, which builds on T-174. The added squares at 332 are those of the row it supersedes. The corner arrangement at 409 is my own.

**AI assistance.** The construction and the checks were produced with Claude Fable 5.2 (Anthropic) under my direction.

## Figures

Tilted squares are orange and upright squares are blue. Click a figure to enlarge it.

<a href="figures/n332.png"><img src="figures/n332.png" alt="Packing of 332 squares" width="280"></a>
<a href="figures/n409.png"><img src="figures/n409.png" alt="Packing of 409 squares" width="280"></a>
