# A packing of 295 squares

![Packing of 295 squares](n295.png)

**s(295) ≤ (17 + 13√2)/2 = 17.692388155425…** The coordinates are exact, with 139 squares parallel to the box and 156 squares at 45 degrees.

| Source | Side | Reduction |
|---|---|---|
| [Squares Project value, 25 December 2026](https://squaremath.org/cases/295.html) | 17.6980429293570371 | 0.0056548 |
| [Kaggle per-puzzle leaderboard](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard), 25 December 2026 | 17.692388155425 | tie |

Kaggle teams reached this score first, and I found no public coordinates for it. No optimality or priority claim is made. This packing replaces the one in [n295](../n295/), which has side 17.699693441716.

## Construction and credits

A block of 45-degree squares, 13 rows wide, lies between four corners of straight squares. The corners of the block are cut off, its outer rows are shifted, and straight squares fill the space along the walls.

The search built layouts of 294 squares, added one square at any angle, and reduced the overlaps in a slightly larger box. The box was then made smaller in steps. At the smallest side, a linear program with all angles fixed at 0 and 45 degrees gave the exact coordinates.

No packing of 295 squares was used as a starting point. The public packings of 203 and 368 squares served to test the search, and the shape of the 203-square packing suggested cutting the corners of the block.

Claude Opus 5.6 (Anthropic) wrote the search, found the packing and prepared this folder, under the direction of Joost de Winter.

## Check

Run with Python 3 and the standard library:

    python3 verify.py

The check uses exact numbers of the form a + b√2 with rational a and b. It tests all walls and all 43,365 pairs. `n295.yaml` holds the same packing as a Witness/v2 file, and `verification.log` holds this check and a passing run of the Squares Project's independent verifier.

`n295_exact.json` lists every centre as [a, b], meaning a + b√2. The folder `search` holds the two programs of the search (C++17). They run on a clock, so repeated runs differ.
