# Sources and credit

Joost de Winter, 20 December 2026. GPT-6.3 Astra did the work.

## The result is wlo2's

The equality s(31) = 6 was reported by wlo2 on 3 December 2026 in [issue 1132](https://github.com/jlevy/squares/issues/1132) of the Squares Project, with the repository [wlo2/s31-exact-proof](https://github.com/wlo2/s31-exact-proof/tree/c9e65f422b1a5fa7a9d2adcb4fe675d34d3ca5d9). See [SquareMath T-382](https://squaremath.org/result/t-382.html). This folder claims no priority for the equality. It offers a second and shorter computation for the same statement.

## Files of wlo2 that the check reads

The check reads four files of wlo2's repository at the pinned commit `c9e65f4`, unchanged. They are kept out of this repository. `get_data.py` downloads them into `data/`, together with wlo2's licence file, and checks their SHA-256. Code, Lean sources and data of that repository are under the MIT licence, copyright (c) 2026 wlo2.

| Local | In wlo2's repository | Role |
| --- | --- | --- |
| data/cover6.py | tools/cover6.py | Exact rational check that every unit square in the container contains a mark |
| data/initial-64 | lean_cover/part2/initial-64 | The marks and the starting polygons of the centres |
| data/cert-64 | lean_cover/part2/cert-64 | Certificates for those polygons |
| data/classes.csv | data/classes.csv | The list of the 273 classes |

## Ideas taken from earlier work

- **Wolfram Bentz.** The 33 marks are the red set of Figure 3 of [arXiv:1606.03746](https://arxiv.org/abs/1606.03746).
- **wlo2.** The set-up follows his proof for side 6: every square owns a mark, two marks stay free, and a mirror image reduces the 528 pairs of free marks to 273 classes. The starting table with its certificates is his, and so is the band rule: six squares whose centres all lie within their chord depth of one line cannot exist, because six chords longer than 1 do not fit on a segment of length 6 ([METHOD.md](https://github.com/wlo2/s31-exact-proof/blob/c9e65f422b1a5fa7a9d2adcb4fe675d34d3ca5d9/docs/METHOD.md), band guard). His [ENGINE_SPEC.md](https://github.com/wlo2/s31-exact-proof/blob/c9e65f422b1a5fa7a9d2adcb4fe675d34d3ca5d9/docs/ENGINE_SPEC.md) states the rules of the geometry kernel as mathematics and proves the arc-pair rule (§5.4, rule R4). His documents are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). PROOF.md restates these arguments for closed unit squares.
- **Mira Cult.** The arc-pair rule comes from the geometry kernel of the 18-square proof in [Mira-Cult/math](https://github.com/Mira-Cult/math) (`arc_pair_variant.py`), which wlo2's proof runs. Those files carry no licence. None of them is copied here, downloaded here or needed here.
- wlo2's notices also name Joost de Winter's `n20.py` and chelokot's Square Packing Archive as sources of his programs and Lean files. This folder uses none of them.

## What is new here

- The search. On a chosen line with six squares it branches on the first square that can escape the chord condition. Five squares with a chord on a common line restrict where a sixth centre can lie.
- A new implementation of the arc-pair rule, with a test that leaves out planes implied by their neighbours.
- A new checker of the starting table against its certificates (`start.py`).

The files `check.cc`, `controls.cc`, `start.py`, `verify.py`, `audit.py`, `compare.py` and the folder `tests/` were written for this folder.

## Provenance of the code

The code was written after reading wlo2's repository, so this is not a blind replication. A comparison of the files here with wlo2's programs and with the 18-square kernel files found no copied passage. The longest identical text is a row of `#include` lines. One line of `check.cc`, which takes the smaller of the two endpoint supports of a bin, has the same form as a line of `arc_pair_variant.py`. It is the formula of the rule.

This folder is a computational corroboration of the claimed equality. It makes no statement about each leaf of wlo2's proof. It contains no machine-checked formalization, and it does not determine the review grade at SquareMath.
