# Fourteen packings between 342 and 999 squares

Each packing has a side below the verified Squares Project value and below the best public coordinates found for that count on 23 December 2026. The [Kaggle "Squares in Squares" per-puzzle leaderboard](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=386947403) of that day (version 386947403) lists a shorter side at all fourteen counts. Those coordinates are not public.

| n | New side (rounded up) | Squares Project value, 23 December 2026 | Below it by | Below best public coordinates by | Above best Kaggle score by | Kaggle team |
|---|---|---|---|---|---|---|
| [342](figures/n342.png) | 18.964037704964 | 18.96430086506434 | 0.00026316 | 0.00026188 | 0.00179702 | Sunstone North Lab |
| [371](figures/n371.png) | 19.773882395792 | 19.77630338354189 | 0.00242099 | 0.00036387 | 0.00684980 | Sunstone North Lab |
| [411](figures/n411.png) | 20.774170851754 | 20.77630338359189 | 0.00213253 | 0.00213253 | 0.00057586 | Sunstone North Lab |
| [417](figures/n417.png) | 20.893937590489 | 20.89714304482199 | 0.00320545 | 0.00316106 | 0.00382990 | bbarclay6 |
| [461](figures/n461.png) | 21.928531958759 | 21.93200195958677 | 0.00347000 | 0.00203064 | 0.00141117 | inspector gadget |
| [462](figures/n462.png) | 21.945792127433 | 21.94797234414137 | 0.00218022 | 0.00209456 | 0.00136103 | Sunstone North Lab |
| [542](figures/n542.png) | 23.775215989681 | 23.77839975753503 | 0.00318377 | 0.00107204 | 0.00224631 | James Press |
| [605](figures/n605.png) | 24.999659985713 | 25 | 0.00034001 | 0.00017753 | 0.00053405 | Cats and boxes |
| [644](figures/n644.png) | 25.840013067589 | 25.84607118718484 | 0.00605812 | 0.00011064 | 0.00004146 | Justmencode |
| [761](figures/n761.png) | 27.989020776184 | 27.99034517220304 | 0.00132440 | 0.00042022 | 0.00060995 | Justmencode |
| [868](figures/n868.png) | 29.890822455157 | 29.89118559885845 | 0.00036314 | 0.00036232 | 0.00006638 | Max Gridnev |
| [903](figures/n903.png) | 30.531702460814 | 30.53316928205097 | 0.00146682 | 0.00143549 | 0.00217560 | Cats and boxes |
| [989](figures/n989.png) | 31.874982822594 | 31.88117708504399 | 0.00619426 | 0.00084500 | 0.00273996 | Maika Namuo |
| [999](figures/n999.png) | 31.992688923495 | 31.99504316271262 | 0.00235424 | 0.00109516 | 0.00100596 | bbarclay6 |

The public comparison uses the Squares Project value, the sides in its open issues and the public Kaggle files up to version 268 of goodpjw2008's [Union Register](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings). At 605 the Squares Project also lists 24.99912593654495, a Kaggle score without coordinates. At 417, Cats and boxes had practically the same side on Kaggle earlier (20.893937587987).

## Construction and credits

| n | Starts from | Change |
|---|---|---|
| 342 | 342, prvsiyan | nine squares moved by more than 0.05 |
| 371 | 411 of this folder | two chains of squares removed |
| 411 | parts of 454 (Sergio Fernández Rubio, GeiserX), 453 (lightningv08) and 542 (samanyu1808) | parts combined with 110 new upright squares |
| 417 | 377, windnict | two chains added |
| 461 | 419, jazivxt | two chains added |
| 462 | 419, jazivxt | two chains added |
| 542 | 495, JoeGun (jonathan1506) | two chains added |
| 605 | 556, a pinwheel from [pinwheels_dec16](../pinwheels_dec16/) | two arms made longer, upright squares added |
| 644 | 697, Sargis Khachatryan (avazaku) | two chains removed |
| 761 | 706, jazivxt | two chains added |
| 868 | 810, goodpjw2008 with Ross Wade's hopper | two chains added |
| 903 | 627, samanyu1808 | five tilted rows repeated, upright columns extended, four columns added |
| 989 | parts of 808 (areebbb), 866 (goodpjw2008 with Ross Wade's hopper) and 755 (lightningv08) | parts combined with 134 new upright squares |
| 999 | 877, goodpjw2008 with Ross Wade's hopper | four chains added |

A chain is a line of neighbouring squares that runs from wall to wall. Adding a chain duplicates its squares and shifts everything on one side of it by one unit. All positions and angles were optimized again after each change.

The names above are the authors listed first for each starting packing. Most of these packings were improved by several people, and [credits.csv](credits.csv) gives the full credit line of each source. A shorter side here does not change who made the starting packings.

- **Sources found afterwards.** The search log is incomplete for 411 and 989. Their parts were identified later by matching the squares and their order in the files. The two parts of 866 are recorded in a saved state of the search.
- **Close to public packings.** The results at 342, 605, 644 and 868 lie close to the public packings of the same count, credited to prvsiyan, goodpjw2008, jazivxt and JoeGun (jonathan1506).
- **Pinwheels.** 605 is a pinwheel, a design that others published first. The earliest ones found are the packings of 109 squares by Guilherme Dias da Fonseca (6 November 2026) and Samanyu-dev (7 November 2026). The pinwheel of 556 also follows Evan Daniel's pinwheels. The idea to carry it over from 556 to 605 came from Joost de Winter.

The search, the packings and the certificates were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter. Claude Opus 5.6 (Anthropic) checked the certificates, compared them with the public values and prepared this folder. The [notices](notices/) keep the licences of the sources. No optimality or priority claim is made.

## Check

Run with Python 3 and the standard library:

    python3 verify.py certificates/*.pin
    python3 verify_vertices.py certificates/*.pin

Both use integer arithmetic and test all walls and all 3,106,603 pairs. The first compares the squares along their edge directions. The second works from the corner points. `witnesses` holds the same packings as Witness/v2 files, and `verification` holds a passing run of the Squares Project verifier for each.

In each certificate the header gives n, H and D, and the side is H/D. Each line x, y, t gives a center (x/D, y/D) and the tangent t/D of half the rotation angle.

## Figures

Tilted squares are orange and upright squares are blue. Click a figure to enlarge it.

<a href="figures/n342.png"><img src="figures/n342.png" alt="Packing of 342 squares" width="200"></a>
<a href="figures/n371.png"><img src="figures/n371.png" alt="Packing of 371 squares" width="200"></a>
<a href="figures/n411.png"><img src="figures/n411.png" alt="Packing of 411 squares" width="200"></a>
<a href="figures/n417.png"><img src="figures/n417.png" alt="Packing of 417 squares" width="200"></a>
<a href="figures/n461.png"><img src="figures/n461.png" alt="Packing of 461 squares" width="200"></a>
<a href="figures/n462.png"><img src="figures/n462.png" alt="Packing of 462 squares" width="200"></a>
<a href="figures/n542.png"><img src="figures/n542.png" alt="Packing of 542 squares" width="200"></a>
<a href="figures/n605.png"><img src="figures/n605.png" alt="Packing of 605 squares" width="200"></a>
<a href="figures/n644.png"><img src="figures/n644.png" alt="Packing of 644 squares" width="200"></a>
<a href="figures/n761.png"><img src="figures/n761.png" alt="Packing of 761 squares" width="200"></a>
<a href="figures/n868.png"><img src="figures/n868.png" alt="Packing of 868 squares" width="200"></a>
<a href="figures/n903.png"><img src="figures/n903.png" alt="Packing of 903 squares" width="200"></a>
<a href="figures/n989.png"><img src="figures/n989.png" alt="Packing of 989 squares" width="200"></a>
<a href="figures/n999.png"><img src="figures/n999.png" alt="Packing of 999 squares" width="200"></a>
