# An exact upper bound for 693 unit squares

![Packing of 693 squares](n693.png)

**s(693) ≤ 26.792544383367** (rounded upward at 12 places). The exact side is 26.7925443833665721982. This is a numerical tie with Max Gridnev’s earlier score on the Kaggle per-puzzle leaderboard. The certificate proves feasibility. Priority and optimality remain open.

## Comparisons

| Source | Side | Reduction in side |
| --- | ---: | ---: |
| [Squares Project value, 21 December 2026](https://squaremath.org/cases/693.html) (Sergio Fernández Rubio, GeiserX) | 26.79319868254430 | 0.00065430 |
| Best public coordinates found, [goodpjw2008’s Union Register v234](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings/versions/234), submission.csv lines 239780–240472 | ≈ 26.792544947587313 | 5.6e-7 |
| [Kaggle per-puzzle leaderboard, run 385476668](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=385476668) · Max Gridnev, 16 December 2026 | 26.79254438336690318569737352925612102124232154917534 | 3.3e-13 |

The new side lies 3.3 × 10⁻¹³ below the Kaggle score, a numerical tie. The Kaggle team's coordinates are not public.

## Construction and credits

The packing starts from the 693-square packing in goodpjw2008’s [Squares in Squares Union and Register Packings](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings/versions/234) (Kaggle dataset version 234, 20 December 2026, CC BY 4.0). The register gives jazivxt as the origin. It credits jazivxt’s [Boxed In Sub](https://www.kaggle.com/code/jazivxt/boxed-in-sub?scriptVersionId=385571782) (20 December 2026), which tightened earlier packings by JoeGun (jonathan1506) and venkateshwar jambula, and contact polishing by goodpjw2008. A local numerical search moved the squares slightly and shortened the side by 5.6 × 10⁻⁷. The coordinates were then converted to exact rational form. Nearly all of the reduction below the Squares Project value is the work of these authors.

The search code adapts code by Evan Daniel (MIT licence). The search and the certificate were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter. The [notices](notices/) keep the licences of the sources used.

## Verify the geometry

Run `python3 -I -S -B verify.py` from this folder. The check uses the standard library only. It tests every corner against the walls and all 239,778 pairs with integer arithmetic, and checks the bound against [scores.csv](scores.csv).

`python3 -B check_witnesses.py` (needs PyYAML) checks that the Squares Project witness in [witnesses/](witnesses/) describes the same squares as the [integer certificate](certificates/). The [verification log](verification/) records a run of the Squares Project verifier.

In the certificate the header gives n, H and D. The board is [0, H/D]². Each line x, y, t gives the center (x/D, y/D). With a = D² − t², b = 2Dt and d = D² + t², the vectors (a, b)/d and (−b, a)/d give the square's orientation exactly.
