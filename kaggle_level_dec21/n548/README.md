# An exact upper bound for 548 unit squares

![Packing of 548 squares](n548.png)

**s(548) ≤ 23.870793243329** (rounded upward at 12 places). The exact side is 23.8707932433280947091. This is a numerical tie with Electric Weasle’s earlier score on the Kaggle per-puzzle leaderboard. The certificate proves feasibility. Priority and optimality remain open.

## Comparisons

| Source | Side | Reduction in side |
| --- | ---: | ---: |
| [Squares Project value, 21 December 2026](https://squaremath.org/cases/548.html) (Sergio Fernández Rubio, GeiserX) | 23.87144639767436 | 0.00065315 |
| Best public coordinates found, [goodpjw2008’s Union Register v234](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings/versions/234), submission.csv lines 149880–150427 | ≈ 23.87079332070491 | 7.7e-8 |
| [Kaggle per-puzzle leaderboard, run 385476668](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=385476668) · Electric Weasle, 19 December 2026 | 23.870793243326244 | −1.9e-12 |

The new side lies 1.9 × 10⁻¹² above the Kaggle score, a numerical tie. The Kaggle team's coordinates are not public.

## Construction and credits

The packing starts from the 548-square packing in goodpjw2008’s [Squares in Squares Union and Register Packings](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings/versions/234) (Kaggle dataset version 234, 20 December 2026, CC BY 4.0). The register gives malyshev as the origin. It credits Malyshev Danil’s [Living Atlas of Tight Packings](https://www.kaggle.com/code/malyshevdanil/squares-in-squares-living-atlas-of-tight-packings) (10 December 2026), which tightened an earlier packing from dennis6886’s [Verified Packing Lab](https://www.kaggle.com/code/dennis6886/squares-in-squares-verified-packing-lab), and contact polishing by goodpjw2008. A local numerical search moved the squares slightly and shortened the side by 7.7 × 10⁻⁸. The coordinates were then converted to exact rational form. Nearly all of the reduction below the Squares Project value is the work of these authors.

The search code adapts code by Evan Daniel (MIT licence). The search and the certificate were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter. The [notices](notices/) keep the licences of the sources used.

## Verify the geometry

Run `python3 -I -S -B verify.py` from this folder. The check uses the standard library only. It tests every corner against the walls and all 149,878 pairs with integer arithmetic, and checks the bound against [scores.csv](scores.csv).

`python3 -B check_witnesses.py` (needs PyYAML) checks that the Squares Project witness in [witnesses/](witnesses/) describes the same squares as the [integer certificate](certificates/). The [verification log](verification/) records a run of the Squares Project verifier.

In the certificate the header gives n, H and D. The board is [0, H/D]². Each line x, y, t gives the center (x/D, y/D). With a = D² − t², b = 2Dt and d = D² + t², the vectors (a, b)/d and (−b, a)/d give the square's orientation exactly.
