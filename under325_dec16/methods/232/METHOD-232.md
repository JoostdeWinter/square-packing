# 232 unit squares

GPT 6.3 Astra found this rearrangement by testing gaps in the columns that border two tilted sections. The column shift in the published 270-square layout suggested trying the same mechanism here. The numerical result agrees with Nevska’s score in the supplied Kaggle snapshot to 50 decimal places after final refinement. That snapshot supplied a side length only. No priority claim is made.

## Geometry

Use the [SquareMath witness for 232](https://raw.githubusercontent.com/jlevy/squares/e0bd829798394ff58d00ebda926e36c8e403646c/packing/witnesses/known-best/n-232.yaml), with original side S and excess r = S − 15. Reflect the packing horizontally. Label each square by the two integers obtained by taking the floors of x − r/2 and y − r/2 for its reflected center.

1. Keep the 64 squares in columns 0 through 9 and rows 0 through 5.
2. Select the 43 squares in columns 10 through 14 and rows 7 through 14. Turn this group by 180 degrees in its original rectangle. Each center becomes (S + 10 − x, S + 7 − y). A half turn preserves a square’s orientation.
3. Rebuild the remaining 125 squares as aligned groups. Place a row of five against the right wall with lower edge at 6, a 5 × 6 grid directly underneath, and a 9 × 9 grid against the upper-left corner. Add the nine squares of the next column with centers on x = 9.5. Keep its three highest squares against the top and lower the other six by 0.04.
4. This creates a small opening for the corner of a tilted square from the turned group. The starting positions overlap near the other end of the column. Refit all centers, angles and the outer side simultaneously. At each step choose the strongest separating axis for each nearby pair, linearize the wall and pair inequalities and minimize the side with a quadratic penalty on displacement. The final spacing can change from its initial 0.04.

## Reproduction

The linked file is included as `n-232.yaml`. Its SHA-256 digest is `88ab8af6151220a25f6ec813de3854af1d4ac9604f2d2a0578998bfe34351442`. The tested versions were Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, Clarabel 0.11.1 and PyYAML 6.0.3.

```sh
python reconstruct_232.py n-232.yaml candidate232.txt
```

The output has one center x, center y and angle in radians per line. The test run gave side 15.758852775263344 after a small numerical expansion. Floating-point results may vary by platform. The exact feasibility evidence is the final rational certificate in this handoff. The script regenerates the numerical input to that refinement.

## Sources and credit

- The reproducible input is from Joshua Levy, the squares project (https://github.com/jlevy/squares), commit `e0bd829798394ff58d00ebda926e36c8e403646c`. Project data are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) as stated in the [project license](https://github.com/jlevy/squares/blob/e0bd829798394ff58d00ebda926e36c8e403646c/LICENSE). The input layout is credited to Tomáš Kodaj, with improvements by JoeGun. The [project review](https://github.com/jlevy/squares/blob/e0bd829798394ff58d00ebda926e36c8e403646c/docs/project/reviews/review-2026-11-21-de-winter-1062-n232.md) credits Alex Chilton’s public compilation as a source and Joost de Winter with the earlier rational certificate.
- The exploratory search also used the related n = 232 layout in [prvsiyan’s compilation, 15 December 2026 snapshot](https://www.kaggle.com/datasets/prvsiyan/squares-verified-best-of-1105), distributed under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). Its credit table lists [jonathan1506](https://www.kaggle.com/code/jonathan1506/152-top-6-1-22-09044-fault-dp-fq-stretch) and identical coordinates from [evgendvorkin](https://www.kaggle.com/datasets/evgendvorkin/squares-in-squares-dataset-v1). It reports Apache 2.0 for the notebook based on an earlier version. The downloaded compilation has SHA-256 `974946274d32a7fa3d39c9bc69f686ed65b287afa55f1fc7da700b93971932b1`. Its terms and the notebook’s source terms are distinct. The reconstruction above reads only the project witness.
- [Inversion’s per-puzzle leaderboard, version 383219173](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=383219173) supplied the comparison with Nevska. The matching numerical value leaves open whether the two geometries coincide.
