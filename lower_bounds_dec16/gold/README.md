# An inexpensive extension for 28

The economy table uses \(s(28)>5.746082\), a modest increase of 0.000002 above the 5.74608 endpoint of Gold14526. See [issue 1260](https://github.com/jlevy/squares/issues/1260) and the project record T-422. The best table uses a different, stronger certificate. Use the commands below in the archive root.

```sh
python3 -B verify.py --replay economy --case 28 --match
python3 -B verify.py --replay economy --case 28 --whole
```

The first calculation takes the coverage on the original side of 5.74608 as given by that result and checks the extra strips. The second checks the whole enlarged board.

## Numerical data and proof

[rectangles.txt](rectangles.txt) is the unmodified list of numerical rectangle coordinates and weights from the attached `squares28-proof.zip`, file `n28/lower/rectangles.txt`. The SHA-256 of the source archive is `57a3a0b09ea1de3113eb4d18f977b99ef7b0db490d2c07545cdbcac1de083415`. Its internal table digest is verified in [extend.py](extend.py). Gold14526 derived these numbers from Hiroaki Hosono's data. See the [MIT notice](LICENSE-Hosono.txt).

Each of the 3,074 seeds specifies two opposite rectangle corners in units of \(10^{-9}\), followed by mass in units of \(10^{-14}\) spread uniformly over that rectangle. Complete the table by both reflections around the middle of the frame of side 5.745 and by transposition. Count each distinct rectangle just once, checking that all copies agree on its mass. The resulting 7,068 rectangles have total mass 27.9999756056808. Overlaps of distinct rectangles contribute additively.

The old and new boards are concentric with the frame. The old one runs from −0.00054 to 5.74554 in both coordinates. Follow the strip argument of [de Winter](../ref/PROOF.md). Reflections reduce the required tile centers to the lower left quarter. If a tile lies in the enlarged square but extends beyond the old square, at least one center coordinate must lie between the new lower boundary plus its half-span and the old lower boundary plus its half-span. The two strips exhaust these possibilities. In each direction the half-span is below 3/4, so any rectangle beginning beyond half the frame plus 3/4 on either axis may be dropped. The checker establishes charge at least one for each pose by 84 angular bins per strip. On this board and the original one, the total mass is strictly below 28, so the usual area-measure and compactness argument gives the strict bound.
