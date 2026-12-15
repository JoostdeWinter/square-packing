# A 636-square packing from two rectangular blocks

![Four component regions in the exact configuration](construction-636.svg)

The attached rational coordinates give the upper bound

\[
L=\frac{502488722723207230897}{19531250000000000000}
=25.7274226034282102219264.
\]

This improves the comparison value \(13+9\sqrt2\) credited to Frits Göbel (1979) by about \(0.00049945793\). Both sides exceed 13, so it suffices to check \((L-13)^2<162\), which the script does in integer arithmetic. The cited Kaggle score for Cats and boxes 😼, about 25.72020607749, is smaller by about 0.00722. This construction therefore makes no claim to a world record or to priority.

## Rebuild and verify

Run these commands from this directory using Python 3.9 or later. They require only the standard library.

```sh
python3 build_636.py
python3 build_636.py rebuilt-636.txt
```

The first command rebuilds the layout from the bundled donor, verifies the donor, both blocks and all 201,930 pairs in the full packing, and compares the output to `witnesses/n-0636.txt`. The second command writes the verified result to a new file. Both checks run offline.

## Placement

Write \(L=25+\delta\), so \(0.72<\delta<1\). Each origin below is the lower-left corner of the designated region.

| Region | Origin | Width | Height | Squares |
|---|---|---|---|---:|
| Upper left | \((0,21)\) | 5.72 | 4.72 | 22 |
| Lower right | \((6,0)\) | \(19+\delta\) | \(21+\delta\) | 408 |
| Lower left | \((0,0)\) | 6 | 21 | 126 |
| Upper right | \((5+\delta,21+\delta)\) | 20 | 4 | 80 |

The two right-hand regions meet along \(y=21+\delta\). The two left-hand regions meet along \(y=21\). The lower pair meet at \(x=6\), and the upper pair are separated since \(5.72<5+\delta\). The two diagonally opposed rectangles are separated in \(x\), while the two grids are separated in \(y\). Thus the regions have pairwise disjoint interiors. The count is \(22+408+126+80=636\).

The upper-left block uses 20 axis-aligned squares and two tilted ones. Both tilted squares have \(\tan(\theta/2)=207/500\). Their centres are \((1.36,1.36)\) and \((4.36,3.36)\) in local coordinates. The function `small_block` lists the remaining centres exactly.

The lower-right block comes from a 539-square donor of side \(S=23+\delta\). Retain exactly those squares contained in \([0,S-4]\times[0,S-2]\). This leaves 408 squares. The test uses each square's full extent. Translate the retained centres six units to the right. Fill the other two regions with ordinary unit grids.

## Certificate convention

The header lists the number of squares, side numerator and common positive denominator \(D\). Row \((X,Y,T)\) gives centre \((X/D,Y/D)\) and \(\tan(\theta/2)=T/D\). With \(a=D^2-T^2\), \(b=2DT\), and \(d=D^2+T^2\), the edge directions are \((a,b)/d\) and \((-b,a)/d\). The identity \(a^2+b^2=d^2\) gives a unit orthogonal basis. The verifier checks the wall distances against \((|a|+|b|)/(2d)\). For each pair, it checks that the projected centre distance on at least one of the four edge normals is at least the sum of the two projected half-widths. All comparisons clear denominators and permit touching.

## Attribution and scope

The contribution described here is the choice and assembly of the blocks for 636 squares, together with the rational witness and check. The underlying layouts have earlier sources.

- The small block adapts a corner of the public \(n=493\) packing in [Alex Chilton’s starter kit, version 193](https://www.kaggle.com/datasets/alexchilton/squares-in-squares-starter-kit/versions/193). The layout is associated with Göbel’s construction. Reflecting the upper-left corner vertically gives the pattern used here. The rational angles and small clearances in this block are chosen for the present size.
- The large block uses a local refinement of \(n=539\) from [goodpjw2008’s Union Register](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings). The register’s `per_n.csv` credits samanyu1808’s *sis-submit v2* and subsequent contact refinement, marked v186. Its earlier credit chain includes JoeGun, Evgen Dvorkin, venkateshwar jambula, Malyshev Danil, Kaliden Aiarys, Areeb Ali, Sargis Khachatryan and kirilltym. The bundled `source/n-0539.txt` preserves the donor arrangement after local contact optimization and rational certification. It is included for reproducibility.
- The comparison is against [SquareMath case 636](https://squaremath.org/cases/636.html) and the [Kaggle Squares in Squares competition](https://www.kaggle.com/competitions/squares-in-squares). The score comparison uses the 15 December 2026 snapshot. The lower Kaggle score was used only as a benchmark.

### Optional donor audit

The original `submission.csv` is separate from this package. With the matching Union Register file available, run

```sh
python3 audit_source.py path/to/submission.csv
```

The audit checks the file hash, normalizes the bounding-box origin, matches all 539 rows by square identifier, and reports the largest coordinate and angle changes. Both were below \(2.01\times10^{-7}\) in the source comparison. The audit uses floating point only for provenance. The proof in `build_636.py` uses integers.

| File | SHA-256 |
|---|---|
| Starter kit `best_current.csv` | `df0af7095435f8c5ca6bf0df4230d97bb2ace680a0bd85cadb7ee08758699059` |
| Union Register `submission.csv` | `161c6802e5afdf1901fb4a1498ef0a1f30c48e55002115e23504aaf6c8521945` |
| Union Register `per_n.csv` | `743d088c56a2e5b063c8a0cafb7cd4f499d0d27756e14181f2c2eb8979cdc7ac` |
| Refined `source/n-0539.txt` | `8db0fb808f66df9660e41b3208fde47c047b857948deea9ecd3a0fada57b315c` |
| Combined `witnesses/n-0636.txt` | `b68b750a16f06d58a6cea1c9d77a2a81ee0256066a8fd104454b103d4842533b` |
