# 304 unit squares

The [exact certificate](../../certificates/304.cert) proves **s(304) ≤ 17.920671785175600**, rounded upward to 15 decimal places.

## Replay

Run this command from the extracted folder on Linux. It compiles `local.cpp` and `opt.cpp` in a temporary directory. The tested versions were Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and g++ 14.2.0 with C++20.

```sh
python3 -B replay.py trial304.txt
```

Each output row gives center x, center y and angle in radians counterclockwise from the horizontal, with the origin at the lower left. The test reproduced `replay.txt` byte for byte. At side 17.920671797229648 this numerical trial still has violations up to about 4.1 × 10⁻¹¹. Floating-point results can vary by machine. The replay stops before constrained refinement, adjustment of nearly horizontal squares and rational conversion.

## Exchanging 17 squares

The 303- and 304-square layouts have similar widths. The exchange replaces an upper-left section of the 304-square layout, including six squares beside the left wall. Indices start at zero.

1. Center the recipient using the extremes of its corners. Use the reference width S = 17.920944093340243. Center the donor of width D = 17.901789273153078 and turn it 90° counterclockwise.
2. Adjust the donor to align the walls. For either centered coordinate z, put c = floor(z + 8.5) − 8 and r = D − 17. Add (S − D) times the value (z − c)/r clipped to [−0.5, 0.5]. Shift the donor up one unit.
3. Discard donor squares protruding more than 0.09 beyond a wall. In a bipartite graph, link a donor square to each recipient square it overlaps by more than 0.09 on all four separating axes.
4. Find a maximum matching. Starting at donor square 182, follow all edges to recipients and only matched edges back. The traversal reaches 17 squares on each side. Exchange these groups.
5. Relax 43 squares within 1.75 of an inserted center, keeping 36 neighbors fixed. Then relax all 304. L-BFGS first minimizes squared violations at fixed widths, then varies the width with a decreasing penalty on its length.

The bundled `donor17.txt` contains the selected rows translated to the lower-left frame, with angles reduced modulo π/2. To repeat the matching on all 303 original rows, run `python3 -B replay.py full304.txt /path/to/submission.csv` using the compilation below. Both paths gave identical output.

## Shorter construction

We inferred a simpler change on Daniel’s 304-square layout after finding the exchange. Set angles 155, 157, 141, 159 and 241 to −0.4 radians and angle 55 to zero. Move 155 down ¾, 141 down ¼, and 157 and 159 right ¼ each. Run `python3 -B sketch.py sketch304.txt` to apply these changes and relax the layout without donor data or SciPy. The test gave a numerical side of 17.920671786656836.

## Sources and changes

- [SquareMath](https://squaremath.org/cases/304.html) credits [Evan Daniel’s packing](https://github.com/jlevy/squares/issues/914), following Deotte’s dynamic programming method. Project data © 2026 Joshua Levy, [the squares project](https://github.com/jlevy/squares), [CC BY 4.0](CC-BY-4.0.txt).
- `source304.txt` converts 304 float32 triples beginning at zero-based index 24288 in [Daniel’s atlas data](https://github.com/evand/square-packing/tree/main/site/www/data), built 5 December 2026. Angles were converted from degrees to radians and reduced modulo π/2. See [the MIT notice](EVAND_LICENSE.txt). The SHA-256 of `frontier.bin` is `6370798966445408b7c0cee2a8e9ab1e43f08f55082021a5bd6ef8f0a757730c`.
- The 303-square donor comes from [prvsiyan’s compilation](https://www.kaggle.com/datasets/prvsiyan/squares-verified-best-of-1105). The credit table lists [avazaku](https://www.kaggle.com/code/avazaku/contact-lp-cusp-bounds), identical coordinates from [jazivxt](https://www.kaggle.com/datasets/jazivxt/boxed-in) and [Apache 2.0](Apache-2.0.txt) for an earlier notebook version. The compilation, donor excerpt and modified packing coordinates in this folder are shared under [CC BY-SA 4.0](CC-BY-SA-4.0.txt). The 15 December 2026 archive has SHA-256 `974946274d32a7fa3d39c9bc69f686ed65b287afa55f1fc7da700b93971932b1`.
