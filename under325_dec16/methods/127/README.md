# 127 unit squares

The [exact certificate](../../certificates/127.cert) proves **s(127) ≤ 11.798204264378543**, rounded upward to 15 decimal places.

## Replay

Run this command from the extracted folder on Linux. It compiles `opt.cpp` in a temporary directory. The tested versions were Python 3.12.16, NumPy 2.3.5 and g++ 14.2.0 with C++20.

```sh
python3 -B replay.py trial127.txt
```

The test reproduced `replay.txt` byte for byte. Each row gives center x, center y and angle in radians counterclockwise from the horizontal, with the origin at the lower left. At side 11.798204325398679 the numerical trial still has violations up to about 3.2 × 10⁻¹⁰. Floating-point results can vary by machine. The replay stops before the alignment, constrained refinement and rational conversion used for the certificate.

## Construction

1. Start with `source127.txt`. Keep the 56 squares with absolute angle above 0.05 radians. Move them left one unit.
2. Reset source square 110, counting from zero, to (0.67, 6.12, −0.47). Add a tilted square at (10.27, 8.11, −0.58).
3. Fill the corners with 70 axis-aligned squares. In `map127.py` each row gives the counts from the left and right walls. The lower rows run upward and the upper rows downward.
4. Minimize squared wall and pair violations with L-BFGS. First fix the side, then let it vary and decrease the penalty on its length.

The original search combined tilted rows by dynamic programming. It then tried new angles and centers for three squares near the upper right. One square moved down the right wall and its left neighbor rotated. The shorter reconstruction above uses only the 127-square input.

## Sources and changes

- [SquareMath](https://squaremath.org/cases/127.html) credits Joost de Winter’s band packing, following an arrangement in compilations by Alex Chilton and Asterios Panoras. Joshua Levy later refined the certificate using Evan Daniel’s method. Project data © 2026 Joshua Levy, [the squares project](https://github.com/jlevy/squares), [CC BY 4.0](CC-BY-4.0.txt).
- `source127.txt` converts the 127 float32 triples beginning at zero-based index 3625 in [Evan Daniel’s atlas data](https://github.com/evand/square-packing/tree/main/site/www/data), built 5 December 2026. Angles were converted from degrees to radians and reduced modulo π/2. See [the MIT notice](EVAND_LICENSE.txt). The SHA-256 of `frontier.bin` is `6370798966445408b7c0cee2a8e9ab1e43f08f55082021a5bd6ef8f0a757730c`.
- The exploratory search also used 127 and 176 from [prvsiyan’s compilation](https://www.kaggle.com/datasets/prvsiyan/squares-verified-best-of-1105), [CC BY-SA 4.0](CC-BY-SA-4.0.txt). Its credit table lists [jazivxt](https://www.kaggle.com/datasets/jazivxt/boxed-in) and [sigmaborov](https://www.kaggle.com/code/sigmaborov/squares-in-squares-certified-contact-polish), respectively. It reports [Apache 2.0](Apache-2.0.txt) for the dataset and an earlier notebook version. The 15 December 2026 archive has SHA-256 `974946274d32a7fa3d39c9bc69f686ed65b287afa55f1fc7da700b93971932b1`.
