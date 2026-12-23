# Pinwheel packings for eight counts between 343 and 1000

Eight exact rational packings that improve the SquareMath upper bounds. Each one also beats every public coordinate collection checked on 16 December 2026 (Alex Chilton's starter kit, goodpjw2008's Union and Register dataset and the Squares-Feeder public file).

| n | SquareMath bound (16 Dec 2026) | New side, rounded up | Decrease |
|---:|---:|---:|---:|
| 343 | 18.97559164348860 | 18.973352742316 | 0.002238901173 |
| 421 | 20.97234339580657 | 20.967154020948 | 0.005189374860 |
| 556 | 23.99546433403282 | 23.991916564342 | 0.003547769691 |
| 707 | 26.99512514543234 | 26.993277762041 | 0.001847383392 |
| 876 | 29.99335770943965 | 29.989254462592 | 0.004103246848 |
| 937 | 30.99975132924322 | 30.993108152723 | 0.006643176520 |
| 999 | 31.99504316271262 | 31.993784086525 | 0.001259076188 |
| 1000 | 31.996998725105293 | 31.996790888867 | 0.000207836238 |

On the Kaggle per-puzzle leaderboard of 15 December 2026 (12:04 UTC), the sides at 876, 937 and 1000 are shorter than the best team score, by about 6.3 × 10⁻⁵, 1.1 × 10⁻⁴ and 2.1 × 10⁻⁴. At 343, 421 and 556 they agree with the best score to within 10⁻¹⁰. At 707 and 999 Kaggle teams report shorter sides.

## Construction

Each packing is a pinwheel: a tilted core surrounded by four arms of aligned squares, like the packing of [157 squares](../n157/) in this repository and Evan Daniel's packing of [308 squares](https://squaremath.org/cases/308.html). The search varied the size of the core and the lengths of the arms, then refined the contacts at high precision and converted the result to exact rational coordinates. Starting positions came partly from [Evan Daniel's atlas](https://evand.github.io/square-packing/frontier.html), whose MIT notice is included. Global optimality is open for all eight counts.

## Files and verification

- certificates/ holds one file per count. The first line gives n, the numerator of the side and a common denominator D. Each further row x y t gives a square with center (x/D, y/D) and rotation angle 2 atan(t/D), so every angle has an exact rational cosine and sine.
- witnesses/ holds the same packings as Squares Project Witness/v2 files (center-basis), made with `python3 to_witness.py`.

Run with Python 3 and only the standard library:

    python3 verify.py certificates/*.pin
    python3 verify_vertices.py certificates/*.pin

Both use exact integer arithmetic. The first checks the walls and separates every close pair along an edge direction. The second checks the corner points directly.

## Credits

The search, constructions and certificates were made with GPT-6.3 Astra. The pinwheel design comes from others. The earliest pinwheels found are the packings of 109 squares by Guilherme Dias da Fonseca (6 November 2026) and Samanyu-dev (7 November 2026). The packings here also follow Evan Daniel's pinwheels of December 2026.

## Figures

Tilted squares are orange and upright squares are blue. Click a figure to enlarge it.

<a href="figures/n343.png"><img src="figures/n343.png" alt="Packing of 343 squares" width="280"></a>
<a href="figures/n421.png"><img src="figures/n421.png" alt="Packing of 421 squares" width="280"></a>
<a href="figures/n556.png"><img src="figures/n556.png" alt="Packing of 556 squares" width="280"></a>
<a href="figures/n707.png"><img src="figures/n707.png" alt="Packing of 707 squares" width="280"></a>
<a href="figures/n876.png"><img src="figures/n876.png" alt="Packing of 876 squares" width="280"></a>
<a href="figures/n937.png"><img src="figures/n937.png" alt="Packing of 937 squares" width="280"></a>
<a href="figures/n999.png"><img src="figures/n999.png" alt="Packing of 999 squares" width="280"></a>
<a href="figures/n1000.png"><img src="figures/n1000.png" alt="Packing of 1000 squares" width="280"></a>
