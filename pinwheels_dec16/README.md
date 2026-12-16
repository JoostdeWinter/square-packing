# Pinwheel packings for eight counts between 343 and 1000

Eight exact rational packings that improve the SquareMath upper bounds. Each one also beats every public coordinate collection checked on 16 December 2026 (Alex Chilton's starter kit, goodpjw2008's Union and Register dataset and the Squares-Feeder public file).

| n | SquareMath bound (16 Dec 2026) | New side, rounded up | Decrease |
|---:|---:|---:|---:|
| 343 | 18.97559164348860 | 18.973352742316 | 0.002238901173 |
| 421 | 20.97234339580657 | 20.969502679609 | 0.002840716198 |
| 556 | 23.99546433403282 | 23.991916564342 | 0.003547769691 |
| 707 | 26.99512514543234 | 26.993335579635 | 0.001789565798 |
| 876 | 29.99335770943965 | 29.989275671722 | 0.004082037718 |
| 937 | 30.99975132924322 | 30.993109385810 | 0.006641943434 |
| 999 | 31.99504316271262 | 31.994506042776 | 0.000537119937 |
| 1000 | 31.996998725105293 | 31.996913641177 | 0.000085083929 |

On the Kaggle per-puzzle leaderboard of 15 December 2026 (12:04 UTC), the sides at 876, 937 and 1000 are shorter than the best team score, by about 4.2 × 10⁻⁵, 1.1 × 10⁻⁴ and 8.5 × 10⁻⁵. At 343 and 556 they agree with the best score to within 2 × 10⁻¹¹. At 421, 707 and 999 Kaggle teams report shorter sides.

## Construction

Each packing is a pinwheel: a tilted core surrounded by four arms of aligned squares, in the style of the pinwheels of SquareMath cases 157 and 308 by Evan Daniel. The search varied the size of the core and the lengths of the arms, then refined the contacts at high precision and converted the result to exact rational coordinates. Starting positions came partly from [Evan Daniel's atlas](https://evand.github.io/square-packing/frontier.html), whose MIT notice is included. Global optimality is open for all eight counts.

## Files and verification

- certificates/ holds one file per count. The first line gives n, the numerator of the side and a common denominator D. Each further row x y t gives a square with center (x/D, y/D) and rotation angle 2 atan(t/D), so every angle has an exact rational cosine and sine.
- witnesses/ holds the same packings as Squares Project Witness/v2 files (center-basis), made with `python3 to_witness.py`.

Run with Python 3 and only the standard library:

    python3 verify.py certificates/*.pin
    python3 verify_vertices.py certificates/*.pin

Both use exact integer arithmetic. The first checks the walls and separates every close pair along an edge direction. The second checks the corner points directly.

## Credits

The search, constructions and certificates were made with GPT-6.3 Astra. The pinwheel idea follows Evan Daniel's packings.
