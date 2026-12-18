# s(735), s(912) and s(978): smaller certified upper bounds

Three exact rational packings that improve the SquareMath upper bounds. Each also beats every public coordinate collection checked on 16 December 2026 (Alex Chilton's starter kit and the Squares-Feeder public file).

| n | SquareMath bound (16 Dec 2026) | New side, rounded up | Decrease |
|---:|---:|---:|---:|
| 735 | 27.60024228531471 | 27.598709869299 | 0.001532416016 |
| 912 | 30.69190109705246 | 30.687995153017 | 0.003905944036 |
| 978 | 31.75066954813810 | 31.748913583427 | 0.001755964712 |

The exact sides are rational numbers, given in full in the witness files. On the Kaggle per-puzzle leaderboard of 15 December 2026, teams report smaller sides at all three counts. Their coordinates are not public.

## Construction

- **735.** A tilted diagonal band whose two ends come from mizeroluckygall's 534-square packing, through prvsiyan's collection (version 105). JoeGun's (jonathan1506) 735-square packing served as a structural reference. See [notes/n0735.md](notes/n0735.md).
- **912.** Starts from the 912-square packing in the Squares-Feeder collection, which the public Kaggle data credit to goodpjw2008. A tilted region with a 21 × 9 grid footprint was duplicated and transposed, and both remaining areas were refilled.
- **978.** Combines a tilted section from the Squares-Feeder 540-square packing with one from the 978-square packing in Evan Daniel's atlas, credited to areebbb. The grid footprints are 9 × 18 and 13 × 22. The second section was transposed and the contacts refined.

The licences of the source material are in credits/. Global optimality is open for all three counts.

## Verification

Run `python3 check.py` with Python 3.9 or later. It uses exact rational arithmetic and only the standard library. For every square it checks that the edge direction has unit length, that all corners lie in the closed container and that each nearby pair of squares is separated along an edge direction of one of the two. Contact is allowed. The witness files use the Squares Project Witness/v2 format.

## Credits

The constructions and refinements were made with GPT-6.3 Astra. Please keep the credits to mizeroluckygall, jonathan1506, prvsiyan, goodpjw2008, areebbb and Evan Daniel for the starting layouts.

## Figures

Tilted squares are orange and upright squares are blue. Click a figure to enlarge it.

<a href="figures/n735.png"><img src="figures/n735.png" alt="Packing of 735 squares" width="280"></a>
<a href="figures/n912.png"><img src="figures/n912.png" alt="Packing of 912 squares" width="280"></a>
<a href="figures/n978.png"><img src="figures/n978.png" alt="Packing of 978 squares" width="280"></a>
