# n = 373: a packing at side 19.800019930719293

![Packing of 373 squares](n373.png)

This folder holds an exactly certified packing of 373 unit squares in a square of side

```text
19.8000199307192932203088357638173487472855539069962442703361574432133585477869270580930754784386939872691995893581644423440505
```

The current Squares Project value for n = 373 is 19.80369543625592 (https://squaremath.org/cases/373.html, 16 December 2026). The new side is smaller by 0.003675506. On the Kaggle "Squares in Squares" per-puzzle leaderboard, the same side to all 50 printed decimals is held by the team Nevska. Their coordinates are not public. No coordinates from that team were used.

## Files

| File | Contents |
| --- | --- |
| `exact/n373.pin` | Exact certificate. The header gives the count, the side numerator and the common denominator D. A row x y t gives the center (x/D, y/D) and tan(θ/2) = t/D. |
| `SquareMath/n373.yaml` | The same packing in Witness/v2 format, with rational centers and unit basis vectors. The schema is next to it. |
| `coordinates/n0373.txt` | Count and side, then one center and basis vector per line, as exact fractions. |
| `exact/side.txt`, `comparison.csv`, `benchmarks.csv` | The full side length and the exact comparisons. |
| `Kaggle/n373.csv` | Decimal coordinates in the Kaggle format. Keep x, y and angle as text. |
| `methods/` | The origin of the two tilted blocks and selected intermediate side lengths. |

## Check

Run at the folder root with Python 3 (standard library only):

```sh
python code/verify_package.py
```

Two independent integer methods check containment and all 69,378 pairs, and the three coordinate formats are checked against each other. Expected output: `PASS 1 packings and 69378 pairs per method. Coordinates and comparisons agree.`

## Construction and credit

The packing has two tilted groups. Their two 84-square blocks started as differently oriented crops of the n = 498 packing in pablodiegoo's dataset "Unit square packing: certified bounds", version 12 (CC0), https://www.kaggle.com/datasets/pablodiegoo/unit-square-packing-certified-bounds/versions/12. The crops are listed in `methods/original_blocks.csv`. Local contact exchanges, repeated linear optimization and nonlinear corrections then reduced the side. The coordinates were rounded to a common denominator of 10^124 with a small outward margin before the exact check.

The search and the certificates were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter. No optimality claim is made.
