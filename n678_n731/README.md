# Exact upper bounds for 731 and 678 unit squares

The 731-square packing fits in a square of side **27.523850947699**. This clears [the request in issue #1279](https://github.com/jlevy/squares/issues/1279#issuecomment-7864335655) by exactly **0.001249052301**. A related construction gives **26.523859950518** for 678 squares.

| Unit squares | Exact side | Rational form | Pairs checked |
| ---: | ---: | ---: | ---: |
| 731 | 27.523850947699 | 27523850947699 / 1000000000000 | 266,815 |
| 678 | 26.523859950518 | 13261929975259 / 500000000000 | 229,503 |

Both certificates establish feasibility. No optimality claim is made.

## Reproduce the checks

Extract the ZIP and open a terminal in the folder containing this file. Both checkers use only the Python 3.9+ standard library and work offline.

```sh
python check.py
python crosscheck.py
```

Append `731` or `678` to either command to check just that count. The exact pass output is in [replay.txt](replay.txt). All positions use a lower-left origin, with x increasing rightwards and y increasing upwards. The enclosing square is [0, L] × [0, L]. Boundary contact is allowed.

| Count | Rational coordinates | SquareMath Witness/v2 | Diagram |
| ---: | --- | --- | --- |
| 731 | [n731.cert](n731.cert) | [n731.yaml](n731.yaml) | [n731.png](n731.png) |
| 678 | [n678.cert](n678.cert) | [n678.yaml](n678.yaml) | [n678.png](n678.png) |

## Construction

Both searches started from the public 731-square layout in [goodpjw2008's Kaggle union](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings), retrieved on 19 December 2026. The n = 731 row credits JoeGun (jonathan1506), Malyshev Danil and Alessandro Daldossi. The original source and comparison rows are in [source-rows.csv](source-rows.csv).

The starting layout has a band of 252 oblique squares. A cluster of slightly tilted squares along one side lets the adjacent upright rows fit more tightly. The key change was to move three complete columns from the right to the left, then rotate a copy of that cluster by half a turn to seed a second cluster across the band. The two sides could then be adjusted separately. The search also changed which tile edges separate several pairs at the ends of the band. Successive linear programs adjusted centers and angles. The final coordinates are rational and can be verified without the optimizer.

* For 731, the first 596 squares fit in a rectangle of width L − 5 and height L. Five columns of 27 upright squares complete the packing.
* For 678, removing an upper row of 22 squares from the central construction and optimizing again gave a rectangle of width L − 4 and height L with 574 squares. Four columns of 26 complete the packing.

The diagrams color the main band teal. Orange identifies smaller tilts of at least half a degree. Light blue includes the upright squares and tilts below half a degree. Run `python draw.py` to regenerate the SVGs from the witnesses.

![731-square layout showing two stepped clusters along the oblique band](n731.png)

## Comparison with the 19 December data

| Count | Public coordinates, L_union | Cats and boxes, L_lb | Certified side here |
| ---: | ---: | ---: | ---: |
| 731 | 27.52510277005956 | 27.523850947759037 | 27.523850947699 |
| 678 | 26.525116951043483 | 26.523859950627354 | 26.523859950518 |

The differences from the two Cats and boxes scores are below 0.00000000011. These are effective ties. Only the numerical scores were available for that team. Their coordinates were not used, so the layouts may coincide. No priority claim is made.

## What the proof checks

The first data line of a `.cert` file gives n and L. Each remaining line contains the exact rational center coordinates x, y and the half-angle tangent t. The unit axes are u = (a,b) and v = (−b,a), where a = (1−t²)/(1+t²) and b = 2t/(1+t²). In the YAML files, written in JSON syntax, each square stores its center and first axis directly.

1. `check.py` clears the denominators and uses integers. It verifies the stated side, the count, the unit axes and the four walls. For each unordered pair it tests the two axes of each square. For an axis e of the first square and center displacement d, separation holds when 2|d·e| ≥ 1 + |u₂·e| + |v₂·e|, using the axes u₂ and v₂ of the second square. It is enough for one of the four axes to separate the pair.
2. `crosscheck.py` reads the center-basis witnesses, checks their agreement with the half-angle files, constructs every vertex with rational fractions and tests containment. If the squared distance between centers is at least 2, the circumscribed disks have disjoint interiors. For every other pair the checker projects the eight vertices and requires disjoint interval interiors on at least one of the four axes.

GPT-6.3 Astra did the work.
