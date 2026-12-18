# A packing of 902 unit squares

![Packing of 902 squares](n902.png)

**s(902) ≤ 30.5140787740619704216119.**

A shorter valid ceiling is **30.514078774062**. The earlier Kaggle score belongs to **mambo**. The difference of 9.36 × 10⁻¹³ is a numerical tie in practice. The contribution is a construction that gives a smaller side than the public coordinates in the survey.

![The published SquareMath reference and the proposed arrangement](comparison.svg)

## Building the rectangle

Write d for the fractional part of the proposed side. The design uses a rectangle of size (27 + d) × (30 + d) containing 812 unit squares. Three columns of 30 more squares fill the strip to the left. The full count is 2 × 406 + 3 × 30 = 902.

The original public layout came from Alex Chilton’s starter kit. The same input rows occur in jazivxt’s Boxed In. The search turns the layout by a quarter turn, takes a section mainly from one end and exchanges two rows of grid cells near the staircase. The other end comes from a half-turn of the first 406 squares. The initial optimization changes a contact between squares 338 and 344.

The second stage changes how squares 88, 801 and 811 sit in the tilted strip. It combines eight rows of coordinates from one trial with two from another trial, reflects those choices by a half-turn and refits the symmetric rectangle. Here and in the code, indices start at zero. Exact certification rounds the coordinates and adjusts the separation, so the final certificate does not require perfect symmetry.

## Comparison

| Source | Previous side | Reduction |
|---|---:|---:|
| SquareMath, malyshevdanil | 30.5166578186981468 | 0.0025790446361763783881 |
| Best adjusted public estimate in the survey | 30.514291621980777708 | 0.0002128479188072863881 |
| Kaggle, mambo | 30.514078774062906 | 0.0000000000009355783881 |

The reduction over SquareMath remains above 0.00257904463 after contracting the old centres to first contact. Most of the listed difference was already available in public files, as indicated in [issue 1279](https://github.com/jlevy/squares/issues/1279). The second row measures the additional reduction. The [sources](SOURCES.md) give the survey's scope and prior credit.

The two pictures are drawn at equal box widths. If an edge has direction (c, s), the inequality 4|cs| > 1 means that it makes an angle greater than 15 degrees with the nearest coordinate axis. The verifier counts **299** such squares in the SquareMath witness and **300** in the proposed witness. This difference rules out a mere uniform contraction, relabelling or symmetry of the old packing. It says nothing about the unknown geometry behind the earlier Kaggle score.

## Verification

In the extracted folder run

```sh
python3 verify.py
```

The check uses the Python standard library and rational arithmetic. It compares the [compact file](witnesses/n-0902.txt) with the [Witness/v2 file](witnesses/n-0902.yaml), tests every wall and every one of the 406,351 pairs, then checks [the prior witness](references/n-0902.yaml) separately. See [replay instructions](REPLAY.md) for numerical reproduction and [project receipts](receipts/project) for local checks. This proves an upper bound. Optimality, publication and record credit remain separate questions.
