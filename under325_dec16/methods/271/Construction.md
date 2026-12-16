# Construction of the 271-square pinwheel

The [final certificate](../../certificates/271.cert) proves **s(271) ≤ 16.945502780445283**. The first stage below constructs a side near 16.94748503524. A second change to the contacts, described below, accounts for most of the gain.

## Geometry

Begin at side 16.947786891163542. Place a 6 × 6 core of unit squares, centered at offset (−0.518617, −0.433136) from the box center and rotated clockwise by 25.29752°. The four arms extend along the axes of this tilted frame. A tilted column can slide along its length independently of adjacent columns.

| Arm direction before the clockwise tilt | Axis-aligned corner heights | Tilted column lengths, inner to outer |
| --- | --- | --- |
| Right | 10, 9, 8, 8, 8, 1, 1 | 5, 5, 5, 4, 3 |
| Up | 9, 8, 7, 7, 7, 6, 1 | 5, 5, 5, 4, 3 |
| Left | 9, 8, 7, 7, 5, 1 | 4, 4, 3, 2 |
| Down | 10, 9, 8, 8, 1, 1 | 5, 4, 3, 2 |

To read a row, turn the whole diagram by a multiple of 90° so that the specified arm points right before the clockwise tilt. The corner occupies the upper right in that frame. Its first column touches the right wall. Read the remaining columns from right to left, each extending downward from the top wall. The core contributes 36 squares, the arms contribute 71, and the four corner patterns contribute 164.

For each arm column the search computes the interval of transverse offsets allowed by its two neighboring corners and the box wall, initially allowing slight penetration. It selects a starting position within this interval or a compromise between the two extremes when the interval is empty. The initial result still has overlaps.

A dynamic program compares cycles of four compatible corner profiles. For each profile it retains the bounds on the adjacent arm and scores how many tilted squares will fit, with a penalty for estimated compression. It varies the core dimensions, tilt and offset. A limited-memory BFGS solver then reduces overlap, first with fixed angles, then a common tilt and finally separate angles. A sequence of sparse quadratic programs changes the centers, orientations and box side with linearized separation and wall constraints.

## Reproduction

The following commands use GNU C++17 and Python with NumPy, SciPy and Clarabel. Run them in a writable copy of this directory.

```bash
g++ -std=c++17 -Ofast -march=native -fPIC -shared rapid.cpp -o rapid.so
python3 rebuild.py
```

The three generated text files contain center x, center y and angle in radians. The first is the raw seed. The second follows overlap minimization. The third is a numerical candidate. Different floating-point implementations can affect the search path or the last digits. For a definitive check, use the rational witness and verifier supplied with the handoff.

To replay the broader combinatorial scan that proposed this profile, run the following optional commands.

```bash
g++ -std=c++17 -Ofast -march=native wheel2.cpp -o wheel2
./wheel2 271 16.947786891163542 6900 211 0 > profiles.txt
```

The first two numbers of each output row give the requested count and an internal search score. The next five give the core dimensions, clockwise tilt in degrees and displacement. The four final fields encode the corner and arm lists using A for 0, B for 1, and so on. The selected row is embedded in `rebuild.py`.

## Second change to the contacts

The successful search changed the supporting axes between neighboring squares and refitted the whole layout. A short way to reach the improved geometry is to rotate squares 78 and 140 to −0.12 radians, shift both down 0.06 units, move 78 left 0.06 and 140 right 0.06, and refit. Indices here start at zero in the first-stage output. The script tests two placements for square 257 and a small set of alternative angles if needed.

From this directory, run the following after the first stage.

```sh
python3 ../bridges/pivot271.py numerical.txt
```

The result is a numerical reconstruction. The original successful trial is preserved in [the refinement seeds](../../replay/seeds/271.txt). The [refinement replay](../../replay/README.md) uses that trial for exact byte comparisons. Interior squares may occupy different positions in a reconstructed packing.

## Lineage

The geometry draws on the [109, 132 and 157 pinwheels](https://github.com/jlevy/squares/issues/958) and [Evan Daniel’s uneven arms at 271 and 308](https://github.com/jlevy/squares/issues/1243). The search built this layout directly from the profiles above. It used the Kaggle per-puzzle score as a comparison. The leaderboard lists a smaller side for Thinking inside the box. No Kaggle coordinates were needed for this construction.
