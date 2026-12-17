# Reproduction

Run all commands from the extracted root directory. For checking the mathematical result, only the first command is needed.

```sh
python3 verify.py
```

For each pair, project its centre difference onto the two edge directions of each unit square. If the absolute displacement on any one of these axes is at least the sum of the two half-widths, the interiors are disjoint. The verifier clears the denominators before making these comparisons. It checks the old witness separately. For each old pair it finds the least scale of the two centres that keeps the interiors disjoint. The largest such scale over all pairs determines the uniform contraction to first contact. The verifier keeps the squares unit-sized throughout and fits a new bounding box around the contracted centres.

## Optional numerical reproduction

Use the original `best_current.csv` from [starter kit v193](https://www.kaggle.com/datasets/alexchilton/squares-in-squares-starter-kit/versions/193), SHA-256 `df0af7095435f8c5ca6bf0df4230d97bb2ace680a0bd85cadb7ee08758699059`. The tested environment was Linux x86-64 with Python 3.12.

```sh
python3 -m pip install -r method/requirements.txt
python3 method/replay.py /path/to/best_current.csv candidate.txt
cmp candidate.txt witnesses/n-0902.txt
```

Use a fresh filename for the destination. The [first stage](method/begin/README.md) also accepts the matching `submission.csv` from [Boxed In v115](https://www.kaggle.com/datasets/jazivxt/boxed-in/versions/115). The table of starting positions is read separately. No leaderboard coordinates are needed.

The numerical replay follows the retained choices. It skips the unsuccessful trials and checks SHA-256 hashes along the way.

1. The first stage rotates the public packing, extracts 406 squares, applies a half-turn and optimizes the resulting rectangle. It obtains a margin of about 0.514079221255, still roughly 4.47 × 10⁻⁷ above the target.
2. The [second stage](method/finish/finish.py) adds the outer columns temporarily and runs three passes to settle the contacts. It replays selected moves from a search over the polygons of feasible centres for a square at fixed tilt. In one trial it removes 88, adjusts the neighbours and replaces 88 at an angle of about 0.3293 radians. In another trial it chooses a different seat for 88 and moves 801 and 811.
3. The program keeps rows displaced by over 0.001 in the combined centre and angle coordinates of the two selected halves. It uses eight from the first trial and two from the reflected second trial, then restores symmetry. It optimizes the 406 independent squares for 109 further steps and performs a final correction. The three columns of 30 squares are included before rational conversion.

The code tests for byte equality with the [certified witness](witnesses/n-0902.txt). Small numerical differences between platforms may affect replay. The integer check is independent of the optimizer and does not use the public input.

## Optional project checks

The [receipts](receipts/project) come from two locally run exact project verifiers at revision `95cef1654a567b5ace2ffef36370c3ec4dba0223`. For a fresh replay with Python 3.11+, uv and network access, run

```sh
python3 run.py --prepare
python3 run.py --out replay --step all 902
python3 run.py --out replay --step routes 902
```

The first step retrieves pinned dependencies. The later steps exercise the project’s own tools. The short verifier above is self-contained and works offline.
