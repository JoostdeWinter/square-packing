# Reproduction

Run all commands from the extracted root directory. For checking the mathematical result, only the first command is needed.

```sh
python3 verify.py
```

For each pair, project its centre difference onto the two edge directions of each unit square. If the absolute displacement on any one of these axes is at least the sum of the two half-widths, the interiors are disjoint. The verifier clears the denominators before making these comparisons. It checks the old witness separately. For each old pair it finds the least scale of the two centres that keeps the interiors disjoint. The largest such scale over all pairs determines the uniform contraction to first contact. The verifier keeps the squares unit-sized throughout and fits a new bounding box around the contracted centres.

## Optional numerical reproduction

To reproduce the final three rounds of quadratic programming, use the included intermediate file. The result is platform-dependent. The tested environment was Linux x86-64 with Python 3.12 and the versions in [requirements.txt](method/requirements.txt).

```sh
python3 -m pip install -r method/requirements.txt
python3 method/finish.py
```

To start with both public parents, follow the [input instructions](method/rebuild/README.md). The first stage requires a C++17 compiler. GCC 14.2 was used here. With the two public CSVs available, the complete run from the archive root is

```sh
python3 method/rebuild/replay.py --union /path/to/union/submission.csv --bank /path/to/bank/submission.csv --save rebuilt
cmp rebuilt/mix-mix0-544-0.fine method/parent.flt
cmp rebuilt/selected.csv method/selected.csv
python3 method/finish.py rebuilt/mix-mix0-544-0.fine result.txt
cmp result.txt witnesses/n-0544.txt
```

The numerical replay reproduced the exact witness byte for byte on the test machine. The three rounds of 72, 42 and 13 steps use different initial trust radii and regularization weights. After each round the program repairs small contact errors by linear programming. The final directions use rational unit vectors. If a different solver build changes the last digits, `verify.py` checks the archived result independently.

## Optional project checks

The [receipts](receipts/project) come from two locally run exact project verifiers at revision `95cef1654a567b5ace2ffef36370c3ec4dba0223`. For a fresh replay with Python 3.11+, uv and network access, run

```sh
python3 run.py --prepare
python3 run.py --out replay --step all 544
python3 run.py --out replay --step routes 544
```

The first step retrieves pinned dependencies. The later steps exercise the project’s own tools. The short verifier above is self-contained and works offline.
