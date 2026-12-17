# Reproduction

Run all commands from the extracted root directory. For checking the mathematical result, only the first command is needed.

```sh
python3 verify.py
```

For each pair, project its centre difference onto the two edge directions of each unit square. If the absolute displacement on any one of these axes is at least the sum of the two half-widths, the interiors are disjoint. The verifier clears the denominators before making these comparisons. It checks the old witness separately. For each old pair it finds the least scale of the two centres that keeps the interiors disjoint. The largest such scale over all pairs determines the uniform contraction to first contact. The verifier keeps the squares unit-sized throughout and fits a new bounding box around the contracted centres.

## Optional numerical reproduction

This stage recreates the reported solution from a public end fragment and an integer sequence. The result is platform-dependent. The tested environment was Linux x86-64 with Python 3.12, GCC 14.2.0 and the versions in [requirements.txt](method/requirements.txt). The C++ compiler must support C++17.

```sh
python3 -m pip install -r method/requirements.txt
python3 method/rebuild/construct.py replay581
python3 method/finish.py replay581/p581-base4.flt replay581/candidate.txt
cmp replay581/candidate.txt witnesses/n-0581.txt
```

The two stages reproduced the exact witness byte for byte here. The first generates the strip and fits the contacts. The second fixes the connector’s angle by increasing the angle of square 481 in that intermediate layout by 0.0009023289213780019 radians. The offset came from a quadratic fit to the side lengths at three trial angles. It then solves successive quadratic programs, repairs residual constraints by linear programming and converts the resulting unit directions to rational vectors. To run just the last stage with the archived intermediate file, use `python3 method/finish.py`. The [construction notes](method/rebuild/README.md) explain how to reproduce the input fragment.

## Optional project checks

The [receipts](receipts/project) come from two locally run exact project verifiers at revision `95cef1654a567b5ace2ffef36370c3ec4dba0223`. For a fresh replay with Python 3.11+, uv and network access, run

```sh
python3 run.py --prepare
python3 run.py --out replay --step all 581
python3 run.py --out replay --step routes 581
```

The first step retrieves pinned dependencies. The later steps exercise the project’s own tools. The short verifier above is self-contained and works offline.
