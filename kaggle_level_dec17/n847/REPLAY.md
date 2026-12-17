# Checking and rebuilding the packing

## Offline proof check

```sh
python3 verify.py
```

The compact witness starts with `n H D`. The box is [0,H/D]². Each line `x y t` specifies a center (x/D,y/D) and a unit edge direction (c,s) = ((D²−t²)/(D²+t²), 2Dt/(D²+t²)). Its perpendicular is (−s,c). The half-width against either wall is (|c|+|s|)/2. The exact tilt count uses |2cs| > 1/2, equivalent to a tilt beyond 15° from the nearest axis.

For each unordered pair, project the center difference onto both edge directions of each square. On an axis belonging to one square, the sum of half-widths equals (1 + |cos Δ| + |sin Δ|)/2, with Δ the difference in orientation. An absolute displacement at least this large on any axis proves separation. Touching is allowed. All comparisons clear denominators and use integers.

For each reference pair, the ratio of this half-width sum to the largest absolute projection gives the smallest admissible scale on its center difference. The maximum over all pairs gives the first contact under uniform contraction. Recomputing both spans after this contraction gives the tighter reference comparison in the README. This measures a particular operation on a packing and says nothing about a global lower bound.

## Rebuild the coordinates

The numerical search ran on Linux x86-64 with Python 3.12.16 and the versions listed in the [requirements](method/requirements.txt). For the diagonal strips at 847 and 907, use a C++17 compiler such as GCC 14.2.0. Use a separate Python environment. Run from this directory.

```sh
python3 -m pip install -r method/requirements.txt
python3 method/construct.py rebuilt
cmp rebuilt/n-0847.txt witnesses/n-0847.txt
```

The numerical construction reproduced the compact witness byte for byte in the original environment. Different solver versions can vary. The offline integer verification is independent of the numerical optimizer.

## Optional project checks

The [saved receipts](receipts/project) came from the two local exact routes in the [Squares Project at revision 95cef1654a](https://github.com/jlevy/squares/tree/95cef1654a567b5ace2ffef36370c3ec4dba0223). This does not imply review or adoption by the project. A fresh setup requires Python 3.11 or later, uv and network access. The first command downloads pinned sources and dependencies.

```sh
python3 run.py --prepare
python3 run.py --out replay --step all 847
python3 run.py --out replay --step routes 847
```
