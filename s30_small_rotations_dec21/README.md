# A fixed neighbourhood of the grid for 30 squares

21 December 2026 · Research draft for mathematical review · AI-assisted

**Proposed theorem.** There is an $\varepsilon>0$ such that if every tile has a side of absolute slope at most $\varepsilon$, measured in board coordinates, 30 unit squares require a square of side at least six. A six-by-six grid shows this is sharp under that restriction.

Equivalently, any packing strictly below six must contain at least one tile whose angle from the board axes exceeds a fixed positive angle, however small the saving in side length. This argument supplies no numerical value for that angle. It does not settle unrestricted packing.

Start with [the six-page paper](Thirty-squares-tilt-limit.pdf) or its [Markdown version](vanishing-tilt/OneScale.md). The geometry is by hand. The computer checks the finite case analysis, with no numerical optimization. The proof and both enumerations require external review.

## Reproduce the finite part

From the directory containing this file, use Python 3.9 or later. No third-party modules, external input or network access are required. Leave Python assertions enabled.

```sh
python3 vanishing-tilt/one_scale.py
python3 vanishing-tilt/check_units.py
python3 vanishing-tilt/all_words.py
```

The first command chooses the least vacancy permutation in each symmetry class. The second uses a separately implemented Boolean propagation method, checking 60 trial signs in parallel with integer bit masks. The third uses this second propagation method on all 720 permutations. It also checks the list of opposing pairs by a direct enumeration of unordered pairs of cells. Both implementations share the code that translates the geometric implications into clauses.

| First applicable exclusion | 115 representatives | All 720 permutations |
| --- | ---: | ---: |
| No adverse tile on a chain | 3,424 | 21,312 |
| Conflict of required signs | 292 | 2,080 |
| A single adverse tile with nonpositive rotated gap | 1,005 | 6,500 |
| First- and second-order implications at the limit | 1,935 | 10,492 |
| **Total assignments** | **6,656** | **40,384** |
| Unresolved | 0 | 0 |

## A second argument

[The alternative proof](vanishing-tilt/Exact.md) normalizes by selected displacement magnitudes. It shares the grid and some local geometric deductions with the main proof. It uses a different argument for the final exclusions. Read sections 1–4 of the [companion note](tilt/Tilt.md) for the preliminary geometry.

```sh
python3 vanishing-tilt/exact_census.py
```

That program checks 6,656 assignments. It expects exactly five remaining cases. Sections 6 and 7 give their mathematical exclusions. The main proof has no such manual cases.

## The companion estimate

The [small-rotation paper](tilt/Thirty-squares-near-axes.pdf) gives a separate, quantitative lower bound $L\ge6-T^2/4$ if every absolute slope is at most $T\le1/12$. The number $1/12$ belongs only to that quadratic estimate. In particular, this package does **not** show that all slopes up to $1/12$ force side six.

```sh
python3 tilt/constants.py
python3 tilt/quarter.py
python3 tilt/quarter_exact.py
```

The unit-chord and chain arguments build on [wlo2’s work on 31 squares](https://github.com/wlo2/s31-exact-proof) and [Joost de Winter’s work on 30 squares](https://github.com/jlevy/squares/issues/1360). Neither argument requires their numerical lower bounds. The files are supplied for review and have no formal Lean verification. SHA256SUMS covers all files apart from itself.

GPT-6.3 Astra did the work.
