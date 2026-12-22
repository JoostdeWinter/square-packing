# Provenance of the 5.98 calculation

The material below is Joost de Winter’s original source list. Filenames, download instructions and first-person descriptions refer to that earlier package. See the [current README](../README.md) for changes. This archive supplies the table and licence locally and proves the two initial geometric statements with separate programs. No downloads are required.

Joost de Winter, 21 December 2026. GPT-6.3 Astra did the work. The search was developed with access to the prior code and arguments. No independent review of the new calculation is claimed.

## Sources

- [Joost de Winter, Squares issue 1355](https://github.com/jlevy/squares/issues/1355) and [the pinned 31-square computation](https://github.com/JoostdeWinter/square-packing/tree/a51d037df0225d20bf66aacc366a699c66cc72d4/s31_chords_dec20), MIT. This package adapts the code, controls and mathematical exposition of that computation. The first-exception branch, five-chord reduction and redundant-plane test follow it. `start.py` is reused. See `LICENSE`.
- [wlo2, Squares issue 1132](https://github.com/jlevy/squares/issues/1132) and [s31-exact-proof](https://github.com/wlo2/s31-exact-proof/tree/c9e65f422b1a5fa7a9d2adcb4fe675d34d3ca5d9). The reported 31-square result is wlo2's. We use its cover test and initial tables. No conclusion about 31 squares is needed here. The setup and chord condition are described in [METHOD.md](https://github.com/wlo2/s31-exact-proof/blob/c9e65f422b1a5fa7a9d2adcb4fe675d34d3ca5d9/docs/METHOD.md). The arc argument is set out in [ENGINE_SPEC.md §5.4](https://github.com/wlo2/s31-exact-proof/blob/c9e65f422b1a5fa7a9d2adcb4fe675d34d3ca5d9/docs/ENGINE_SPEC.md). Those two documents are [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The exposition here applies the rules to closed squares, a variable wall margin and different angular subdivisions.
- [Wolfram Bentz, Figure 3](https://arxiv.org/abs/1606.03746) supplies the 33 marks. Rule R4 originated in [Mira Cult's work on 18 squares](https://github.com/Mira-Cult/math). The latter kernel is neither included nor required.
- The rational 29-square control in `check29.txt` was derived from [Schadt's 29-square packing](https://github.com/jlevy/squares/blob/main/packing/witnesses/schadt-n029-2025-decimal.yaml) by multiplying centred coordinates by 1.006, rounding to millionths, and rounding the half-angle tangent to a multiple of $2^{-16}$. The control is checked directly by `known.py` in rational arithmetic.
- The comparison uses the [Squares case file for 30](https://github.com/jlevy/squares/blob/main/packing/frontier/n-030.md). It listed $21011063/3564000$ from [T-441, issue 1330](https://github.com/jlevy/squares/issues/1330) and the upper bound 6 when consulted.

- The optional chain tests in the zero-margin search build on [Joost de Winter’s five-tile paths](https://github.com/JoostdeWinter/square-packing/blob/main/s20_proof/Paths.md). Section 9 adapts the proof to six tiles and a common variable height. Section 8 tests the possible signs of tilts along the chain.

## Included upstream inputs

The four files in `data/` are wlo2's, at commit `c9e65f422b1a5fa7a9d2adcb4fe675d34d3ca5d9`. They are not stored in this repository. `get_data.py` in the parent folder downloads them verbatim and checks their SHA-256 digests, and the launcher checks the same digests again. The MIT notice for wlo2's code and data is `data/LICENSE`.

| Local file | Original path |
| --- | --- |
| `data/cover6.py` | `tools/cover6.py` |
| `data/initial-64` | `lean_cover/part2/initial-64` |
| `data/cert-64` | `lean_cover/part2/cert-64` |
| `data/LICENSE` | `LICENSE` |

## Changes for 30 squares

The reduction enumerates three vacancies. It adds a wall margin, mark exclusion, nonuniform angular meshes with local refinements, a directional wall constraint, the forbidden-rectangle rule, cached supports and an optional vectorized plane filter. The schedule can vary the settings for each representative. The main and zero-margin runs have separate scopes. All search trees are recomputed by the verifier.
