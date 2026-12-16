# Inputs and attribution

## Comparison set

The reference is the [Frontier Survey](https://squaremath.org/frontier.html) by Joshua Levy and [The Squares Project](https://github.com/jlevy/squares). The comparison used the version retrieved on 14 December 2026 at about 04:41 UTC and checked again at 05:20 UTC. The two downloads were identical. The SHA-256 of the HTML was `30871309d7490e8e621ef1faa5986988eb04787155e298666c6b6661d8616eba`. The public intake list was checked through [pull request 1244](https://github.com/jlevy/squares/pull/1244). Future revisions can change the comparison.

Of the 324 positive counts through 324, the survey marked 82 proved. Among the other 242 rows, 22 were labelled “reported proved”. We compare results for the remaining 220. This choice prevents a claim of improvement over a stale lower entry where the optimum itself has already been reported.

The file comparison.csv is an adapted numerical extract. Each row includes the public case link. The survey expression is transcribed exactly for the 220 target rows using the rational title, the displayed fraction or the radical expression. For a positive irrational radical, replace its square root by the next multiple of 10⁻²⁰, checked by integer squaring. The comparison endpoint also retains any stronger endpoint already used in this search, including conservative decimal rounding. The audit checks that it dominates the transcribed expression. The exact difference in results.csv is against that rational comparison endpoint. This convention can slightly understate the improvement. Non-target rows are included for bookkeeping and can contain rounded display values.

Comparison data remain subject to the [Squares Project licence](upstream/licenses/SQUARES_PROJECT_LICENSE.txt), including [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) for the data. See [issue 1222](https://github.com/jlevy/squares/issues/1222) for Joost de Winter's integer-border argument.

## Grid witnesses

Each file in grids/ was produced in this search. A cutting-plane search alternated between choosing nonnegative weights by linear programming and finding poorly covered poses. Mesh widths, the density variables and the poses were varied in the search. The integer numerators and mesh coordinates in the released files suffice to reproduce the proofs. Page 2 of SquarePacking.pdf describes the storage convention. No random seed, search result or numerical optimization package is needed to check a grid.

The mass obstruction and the finite coverage method build on earlier work by Hiroaki Hosono, Joost de Winter and Hakan Karakuş. The efficient area routine, the new searches, extensions, integrations and presentation were developed with OpenAI ChatGPT and Codex.

## Reference geometry and finite measures

Hakan Karakuş's [issue 1228](https://github.com/jlevy/squares/issues/1228) and [How little can half a unit cost?](https://github.com/Hakkush-07/square-packing/blob/f87a04859c27c63857464c8253254f3d59316ed0/papers/how-little-can-half-a-unit-cost.pdf) are the starting point for the local fields. The directory upstream/ is the pinned [verification package](https://github.com/Hakkush-07/square-packing/tree/f87a04859c27c63857464c8253254f3d59316ed0/verification/external/square-packing) at `f87a04859c27c63857464c8253254f3d59316ed0`, with its root licences. Individual hashes are in source.sha256. Its provenance and notices credit Hosono, de Winter, Tokoharu, Levy and other contributors.

* The finite orbit lists for 37, 42, 50, 65, 66, 67, 74, 83, 84, 85, 93, 104 and 127 are unmodified. The original side and the frame are distinguished in extension.py. The strip option assumes the same field covers the previous board. The whole-board option redoes coverage independently of that assumption.
* The two periodic fields are unchanged inputs to the six joins. The smaller corner supplement, the joins and their integrals are explained in PROOF.md. The separate integration code is crosscheck.py. The joined proofs are retained as part of the history and can reduce the incremental replay cost.
* The files for 58, 161, 188 and 217 in fields/ are the original orbit lists from [de Winter's eight lower bounds](https://github.com/JoostdeWinter/square-packing/blob/main/attachments/eight-lower-bounds.zip), after Hosono. See [issue 1224](https://github.com/jlevy/squares/issues/1224) and the reviews in [1239](https://github.com/jlevy/squares/pull/1239) and [1240](https://github.com/jlevy/squares/pull/1240). The archive SHA-256 is `93120484bd110a91fc5e7d7829970f88caa0d0cac57e169b577da1730289cfdb`. The earlier coverage of these specific measures is a premise only for strip checks.

The code in quick.cpp and hull.cpp modifies upstream/coverage.cpp by Karakuş after de Winter. It changes clipping, pruning, caching and subdivision choices. The reference code is supplied unchanged for comparison. See [Apache 2.0](upstream/LICENSE), [CC BY 4.0](upstream/LICENSE-CC-BY-4.0), [Hosono's notice](upstream/licenses/HOSONO_LICENSE.txt) and [de Winter's notice](upstream/licenses/LICENSE-de-Winter.txt). The reference attribution is preserved in [upstream/PROVENANCE.md](upstream/PROVENANCE.md).

## Whole-board extensions using archived fields

All witnesses in this section are checked on the entire larger board. Their original numerical inputs are credited here. The checker needs only the included rational lists.

For a source field of frame side S, margin a and scale u, intersect each rectangle with the central square [a,S−a]². Multiply its mass by the retained area fraction. Subtract a from both coordinates, divide by u, and centre the resulting square of side (S−2a)/u in the new reference frame. When no reduction is needed use a = 0 and u = 1. For the following rows renormalize the positive orbit masses to sum to n−10⁻¹⁰. Subsequent board expansions keep the field fixed. The transformations are ways to obtain witnesses. No transfer of a coverage claim through a scaling operation is presumed.

The data come from Joost de Winter's [lower-bounds-A.zip](https://github.com/JoostdeWinter/square-packing/blob/main/attachments/lower-bounds-A.zip) and [lower-bounds-B.zip](https://github.com/JoostdeWinter/square-packing/blob/main/attachments/lower-bounds-B.zip). The following source keys refer to the embedded earlier archives.

| Counts | Source key or evidence label |
|---|---|
| 19 | `9641ca15ac63213d`, lower-bounds-56.zip, `irregular_partial_n19_4144`, evidence `partial_n19_4144` |
| 28 | `a2e47a39e310c695`, registered boundary measure |
| 29 | `a20de8fbcd65046c`, first boundary level |
| 39 | `18f4a2bd45863543`, first boundary level |
| 40, 41, 43, 51 | `9641ca15ac63213d`, lower-bounds-56.zip, corresponding `published_n` evidence and exact transfer |
| 69 | `142f5736d1155dd3`, first boundary level |

The SHA-256 hashes for parts A and B are respectively `efc7a02b00b4231145c971295e94fbaec6820c18d00700b45dcc7da6b9dbf8bd` and `fbe704a02d7834ddbb93c2e71bb231824e2f40a2b256a241e219be4cd1cd5a7a`.

Two other whole-board inputs use the original weights.

* **30 tiles.** [David Park's revision 2](https://github.com/davidpark7500-code/frontier-square-packing/blob/52a0b8df4945cc674db7264ab1a7dd12ae225230/Frontier-30-58952.zip) from [issue 1226](https://github.com/jlevy/squares/issues/1226). The 481 rows in measure.json use units of 10⁻¹⁰ for all four coordinates and the mass. They are re-encoded as fractions. The archive SHA-256 is `7864ad7a0a9b37a3ed670387b8bed65f879f3082610e670c2f1d9edbbdac6f38`. See [Park's notice](notices/Park-LICENSE.txt) and the three notices in upstream/licenses/.
* **38 tiles.** [Joost de Winter's side-6.58 archive](https://github.com/JoostdeWinter/square-packing/blob/main/attachments/SquareMath-s38-6.58.zip) from [issue 1225](https://github.com/jlevy/squares/issues/1225). Its field.json.gz is preserved byte for byte. The archive SHA-256 is `c29fa4b54c77ddd6ef582d5da0db40a2cba9858efceec24b1d2cddef5b604547`.

Individual SHA-256 hashes for all the supplied compressed fields are in fields.sha256. Nothing is fetched during verification.
