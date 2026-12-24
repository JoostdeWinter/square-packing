# Lower bounds for seven counts between 775 and 1015

**Claim.** A square that holds n unit squares, each rotated freely, has a side larger than the bound in this table.

| n | New lower bound | Earlier lower bound | Gain | Earlier bound from |
|---:|---:|---:|---:|---|
| 775 | 27.936310 | 27.928206996 | 0.008103 | [issue 1290](https://github.com/jlevy/squares/issues/1290) |
| 832 | 28.948510 | 28.9340142 | 0.014496 | [issue 1379](https://github.com/jlevy/squares/issues/1379) |
| 891 | 29.954990 | 29.9385699 | 0.016420 | [issue 1379](https://github.com/jlevy/squares/issues/1379) |
| 951 | 30.918410 | 30.918025906 | 0.000384 | [issue 1290](https://github.com/jlevy/squares/issues/1290) |
| 952 | 30.959440 | 30.9424512 | 0.016989 | [issue 1379](https://github.com/jlevy/squares/issues/1379) |
| 1014 | 31.925360 | 31.918333 | 0.007027 | [issue 1402](https://github.com/jlevy/squares/issues/1402) |
| 1015 | 31.962850 | 31.945913 | 0.016937 | [issue 1402](https://github.com/jlevy/squares/issues/1402) |

For positive integers j the proof also gives two general bounds:

- s(k² − 8 − j) > k − j/(2(k − 19.10)) for k ≥ 30 and 6j ≤ k − 20
- s(k² − 8 − j) > k − j/(2(k − 18.69)) for k ≥ 32 and 5j ≤ k − 19

**What the proof uses.** It starts from asa.jp's table of weights for every side k ≥ 26 ([issue 1399](https://github.com/jlevy/squares/issues/1399)). In this table every closed unit square inside the board weighs at least 1, and the whole board weighs about k² − 8.004. The Squares Project [reviewed](https://github.com/jlevy/squares/blob/main/docs/project/reviews/review-2026-12-23-asa-1399-k2-minus-8-exact-lean.md) this result on 23 and 24 December 2026 and found no defect.

**Idea.** Suppose that n squares fit on a board slightly smaller than k. Stretch that board to side k, most strongly in its middle part. A stretched tile far from the walls has an area above 1. A stretched tile near a wall contains a unit square, which weighs at least 1, and the rest of the tile adds weight. The stretched tiles do not overlap, so together they weigh at most as much as the board. For the sides in the table they would weigh more, so such a packing does not exist. The new step concerns the tiles near a wall. The unit square inside such a tile is shifted along the wall and turned slightly, and the proof bounds the cost of this turn at every height above the wall.

[Strip-Contraction.pdf](strip/Strip-Contraction.pdf) gives the full proof in ten pages.

**Credit.** The table and its proof are by asa.jp, after the area-and-line measures of Poojan Vachharajani. Stretching the board and adding up the gains follow [issue 1352](https://github.com/jlevy/squares/issues/1352) (Joost de Winter) and [issue 1379](https://github.com/jlevy/squares/issues/1379) (cyanseek). The rule for the angle builds on [issue 1402](https://github.com/jlevy/squares/issues/1402) (Tessera). GPT-6.3 Astra (OpenAI) found the shifted unit square and the estimate along the wall, and wrote the note and the programs in `strip`. Claude Opus 5.6 (Anthropic) checked the proof and wrote the programs in `second_check`. Both worked under the direction of Joost de Winter.

## Check it

Python 3.10 or later is enough for the programs of the note:

```sh
python3 -B strip/check.py
python3 -B strip/tests.py
python3 -B strip/example.py
```

They take a few seconds. `check.py` proves the cost table and all inequalities for the seven bounds and the two general bounds in integer and fraction arithmetic. `tests.py` compares its estimates with exact values at 642 positions and checks that six wrong inputs are refused. `example.py` shows for n = 775 why the unit square has to be shifted. `leaf_audit.py` tests every accepted box and takes about a minute.

## Second check

```sh
python3 -B second_check/run.py
```

This needs gcc and takes under a minute. Its programs were written separately from those in `strip`:

- [run.py](second_check/run.py) computes the weight of the board and of the strip along a wall from asa.jp's table, and the seven bounds in exact fractions. It also confirms the two general bounds for all 26,155 pairs (k, j) with k < 400.
- [turning.c](second_check/turning.c) proves the cost table again with intervals.
- [tiles.c](second_check/tiles.c) draws random tiles near a wall and tests every inequality of pages 3 to 9 for one tile. The [log](second_check/log.txt) shows 50,000 tiles for each of the seven counts, and all inequalities hold.

## Files

| Folder | Contents |
|---|---|
| [strip](strip/) | the note (PDF and LaTeX), its programs and the parameters of the seven bounds |
| [certificates](certificates/) | asa.jp's table, checker, proof and MIT licence, unchanged from [commit c393827](https://github.com/asa20261224/squares-k2-minus-8/tree/c393827610a703c1f017c534c4a9905e49971070) |
| [evidence](evidence/) | logs of the programs in `strip` on two machines, and the logs of a complete run of asa.jp's checker on this table |
| [second_check](second_check/) | the separate programs and their log |
