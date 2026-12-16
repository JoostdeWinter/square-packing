# Decimal exports and Kaggle comparison

Each coordinate CSV supplies **1,548 center and angle triples** for counts 127, 232, 271, 304, 306 and 308 only. They are partial sets of puzzle rows, so a full competition entry would need the other counts. No submission was sent. The columns are `id,n,square_id,x,y,angle`, with angles in radians and zero-based square IDs.

| File | How to read it | Purpose |
|---|---|---|
| [exact-decimals.csv](exact-decimals.csv) | Keep the 75-place strings, for example with `dtype=str`. | Closest decimal representation for local scoring. |
| [float-safe.csv](float-safe.csv) | The reference run tested a normal pandas read and write. | A little extra clearance tolerates that conversion. |
| [target.csv](target.csv) | Preserve strings. | The six comparison sides copied from the leaderboard snapshot. |

**Do not parse the 75-place export as binary floats and then save it.** That path produced certified overlaps for all six cases. [The detailed results](exact-decimals-results.csv) preserve these failures as well as the successful original-text runs. Both modes passed for [the import-safe export](float-safe-results.csv). Other parsers may round differently.

For the full-precision CSV, centers are expanded by a factor of 1 + 10⁻⁵⁷ before decimal rounding. For the 15-place CSV, the factor is 1 + 1.7 × 10⁻¹⁴, except at 127, which uses 1 + 2.1 × 10⁻¹⁵ after subtracting (6, 6) from the centers. This explains the negative coordinates in that group. The score uses bounding spans and is translation invariant. The angles in both files approximate 2 atan(t). [The rational certificates](../certificates/) avoid these conversions.

## Published comparison

These figures are external side lengths from [inversion’s notebook, version 383219173](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=383219173), dated 15 December 2026. The table compares per-puzzle side lengths before any aggregation into a competition score. A positive difference favors the supplied packing.

| n | Snapshot team | Snapshot minus full-decimal side | Interpretation |
|---:|---|---:|---|
| 127 | prapproved | +3.0241251 × 10⁻¹⁴ | Shorter, also by 7.0463 × 10⁻¹⁵ after the tested import-safe round trip |
| 232 | Nevska | 0 at 50 places | Same displayed side |
| 271 | Thinking inside the box | −0.002378873634 | Snapshot shorter |
| 304 | Nevska | −0.002666312350 | Snapshot shorter |
| 306 | Cats and boxes 😼 | −0.001877613098 | Snapshot shorter |
| 308 | P = NP | +1.69932844327 × 10⁻³⁹ | Effectively tied |

The 232 match and the tiny 308 difference disappear after the import-safe conversion. Equal side lengths alone do not identify the same coordinates. No inference about private layouts or the live leaderboard follows from this snapshot.

## Recheck

The [interval check](INTERVALS.md) proves feasibility and an upper bound directly on the original decimal strings with Python’s standard library.

```sh
python3 metric/intervals.py --self-test
```

To rerun the local metric, use Python with pandas 2.2.3 and mpmath 1.3.0. The following command downloads only [the pinned metric notebook](https://www.kaggle.com/code/metric/squares-in-squares?scriptVersionId=362888901) and checks its extracted code digest before running it locally. No coordinates leave the machine.

```sh
python3 metric/replay.py
```

If the notebook is already available locally, supply its path as the sole argument. The replay checks the original decimal text and both supported modes of the import-safe CSV. The deliberately failing import of the 75-place file is excluded from that success test.

To regenerate both CSVs in a fresh directory, run `export.py` there with the six certificate paths in increasing order. The script writes `exact-decimals.csv` and `float-safe.csv` to the current directory.
