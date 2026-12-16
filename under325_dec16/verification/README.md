# Independent verification

Start at the archive root. The first four commands use Python 3.10 or later with only the standard library.

```sh
python3 verify.py
python3 priorcheck/first_contact.py --json
python3 verification/regression.py
python3 metric/intervals.py --self-test
```

For an integrity check use `python3 verification/integrity.py`. The checksums detect accidental changes to this copy. The mathematical test is independent of a checksum.

## Exact certificate

For an input row `x y t` put c = (1 − t²)/(1 + t²) and s = 2t/(1 + t²). Then c² + s² = 1 exactly. The four corners are the center plus all choices of ±(c,s)/2 ±(−s,c)/2. The four containment tests use the half-width (|c| + |s|)/2. Contact is permitted.

Two convex squares have disjoint interiors exactly when an axis perpendicular to an edge of either square separates their interiors. Let M be the largest absolute projection of the displacement between centers on the two axes of each square. If the bases are (c,s) and (u,v), separation is equivalent to

**2M ≥ 1 + |cu + sv| + |cv − su|.**

Two algorithms check the main certificates.

1. [cornercheck.py](../cornercheck.py) constructs integer-scaled vertices. It accepts a pair immediately if the horizontal or vertical spans are disjoint. Otherwise it tests whether an edge of one square has all vertices of the other on its exterior side or on the line.
2. [projections.py](projections.py) clears denominators and applies the projection inequality to every pair. It uses no spatial pruning and no trigonometric functions.

The [recorded projection margins](projection-margins.json) come from a separate all-pairs computation with exact fractions. All 165,325 pairs have positive separating margin. Some squares touch the box. The smallest pair margin among the five is about 1.33 × 10⁻⁷⁶ at 232. A rounded drawing or a floating-point tolerance would be inadequate for this test.

The early recovery checker had two edge directions reversed. This release contains the correction and regression tests. The independent projection test and the upstream verifier both pass the same six certificates.

## Prior-side comparison

[exact.json](exact.json) stores the exact new and old fractions, prior uniform center scale, first-contact side and source hashes. The [first-contact script](../priorcheck/README.md) independently reads the archived six predecessors, rechecks their geometry and recomputes the tighter comparison. See the [Squares Project comparison rule](https://github.com/jlevy/squares/blob/1c4de7575c94e742b00987fd520b6d0f168201d4/packing/campaign/result-import.md).

## Squares Project replay

The [receipts](receipts/) record local runs of the project's exact verifier with its GMP backend. Each receipt names the digest of the corresponding Witness/v2 file. `verify.py` recomputes the witness from the certificate and matches the digest and result. The new witness files use JSON syntax, a subset of YAML 1.2, so they can be read with a standard JSON parser. The included schema is upstream's unmodified schema.

To repeat the upstream run, use a local [project checkout at e0bd829](https://github.com/jlevy/squares/tree/e0bd829798394ff58d00ebda926e36c8e403646c/packing) and install its Python dependencies. With `sqpack` importable, run the following from this archive.

```sh
python3 verification/project.py
```

The exact verifier also accepts individual cases, for example `python3 verification/project.py 127 306`. This replay compares both clearances, the count, the number of pairs and the side against the receipt. The new [witnesses](../witnesses/) are unchanged lossless conversions of the five rational certificates. Upstream acceptance of a submission is a separate decision.
