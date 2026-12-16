# Generating strip inputs in the checker

The optional `--compact` flag moves the batch strip tree generator from Python into C++. The normal mode retains the original expanded input stream. Both use the same grid reader, immediate-parent cache and coverage algorithm. The extension affects the two newly exposed strips, including the small-board and Gold14526 variants. A full board still goes through the single-tree reader.

For a strip, Python sends its axis, root index, depth, two rational shifts and the frame midpoint rounded up. Write G = 2³⁰, S for the frame, L for the old side and H for the extended side in this bin. The two shifts are G(S−H)/2 and G(S−L)/2. They are in lattice units. See [the tree definition](../BATCH.md) for the angle bounds and center boxes.

For the exceptionally large rational input at n = 19, Python rounds the first shift down and the second up to multiples of 10⁻¹¹ lattice units. Rounding in these directions can only enlarge the search region. The cross-check also established exact equality of every final integer box in this release.

## Integer range and subdivision

The queue starts with (u,v) = (j,200), 0 ≤ j ≤ 83. At depth at most eight, v ≤ 1,312,200 and the code checks 0 ≤ u ≤ v/2. For each child numerator z in 3u−1, 3u, 3u+1, the condition z ≥ 0 and (2z−1+6v)² < 72v² is the same fold comparison as in the Python generator. The queue is breadth-first. A non-leaf with zero children fails. The entire tree has at most (3⁹−1)/2 entries. The direction triple (v²−u², 2uv, v²+u²) satisfies the exact Pythagorean identity.

For the half-extent calculation p ≤ v+1, q = 2v. Both q²+2pq−p² and 2(q²+p²) are positive and below 2×10¹³, as are the substitute constants at the fold. These expressions and the fold tests fit signed 64 bits. For a shift a/b and an extent num/den, the combined numerator is a·den + G·num·b. The program bounds b by 10¹⁵, and a fits a signed 64-bit integer. The absolute numerator plus the possible ceiling adjustment is below 2.2×10³⁷, less than 2¹²⁷−1. Products begin with a signed 128-bit factor. The program rejects negative combined bounds and requires the lower bound at most the upper bound capped by the frame midpoint, which in turn is at most 12G. Floor and ceiling therefore use ordinary nonnegative integer division.

## Comparison

Run from the archive root.

```sh
python3 -B audits/strip_crosscheck.py 3
```

The diagnostic serializes each newly generated tree, compares the full string with the expanded Python tree, then replays the geometry and compares the stored statistics. It covers both strips of 209 witnesses, or 35,112 roots. The economy run retains the inherited coverage assumptions described in the main guide. This comparison validates the encoding and the additional coverage checks.

On the same final economy table with four jobs, the ordinary and compact versions took 155.24 and 152.77 CPU seconds respectively. Summing the rounded per-certificate times for the 209 strip witnesses gives 69.63 and 62.40 seconds respectively. This is a single comparison on a shared machine. Differences in total time include variation in proofs whose implementation did not change. The two runs included compilation. The paired cache tests in [INHERIT.md](INHERIT.md) are separate measurements.

The preprocessor guard around the legacy entry point in batch_split.cpp allows compact.cpp to share its grid reader. The original source hash in INHERIT.md predates that guard. On GCC 14.2.0 the two ordinary builds gave identical output from `c++ -E -P -std=c++17 -O3` with SHA-256 `5b351ab07daffab7cbb50a3e0cf970700583f3415db76dc42e04e72d65566e56`.
