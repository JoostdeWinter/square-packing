# Nine deletions at side 27

**Theorem.** For freely rotating unit squares with disjoint interiors, $s(720)=27$. In particular $s(n)=27$ for every $720\le n\le729$. The new endpoint is 720. Taking as premises the earlier reported results cited in [#1498](https://github.com/jlevy/squares/issues/1498), we also obtain $s(k^2-9)=k$ for every integer $k\ge27$. The proof at 27 uses no numerical result at another side.

**Structure at equality.** Every optimal packing contains a chain of 27 axis-parallel squares joining opposite walls. Consecutive squares share a segment of positive length. They may be offset. At 725 tiles and above, the board must have chains in both directions. See [the seven-page note](Side-27.pdf) for an overview and [the proof of the contact inequality](CHAINS.md) for all details, including counts for 720 through 729.

**Removing a chain.** The [deletion argument](ALIGNMENT.md) proves that a packing in an integer-sided rectangle with at most two square units of empty space must be entirely axis-parallel. A tilt is possible at three if both dimensions are at least two. With one missing tile, the grid is full outside a single row or column. See page 7 of the note for the strongest counts on the side-27 board. The [large-board supplement](LONG.md) also bounds the number of tilted tiles for any size with up to nine missing tiles. The extension to arbitrary dimensions uses the earlier C9 covering theorem of asa.jp. Its [provenance and verification instructions](rectangle/README.md) distinguish the published full C9 log from local computations.

## Proof

Delete nine tiles from a $27\times27$ grid. This gives the upper bound. Suppose a packing of 720 unit squares existed at a side $\ell<27$. Place the board concentrically in $D=(0,27)^2$ and dilate it and the tiles by a factor $1<r<27/\ell$. Inside each enlarged tile take the concentric unit square in the same orientation. The new **closed** unit squares are disjoint, since each lies in the interior of its enlarged tile and those interiors are disjoint. They all lie strictly inside $D$. This is important because the measure below charges some segments.

The certificate is a finite nonnegative measure $\mu$ on $D$. The [table](side27.txt) gives densities in units of $2^{-32}$. On one quadrant, the first 324 rows contain the densities on the $324\times324$ cells of side $1/24$. They form a symmetric array. The next 13 rows give length densities on consecutive $1/24$ segments on the lines $x=1,\ldots,13$. Reflect in both midlines and exchange coordinates to get the full measure. Write $A$ for the sum of area entries and $B$ for the sum of line entries, before division. There is no integer line on the midline. Each stored segment therefore occurs eight times, with multiplicity two each for the two reflections and for exchanging the coordinates. Hence

$$
\mu(D)=\frac{4A+192B}{576\cdot2^{32}}
=\frac{445301986169899}{618475290624}=720-\frac{223079381}{618475290624}<720.
$$

**Computer-assisted step.** Every closed unit square $Q$ strictly inside $D$ satisfies $\mu(Q)\ge1$. The geometry, subdivision and bounds are detailed below. Adding these inequalities for the 720 pairwise disjoint squares gives $\mu(D)\ge720$, a contradiction. This proves the lower bound. Monotonicity and the grid give the stated interval.

## Coverage of the continuous domain

The two reflections put the center in the lower-left quadrant. Transposition, if necessary, puts the angle $\theta$ between $0^\circ$ and $45^\circ$ up to the rotational symmetries of a square. Coordinates are the minima of the axis-aligned bounding box, measured in cells, and $u=\tan(\theta/2)$. The coordinate minima are nonnegative and at most 324 cells, so the checker deliberately overcovers them with 336 unit intervals on each axis. There are 27 intervals in $u$ of width $1/64$, with the last one clipped above $\sqrt2-1$ by outward rounding. This gives $336^2\cdot27=3{,}048{,}192$ starting boxes.

The checker discards a box only by a necessary containment condition, certifies its entire range by a lower bound, or covers it by both halves. Every starting box must pass. The [underlying argument](rigorous/CORE-PROOF.md) is due to asa.jp. The [mesh adaptation](extend/CHECK24.md), [tilted squares](extend/AllTilts.md), [small tilts](extend/SmallTilt.md) and [rounding analysis](extend/Arithmetic.md) specify the bounds in this version. The worst-case board-size bounds still apply because $27\le41$. An additional [finite formula for the upright limit](Upright.md) independently checks the zero-angle boundary. The main proof passes from positive angles to zero by upper semicontinuity. Every neighborhood of a fixed closed upright square contains its sufficiently small rotations, which are still strictly inside the open board. Shrinking the neighborhoods gives the inequality since the measure is finite.

## Reproduce

Extract the ZIP to a short path. Use Python 3.9 or later and 64-bit GCC with OpenMP, arithmetic right shifts and signed 128-bit integer support. The Windows launcher expects 64-bit MinGW-w64 GCC on PATH. The runs here were on Linux. No search program, network access or external mathematical software is needed.

```sh
python -IB tests.py
python -IB upright.py
python -IB contacts.py
python -IB strip_check.py
python -IB rectangles.py
python -IB rectangle/corners.py
python -IB replay.py --threads 4
```

The third and fourth commands reproduce the additional contact counts in two ways. The fifth and sixth commands check the finite comparisons for chain deletion. Only the last command checks the side-27 covering inequality over all positions and angles. Require the final PASS line. The [included run](replay.log) evaluated 274,908,440 bounds and accepted 138,705,365 leaf boxes. It left zero unresolved boxes. The smallest accepted lower bound on $\mu(Q)-1$ was 4,332 ticks of $1/(576\cdot2^{44})$. The number of boxes may depend on the arithmetic path. The [second full run](scalar.log) with `--scalar` used the same geometric argument and a different arithmetic path. It evaluated 293,439,574 bounds, left zero unresolved and gave a minimum of 1,787 ticks. Both runs were made with signed-overflow and shift traps enabled. The optional `--mass-only` flag checks file hashes, symmetry, structure and total mass and omits the coverage proof.

A further [clean-extraction run](clean.log) gave exactly the same primary counts and bounds. It took about 17 minutes on this shared Linux machine. Timings depend on the machine. This is a computer-assisted proof. The new results have no Lean formalization here.

## Checks by a second AI model

Claude Opus 5.6 (Anthropic) repeated the full calculation on 30 December 2026 on two cores with GCC 13.3.0 and the overflow and shift traps. It took 10 minutes. Every row gave the same counts as in [replay.log](replay.log), with zero unresolved boxes. The output is in [repeat.log](repeat.log). A separately written program, which clips a square to every cell, also searched for unit squares with mass below 1. In 127,634 searches with 33 million positions the lowest mass was 1 + 1.4 · 10⁻⁷. This search uses ordinary floating-point numbers. It supports the program and is not part of the proof. Claude also read the arguments in [CHAINS.md](CHAINS.md) and [ALIGNMENT.md](ALIGNMENT.md), reran the five short arithmetic programs and found no error. The full C9 calculation of asa.jp was not repeated.

For a separate diagnostic, [the exact polygon clipper](audit/README.md) tested the C lower bound on 777 rational placements, including difficult boxes from the search. All sampled comparisons passed. Run `python -IB audit/clip.py`. This supplementary test does not replace the complete coverage proof. See [Changes.md](Changes.md) for attribution and table construction.
