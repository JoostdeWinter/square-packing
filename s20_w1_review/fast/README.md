# Optional optimized replay

From the package root, run `python3 -IB fast/run.py --jobs 8`. Add
`--only 11-cases`, `--only 37-cases` or `--only v3` for one set.
The single-set options skip the handover and the separate grid calculation.
Run `python3 -IB quick.py` for those. Use Linux with GNU C++17 and OpenMP.

prepare.py makes temporary copies. It changes the constructor of Source,
adds a per-thread cache to the two kernels that run repeated sweeps, and
enables native CPU targeting. In the 11-case runner it also changes the
order in which jobs start and compares the SHA-256 of every exported set
of extrema to the corresponding reference digest. The original checkers,
cover tests, proof strings and terminal mathematics remain available.

For a normal n and its quarter-turn r, one scan of a polygon computes
the minima of the projections on n, r, −n and −r. The last two minima
are the negatives of the maxima on n and r. Adjacent bins have an
identical integer ray at their shared endpoint. Both can therefore use
the same four minima. Their thresholds are evaluated separately, and
the original order of all directional constraints is retained.

A Source depends on the grid and the ordered polygons of its tile.
A cached entry is used only when the complete vectors of polygons compare
equal, including empty bins. Their lengths give the bin count, which
uniquely determines the grid and thresholds within each executable.
The cache holds only the latest source per tile in each thread. There
is no disk cache of geometric deductions.

## Reproduce the table comparison

From the package root run

```sh
g++ -O3 -march=native -std=c++17 fast/compare.cpp -o /tmp/w1-compare
/tmp/w1-compare
```

This tests the table construction in isolation on 72 deterministic inputs
for nine grid sizes. It compares all ordered entries by integer equality.
The three archives originally use the same Source implementation. See
[tables.txt](tables.txt) for the recorded test. The complete replay also
checks proof structure and geometric deductions, which account for much
of the cost.

## Timings

The original 11-case replay took 822.69 CPU seconds and 206.50 elapsed
seconds. The optimized 11-case pass took 667.76 CPU seconds and 249.66
elapsed seconds. These were separate eight-worker runs on a shared
machine with different concurrent workloads. They show lower CPU use in
this sample. The optimized pass took longer by the wall clock. The
Python driver counts user and system CPU time of child processes, including
compilation. No timing is part of the proof.

[The complete run](replay.txt) took 7 minutes 22 seconds elapsed with
eight workers. It includes the coverage comparison, separate grid
calculation, all three sets of geometric certificates and their rejection
tests. The quick check on its own took 9.46 seconds in a separate run.
