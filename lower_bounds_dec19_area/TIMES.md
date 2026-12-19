# Version 2 verification measurements

The 60 improvements took **188.88 seconds on eight workers** and **1,439.09 CPU-seconds**, including input checks and compilation. That is a 54% reduction in elapsed time and a 50% reduction in CPU time from the first accelerated version. Both runs completed all 4,788 angular intervals. The 57 direct certificates imply three more results by deletion.

| Scope | V1 CPU-hours | V2 CPU-hours | V1 elapsed | V2 elapsed |
| --- | ---: | ---: | ---: | ---: |
| 731 alone | 0.07023 | 0.03780 | 45.21 s | 24.41 s |
| All 60 improvements | 0.79839 | 0.39975 | 6 min 50 s | 3 min 9 s |
| 32 previous area proofs | 0.42713 | 0.19655 | 3 min 39 s | 1 min 34 s |
| Seven supporting line proofs | 0.08691 | 0.08136 | 47 s | 44.35 s |
| Combined bundled checks | 1.31243 | 0.67765 | 11 min 17 s | 5 min 27 s |

The last row adds the three disjoint runs. The separate timing for 731 is excluded from that sum. Its second replay produced an identical receipt. The unchanged line checker is subject to normal timing variation. The two versions were run on the same host with eight workers, Debian 13, AMD EPYC 9V74, Python 3.12.16 and GCC 14.2 with C++17, assertions, -O3 and -march=native. CPU time combines the parent process clock with user and system time of completed children. Elapsed time uses a monotonic clock. Routine development checks sometimes occupied the ninth logical processor. Performance on a different machine will vary.

Both columns are measurements. The [version 1 report](BENCHMARK.md) also contains an older sample-based estimate for the original traversal. The totals cover all 89 area proofs and all seven line proofs in this package. The 180 older facts from #1325 and the three equalities taken from the cited issues remain external premises of the interval statements. The aggregate interval arithmetic was checked separately.

## Region visits

| Board or set | Version 1 | Version 2 |
| --- | ---: | ---: |
| 426 | 36,606,031 | 6,280,749 |
| 628 | 24,671,988 | 13,521,271 |
| 731 | 49,754,451 | 29,278,647 |
| 57 direct boards | 551,404,036 | 291,606,271 |
| 32 earlier boards | 326,569,769 | 169,919,870 |

All 57 direct certificates needed fewer region visits. The amount saved varies because a visit can cover multiple translations. In particular, paying for the shortfall before traversal eliminated many fine subdivisions at 426. The shallow-angle and adjacent-edge estimates reduce the cost of the remainder. The mathematical argument is in [V2.md](V2.md).

The smallest v2 margin among the 57 direct results is approximately 0.00006863084 at 362. The smallest among all 89 boards is approximately 0.00000000229237 at 330. These are positive residual masses after paying for the entire schedule. The verifier compares exact fractions. The board sides and densities are unchanged. The version 1 margins refer to its own way of accounting for shortfalls.

## Reproducing the measurements

* Run `python3 -B replay.py --new --jobs 8` to reproduce [the 60 improvements](measurements/new.txt).
* Run `python3 -B replay.py --n 731 --jobs 8` to reproduce [the single-board test](measurements/731.txt).
* Run `python3 -B replay.py --jobs 8` for the whole collection, which includes [the previous area proofs](measurements/prior.txt) and [the seven line proofs](measurements/lines.txt). A combined run can share startup work.
* Run `python3 -B audit_v2.py` for [the independent schedule arithmetic](measurements/audit.txt) and the completeness check on the supplied 7,476 area root records. Fresh geometry requires the replay command above.
* Run `python3 -B check_v2.py --sanitize` on a supported GCC/Linux system for [the rational comparison](measurements/rational.txt). The separate polygon clipper tested 55,295 poses, including 28,090 two-side cases. The sampled tests supplement the continuum proof.
* Run `python3 -B tests/v2smoke.py` for [the negative controls and selected roots](measurements/smoke.txt). These include an unaffordable schedule and a zero-credit input. On other platforms floating-point proposals may produce different traversal counts even when the exact pass test succeeds.

