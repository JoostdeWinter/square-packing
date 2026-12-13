# Assignment coverage check for s(20) = 5 (Gemini implementation)

This folder holds an implementation of the coverage check in [SPEC-v2.md](../s20_enumeration_check/SPEC-v2.md). It tests whether the list of 8,400 assignments (`ref/assignments.txt`, SHA-256 8880b765…7a2) contains every assignment that a packing of twenty unit squares in a square of side less than five could produce. REPORT.md gives the method, the soundness argument for each rejection rule, the counts and the tests.

## Results

| Run | When written | Survivors | Not covered by the list | Result |
|---|---|---:|---:|---|
| `frozen_v1` | Fixed and hashed before the list was opened | 10,898 | 3,341 | Inconclusive |
| `followup_v2`, pass A | After the list was opened | 540 | 4 | Inconclusive |
| `followup_v2`, final | After the list was opened | 393 | 0 | Covered |

The follow-up adds a chord filter (`src/chord_filter.hpp`). Along any horizontal or vertical line, the twenty tiles cut disjoint segments, and positive clearance makes their total length strictly less than five. The filter was written after the list was opened and after the uncovered rows of the first run had been inspected. It reads only `frozen_v1/L_prime.txt`, never the list, and keeps any assignment it cannot exclude within its depth and budget. The final result rests on the soundness of both `frozen_v1` and the chord filter.

## Provenance

The implementation was written by a Gemini session in Antigravity on Joost de Winter's computer, from SPEC-v2.md. The session reports that it had no project workspace attached, that its commands ran in a sandbox limited to this folder, and that it fetched only SPEC-v2.md and, after the freeze in `frozen_v1/FREEZE_MANIFEST.txt`, the reference list. The session transcript (745 steps) records no web searches, browser sessions or subagents, and exactly two network requests, both to raw.githubusercontent.com: SPEC-v2.md at commit 21e2d49 (15:03 CET) and the reference list at commit a01a436 (17:51 CET), one minute after FREEZE_MANIFEST.txt was written (17:50:56 CET). All other commands ran in the network-blocked sandbox. The computer may hold other files of the project. The file links in REPORT.md were made relative; all other files are as produced.

## Reproduction

```
g++ -O3 -std=c++20 -pthread -I src src/main.cpp -o s20_solver
g++ -O3 -std=c++20 -I src src/tests.cpp -o tests && ./tests
g++ -O3 -std=c++20 -I src src/tests_v2.cpp -o tests_v2 && ./tests_v2
g++ -O3 -std=c++20 -pthread -I src src/followup_v2.cpp -o followup_v2
./s20_solver --bins 16 --fine-bins 64 --threads 16 --out-assignments frozen_v1/L_prime.txt --out-counts frozen_v1/rep_counts.csv --out-log frozen_v1/run.log
./followup_v2 --in frozen_v1/L_prime.txt --out-assignments followup_v2/L_prime_v2.txt --out-counts followup_v2/rep_counts_v2.csv --out-log followup_v2/run_v2.log --depth 4 --budget 6 --threads 16
./followup_v2 --in followup_v2/L_prime_v2.txt --out-assignments followup_v2/L_prime_v2_final.txt --out-counts followup_v2/rep_counts_v2_final.csv --out-log followup_v2/run_v2_final.log --depth 7 --budget 25 --threads 16
python3 scripts/compare.py --lprime followup_v2/L_prime_v2_final.txt --ref ref/assignments.txt
```

The original runs used 16 threads on Windows (MinGW g++ 16.2) and took about 29, 16 and 10 minutes. A Claude session later rebuilt the programs with g++ on a Linux cloud machine, where both test suites also pass. On random samples, the Linux rebuild and the original Windows run give identical verdicts: 300 rows in pass A (17 survivors each) and 50 rows in the final pass (31 survivors each). All 393 final survivors are rows of the list.

## Scope

This checks assignment coverage only. It does not validate the eliminations of the listed assignments in the submission, does not verify the labelling premises, and does not establish s(20) = 5 on its own.
