# Replaying the proposed proof of s(20) = 5

Version 2.1 • 12 December 2026

The proof and its software were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter.

Start with `SquareMath-s20-proof.pdf`. Version 2.1 corrects two passages of the PDF and the matching notes: the path lemma in `Paths.md` now bounds every separating slope by $e$, and the virtual wall term in `corner/Proof.md` now gives $L_2'>-.102$ for $p=1$. The point sets, enclosures, grid multipliers, decision records and code are unchanged. This ZIP contains all source code and proof data needed for verification.

## First full audit

Use Linux, Python 3.10 or later with assertions enabled, and GNU C++17. The commands below run in the extracted folder. The output path must be new for a first run. Eight workers were used for the timing comparison. Change `--jobs` to suit the machine.

```sh
sha256sum -c SHA256SUMS
python3 -Bu reproduce.py ../audit --jobs 8
```

A complete successful run ends with `PASS through final` and identifies the stages recalculated. This procedure compiles the programs, checks the point covers and symmetry partition, generates the two geometric screens, reruns the reductions and compares the resulting decisions with the recorded proof. The supplied terminal enclosures are never read by the full replay. Earlier test choices can guide the order of native checks. Every assignment receives an actual geometric test.

## Measured times

| Audit | Previous fast release | Version 2 |
|---|---:|---:|
| Full replay from scratch, eight workers | 6 min 15.46 s | **4 min 52.56 s** |
| Quick check, five workers | 0.462 s | **0.308 s** |
| Rehash unchanged local work | 1.162 s | **0.812 s** |

On this host the new full run took 82.9 fewer seconds, a 22.1% reduction in elapsed time. Each full time is one run. The quick checks are medians of five alternating runs. A separate spot check of mask pair `2097119_3145725` took 20.27 seconds from raw points and 3.48 seconds with verified local profiles.

See `results/optimization-v2.txt` for the run details and `audit-notes.md` for the mathematical justification of the shortcuts. Timing depends on hardware and system load. Only a fresh full replay checks all stages from the original point sets.

## Compare with the previous full replay

After a fresh run, this optional command compares 8,730 deterministic output files with digests generated from the prior fast release's full replay.

```sh
python3 -B compare.py ../audit
```

The check includes 553 reduction files, 236 intermediate files from the last stage, and the complete terminal decision table. It reports the first group that differs. Comparison reads the regenerated files and does not execute programs from the earlier version. A match establishes reproducibility of the recorded computations. The hashes play no part in the proof itself.

## Review a particular part

| Goal | Command | Scope |
|---|---|---|
| Check supplied analytic evidence | `python3 -B quick.py` | 58 paths, 290 integer combinations and both corner orientations |
| Regenerate every inequality and search for the paths again | `python3 -B quick.py --dense` | Also compares each used inequality with the sparse calculation |
| Compare the complete integer row digest | `python3 -B grid_digest.py` | All 76,814 rows, including those with zero multiplier |
| Try deliberately corrupted inputs | `python3 -B controls.py` | Five erroneous certificates or records, plus a checkpoint change |
| Check a single mask pair from the point sets | `python3 -Bu focus.py 2097119_3145725 ../spot --jobs 8` | Every matching of the chosen representative and its subsequent reductions |
| Repeat that pair with locally checked profiles | `python3 -Bu focus.py 2097119_3145725 ../spot2 --jobs 8 --reuse-profiles ../audit` | Repeats actual matching and branch checks after validating prior work through stage 2 |
| Revisit your completed local audit | `python3 -Bu reproduce.py ../audit --resume --jobs 8` | Hashes output files and recomputes changed stages and their successors |

The two quick modes assume the saved enclosures. They do not establish coverage, the validity of the enclosures or the eight terminal closures that depend solely on geometry. The terminal table and enclosures are checked by SHA-256. The short check verifies the hypotheses of each indicated path, including any shared diagonal. It constructs coefficients for the 4,410 rows with nonzero multipliers, checks their indexing, signs and strictness, and verifies all integer sums. Use `--jobs 1` for a serial check.

The file `results/case-index.csv` links the 88 later assignments to the first-column mask pair accepted by `focus.py`. Each run needs a fresh output directory. With `--reuse-profiles` the program validates the local covers, compiled executables, both sets of profiles and all other saved outputs through the second screen. It reruns the selected matching and geometric tests, writing all new output separately. It stops on a stale or damaged checkpoint. A spot check leaves the rest of the mask pairs unaudited.

## Stopping and resuming

| Stage | Expected calculation |
|---|---|
| `covers` | 141 uses of 41 representative point sets, 53,361 ordered mask pairs in 6,787 symmetry orbits |
| `stage1` | 231 profiles with 32 angle bins, 8,400 bijections and 594 surviving assignments |
| `stage2` | 231 profiles with 64 bins, 594 decisions and 88 survivors |
| `endpoint` | 88 reduction histories, 47 assignments split into 62 branches |
| `final` | All 62 branch closures compared with `results/decisions.json` |

Each stage has its own output directory and logs. A prefix run checks only the stages indicated. The following commands stop after the second screen, continue later, and then force a replay of the final stage.

```sh
python3 -Bu reproduce.py ../review --through stage2 --jobs 8
python3 -Bu reproduce.py ../review --resume --jobs 8
python3 -Bu reproduce.py ../review --resume --from-stage final --jobs 8
```

**Use checkpoint options only with your own trusted local output.** A checkpoint records code and input digests, compiler and Python identification, the preceding stages and a digest over output names, contents and executable status. This catches accidental changes, even with unchanged timestamps. Someone able to edit both the manifest and the outputs could fabricate a pass. Never run executables from someone else's cache. After system or toolchain changes, start fresh. The driver preserves older stage directories and lists the active ones in `audit.json`. If interrupted, the current stage restarts. Completed stages can be reused.

With at least four jobs, the driver compiles the later tools alongside the initial screen and shares the generator. All native sources are included in the first screen's checkpoint key. A change to native source code causes both screens to be rebuilt. Lower job counts use sequential stage builds. No network or third-party verification packages are needed.

## Additional regression tests

To repeat the positive controls, projection tests and cache collision tests after a fresh run, use the commands below. These sample tests can reveal implementation errors. They cannot establish general mathematical validity.

```sh
g++ -std=c++17 -O1 -ffp-contract=off -fsanitize=undefined -fno-sanitize-recover=all src/test.cpp -o ../audit/positive
../audit/positive ../audit/stage1/start
../audit/positive ../audit/stage2/start
g++ -std=c++17 -O1 -ffp-contract=off -fsanitize=undefined -fno-sanitize-recover=all tests/changes.cpp -o ../audit/changes
../audit/changes
```

To compare with the previous fast release, supply the directory containing its `quick.py`. The second command calculates the row digest with that release's own generator.

```sh
python3 -B benchmark.py /path/to/previous-fast --runs 5 --jobs 5
python3 -B grid_digest.py /path/to/previous-fast
```

The older `benchmark_screen.py` compares batch mode to the original per-matching process method. Both recent releases use batching, so that comparison does not measure the improvement from version 1 to version 2. `results/optimization.txt` documents version 1. `results/final-run.txt` and `results/verification.txt` document the earlier proof run.

## Scope and provenance

The files `results/unresolved-at-five.txt` and `results/remaining-at-five.txt` contain intermediate lists of 88 and 47 assignments. An open entry in `results/shortcut.json` continues to the final stage in `results/decisions.json`. The optional search helper `grid/search.py` uses SciPy and NumPy. Neither package is needed to verify the result.

This is a candidate computer-assisted proof for independent review. It does not assume any fixed minimum positive gap. There is no dependency on Mira-Cult/math code, executables, exclusions or enclosures. Earlier work informed the approach and its sources were seen during the previous audit. The corner and grid inequalities develop earlier arguments in this research series. Agreement with the previous verifier checks reproducibility. Independent review of the mathematical reductions, rounding and native arithmetic remains important.

