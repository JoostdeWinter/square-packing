# Packing thirty unit squares in a square of side six

**New to the argument?** Open [start.html](start.html) in a browser to explore all 2,751 classes, including their reflections. It works offline. The ten-page [paper](S30-Paper.pdf) presents the argument. Its first page explains why the search can work at side six without fixing a positive clearance.

This AI-assisted calculation is for independent review. It proposes that **s(30) = 6**, allowing a different orientation for each tile. It makes no claim of uniqueness or priority. Repeating the calculation checks reproducibility. The geometry and the implementation also need review.

**Status on 22 December 2026.** A complete run on a second computer ended in `FULL PASS` after 36 minutes with 16 workers. The result on the widths of groups of five centers (Section 2.6 of the paper) was checked with separately written programs in [second_check](second_check/README.md). No one outside this work has reviewed the proof yet.

## Choose a check

Get the folder and go to it:

```sh
git clone --depth 1 https://github.com/JoostdeWinter/square-packing
cd square-packing/s30_proof
```

 Use Python 3.10 or later. No third-party Python packages or downloads are needed.

| Goal | Command | Expected final message |
| --- | --- | --- |
| Check the archive and counts | `python3 run.py audit` | `AUDIT PASS` |
| Try real geometry | `python3 run.py sample` | `SAMPLE PASS` |
| Recompute the entire argument | `python3 run.py full` | `FULL PASS` |

The inventory runs with Python alone. On Windows, use `py -3 run.py audit` if that is how you start Python. The geometric commands require **Linux with g++ supporting C++17 and signed 128-bit integers**. On Windows use a Linux installation such as WSL for those commands. The source code is compiled locally into a temporary directory. No binaries ship with this folder.

- **Audit** checks both hash lists, regenerates the 5,456 vacancy triples and 2,751 reflection classes, and checks the common order, schedules, split choices and tree-count identities against the records. It never tests geometric exclusions.
- **Sample** also checks the covering and all 2,112 initial polygons. It runs direct cases 2700, 1 and 2597 with the extended solver. This tests the local compiler, both extended search settings and actual branch closure. It omits the ordinary and conditional searches and the auxiliary proofs.
- **Full** builds all required executables, reruns the controls and auxiliary results, and checks every scheduled tree. The default worker count is the smaller of eight and the available CPU count. On a smaller machine, try `python3 run.py full --jobs 2`. To keep a new row for every class, use `python3 run.py full --jobs 4 --out replay.csv`. The output path must be unused.

An error, an interrupted command, an exhausted budget, an unmatched counter or an unresolved node is a failed or incomplete check. A sample or inventory alone cannot support the conclusion. If a hash fails, check that the text files were left unchanged, including line endings. A manifest verifies consistency with the distributed files. It does not authenticate their author.

## What a full run must reproduce

| Search | Classes | Nodes | Terminal branches |
| --- | ---: | ---: | ---: |
| Ordinary | 1,034 | 288,152 | 1,612,514 |
| Extra line and axis tests | 1,553 | 787,782 | 3,076,348 |
| Four views | 164 | 284,576 | 781,860 |
| **Total** | **2,751** | **1,360,510** | **5,470,722** |

The maximum prescribed wall margin must be zero. All classes must close. The original successful searches used about 6.42 CPU hours before compilation, controls and separate auxiliary proofs. CPU hours sum work across workers. Your elapsed time depends on the processor and available parallelism.

The complete run of 22 December 2026 used Linux under Windows (WSL) with 16 workers. It reproduced every count above in 2,161 seconds, with 33,599.5 CPU seconds in the searches. Its [log](evidence/full-run.log) and its [row for every class](evidence/full-run.csv) are in `evidence`.

## What changed in this edition

The original distribution is preserved inside [proof](proof/README.md). Its [earlier guide](proof/S30-Zero-Margin.pdf) remains there for comparison. The top-level paper and launcher are the new entry points.

1. The inventory stores the result of the mark enumeration for reuse during a run. A second enumerator reconstructs the classes from the geometric coordinates.
2. Independent builds and prerequisite checks can run concurrently. The launcher starts longer search jobs early, so fewer workers sit idle near the end. Each direct case runs the original solver for its schedule.
3. The 164 conditional classes use [eleven groups](proof/second/) for reuse of initial polygons. They share the original global class order. The extra per-class node allowance of 30,000 only limits execution. The original branch counts must still match.
4. The original [split heuristic](proof/picks.h) tries several possible moves to select a tile and an axis. Those trials are discarded. The fast replay reads the choices from [routes.csv](fast/routes.csv), checks that the tile is live and recomputes the midpoint from the actual current interval. **Both children are still checked.** A hint never supplies a geometric exclusion or a terminal answer.

Each selector is one byte written as two hexadecimal digits. Dividing the byte by two gives the zero-based mark index after rounding down. An even byte selects x, an odd byte y. A missing, extra or invalid selector stops the run. The file also reports the number of source visits spent on discarded trials in the eleven-group run. The comparison subtracts these visits from that group's source counter. It still checks the mask, depth, nodes, branches, terminal reasons, fine checks and all other deterministic fields. Timing and peak memory are machine-dependent.

## Inspect or reproduce the acceleration

- [run.py](run.py) checks coverage and compares rows. [controls.py](fast/controls.py) runs the prerequisite checks. [route.py](fast/route.py) applies three small source substitutions to a temporary copy of [sight.cc](proof/sight.cc). [route.h](fast/route.h) validates the choices. No original file is modified.
- To regenerate all the choices by running the original trial heuristic, use `python3 fast/route.py`. This is a separate, expensive diagnostic that runs the eleven groups serially. It compares with the distributed choices and saved counters. It does not check the direct searches or the auxiliary results.
- To run the original verification without any supplied split choices, enter the `proof` directory and run `python3 -IB verify.py --jobs 4 --out original.csv`. To inspect one class, for example, use `python3 -IB verify.py --classes 2328` there. This includes prerequisites and may repeat an entire conditional batch.
- [Detailed proof notes](proof/README.md), [earlier sources](proof/background/SOURCES.md), [software license](proof/LICENSE) and [input license](proof/data/LICENSE) document the underlying calculations. The editable manuscript is [paper.tex](paper.tex).

To typeset the manuscript, run XeLaTeX twice on `paper.tex`. The source uses Liberation Serif, DejaVu Sans Mono and DejaVu Math TeX Gyre. The font paths in the preamble refer to the Linux system that produced the PDF. If your fonts are elsewhere, adjust those paths. No TeX installation is needed for verification.

## Credits

The 33 marks are Wolfram Bentz's. The cover check and the initial polygon table are wlo2's ([s31-exact-proof](https://github.com/wlo2/s31-exact-proof)). His input files are included in `proof/data` under his MIT license. The pair exclusion comes from Mira Cult's work on 18 squares. The 29-square control is adapted from Schadt's packing. [SOURCES.md](proof/background/SOURCES.md) gives the details. It was written for the earlier bound s(30) ≥ 5.98, where wlo2's files were downloaded separately.

GPT-6.3 Astra (OpenAI) did the work: the argument, the programs and the first version of the paper.

Claude Opus 5.6 (Anthropic) checked it. It

- reviewed the argument in the paper and recounted the 2,751 classes and the three schedules,
- repeated 45 randomly chosen classes, with identical counts,
- went through the proof of the group-width result line by line and wrote separate programs for its calculations,
- tested the search programs on real packings of 22 to 29 squares,
- edited the paper and this page.

It found no error in the argument. The main search has no second implementation yet.

Both models worked under the direction of Joost de Winter.
