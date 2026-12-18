# Square packing

Results on packing n unit squares in a square, where s(n) is the side of the smallest square that holds n unit squares. The repository holds candidate proofs that s(20) = 5 and s(94) = 10, exact values of s(n) for several counts, packings with a smaller side than the listed value, and raised lower bounds. The results are submitted to [the Squares Project](https://squaremath.org/).

## Candidate proof of s(20) = 5

The folder [s20_proof](s20_proof/) holds a candidate computer-assisted proof that s(20) = 5: twenty unit squares do not fit in any square of side less than five. Start with the paper, [SquareMath-s20-proof.pdf](s20_proof/SquareMath-s20-proof.pdf). `README.md` in that folder explains how to replay the full computation (about 14 minutes on two cores). The proof and its software were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter. The fresh replay and the audit were done with Claude (Anthropic).

## Candidate proof of s(94) = 10

The folder [s94_proof](s94_proof/) holds a candidate computer-assisted proof that s(94) = 10: ninety-four unit squares do not fit in any square of side less than ten. Removing six tiles from the 10 × 10 grid gives the matching packing. Start with the five-page note, [NOTE.pdf](s94_proof/NOTE.pdf). The checker `check.py` is plain Python with no other packages and takes about two minutes. `tests/run_tests.py` confirms that twelve weakened or damaged certificates are rejected. The line weights started from the side-14 data in Poojan Vachharajani's [square-packing-proofs](https://doi.org/10.5281/zenodo.25241146) and were reoptimized for n = 94. The proof and its software were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter.

## Packings

Packings of n unit squares in a square, each with a smaller side than the value listed by [the Squares Project](https://squaremath.org/) on the date shown.

| n | Side, rounded up | Squares Project value | Date |
| ---: | ---: | ---: | :--- |
| [90](n90/) | 9.994038766610 | 9.998277166926 | 15 November 2026 |
| [127](n127/) | 11.800793726615 | 11.8017538904864874 | 17 November 2026 |
| [132](n132/) | 11.976048383604 | 11.9856801988458088 | 11 November 2026 |
| [157](n157/) | 12.993302611344 | 13 | 11 November 2026 |
| [172](n172/) | 13.614689853284 | 13.6146898532862152 | 10 November 2026 |
| [199](n199/) | 14.614689853284 | 14.6175721735928069 | 9 November 2026 |
| [210](n210/) | 14.971210632446 | 14.9712106622156907 | 12 December 2026 |
| [211](n211/) | 14.993269684394 | 14.9935496262994211 | 18 December 2026 |
| [227](n227/) | 15.563796703670 | 15.57106781186547 | 17 October 2026 |
| [229](n229/) | 15.650174756949 | 15.65685424949238 | 17 October 2026 |
| [260](n260/) | 16.645778804182 | 16.65685424949238 | 17 October 2026 |
| [262](n262/) | 16.699693441904 | 16.70710678118655 | 16 November 2026 |
| [264](n264/) | 16.770288527716 | 16.7721683022601861 | 11 December 2026 |
| [268](n268/) | 16.870013850405 | 16.87202984908445 | 17 November 2026 |
| [270](n270/) | 16.927314216352 | 16.928148603342855 | 17 November 2026 |
| [292](n292/) | 17.590016442847 | 17.5913781454976982 | 16 November 2026 |
| [295](n295/) | 17.699693441716 | 17.70423279073603036 | 16 November 2026 |
| [297](n297/) | 17.739455558289 | 17.7404172875438019 | 14 November 2026 |
| [298](n298/) | 17.776880389306 | 17.77817459305202 | 11 December 2026 |
| [299](n299/) | 17.793636991744 | 17.801004434255294 | 18 November 2026 |
| [305](n305/) | 17.945755838742 | 17.9457623596589697 | 20 November 2026 |

The folders for n = 227, 229 and 260 hold the coordinates, an exact rational certificate, before/after figures, a proof report and three exact checkers. To check one of these packings, run `python3 -B verify_all.py` in its folder (Python 3.10 or later, standard library only). The folders for n = 132, 157, 172, 199 and 297 hold the exact rational coordinates, a figure and one exact checker (`python3 -B verify_exact.py`).

For n = 227, 229 and 260, the numerical search, rational certificate construction, checking and visualization were performed with OpenAI Codex agents under the direction of Joost de Winter. For n = 172 and 199, this work was performed with Claude (Anthropic) under the direction of Joost de Winter. For n = 132, 157 and 297, this work was performed with Claude Fable 5.2 (Anthropic) under the direction of Joost de Winter.

For n = 90, the local search was run with GPT-6.1 Sol Max (OpenAI), and the local optimization, rational certificate, checking and figures were produced with Claude Fable 5.2 (Anthropic), under the direction of Joost de Winter.

For n = 127, 268, 270 and 299, the search, optimization and rational certificate were produced with GPT-6.2 Sol (OpenAI), and the repository files, checks and figure with Claude (Anthropic), under the direction of Joost de Winter. The folders name the public compilations the arrangements come from.

For n = 292, the construction and the search were run with Gemini Carbon (Google), and the checking, witness file and figure were produced with Claude Fable 5.2 (Anthropic), under the direction of Joost de Winter. The tilted ribbon of this packing extends the ribbon of David W. Cantrell's packing of 146 squares.

For n = 262 and 295, the construction, search and rational certificate were produced with Gemini Carbon (Google) under the direction of Joost de Winter.

For n = 210, the search, optimization and certificates were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter. The folder holds the exact rational certificate, an algebraic certificate and the checkers (`python3 compare.py`).

For n = 264 and 298, the search, optimization, high-precision solution, rational certificate, repository files, checks and figure were produced with Claude Opus 5.5 (Anthropic), under the direction of Joost de Winter.

The folder [above324](above324/) holds fifteen further packings for n between 413 and 910, each with a smaller side than the best value recorded by the Squares Project on 9 November 2026. This work was performed with Claude (Anthropic) under the direction of Joost de Winter.

The folder [above324_refined](above324_refined/) holds twenty-two packings for n between 597 and 991 that refine public packings of the Kaggle competition "Squares in Squares". This work was performed with Claude (Anthropic) under the direction of Joost de Winter.

The folder [above324_from_n297](above324_from_n297/) holds packings for n = 332 and n = 409, which are the packing for n = 297 plus rows of axis-aligned squares. This work was performed with Claude Fable 5.2 (Anthropic) under the direction of Joost de Winter.

The folder [pinwheels_dec16](pinwheels_dec16/) holds exact pinwheel packings for n = 343, 421, 556, 707, 876, 937, 999 and 1000, each with a smaller side than the best value recorded by the Squares Project on 16 December 2026. The search, constructions and certificates were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter, following the pinwheels of Evan Daniel.

The folder [n735_n912_n978](n735_n912_n978/) holds exact packings for n = 735, 912 and 978, each with a smaller side than the best value recorded by the Squares Project on 16 December 2026. They recombine tilted sections of published packings or refine them. The search, constructions and certificates were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter. Earlier constructions are credited in the folder.

The folder [under325_dec16](under325_dec16/) holds exact packings for n = 127, 232, 271, 306 and 308, each with a smaller side than the best value recorded by the Squares Project on 16 December 2026. The constructions rebuild the patch where two structures meet, change which edges separate a few squares, or reshape pinwheels. The search, constructions and certificates were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter. Earlier constructions are credited in the folder.

The folder [n636](n636/) holds an exact packing for n = 636 with side 25.7274226034282102219264, below the bound 13 + 9√2 of Göbel (1979). It combines a 408-square rectangle cut from a refined 539-square packing, a 22-square corner and two grids. The search, construction and certificate were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter.

The folder [n497_n592](n497_n592/) holds exact packings for n = 497 and n = 592, each with a smaller side than the best value recorded by the Squares Project on 15 December 2026. The 592 packing combines two tilted sections of published packings by areebbb and avazaku, and the 497 packing refines a packing by prvsiyan. The search, constructions and certificates were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter.

The folder [above1000](above1000/) holds packings for 2,837 counts between 1,036 and 9,928, each with a smaller side than the best public value on 17 November 2026. The search, constructions and certificates were produced with GPT-6.2 Astra (OpenAI) under the direction of Joost de Winter.

The folder [method_n132_n157](method_n132_n157/) holds the code that produced the packings for n = 132 and 157: the growth step, the optimization model, the high-precision solutions and two further checks.

## Lower bounds

The folder [kaggle_level_dec17](kaggle_level_dec17/) holds exactly certified packings of 544, 549, 581, 847, 902 and 907 squares, each below the Squares Project value and the best public coordinates, and level with the best Kaggle per-puzzle score. The search and the certificates were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter.

The folder [n373_dec16](n373_dec16/) holds an exactly certified packing of 373 unit squares at side 19.800019930719293, below the Squares Project value of 19.803695436 on 16 December 2026. Its two tilted blocks started from pablodiegoo's public CC0 dataset. The search and the certificate were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter.

The folder [lower_bounds_dec16](lower_bounds_dec16/) holds a computer-assisted proof that s(k² − 6) = k for every integer 10 ≤ k ≤ 31, which gives 21 new exact values, and raised lower bounds for all 817 counts up to 1000 whose value was open on the Squares Project on 15 December 2026. Start with its `README.md`. On Windows, `Verify-Windows.cmd` runs the full check (about 14 minutes). The full check passed natively on Windows on 16 December 2026. The proofs and software were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter. The folder [s94_proof](s94_proof/) gives the case n = 94 in a short, self-contained form.

The folder [lower_bounds_dec18](lower_bounds_dec18/) holds a computer-assisted proof that s(k² − 7) = k for k = 15, 16, 17 and 18, which gives the exact values s(218) = 15, s(249) = 16, s(282) = 17 and s(317) = 18, and raised lower bounds for 205 further counts below 325. Start with [Seven-Deletions.pdf](lower_bounds_dec18/Seven-Deletions.pdf). The full check passed natively on Windows on 18 December 2026 (about 18 minutes with eight workers), and a second checker confirmed the four exact values. The proofs and software were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter.

The folder [lower_bounds_2026_11_19](lower_bounds_2026_11_19/) holds lower bounds for 48 counts between 50 and 218, after Hiroaki Hosono's measures. `CLAIM.md` lists the claimed bounds.

The folder [lower_n108](lower_n108/) holds a lower bound for n = 108 and n = 109: s(108) >= 10.630037940829, raised from 10.62 (Hiroaki Hosono). It rescales Hosono's measure and checks it with the Squares Project verifier at 401 directions. The computation and proof were produced with GPT-6.2 Astra (OpenAI) under the direction of Joost de Winter.

The folder [lower_n20](lower_n20/) holds an earlier lower bound for n = 20: s(20) > 99/20 = 4.95. The application to twenty squares and the certificate search were produced with GPT-6.2 Astra (OpenAI), and the fresh replay and repository files with Claude (Anthropic), under the direction of Joost de Winter. The marks are those of Wolfram Bentz, and the exclusion software is by Mira Cult.

## Issue attachments

The folder [attachments](attachments/) holds the ZIP files that support issues and comments on jlevy/squares. Its `README.md` names the issue for each file.

## Licence

All files are released under the MIT licence (see `LICENSE`).
