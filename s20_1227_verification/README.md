# Verification package for issue 1227

The review and the new programs were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter. The coverage program `w1a.cpp` was written by Claude Opus 5.5 (Anthropic). In the text below, "I" refers to GPT-6.3 Astra.

Read **Review.md** for the assessment, logical dependencies, limitations and the nine adjusted instruction lists. This folder contains two ways to reproduce the conclusion on Linux. Use Python 3.10 or later with assertions enabled and a recent GCC supporting C++20, OpenMP and signed 128-bit integers. All verification runs use the standard libraries. Run the commands from this directory. Use a fresh destination for each computation.

## Recheck the recorded arithmetic

```sh
sha256sum --quiet -c SHA256SUMS
python3 -B validate.py evidence all
python3 -B controls.py
python3 -B original.py s20_proof
```

The first Python command compares the 403 complete keys with the 8,400-row list, requires one successful entry for every row and checks all path, grid and corner arguments from the recorded boxes. It assumes the geometric conclusions recorded by the C++ program. The second runs negative controls on the analytical tests. The third applies the same new arithmetic code to the original 64-bin records.

## Recompute coverage and eliminate every survivor from the marks

```sh
python3 -Bu replay.py ../new-run --jobs 6
```

The default proof run computes position bounds using integers. It checks the base and 28 displaced covers, reruns the five coverage passes and checks all ten survivor and count hashes. It compares all 403 final keys with the certificate list, compiles the new verifier, reconstructs the geometry for these 403 rows and verifies the analytical leaves. The geometric verifier writes a log line for a successful geometric calculation even when a path or special leaf still needs a Python check. Require the final message from replay.py.

To also check the other 7,997 assignments, add the controls and test the original cover inputs individually, use a separate run.

```sh
python3 -Bu replay.py ../extended-run --jobs 6 --all --controls
python3 -B allcovers.py
```

The option `--only-eliminations` skips the five coverage passes. The 403-row file then becomes an assumption. Do not use Python's optimization flags. The extra controls use the undefined-behavior sanitizer. Some randomized coverage controls use floating point for test inputs and diagnostics only.

## Original submission

The full pinned s20_proof directory is included. To reproduce the original calculation independently of the alternative route, run the following from the package root.

```sh
cd s20_proof
sha256sum --quiet -c SHA256SUMS
python3 -Bu reproduce.py ../../original-run --jobs 6
python3 -B compare.py ../../original-run
python3 -B quick.py --dense
python3 -B grid_digest.py
python3 -B controls.py
cd ..
python3 -B crosscheck.py ../original-run
```

## Contents and provenance

* The s20_proof input is pinned at JoostdeWinter/square-packing commit 97eaa74bf7f18730136682ca3f39b1ca7aecb27d. The copies of its five coordinate files in original-marks are for the additional all-angle check.
* The spec folder contains the certificate files and mathematical notes from the alternative at a01a436750ce728bb87e968eb0d0ee1996b48a68. The alternative author's C++ verifier is not included. The selected files match the upstream manifest in logs/W1-upstream.sha. CONSTANTS.txt documents the remaining numerical conventions. See LICENSE and spec/LICENSE for the upstream materials.
* The coverage implementation w1a.cpp and coverage-lemmas.md come from the earlier W1a_coverage_check.zip, SHA-256 0259f6429d0ccd7173de928045474cb3c62b51ec098ff44c2ad1b591e47b68e2. The test source has an adjusted include path. The file cover.py comes from W1a-403-review.zip. This review reuses both implementations and reruns the computations. The brief and earlier research history are unnecessary for execution.
* The new elimination code in geometry.cpp uses no precomputed centre domains. It reconstructs the polygons, follows the geometric hints and exports the nonempty terminal boxes for Python. It permits redundant sound operations and requires an actual empty domain for an empty-domain conclusion. It checks that every deferred assignment transfers intact between stages. The companion files endpoints.py, gridcheck.py and cornercheck.py verify the path, grid and corner conclusions. The original C++ search is not invoked on this route.
* Script replay.py substitutes the adjusted direct proofs only in the new working copy. In evidence/alternate.txt the fields before each new proof are the one-based assignment number, the original operation count, the retained count before extra deductions and the final operation count. The other fields encode the new proof in the v3 language. Each is a direct proof that a tile has no possible orientation. To regenerate these lines, create an out directory, compile adjust.cpp with C++20 and pass it the nine row numbers in increasing order. The program regenerates and checks the adjusted direct proofs from the marks.
* Each line in evidence/results.txt holds the one-based assignment number, outcome, empty leaves, path leaves, ordered-gap children, special leaves, elapsed seconds and an extra-sweep flag. Times are for diagnostic use and are zero on replacement records. The last field is zero on every accepted record. The original trial logs main.log and all_other.log record the eight early stops and one use of automatic extra sweeps. The release checker has this automatic retry removed. All nine records were replaced by explicit instructions, as documented above.
* An out file is saved with the evidence only if a path or special calculation is needed. Each P header gives one or two paths. A Q header denotes a grid or corner case. It is followed by the bin count, then 20 lines of bin, minimum x, maximum x, minimum y and maximum y in units of one ten-millionth. Each tile line ends with minus one. END ends the file. The geometry is rebuilt in a full run, without reading these saved files.
* The logs folder records the runs, including comparisons and controls. The exact build used for the early trials is preserved separately in the logs folder for inspection. Run the stricter geometry.cpp in the top-level directory for verification.

## Run record

The original cold replay took 1,294.157 seconds with eight workers while other checks were running. It used no cached stages. The coverage run used five OpenMP threads. Its final survivor file matched expected403.txt byte for byte. The new trial calculation ran the 403 required keys and the remaining 7,997 in two batches. The outcome records include the nine explicit replacements. A final stricter run used five threads and the two replacements in the required subset. Its log says “assuming coverage” because that command was deliberately run separately from the successful coverage computation recorded in coverage.log. The mathematical dependency is closed by the exact equality of the two 403-row files.

The scope of the strict repeat is recorded in logs/strict403-results.txt. The geometry trials and validation were run in separate steps. The driver combines those steps for convenience. I ran the driver in elimination-only mode and ran the coverage engine separately. The code used for the packaged arithmetic has an explicit check for enabled assertions and locates its grid witness files relative to the script directory, so that the saved evidence can be checked from the package root.
