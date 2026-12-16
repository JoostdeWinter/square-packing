# Ninety-four unit squares

**Claim.** The least side of a square that holds 94 unit squares is 10. Tiles may rotate freely and touch along their boundaries. Removing six tiles from a 10 × 10 grid gives the upper bound. The lower bound uses one finite check. This package covers only n = 94.

**Author** — Joost de Winter, independent researcher. No institutional affiliation.  
**Credit** — GPT-6.3 Astra did the work.

## Run the check

Extract the ZIP. Open a terminal in the folder containing `check.py`. Use Python 3.10 or later. Verification uses only the standard library. It needs no compiler, external packages, search program or network.

| System | Full proof check | Rejection tests |
|---|---|---|
| Windows 10 or 11, PowerShell | `python check.py` | `python tests\run_tests.py` |
| Linux | `python3 check.py` | `python3 tests/run_tests.py` |

On Windows, `py -3` also works in place of `python` if the Python launcher is installed. The full check is quiet until it finishes. Its expected output is

```text
PASS s(94) = 10 | 10125 roots | margin 6983424
```

The tests print twelve `REJECTED` lines with names and reasons, then `PASS 12 rejection tests`. A failed check prints `FAIL` with a reason and exits with status 1. The tests apply the changes in `tests/cases.json` to temporary copies. Run both commands. The tests alone do not verify the theorem.

**Timing.** On Linux with Python 3.12.16 and eight workers on an AMD EPYC 9V45, the full check took 92 seconds elapsed and 716 CPU seconds in total. The twelve tests took about four seconds. The default uses up to eight workers. Add `--jobs 1` to the full check to use less memory and one process. Expect a longer wait. A Linux run with Windows-style process startup also passed in 97 seconds. Native Windows timing is untested.

## Human review

Read the five-page `NOTE.pdf` first. Check the strict-gap argument, selector exclusivity, coverage at small positive slopes and the signed chord bounds. Compare the rounding directions and the use of all eight coefficients with `check.py` (415 lines). `FORMAT.md` specifies the data and arithmetic for an independent implementation. `CROSSCHECK.md` records agreement with the handoff on the three shared charge files and explains how the subdivisions differ.

To rebuild the note, run `pdflatex NOTE.tex` twice. This is optional.
