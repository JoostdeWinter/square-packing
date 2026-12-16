# Verifying the handoff on Windows 10 or 11

Use the native 64-bit versions of Python 3.10+ and WinLibs MinGW-w64 g++. If you already have Python 3.12 and WinLibs g++ 16, use those. The launcher installs nothing. It needs no WSL, administrator privileges or network connection.

1. Extract the entire archive to a short path such as `C:\tmp\squaremath`. Leave the files together. Avoid paths containing characters outside the system code page.
2. Double-click **Verify-Windows.cmd** in the extracted folder.
3. Choose **5** for every strongest result or **7** for one of 32 parts. Choose **8** to finish after the original standalone Step 4 passed in full. Choose **2** for a fresh Step 4 or **6** to test your setup.
4. Look for the final PASS line with the expected number of checks and a successful exit. If a check fails, keep the first error message. A log ending in an exception does not certify the full selection.

| Choice | What is checked | Expected result |
|---|---|---|
| 1 | An improvement for all 817 counts using prior T-403, T-422 and T-395 geometry | 230 shared certificates and an explicit prior-coverage message |
| 2 | The same 817 standalone improvements as Step 4, including every needed domain | 174 shared certificates |
| 3 | One independent part of choice 2 | Only the counts in the selected part |
| 4 | All 21 exact improvements | 3 shared certificates |
| 5 | The strongest endpoints for all 817 counts, from scratch | 310 shared certificates |
| 6 | Hashes, C++ runtime, 128-bit arithmetic, corner imports and all 116 low-angle wall rows | PASS setup |
| 7 | One independent part of choice 5 | Only the counts in the selected part |
| 8 | [Finish after an original full Step 4 pass](CONTINUE.md) with matching inputs | 289 shared certificates plus 21 reused checks |

Step 4 and the economy table give smaller improvements than the strongest table on some counts. For a split review, all 32 parts of choice 7 cover the strongest table. All 16 parts of choice 3 cover Step 4. Use the same ZIP for everyone. The [assignment list](review-parts.csv) gives each count's part number. The launcher uses up to eight workers for a full replay. Use the command line for a different worker count.

## If you already passed Step 4

Choose 8 only after an unfiltered original standalone check that ended with `PASS 174 shared certificates` and exit code 0. Type `YES` to confirm that result. Paste the path to the old extracted folder containing `SHA256SUMS`. The launcher verifies all 2,631 listed original files, checks the overlap and repeats endpoint arithmetic for the 66 matching rows. It runs the remaining 289 checks. If you have only an old log or an incomplete extraction, choose 5.

## If a long replay stops

Choices 2, 5 and 8 save each finished proof under `%LOCALAPPDATA%\.squaremath-817`. Reopen the same option after an interruption. Only completed proofs carry over. A proof that was running at interruption must run again. When a review finishes, its progress file is removed.

The journal is private to your review. Use only progress created by your own run on a trusted machine. The checker verifies the package hashes, table, selection and journal digest. These checks detect accidental changes. They cannot establish that someone else verified a claim. Use one session per selection at a time. To ignore previous progress, run a fresh command below without `--resume`. Elapsed time after resuming covers only the latest session.

## PowerShell alternatives

Run these in the extracted directory. Each is a separate choice. The number in the first two commands is the menu choice, followed by the part number where needed.

```powershell
python -B windows_review.py 1
python -B windows_review.py 7 1
python -B verify.py --replay best --fast --jobs 8
python -B verify.py --replay standalone --fast --jobs 4
python -B plan.py --table standalone --seconds 180 --replay --jobs 4
python -B verify.py --replay best --fast --case 325 326 --jobs 2
```

The budget command selects a subset that includes all 21 exact improvements. The recorded CPU budget is a target. Windows reports elapsed time because Python's child CPU times are unavailable there. In a parallel run the final elapsed time includes concurrent work. Do not sum the individual elapsed times to estimate CPU use.

For the original Step 4 traversal and historical statistics, run `python -B verify.py --replay standalone --jobs 4 --match`. This is the older, more expensive route. The accelerated command checks the same endpoints from the original witnesses. It traverses different subdivisions, so the historical counters generally differ.

## What changed for Windows

* The launcher uses `python.exe` or `py -3` and clears the previous session's Python and compiler overrides for this process. It locates WinLibs in the usual WinGet folder or looks for a native compiler. Its binary directory goes first on the process PATH. This prevents a different C++ runtime from Git Bash taking precedence. The changes do not persist after exit.
* The corner and wall checks no longer import the Unix-only `resource` module. Windows uses a monotonic timer. The top-level driver writes a blank CPU field to optional timing CSVs on Windows.
* For the mesh-16 wall checker, GCC uses `-fsanitize=undefined -fno-sanitize-recover=all -fsanitize-trap=undefined` on Windows. The trap stops a failed run without requiring the separate libubsan runtime. The original C++ source, assertions, all 116 row tests and acceptance thresholds remain intact.
* Before starting the long replay, the driver runs a compiled test. When the selected proofs need the wall program, it also checks both corner imports and runs the wall test in trap mode. If one worker fails later, the driver reports the failure and cancels queued jobs. Running checks can take a little time to stop.

## Troubleshooting

If the compiler is outside the standard locations, use a fresh PowerShell window and set `$env:CXX` to the full path of the actual `g++.exe`. Then run `python -B windows_review.py 6`. The console launcher resets overrides, so use the Python command when specifying a compiler yourself. If a previous run set up a temporary compatibility folder, the new launcher does not need it.

If the setup test cannot start a program, use a short local extraction path and a writable temporary folder. A compiler for 32-bit Windows or Microsoft's `cl.exe` cannot be used with these GCC command lines. If needed, obtain a 64-bit Windows compiler from [WinLibs](https://winlibs.com/) or [MSYS2](https://www.msys2.org/). For the latter, the UCRT64 compiler package is `mingw-w64-ucrt-x86_64-gcc`. Python for Windows is available from [Python.org](https://www.python.org/downloads/windows/).

The instructions apply to the top-level driver. The archived `ref` directory preserves the earlier project as supplied, including its own Unix-oriented scripts. Use the top-level commands above.

The reported replay times were measured on Linux. A [compatibility exercise](audit-logs/portable-v2.log) used Windows-style worker startup, the trap-mode wall build, simulated Windows reporting, progress files and paths containing spaces on Linux. The launcher and verification code have yet to run on native Windows in this release.
