# Finish the strongest table after the original Step 4

Use this shortcut only if you already ran the **complete standalone replay** on the original handoff. That run must have included all 817 counts, finished with **PASS 174 shared certificates** and exited successfully. An economy check, an arithmetic audit, a sample, a partial run and the logs supplied with the ZIP do not establish this prerequisite. If you have any doubt, run a fresh check of the strongest table in the new folder.

```powershell
python -B verify.py --replay best --fast --jobs 4
```

If you already passed the entire original standalone replay, keep both folders and run the next command in the **new** folder. Replace the quoted path with the original extracted folder containing `SHA256SUMS`. On Linux use `python3`.

```powershell
python -B continue_best.py "C:\old handoff\handoff" --standalone-passed --jobs 4
```

The option `--standalone-passed` is your explicit confirmation of the earlier successful run. To check the files and overlap only, replace it with `--check-only`. File checks cannot show whether you completed a replay. Both folders must stay unchanged during verification.

The command reads the old folder as data. It requires the original manifest to match the pinned [reference](accelerated/original.sha256) byte for byte and checks all 2,631 listed files. It also checks the new manifest and compares the new copies of the old files with the original hashes, except the documentation and driver changes listed in [the wrapper](continue_best.py). This ties the shared witnesses and result tables to the same inputs.

## Reading the result

Look for **PASS 289 shared certificates**, a message reporting **21 reused coverage checks**, and a zero exit status. This result is conditional on the earlier full standalone replay. A fresh strongest-table replay runs all 310 jobs.

| Earlier work that carries over | Proof IDs | Identical strongest rows |
|---|---:|---:|
| Exact results | 3 | 21 |
| Tiny, grid, mid and micro certificates | 12 | 14 |
| Periodic fields | 4 | 31 |
| Fractional and refit prerequisites | 2 | 0 |
| Total | 21 | 66 |

The two prerequisites support the stronger central-density argument. That argument still runs. The driver rechecks endpoint arithmetic, including periodic joins, for the reused proofs. It schedules 289 further jobs for the remaining 751 strongest rows.

In the [measured full replay](timings/accelerated.csv) the 21 reusable jobs took **269.61 CPU seconds**. The 289 others took 3,229.46 CPU seconds in total. These are subtotals from that full run. The continuation also needs setup, file checks and a new arithmetic audit. Its complete elapsed time has not been measured. Starting a new standalone run solely to use this option costs more than checking the strongest table directly.

Windows menu choice 8 runs this command with local progress enabled. It requires your confirmation of the earlier pass on each launch. You can add `--resume` to the command above to do the same from the command line. The old folder is only read. Do not copy saved progress from anyone else.
