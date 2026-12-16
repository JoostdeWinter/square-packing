# Comparison snapshot for lower bounds on s(n)

The table compares candidate strict lower bounds on the least side of a square holding n independently rotatable unit squares with disjoint interiors. The snapshot uses the public records checked on **15 December 2026 at 22:30–22:35 UTC**. It supports a comparison to named sources. No worldwide priority search can rule out every unpublished result.

## Use

Run `python3 rebuild.py` for an offline comparison audit using Python 3.10 or later. This checks the source hashes, recalculates the reported formula by exact integer and rational arithmetic, incorporates stronger transfers and compares the rebuilt rows to `baseline.csv`. No network or third-party package is needed. The input file `survey.csv` retains the 1–1,024 survey display values and the earlier 220 endpoints. The output ends at 1,000 as requested.

Only rows with `status=open` can improve both the verified and reported lower bounds in this comparison. Compare the candidate L to `lower` as exact rational numbers. Count an improvement only if **L > lower**. The `lower` column is a comparison threshold. For irrational or repeating endpoints it rounds **up** to 30 decimal places. This increases the threshold by less than 10⁻³⁰ and makes any computed improvement a conservative lower estimate of the gain. This rounded-up number is not itself a claimed lower bound. On excluded rows the columns give the displayed side for reference. Status `closed` includes elementary implications from a confirmed theorem. Status `reported-closed` excludes numbers with a reported optimal value even where the project has yet to confirm it.

The `upper` and `verified_upper` columns are numerical sanity checks, not independently verified packings. They are unsuitable for proving any upper bound. The latter uses the survey's verified display, including digits recovered by adding the displayed gap to the lower value used to calculate it. The former also incorporates five claim-only entries (605, 762, 819, 877, 1000) and the upper-bound reports [#1269](https://github.com/jlevy/squares/issues/1269), [#1270](https://github.com/jlevy/squares/issues/1270) and [#1271](https://github.com/jlevy/squares/issues/1271).

## Sources and additional deductions

The base data are adapted from Joshua Levy, the squares project (https://github.com/jlevy/squares), [Frontier Survey](https://squaremath.org/frontier.html) and its [supplement](https://squaremath.org/atlas-data/frontier-cases-325-1024.json), under CC BY 4.0. See LICENSE-jlevy. Reference [results register at e0bd829798394ff58d00ebda926e36c8e403646c](https://github.com/jlevy/squares/blob/e0bd829798394ff58d00ebda926e36c8e403646c/packing/frontier/results.yaml). The comparison modifies the published table as follows.

| n | Open | Comparison threshold source |
|---|---:|---|
| 1–324 | 218 | Joost de Winter, [T-403 / #1246](https://github.com/jlevy/squares/issues/1246), exact decimals |
| 28 | 1 | Gold14526, [T-422 / #1260](https://github.com/jlevy/squares/issues/1260), 5.74608 |
| 325–1000 | 542 | Hiroaki Hosono (wand125), [T-180](https://squaremath.org/result/t-180.html), 34-interval formula |
| 325–1000 | 56 | Hakan Karakuş, [T-395 / #1228](https://github.com/jlevy/squares/issues/1228), Theorem 4 and deletion |

Of the 220 earlier T-403 endpoints, n = 28 was improved and [Poojan Vachharajani proved s(190) = 14](https://github.com/jlevy/squares/issues/1261) (T-421). Deletion implies 191 and 192 also require side 14. The integer-border argument implies s(165) = 13, since adding one layer of 25 squares would turn a smaller packing into a contradiction at 190. Those three rows already have reported integer values. All six deficits 0–5 from the next perfect square are excluded for n ≥ 325. For deficits 4 and 5 this includes the unconfirmed exact results T-081 and T-298.

For k = floor(√n) ≥ 18, T-180 uses intervals (d₀,d₁] with line coefficients α,β. The candidate is the smaller of k + d₁ and 2α + √(4α² + 4β + n − 4αk), provided the radical is real and the latter endpoint exceeds k + d₀. Take the greatest candidate. See the [project's computation](https://github.com/jlevy/squares/blob/e0bd829798394ff58d00ebda926e36c8e403646c/packing/devtools/assemble_n1024_lower_bounds.py). The archived [interval constants](https://github.com/jlevy/squares/blob/e0bd829798394ff58d00ebda926e36c8e403646c/packing/resources/web/wand125-closed-form-2026-10-14/square-packing/problems/closed-form/intervals.json.gz) are used unchanged under the included wand125 MIT notice. On all open supplementary counts the formula exceeds T-083, ½ + √(n − k + ¼). This compares the reported T-180 formula irrespective of its review status.

The site's supplementary display omits a stronger result on 56 counts. At m = k² + k − 5 and k ≥ 16, T-395 gives s(m) > k + ½ + 1/(84k + 42), hence the same lower bound at every larger count by deletion. We take the maximum with T-180. The script also checks every open target n against all sources through 1,024 by [de Winter's integer-border transfer](https://github.com/jlevy/squares/issues/1222). With j = floor(√n), t ≥ 0 full layers add (j + t)² − j² squares and increase the side by t. Any count up to that total can be reached by deletion. No further increase appears.

## Reproducing extraction or refreshing the comparison

The optional `extract.py` documents the conversion of the two survey files (saved one directory above as `frontier` and `cases.json`) and `../ref/results.csv` from [the pinned de Winter archive](https://github.com/JoostdeWinter/square-packing/blob/284c9ff0e939c6b0ef180048f1b8eb0e6d02d604/attachments/SquarePacking-LowerBounds.zip). Their SHA-256 digests are recorded in the script. The survey URLs are live and may change. The raw survey downloads are unnecessary for the offline rebuild. If updating, review the differences before changing the pins.

The search checked [issues through #1271](https://github.com/jlevy/squares/issues) and recent commits of [Karakuş](https://github.com/Hakkush-07/square-packing/tree/8be3389834b697961dcee53a315d702d27011423), [Hosono](https://github.com/wand125/square-packing/tree/3f2ad72eee4cea2babc9a040e3aac75ea2a0db39), [de Winter](https://github.com/JoostdeWinter/square-packing/tree/56662d3998ed55f216c1bca5cd948a8f9b0f4e1a) and [Evan Daniel](https://github.com/evand/square-packing/tree/c314477a52cbc0a42d7afdb3a4dde0682a2ec8a7). Asymptotic lower bounds with unspecified constants give no numeric screen here. Daniel's explicit extra-side bound m^(1/3) k^(−2/3) / 2600 for n = k² + m, 1 ≤ m ≤ k ≤ 31, is already weaker than area, since √n − k ≥ m/(2k + 1).
