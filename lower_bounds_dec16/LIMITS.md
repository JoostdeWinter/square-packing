# Evidence and limits

## Included claims

The open-row screen is fixed before scoring. The strongest 817 entries passed a fresh, complete run of the integrated checker, with earlier geometry discharged. The 817 standalone entries also passed a full run. Each table includes all 21 exact improvements. The claims are computer-assisted mathematical results subject to the supplied arguments and implementation. An external review of these new results has not taken place.

At n = 75 the strongest result is **≥ 8.987**. The charge argument excludes smaller sides. No strict claim at 8.987 is made. At n = 94 and the other 20 new integer endpoints, a grid with six vacancies provides the matching upper bound. For the other 796 rows no equality or new packing is claimed.

The fast run assumes prior coverage on the indicated cases. It uses 209 boundary witnesses covering 210 rows and the earlier Karakuş mesh for 59 rows. The arithmetic and receipt audit alone cannot certify that all possible centers and angles were covered.

## What was excluded

* The comparison has 140 closed and 43 reported-closed counts. Those 183 rows are retained for transparency with blank improvement columns. Unconfirmed prior claims are excluded conservatively. Poojan Vachharajani’s side-14 theorem at 190 is included in our geometry checks and excluded from every improvement total.
* Unfinished searches, numerical optimizer outputs without a coverage proof and partial angle logs are absent from the result tables. One exploratory periodic field for n = 748 at side 27.431775 remained undecided on angular root 79, even after refinement. This is neither a proof nor a counterexample for that field. A different witness proves the stronger result s(748) > 27.433528017 in best.csv. No candidate-only result contributes to the 817 or the 21.
* The search did not establish the proposed stronger universal denominator \(2k-1\) in the linear comparison \(s(k^2+m)>k+(m+3)/(2k-1)\). Use the proved denominator \(2k\) and the precise range in [the proof map](PROOFS.md).
* All “improvement” and “exact beyond the comparison” language refers to the dated public sources. The work does not establish worldwide priority. A prior publication, a parallel search or a later project update could change attribution or the number of records without changing the inequalities.

## Scope of verification

The arithmetic uses exact integers and fractions for the endpoint comparisons. The area checker uses integer enclosures and the broad-phase and rounding analysis in [ARITHMETIC.md](ref/ARITHMETIC.md). That analysis, the reductions from local certificates to a full board and the proofs of the geometric inequalities require human mathematical review. Program output and checksums alone do not prove the soundness of these reductions. The secondary implementations share data and some arguments. They provide additional internal checks.

The distributed search experienced interruptions. We recovered completed files from disk and regenerated the selection from successful receipts. The full timings reported here come from complete fresh runs, without adding partial runs together. The early attempt to accelerate strip checks failed to handle a very long rational input at 19. The final implementation rounds the shift outwards and passed byte-for-byte reconstruction of every recorded strip tree. See [the input comparison](smallhigh/speedup/COMPACT.md).

The archive reproduces verification, including the integerized witnesses. It omits the optimizer state, random exploration, abandoned grids and other data used only to discover witnesses. There were no external submissions.
