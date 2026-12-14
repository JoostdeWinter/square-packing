# Twenty squares • W1b elimination certificates

w1b_verifier_frozen.zip is the unchanged archive returned by a separate session (Google Gemini, local
offline sandbox) that implemented a certificate verifier from the W1b packet alone. SHA-256:
b31f616bb3a7c619ec7823ccda685307f519edf25208995a7f18612388d5c4cc

Reported result: status COMPLETE. All 8,400 certificates pass (8,363 in v3, 26 in 37-cases, 11 in
11-cases), the base cover and 28 displaced covers were proved again, the four grid rows were checked
with regenerated enclosures (row hash equal to rows/Grid-rows.md), and corner row 6431 was checked in
both coordinate frames. Damaged certificates and witnesses were rejected.

Check in this package (python3 -I check_w1b.py, output in check.log):
- ZIP digest and all 25 manifest entries verified.
- The 8,400 rows in the W1b packet are identical to the pinned list used for W1a.
- The 403 frozen W1a survivors (w1a_survivors_403.txt) are exactly the 403 rows the W1b run marks
  as priority, and all 403 pass.

Points for review:
- The verifier was revised three times after rows failed. Each revision cites v3/PROOF.md (point
  exclusion before nearest-mark cuts, pre-sweep chord bounds at line 224, direct line contradiction
  recorded on tile 0 at line 39, and the sqrt(2) nearby-mark radius). The cited passages support them.
- Row 1817 contains one step that changes nothing before the required tile empties. Rows 1817 and
  3592, the last two to pass, are outside the 403.
- The W1b run followed the same session's own W1a run (which never saw the list or the author's code)
  on the author's computer. Its isolation is self-reported. Neither verifier has had a line-by-line
  human review.
