# Independent checks for W1 (twenty unit squares)

- W1a/ — assignment coverage. Contains the frozen verifier archive (W1a_coverage_check.zip,
  SHA-256 0259f6429d0ccd7173de928045474cb3c62b51ec098ff44c2ad1b591e47b68e2), the comparison with the
  8,400-row list (403 of 403 rows present), a replay log and a separate check of the point covers.
  Start with W1a/README.md.
- W1b/ — elimination certificates. Contains the frozen verifier archive (w1b_verifier_frozen.zip,
  SHA-256 b31f616bb3a7c619ec7823ccda685307f519edf25208995a7f18612388d5c4cc; all 8,400 certificates pass),
  a check script against the 403 W1a rows, a targeted code review and numerical checks of the path
  lemma and the corner argument. Start with W1b/README.md.

Each folder has its own SHA256SUMS. Verify with `sha256sum -c SHA256SUMS` inside the folder.
