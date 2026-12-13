# Assignment coverage check for s(20) = 5

This folder holds two specifications for an independent check that the list of 8,400 assignments in the submission is complete. SPEC.md is the original version. SPEC-v2.md adds guidance on propagating constraints across all twenty tiles. The acceptance criterion is the same in both.

Status, 13 December 2026: two attempts following these specifications were inconclusive. Their filters were weaker than the submission's, and the second did not finish within the time available. A third implementation, in [s20_coverage_check](../s20_coverage_check), was also inconclusive in its run fixed before opening the list. A chord filter added after the list was opened reduced its survivors to 393 assignments, all in the list. See that folder for the result and its limits.
