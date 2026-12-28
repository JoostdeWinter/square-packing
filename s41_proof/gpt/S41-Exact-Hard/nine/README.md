# Nine complementary groups

Run `bash nine/replay.sh` from the directory above this one on little-endian x86-64 Linux with AVX2, FMA, g++ and sha256sum. The script checks the inputs, builds in a temporary directory, runs the checks sequentially, and removes the executables. No optimizer, new search or local-packing exemption is used. It runs all nine without an internal CPU limit.

The initial polygon constraints use side 6.9267 and ownership radius 0.4944. The tighter box inequalities use the binary64 value nearest 6.92669309446881, printed to 17 significant digits as 6.9266930944688099. Comparing that number to the exact algebraic side is a separate step. Both engines test all coarse neighbours passing at a kept endpoint of an edge. Both guard committed polygon coordinates.

## Binary trees

The 4005080 and 40010440 inputs originated in the handoff. Their side fields were raised and all inequalities are evaluated at the new upper endpoint. The latter file also has additional propagation and repetitions of the supplied laws. Verification uses the new interval implementation in two/bounds.h. In 40010440 the checker must additionally close a child at node 187, which it does by fresh deductions. A still-open child would fail the run.

Both binary trees passed the restored replay. The results are in two.log. Neither uses a Q closure. These checks still rely on the inherited polygon engine and the corrected edge screening.

## Seven text trees

The input retains lines 1–48 and 19912 through the end of Gemini's proof41.txt with LF endings. The source descends from the relevant routines of Gemini's check.cpp. The checker validates seven expected mask IDs, checks each preorder and requires full consumption of all trees. It accepts geometric contradictions and Farkas certificates. The replay recorded in seven.log found 737 geometric closures and 34 Farkas closures across the seven groups.

See seven/FARKAS.md for details of the restored arithmetic. The SHA256SUMS file here covers the verifier sources and data used for this replay.
