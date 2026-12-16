# Checking the first 19 direct certificates

> **Historical scope.** This supplement treats the first 19 direct certificates and their 40 implications in bounds.csv. For the complete release, see [README.md](README.md), [results.csv](results.csv) and [SquarePacking.pdf](SquarePacking.pdf).

This research package is for review. No result has been submitted by this project. The claimed endpoint in each row of **bounds.csv** is a strict lower bound on s(n). Each finite decimal in the side column is exact. See **PROOF.md** for the geometry, counting and exact integration arguments.

## Verification

Run the following commands in this directory with Python 3.10 or later, without optimization flags.

```sh
python3 check.py
python3 crosscheck.py
python3 check.py --full --workers 4
```

The first command checks the input hashes, both inequalities for each periodic construction, the exact new masses and transfers, assuming the prior local coverage lemmas and the new finite geometry results. The second computes the same six integrals by direct partition. The third re-establishes the geometry from scratch with the original verifier. It requires a C++17 compiler with signed 128-bit integers and the undefined-behavior sanitizer. It can take substantial CPU time. No network access, third-party Python packages or numerical solver are needed for verification.

To check one of the larger examples, use `python3 check.py --mesh 16 --workers 4` for the two fine fields, or replace 16 with 8 for the other four. To check a finite example, use `python3 check.py --finite 66 --workers 4`. Partial runs replay only the selected geometric premises and still print the conditional arithmetic for the entire table. Logs are retained for comparison. Each geometry run labelled PASS is complete for its listed domain, with least in units of 2⁻⁴⁸. The proof does not depend on the exact number of subdivisions.

## Provenance

The original code and data in upstream/ are the files from [Hakan Karakuş's verification directory at f87a048](https://github.com/Hakkush-07/square-packing/tree/f87a04859c27c63857464c8253254f3d59316ed0/verification/external/square-packing) and the two root licenses. Input hashes are in source.sha256. The original source includes contributions from Hiroaki Hosono and Joost de Winter. See upstream/PROVENANCE.md and the included notices. The survey is by Joshua Levy and [The Squares Project](https://squaremath.org/frontier.html). The comparison includes [issue 1228](https://github.com/jlevy/squares/issues/1228) and its integer-border implications, as of 13 December 2026. All verification runs used the pinned original geometry code. The additional proof, endpoint calculations, comparison and independent integration code were prepared using OpenAI ChatGPT and Codex.
