# A 636-square packing below Göbel’s bound

![Packing of 636 squares](n636.png)

**15 December 2026** · Joost de Winter · Made with GPT-6.3 Astra

**The certified side is 25.7274226034282102219264.** This reduces the SquareMath entry of 13 + 9√2 by approximately 0.00049945793. It is an upper bound. Cats and boxes 😼 have a smaller Kaggle score by approximately 0.00722.

![The four blocks in the submitted configuration](construction-636.svg)

Read [the construction](construction-636.md) for exact placements and the proof. Two ordinary L steps from 539 would give 539 + 47 + 49 = 635. The selected crop and corner fit one additional square.

## Offline check

Extract this directory and run the following commands with Python 3.9 or newer. No packages, network access or optimization are needed.

```sh
python3 verify.py
python3 directions.py
```

The first command checked 636 unit squares and 201,930 unordered pairs in 1.45 seconds on the test host. It checks every compact row against all four rational corners. The result log is in `receipts/offline.json`. The first command rebuilds both blocks and both grids, checks every contact, and verifies the exact comparison with 13 + 9√2. The second command compares the orientations with Göbel’s earlier arrangement. It finds 312 axis-aligned and 324 diagonal squares there, against 410 axis-aligned and 226 other orientations here. These counts rule out a simple rotation, reflection or uniform contraction of the earlier arrangement.

`python3 build_636.py rebuilt-636.txt` writes a fresh copy. The target file must be new. The source rectangle comes from the included rational 539-square donor. `python3 audit_source.py submission.csv` checks the hash and compares it with the original v179 source by row.

The use of opposite rectangular blocks and grids has prior examples, including [Sergio Fernández Rubio’s analysis](https://github.com/GeiserX/squares-in-squares/blob/71e8a1c9323d369bdf30489bb4615ab087426bfc/forensics_rect.py). The small block adapts 22 squares from the vertically reflected upper-left corner at 493. Its zero-based IDs are 0–4, 7–9, 12–14, 33–38 and 47–51. The new block uses the rational half-angle 207/500 and simple decimal centres.

## Files for the reviewer

- `witnesses/n-NNNN.yaml` contains the exact rational corners and side in SquareMath’s Witness/v2 format. The compact files in `witnesses/` encode the same submitted geometries.
- [Source credits](SOURCES.md) distinguish the public input files, earlier work and competition results. [Earlier SquareMath entries](BASELINES.md) identify the comparison certificates, preserved in `references/`.
- [Project replay](REPLAY.md) describes the two local checks using SquareMath code at [revision 95cef1654a56](https://github.com/jlevy/squares/tree/95cef1654a567b5ace2ffef36370c3ec4dba0223). Every candidate pair was checked on both routes. The machine-readable receipts are in `receipts/`. This is a local replay. Registration and credit remain with the maintainers.
- `WITNESSES.sha256` pins the submitted coordinates. `SHA256SUMS` covers the package contents except that checksum list itself. Run `sha256sum -c SHA256SUMS` from the extracted directory.

### Optional numerical replay

This step accesses the pinned public bank. With a local file, append `--csv /path/to/file.csv`. Use a separate environment for the numerical tools. On Linux x86-64 with Python 3.12.16 and the versions below, the selected branch was reproduced byte for byte. Floating-point tie breaking, extended precision and solver versions can affect the search on another system. They do not affect the certificate.

```sh
python3 -m pip install -r search/requirements.txt
python3 search/replay.py
```
This command reproduces the intermediate 539-square donor. The offline construction then produces the exact 636-square layout.

## Authorship and limitations

GPT-6.3 Astra did the work: the search, the construction, the supporting code, the checks and these materials. Prior layout credits are retained. The public file comparison is a finite numerical screen. It cannot settle publication priority. No claim is made to an optimal solution or competition ranking.
