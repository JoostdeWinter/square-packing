# Reproducing the rectangle results

All commands here start in the **top directory** that contains `replay.py`.

For side 27 and every rectangle whose dimensions are both at most 27, use

```sh
python -IB replay.py --threads 4
python -IB rectangles.py
python -IB rectangle/corners.py
```

The first command proves the side-27 geometric covering premise. The other two perform the arithmetic for [the deletion proof](../ALIGNMENT.md) in two ways. They also check the arithmetic for larger rectangles using the supplied C9 data. The main calculation adds edge and area costs per block. The second keeps the two measures separate and sums the original meshes by prefixes. Neither numerical deduction assumes in advance that the squares in the packing are upright.

## Earlier geometric premise for arbitrarily large rectangles

The all-sizes extension relies on the **specific open-board covering inequality** in Sections 2–5 of [asa.jp's proof](../rigorous/CORE-PROOF.md) for the C9 pattern at integer side at least 38. The minimum-side conclusion alone would be insufficient. The all-sizes argument uses the periodic structure and internal line weights. The 720 result uses no C9 computation.

The earlier files are from [asa20261224/squares-k2-minus-9 at fe374ed5898eb224bfd5237345328c46210ced64](https://github.com/asa20261224/squares-k2-minus-9/tree/fe374ed5898eb224bfd5237345328c46210ced64), under the [MIT license](../LICENSE-asa.txt).

| Included | Original |
|---|---|
| `../rigorous/CORE-PROOF.md` | `PROOF.md` |
| `cover_c9.txt` | `certificates/cover_c9.txt` |
| `verify_exact.c` | `exact/verify_exact.c` |
| `UPSTREAM.log` | `exact/logs/verify_exact_c9.log` |

The full C9 log is **asa.jp's**. In this work the source and table were pinned by digest, the first column was rerun with integer traps and its 109,871,809 bound evaluations and 42,871,325 accepted boxes matched. [The local excerpt](column0.log) records this partial check. We rely on the earlier published covering proof for all 19 columns. We do not claim a new full replay of C9. Its original Lean development is in the source repository and does not formalize our new deductions.

To check the pinned inputs only, use `python -IB rectangle/check_c9.py --hashes-only`. For a fresh, computationally expensive C9 geometry verification with 64-bit GCC and OpenMP, use

```sh
python -IB rectangle/check_c9.py --threads 4
```

This wrapper compiles the original source in a temporary directory, runs it on the pinned original table and requires the complete successful transcript. The earlier log reports more than four billion bound evaluations. Time may be several hours. The wrapper never uses a saved log to award a pass.

## Reading order

1. [Contact cuts and chains](../CHAINS.md), Sections 1 and 2.
2. [Chain deletion and the sharp threshold at two missing squares](../ALIGNMENT.md).
3. [A dimension-independent bound for up to nine missing squares](../LONG.md), an optional extension for very large boards.

The handwritten implications in these notes are part of the proof. A successful arithmetic replay checks their finite comparisons.
