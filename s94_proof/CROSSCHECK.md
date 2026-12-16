# Cross-check for n = 94

Both checkers accepted the same three charge certificates. The files are byte-for-byte identical. Both runs used the full center and slope domain and gave the same strict margin.

| Checker | Command in its directory | Result | Roots | Margin | Elapsed |
|---|---|---|---:|---:|---:|
| Pilot, Python | `python3 -B check.py` | PASS | 10,125 | 6,983,424 | 91.94 s |
| Turbo, original | `python3 -B verify.py` | PASS | 10,125 | 6,983,424 | 18.34 s |
| Turbo, undefined-behavior sanitizer | `python3 -B verify.py --sanitize` | PASS | 10,125 | 6,983,424 | 35.23 s |

These are separate Linux runs. The pilot used eight workers. The original uses a compiled C++17 checker. Its times include building the executable. The shared threshold is 999,960,000. The total cost is 93,989,256,576. The subtraction is `94 × 999,960,000 − 93,989,256,576 = 6,983,424`.

## Scope of the comparison

Turbo constructs a subdivision internally. The pilot takes two extra text files. `claim.txt` states the domain and `cover.txt` prescribes the cuts. Turbo does not read either file. The pilot independently reconstructs each region and verifies its payment. Neither program consumes the other program's answers.

The original reports 3,417,408 nodes at depth at most 45. Its count excludes 1,219 immediate wall exclusions. The pilot records those exclusions and uses 36 extra binary splits in eight roots. These accommodate differences in which line contributions are retained. The pilot has 3,418,699 symbols, also at depth at most 45. The comparison establishes agreement on these particular charge tables. It makes no claim that the programs accept every possible altered input in common.

## Reproduction

The pilot is self-contained. Only the optional comparison needs the original `SquareMath-817-Turbo.zip`. Its SHA-256 is `c405d55237177969d5184c89587753bae255afd4fc49b7ffd81b71393cea0981`.

Extract both top-level directories side by side. From `SquareMath-94-Pilot/` on Linux run the following. The comparison command must print `True`. For the last two commands the original requires a C++17 compiler with signed 128-bit integer support. The last also requires the sanitizer runtime.

```sh
python3 -B check.py
python3 -c "from pathlib import Path as P; a=P('certificates'); b=P('../SquareMath-817/analytical/ninetyfour'); print(all((a/f).read_bytes()==(b/f).read_bytes() for f in ('lines.txt','points.txt','selectors.txt')))"
cd ../SquareMath-817/analytical/ninetyfour
python3 -B verify.py
python3 -B verify.py --sanitize
```

| Shared file | SHA-256 in both directories |
|---|---|
| `lines.txt` | `d274b959e0b323eb436342a71067c31a94b52a3da9a3c802e1718ea63dd55d33` |
| `points.txt` | `54ec21d03392d2952eeafa130f349d8fbbc022dca5b9f37c364d5a0c97a1af4c` |
| `selectors.txt` | `1b86a0b1523320da03ee9aa68c167fc6da64673834d953aa89c2604d89e36a0b` |

## Data credit

The handoff credits Poojan Vachharajani's [square-packing-proofs, version 1.0.0](https://doi.org/10.5281/zenodo.25241146), file `s190/lean/SqPack/SqPack/Draft/FundedData.lean`, for the side-14 data used to start the line search. The handoff reports that all line weights were reoptimized for this case. The source license is included as `Apache-2.0.txt`.
