# Replay the 636-square proof

The submitted side is exactly 25.7274226034282102219264. The local receipts were generated with the [SquareMath project tools at 95cef1654a56](https://github.com/jlevy/squares/tree/95cef1654a567b5ace2ffef36370c3ec4dba0223/packing). The checks use the enclosed coordinates. No Kaggle download or account is needed.

From the extracted package root, use Python 3.11 or newer and [uv](https://docs.astral.sh/uv/). The first command downloads 59 source and configuration files, checks their SHA-256 digests and creates a local Python 3.14.7 environment. The second runs offline.

```sh
python3 run.py --prepare
python3 run.py --step candidate --out replay 636
```

With a prepared checkout of the same upstream revision, use its Python environment directly.

```sh
/path/to/packing/.venv/bin/python run.py --project /path/to/packing --step candidate --out replay 636
```

| Receipt | Evidence |
| --- | --- |
| `offer-n0636.json` | The project’s `witness-corners` adapter recovered the same rational centres and half-angle tangents as the compact integer file. The project’s `admit` function accepted the exact side and the displayed upward decimal roundings. |
| `candidate-n0636.json` | The project’s `packing-witness verify --rational-backend gmp --json` check passed. |
| `independent-n0636.json` | The project’s independent rational corner checker also passed. |
| `goebel-n0636.json` | The project’s `devtools.goebel_construction.compare` found a strictly smaller side than the least classical Göbel construction at this count, including deletions. |

Each geometry route checks all 201,930 unordered pairs as well as unit-square shape and containment. The minimum wall clearance and separating gap are both exactly zero. Touching is permitted.

The classical comparison uses the exact sign in the quadratic field. For the submitted rational side \(s\), it can also be checked by observing \(s>13\) and

\[
162-(s-13)^2=\frac{4849957940933027669226410293328575391}{381469726562500000000000000000000000000}>0.
\]

Hence \(s<13+9\sqrt{2}\). The floating margin is for orientation only. This proves a feasible upper bound and the stated comparison. It does not decide priority or optimality.
