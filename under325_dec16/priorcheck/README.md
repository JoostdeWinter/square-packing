# Check the six improvements against first contact

Run from the extracted archive root with Python 3.10 or newer. The verifier works offline and uses only the standard library.

```sh
python3 priorcheck/first_contact.py
python3 priorcheck/first_contact.py --json
```

The first command prints rounded summaries. The second prints the exact fractions, one first-contact pair with 1-based square IDs, and the translation applied after contraction. An alternate certificate directory can be given with `--certificates PATH`.

The six YAML files are unchanged [Squares Project witnesses](https://github.com/jlevy/squares/tree/1c4de7575c94e742b00987fd520b6d0f168201d4/packing/witnesses/known-best) from revision `1c4de7575c94e742b00987fd520b6d0f168201d4`. Each retains its source attribution. `reference.json` lists the original URLs, SHA-256 digests of both inputs, and exact comparison values. The script checks the digests and reads the fixed geometry layout of these six files directly. It verifies unit lengths, containment and pair separation for both packings, recomputes the comparison, and fails on any mismatch.

## What first contact means

Multiply all prior centers by a common positive ratio while keeping sizes and orientations fixed. For each pair, let M be the largest absolute projection of the center difference onto the four square axes. At relative angle h the sum of projected half-widths on any of those axes is T = (1 + |cos h| + |sin h|) / 2. The pair stays separated exactly when the ratio is at least T / M. The largest of these pair ratios gives first contact. The script uses dot products and determinants to obtain the two trigonometric values exactly.

Translate the scaled centers to put the lower-left corner of their bounding rectangle at the origin. The larger span is `first`. Each PASS verifies `side < first <= old`, where `side` is the new certificate side and `old` is the registered side. The gain is `first - side`. This comparison concerns these witnesses and leaves global optimality open.
