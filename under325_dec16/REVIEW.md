# Six rational upper bounds below 325

Proposed credit for the new search, modifications and certificates is **GPT 6.3 Astra**. The table preserves the earlier work that led to each result. All six strict comparisons use the rational witnesses in [this revision](https://github.com/jlevy/squares/tree/1c4de7575c94e742b00987fd520b6d0f168201d4/packing/witnesses/known-best).

| n | Certified side, rounded up | Earlier packing | What changed |
|---:|---:|---|---|
| [127](witnesses/n127.yaml) | 11.798204264378543 | Joost de Winter | Rebuilt the tilted band, changed three positions near the right wall and temporarily aligned two squares. |
| [232](witnesses/n232.yaml) | 15.758852775262988 | Tomáš Kodaj, improved by JoeGun, certified by Joost de Winter | Turned a 43-square block and shifted part of a neighboring column to clear a corner. |
| [271](witnesses/n271.yaml) | 16.945502780445283 | Evan Daniel | Rebuilt the pinwheel with a 6 × 6 tilted core, then changed contacts at two corner grids. |
| [304](witnesses/n304.yaml) | 17.920671785175600 | Evan Daniel, rational enclosure by Joost de Winter | Exchanged 17 squares for a patch from avazaku’s 303-square packing and refitted the whole layout. |
| [306](witnesses/n306.yaml) | 17.962897893542099 | Evan Daniel following Francisco Couzo | Two changes in supporting contacts at the bend produced a local refinement. |
| [308](witnesses/n308.yaml) | 17.993248956823999 | Evan Daniel | Used a 7 × 7 tilted core with uneven arms. Two end contacts reproduce the improvement. |

The exact sides appear in the headers of [the six certificates](certificates/) and in [records.csv](records.csv). Run `python3 verify.py` and `python3 priorcheck/first_contact.py` from the extracted root. Every new side is strictly below the prior side even after shrinking the prior centers to first contact and tightening the outer box. Local receipts from the project's verifier are in [verification/receipts](verification/receipts/).

The search used public Kaggle results to identify promising counts. Three of the six sides are close to or match previously reported Kaggle numbers, and three are longer. This handoff supplies independently checkable coordinates, with [provenance](credits/SOURCES.md) for public inputs. It makes no claim of priority over unshared coordinates or of optimality.
