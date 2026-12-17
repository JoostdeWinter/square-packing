# Packings of 544, 581 and 902 squares at the Kaggle level

Each subfolder holds an exactly certified packing whose side is below the current Squares Project value and below the best public coordinates found for that count. On the Kaggle "Squares in Squares" per-puzzle leaderboard (version 383697876), each side is within 2 × 10⁻¹⁰ of the best printed score. These are numerical ties, and the teams named below reached them first. Their coordinates are not public.

| n | New side (rounded upward at 12 places) | Squares Project value, 17 December 2026 | Below it by | Beyond the best public coordinates | Kaggle team with the same score |
|---|---|---|---|---|---|
| 544 | 23.794129545300 | 23.79570472205076 | 0.00157518 | 0.00010159 | Sunstone North Lab |
| 581 | 24.593774881787 | 24.59604311779712 | 0.00226824 | 0.00226823 | Sunstone North Lab |
| 902 | 30.514078774062 | 30.51665781869815 | 0.00257904 | 0.00021285 | mambo |

Start with each subfolder's README. Run `python3 verify.py` inside a subfolder for an offline exact check of every square pair in the new packing and in the earlier reference.

Sources: 544 combines public packings from goodpjw2008's Union Register v179 and jinusun's Bank Merge + Hopper v77. 581 is a new diagonal-strip construction that uses a 19-square end pattern from Evgen Dvorkin's Packing Atlas v55 and no 581-square coordinates. 902 starts from the public layout in Alex Chilton's starter kit v193. Each subfolder's SOURCES.md and notices/ give the full credits and licences.

The search and the certificates were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter. No optimality or priority claim is made.
