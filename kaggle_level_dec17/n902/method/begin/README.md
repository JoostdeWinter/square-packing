# Building the 902-square intermediate

Use Python 3.12 on Linux x86-64 with NumPy 2.3.5, SciPy 1.17.0 and Clarabel 0.11.1. From this directory run

```sh
python3 replay902.py /path/to/best_current.csv output --strict --checkpoints
```

The numerical output for the next stage is `output/switch902-5.rect`. The first line gives the fractional margin `d`. Each later line gives one unit square's center x, center y and angle in radians. The file holds 812 squares in a rectangle of width 27 + d and height 30 + d. Adding three columns of 30 squares gives 902.

This stage reaches d = 0.51407922125495995056. Its side still exceeds the recorded Kaggle value by about 0.0000004472. Further optimization and exact certification follow separately.

## Public input

The search started with [Alex Chilton's starter kit, version 193](https://www.kaggle.com/datasets/alexchilton/squares-in-squares-starter-kit/versions/193), published 15 December 2026 at 16:32 UTC. The [versioned best_current.csv](https://www.kaggle.com/api/v1/datasets/download/alexchilton/squares-in-squares-starter-kit/best_current.csv?datasetVersionNumber=193) has SHA-256 `df0af7095435f8c5ca6bf0df4230d97bb2ace680a0bd85cadb7ee08758699059`.

All 902 source records also appear in the same order in [jazivxt's Boxed In, version 115](https://www.kaggle.com/datasets/jazivxt/boxed-in/versions/115), file `submission.csv`, SHA-256 `eb2cece2043f9c708aa360e94673f4ab0cacff0df0f5b1bcf3b3f3d97ec1e4d3`. Either file works. The script checks the original records with LF line endings, excluding the header, against SHA-256 `d1af09b7a20f32ef170ffc7adfc726e8db441107700cc936348ad4fec7df365e`.

[Prvsiyan's source register, version 107](https://www.kaggle.com/datasets/prvsiyan/squares-verified-best-of-1105/versions/107) credits [jazivxt's Boxed In Sub](https://www.kaggle.com/code/jazivxt/boxed-in-sub) and lists areebbb and avazaku as publishing the same coordinates. These are source credits. They cannot establish priority of discovery.

## Construction

1. Center the bounding box of the public layout, reduce angles modulo 90 degrees, and correct small contact errors with successive linear programs. Rotate the arrangement by 90 degrees.
2. Identify lattice cells by flooring each center coordinate after subtracting d/2. Keep the first 27 columns. Turn the grid cells in rows 15 through 29 through 180 degrees about the rectangle center. At the seam, replace cells in columns 0 through 12 of rows 13 and 14 with the matching cells from the original lower end where available. This gives 241 grid squares from the upper end and 16 from the lower end.
3. Sort the more strongly tilted squares by their projection onto the normal of a line at 0.38 radians. Split the ordering at gaps larger than 0.44. The public layout has 29 such rows. Take the last 14 rows, containing 149 squares, and turn them by 180 degrees about the same center.
4. Combine these 406 squares with their half-turn images. This replaces the original 301 strongly tilted squares with a symmetric strip of 298. Pair i with i + 406 throughout optimization, counting from zero.
5. Minimize d with repeated quadratic programs using linearized separating-axis constraints. First share rotation changes among tiles with equal angles, then release those groups and finally free the grid angles. Refit with a larger initial displacement limit. For one step, separate squares 338 and 344 along the first local axis of 338 in place of that of 344. Continue fitting with the usual axis choices.

The search tested both ends, multiple seam widths, step sizes and contact changes. The replay fixes the chosen sequence. It reads only the source CSV and uses no fitted coordinates as input.

## Verification

`--checkpoints` saves every intermediate layout and `source-index.csv`, which identifies the source square for each of the 406 initial positions. Without that flag the program writes only the final rectangle. `--strict` checks each stage against its recorded hash and stops if any differs. Exact floating-point output can depend on processor arithmetic, extended precision and solver versions.

The reference SHA-256 of `switch902-5.rect` is `aae26b9bf29823fb9440131a2b8cba1d6d0754b638a35fe89246ec93fa990c2c`.
