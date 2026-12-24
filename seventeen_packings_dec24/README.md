# Seventeen packings between 342 and 975 squares

Each packing has a side below the value listed by the [Squares Project](https://squaremath.org/frontier.html) and below the best public coordinates found for that count on 24 December 2026. The packings of 409 and 461 squares equal the best score on the [Kaggle "Squares in Squares" per-puzzle leaderboard](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard), 409 to within 0.000000000001 and 461 to within 0.00000000003. At the other fifteen counts the leaderboard lists a shorter side. Those coordinates are not public.

| n | New side (rounded up) | Squares Project value, 24 December 2026 | Below it by | Below best public coordinates by | Above best Kaggle score by | Kaggle team |
|---|---|---|---|---|---|---|
| [342](figures/n342.png) | 18.962243983265 | 18.964300865064335 | 0.00205688 | 0.00179372 | 0.00000330 | Sunstone North Lab |
| [370](figures/n370.png) | 19.752844576020 | 19.75320486044569 | 0.00036028 | 0.00036028 | 0.00276887 | Cats and boxes |
| [405](figures/n405.png) | 20.631306590447 | 20.63394606893213 | 0.00263948 | 0.00040056 | 0.00113869 | CUDA out of memory |
| [409](figures/n409.png) | 20.738057206721 | 20.739455513052675 | 0.00139831 | 0.00139831 | equal | CUDA out of memory |
| [461](figures/n461.png) | 21.927120788306 | 21.932001959586767 | 0.00488117 | 0.00141117 | equal | inspector gadget |
| [553](figures/n553.png) | 23.957949945649 | 23.96147529722699 | 0.00352535 | 0.00352535 | 0.00085366 | mambo |
| [582](figures/n582.png) | 24.626691599796 | 24.62901910273676 | 0.00232750 | 0.00068322 | 0.00454164 | Tufaben |
| [635](figures/n635.png) | 25.699799606300 | 25.70110928494377 | 0.00130968 | 0.00130968 | 0.00334204 | Cats and boxes |
| [640](figures/n640.png) | 25.780790716786 | 25.784097109168574 | 0.00330639 | 0.00330639 | 0.00263840 | Cats and boxes |
| [643](figures/n643.png) | 25.826270266611 | 25.829462439663573 | 0.00319217 | 0.00142430 | 0.00249109 | bbarclay6 |
| [736](figures/n736.png) | 27.626691599702 | 27.631618842448606 | 0.00492724 | 0.00068322 | 0.00322969 | Cats and boxes |
| [759](figures/n759.png) | 27.965809428794 | 27.96996092424815 | 0.00415150 | 0.00141206 | 0.00346666 | Sunstone North Lab |
| [794](figures/n794.png) | 28.671404250907 | 28.68110714118598 | 0.00970289 | 0.00242278 | 0.00451468 | Electric Weasle |
| [918](figures/n918.png) | 30.771144338627 | 30.771766993790227 | 0.00062266 | 0.00062266 | 0.00310156 | Cats and boxes |
| [919](figures/n919.png) | 30.782312773527 | 30.787417023443535 | 0.00510425 | 0.00347842 | 0.00220411 | Cats and boxes |
| [970](figures/n970.png) | 31.633924391608 | 31.634827780376487 | 0.00090339 | 0.00024462 | 0.00797756 | Cats and boxes |
| [975](figures/n975.png) | 31.701723298754 | 31.70486318741104 | 0.00313989 | 0.00017786 | 0.00213258 | Cats and boxes |

The public comparison uses the Squares Project value, the sides in its open issues and version 271 of goodpjw2008's [Union Register](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings) on Kaggle (24 December 2026). The packings of 342 and 461 replace the longer ones in [fourteen_packings_dec23](../fourteen_packings_dec23/).

## Construction and credits

| n | Starts from | Change |
|---|---|---|
| 342 | 342 (ours of 23 December, after prvsiyan), 380 (avazaku), 381 (jazivxt) | one arm exchanged, eleven squares placed as in 381 |
| 370 | 370 (JoeGun, goodpjw2008 with Ross Wade's hopper) | one arm kept, the other arm replaced |
| 405 | 683 (Donart) | a region of 305 squares kept, five upright columns of twenty added |
| 409 | 332 (alessandro daldossi), 493 (Chris Deotte) | the two packings joined |
| 461 | 461 (ours of 23 December, after jazivxt), 419 (jazivxt) | one arm exchanged for the arm of 419 |
| 553 | 506 (samanyu1808) | two layers added to the arms, two contacts changed |
| 582 | 736 (seddiktrk, after JoeGun and jazivxt), 582 (jazivxt, after JoeGun) | one corner of each, upright squares added |
| 635 | 913 (seddiktrk, after samanyu1808) | a region of 227 squares joined to a new strip of 73 squares |
| 640 | close to 746 (Kaliden Aiarys), 640 (nilanjansaha123, JoeGun) and 542 (ours of 23 December, after JoeGun) | two arms from a search, joined at a corner |
| 643 | 643 (jazivxt, after JoeGun), 545 (jazivxt, goodpjw2008) | one arm of each |
| 736 | 736 (seddiktrk, after JoeGun and jazivxt) | one corner reworked and reflected |
| 759 | 759 (avazaku), 705 (jazivxt, after JoeGun), 815 (prvsiyan) | arms exchanged twice |
| 794 | 794 (alessandro daldossi, Kaliden Aiarys), 973 (avazaku, samanyu1808) | one region of each |
| 918 | 918 (JoeGun), close to 542 (ours of 23 December, after JoeGun) | one arm kept, the other arm from a search |
| 919 | 746 (Kaliden Aiarys, lightningv08), 919 (jazivxt, after prvsiyan) | one region of each |
| 970 | 683 (Donart), 792 (jazivxt, after JoeGun) | one region of each, two squares turned |
| 975 | 913 (seddiktrk, after samanyu1808), 975 (prvsiyan, after goodpjw2008 and jazivxt) | one region of each |

An arm is a band of tilted squares along one side of the box. A number with a name is the packing of that many squares by that author. All positions and angles were optimized again after each change.

The names above are the authors listed for each starting packing. Most of these packings were improved by several people, and [credits.csv](credits.csv) gives the full credit line of each source. A shorter side here does not change who made the starting packings.

- **Sources found afterwards.** The packings of 370, 640 and 918 come from a search that combined arms from a library, and its log does not name the source of each arm. The sources in the table were identified by matching the tilted squares with public packings. At 370, 59 of the 105 tilted squares lie within 0.035 in x and y of a square in the public 370, after alignment. At 918 this holds for 205 of the 290 tilted squares and the public 918. For the other arm at 370 no close public match was found.
- **Packing of 683 squares.** The region used in 405 and 970 comes from a packing by Donart in the GitHub repository [bleronbaftiu21/squares-in-squares](https://github.com/bleronbaftiu21/squares-in-squares/blob/bb9d5f2a2ff5ad7f47a8af3c440b961355df4a54/data/store/best/n_0683.csv). No licence file was found there. The region was optimized again, and the certificates here hold only the new coordinates.
- **Share-alike sources.** The starting files of 746 and 794 were read from the collection of [prvsiyan](https://www.kaggle.com/datasets/prvsiyan/squares-verified-best-of-1105/versions/105), which is under CC BY-SA 4.0. The files for 794 and 919 in this folder are therefore shared under [CC BY-SA 4.0](notices/CC-BY-SA-4.0.txt).

The search, the packings and the certificates of 342, 405, 553, 582, 635, 643, 736, 759, 794, 919, 970 and 975 were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter. The packings of 370, 409, 640 and 918 were found with Claude Opus 5.6 (Anthropic) under his direction. Both models found the layout of 461, and the shorter side comes from the search with Claude Opus 5.6. Claude Opus 5.6 also shortened 553, 635, 643, 736, 759 and 919 by local optimization, checked all certificates, traced the sources and prepared this folder. The [notices](notices/) keep the licences of the sources. No optimality or priority claim is made.

## Check

Run with Python 3 and the standard library:

    python3 verify.py certificates/*.pin
    python3 verify_vertices.py certificates/*.pin

Both use integer arithmetic and test all walls and all 3,992,205 pairs. The first compares the squares along their edge directions. The second works from the corner points. `witnesses` holds the same packings as Witness/v2 files, and `verification` holds a passing run of the Squares Project verifier for each.

In each certificate the header gives n, H and D, and the side is H/D. Each line x, y, t gives a center (x/D, y/D) and the tangent t/D of half the rotation angle.

## Figures

Squares tilted by more than 1 degree are orange and the others are blue. Click a figure to enlarge it.

<a href="figures/n342.png"><img src="figures/n342.png" alt="Packing of 342 squares" width="200"></a>
<a href="figures/n370.png"><img src="figures/n370.png" alt="Packing of 370 squares" width="200"></a>
<a href="figures/n405.png"><img src="figures/n405.png" alt="Packing of 405 squares" width="200"></a>
<a href="figures/n409.png"><img src="figures/n409.png" alt="Packing of 409 squares" width="200"></a>
<a href="figures/n461.png"><img src="figures/n461.png" alt="Packing of 461 squares" width="200"></a>
<a href="figures/n553.png"><img src="figures/n553.png" alt="Packing of 553 squares" width="200"></a>
<a href="figures/n582.png"><img src="figures/n582.png" alt="Packing of 582 squares" width="200"></a>
<a href="figures/n635.png"><img src="figures/n635.png" alt="Packing of 635 squares" width="200"></a>
<a href="figures/n640.png"><img src="figures/n640.png" alt="Packing of 640 squares" width="200"></a>
<a href="figures/n643.png"><img src="figures/n643.png" alt="Packing of 643 squares" width="200"></a>
<a href="figures/n736.png"><img src="figures/n736.png" alt="Packing of 736 squares" width="200"></a>
<a href="figures/n759.png"><img src="figures/n759.png" alt="Packing of 759 squares" width="200"></a>
<a href="figures/n794.png"><img src="figures/n794.png" alt="Packing of 794 squares" width="200"></a>
<a href="figures/n918.png"><img src="figures/n918.png" alt="Packing of 918 squares" width="200"></a>
<a href="figures/n919.png"><img src="figures/n919.png" alt="Packing of 919 squares" width="200"></a>
<a href="figures/n970.png"><img src="figures/n970.png" alt="Packing of 970 squares" width="200"></a>
<a href="figures/n975.png"><img src="figures/n975.png" alt="Packing of 975 squares" width="200"></a>
