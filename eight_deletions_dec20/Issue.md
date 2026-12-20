# Fourteen strict lower bounds after eight or nine deletions, and a uniform bound after eight

I would like to submit the following computer-assisted lower bounds for freely rotated unit squares. Write $s(n)$ for the minimum side and $n=k^2-d$. Every new inequality is strict. The comparisons use #1325 for the first eight rows, #1330 for 316 and 833, and #1290 for the other four.

| $n$ | $d$ | New lower bound | Earlier endpoint |
| ---: | ---: | ---: | ---: |
| 112 | 9 | > 10.8743 | 10.87412341 |
| 113 | 8 | > 10.915 | 10.91448579 |
| 135 | 9 | > 11.8965 | 11.89626796 |
| 136 | 8 | > 11.933 | 11.93252826 |
| 160 | 9 | > 12.9095 | 12.90910901 |
| 161 | 8 | > 12.9434 | 12.94286418 |
| 187 | 9 | > 13.907 | 13.90579236 |
| 188 | 8 | > 13.9523 | 13.95179532 |
| 316 | 8 | > 17.975 | 17.974 |
| 833 | 8 | > 28.96767 | 28.9674 |
| 891 | 9 | > 29.93855 | 29.934959854 |
| 892 | 8 | > 29.96988 | 29.958600909 |
| 952 | 9 | > 30.94244 | 30.93787802 |
| 953 | 8 | > 30.97177 | 30.960449313 |

After eight deletions, combining these results with #1325 and #1330 gives

$$
0\le k-s(k^2-8)<0.95/k\qquad (k\ge10).
$$

Thus the empty area exceeds $6.1$ for every $k\ge10$, $49/8$ for every $k\ge29$ and $25/4$ for every $k\ge31$. The question of zero shrinkage remains. After nine deletions the empty area exceeds $11/2$ for every $k\ge32$.

There are three parts that can be reviewed separately.

- **112 through 188 in the table.** Eight area densities are obtained by changing the two parts of each unit period and adding mass near the corners. Every fitting tile receives at least one unit. All eight replays use zero allowance for exceptional positions.
- **316.** Some poses receive slightly less than the chosen threshold. A weighted cover of 469 exceptional center cells by 183 sets of diameter less than one per quadrant bounds the simultaneous loss. The final margin is 10,993.2 ticks. Two different programs check the continuous line geometry. Strictness uses the perturbation in #1333.
- **833, 891, 892, 952 and 953.** These depend on Poojan Vachharajani's measure in #1331. A nonuniform change of coordinates shortens the central strip. A small change of tile angle and a bound for the unused line mass from chord midpoints control the loss. The reference computation at side 23 has been replayed locally. The family transfer is used as in Section 3 of Vachharajani's proof.

The folder [eight_deletions_dec20](https://github.com/JoostdeWinter/square-packing/tree/main/eight_deletions_dec20) contains the manuscript, the exact endpoints, the witnesses and the replay commands. All geometry checks and the reference replay also passed on a second machine, with the same results as the archived receipts. After `python3 -B get_base.py`, the command `python3 -B verify.py --all --cross` replays everything with faster programs in about 6 minutes on two cores. FAST.md describes what these programs change. In particular, independent review of the line-mass estimate in Sections 6 and 7 would be valuable.

GPT-6.3 Astra did the work.
