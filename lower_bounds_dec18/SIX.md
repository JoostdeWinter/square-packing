# More than six units of unused area

**Finite corollary.** Let $9\le k\le17$ be an integer. For
$$
k^2+1 \le n \le (k+1)^2-7
$$
every packing of $n$ unit squares in a square leaves more than $49/8=6.125$ square units unused. Tiles may rotate independently.

**Proof.** If $B_n$ denotes the rational lower endpoint in `bounds.csv`, the main certificates prove $s(n)\ge B_n$ in all cases. Each tile has area one and the interiors are disjoint. A packing of side $L$ therefore leaves $L^2-n \ge B_n^2-n$ unused. The table gives the smallest value of the latter expression in each of the nine ranges. All computations use fractions. $\square$

| $k$ | Counts $n$ | Rows | Earlier value below 6 | Minimizer $n$ | Minimum $B_n^2-n$ |
|---:|---:|---:|---:|---:|---:|
| 9 | 82–93 | 12 | 8 | 82 | 6.1260000005196036 |
| 10 | 101–114 | 14 | 8 | 104 | 6.1251737624187241 |
| 11 | 122–137 | 16 | 11 | 124 | 6.1260000388154244 |
| 12 | 145–162 | 18 | 11 | 146 | 6.1260001932178249 |
| 13 | 170–189 | 20 | 15 | 171 | 6.1328559122957041 |
| 14 | 197–218 | 22 | 18 | 216 | 6.1260000265202521 |
| 15 | 226–249 | 24 | 17 | 245 | 6.3321232651733729 |
| 16 | 257–282 | 26 | 24 | 258 | 6.1260000420609129 |
| 17 | 290–317 | 28 | 26 | 312 | 6.1529999562303321 |

**Nine additional counts.** For $66\le n\le74$ the unused area is more than six. The same calculation gives a minimum of 6.0220000381035249 at $n=73$ among the nine certified estimates.

**Verification.** Check all 189 inputs with `python3 -B verify.py --six --jobs 4`. The script constructs the ranges, verifies the 180 comparisons with $49/8$ and the nine comparisons with six, then checks each required certificate. Approximate CPU time here was 1.41 hours in total, excluding compilation. The ordinary full-table check includes these comparisons. Adding `--audit` skips the geometric proofs.

The fourth column counts the rows where the lower endpoint from [issue 1290](https://github.com/jlevy/squares/issues/1290) gave a value below six for the same expression. There are 138. These comparisons say how much the certificates prove. The minimizer in each row is for the certified lower estimates. The actual minimum could occur elsewhere.

The cutoff has a simple explanation. With one more tile than the last count in a row, the ordinary $(k+1)$ by $(k+1)$ grid with six cells removed leaves exactly six square units unused. A strict bound above six cannot extend to that count.

### Relation to six deletions

Using in addition the reported result $s(j^2-6)=j$ from [issue 1309](https://github.com/jlevy/squares/issues/1309) for $9\le j\le18$, one obtains
$$
s(n)\ \ge\ \min\left(\lceil\sqrt n\rceil,\sqrt{n+c}\right)
\qquad(66\le n\le324),
$$
where $c=6$ through $n=81$ and $c=49/8$ from $n=82$ onwards. For the last six deletions and the full grid this follows from monotonicity and the grid construction. The 189 cases above supply all the remaining counts. This last formulation uses prior work. The two strict area statements and the other proofs in this package are self-contained.
