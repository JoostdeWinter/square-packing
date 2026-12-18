# Refined public packings above n = 324

Twenty-two packings of n unit squares in a square. Each has a smaller side than the best value in the Squares Project register (repository `jlevy/squares` at commit f54ad104, 9 November 2026) and than the best public packing of the Kaggle competition "Squares in Squares" that I could find.

| n | New side, rounded up | Best public competition value | Register value | Gain over best public |
| ---: | ---: | ---: | ---: | ---: |
| 597 | 24.8969258585 | 24.8971430569 | 24.9011505664 | 2.2e-04 |
| 632 | 25.6456954277 | 25.6460731755 | 25.6568542495 | 3.8e-04 |
| 637 | 25.7447388658 | 25.7447480924 | 25.7692895103 | 9.2e-06 |
| 655 | 25.9996711101 | 25.9997111248 | 26.0000000000 | 4.0e-05 |
| 684 | 26.6456964776 | 26.6460731833 | 26.6568542495 | 3.8e-04 |
| 685 | 26.6870020013 | 26.6870514965 | 26.6923881597 | 4.9e-05 |
| 744 | 27.7601633593 | 27.7601696095 | 27.7867158070 | 6.3e-06 |
| 750 | 27.8595204745 | 27.8595284738 | 27.8745855412 | 8.0e-06 |
| 754 | 27.9075316299 | 27.9075373596 | 27.9204228315 | 5.7e-06 |
| 756 | 27.9245802503 | 27.9245818149 | 27.9496026382 | 1.6e-06 |
| 805 | 28.8450303356 | 28.8450375703 | 28.8582163416 | 7.2e-06 |
| 814 | 28.9549571055 | 28.9549585758 | 28.9614408088 | 1.5e-06 |
| 864 | 29.8530288378 | 29.8530313845 | 29.8738709866 | 2.5e-06 |
| 865 | 29.8693054513 | 29.8693091728 | 29.8838158091 | 3.7e-06 |
| 869 | 29.9122235088 | 29.9122248917 | 29.9132385326 | 1.4e-06 |
| 918 | 30.7867372035 | 30.7867520399 | 30.7960576884 | 1.5e-05 |
| 921 | 30.8271449853 | 30.8271453670 | 30.8396216603 | 3.8e-07 |
| 924 | 30.8553857463 | 30.8553859309 | 30.8708286934 | 1.8e-07 |
| 935 | 30.9800571865 | 30.9800574656 | 30.9941740581 | 2.8e-07 |
| 970 | 31.6389903231 | 31.6391025154 | 31.6568542495 | 1.1e-04 |
| 989 | 31.8889473785 | 31.8890306338 | 31.9096793514 | 8.3e-05 |
| 991 | 31.9019684133 | 31.9019695767 | 31.9345616127 | 1.2e-06 |

## Construction

The starting packings come from the file `data_out/best_certified_22.2226173_before_clearance.csv` in the repository `Samanyu-dev/squares_in_squares` at commit 53551d7. That file is a per-puzzle merge of public Kaggle notebooks and datasets. Its README credits Chris Deotte, lightningv08, alexchilton, kirilltym, malyshevdanil, prvsiyan, busyaprime, nilanjansaha123, jazivxt and the register of Francisco Couzo. The file does not name the author of each packing.

All 1000 packings of that file were tested for a remaining descent direction with a linear program on the contact constraints. The descent was followed to convergence, starting with the packings that showed the strongest descent directions. A first run gave sixteen values that are more than 1e-7 below the best public competition value. A second run on the next packings gave six more values with a gain above 1e-6. These twenty-two values are in the table. Eighteen further packings improved by less than 1e-6 and are not listed. The arrangements of the squares are unchanged.

Each certificate carries a margin above the numerical optimum, which is the floating-point result of the local optimization. When a certificate is written, every centre and the side are multiplied by 1 + 2e-10 + 4v, where v is the largest constraint violation left in the floating-point packing, and the side is then rounded up at the 13th decimal. The margin is 5.0e-9 to 6.4e-9 for eighteen certificates. For the other four it is estimated from the clearances in the certificates: 8.4e-9 for n = 754, 1.1e-8 for n = 637 and 684, and 4.6e-8 for n = 805.

## Files

- `nNNNN.cert`: exact rational certificate. First data line: n and the side. Then one line per square: centre x, centre y, and t = tan(theta/2) for the rotation angle theta.
- `verify_cert.py`: exact checker (containment and pairwise disjoint interiors, rational arithmetic). Run `python3 -B verify_cert.py` (Python 3.10 or later, standard library only).
- `SHA256SUMS`: checksums.

## Method and AI assistance

The descent test, local optimization, rational certificates and checking were produced with Claude (Anthropic) under the direction of Joost de Winter.

## Figures

Tilted squares are orange and upright squares are blue. Click a figure to enlarge it.

<a href="n0597.png"><img src="n0597.png" alt="Packing of 597 squares" width="200"></a>
<a href="n0632.png"><img src="n0632.png" alt="Packing of 632 squares" width="200"></a>
<a href="n0637.png"><img src="n0637.png" alt="Packing of 637 squares" width="200"></a>
<a href="n0655.png"><img src="n0655.png" alt="Packing of 655 squares" width="200"></a>
<a href="n0684.png"><img src="n0684.png" alt="Packing of 684 squares" width="200"></a>
<a href="n0685.png"><img src="n0685.png" alt="Packing of 685 squares" width="200"></a>
<a href="n0744.png"><img src="n0744.png" alt="Packing of 744 squares" width="200"></a>
<a href="n0750.png"><img src="n0750.png" alt="Packing of 750 squares" width="200"></a>
<a href="n0754.png"><img src="n0754.png" alt="Packing of 754 squares" width="200"></a>
<a href="n0756.png"><img src="n0756.png" alt="Packing of 756 squares" width="200"></a>
<a href="n0805.png"><img src="n0805.png" alt="Packing of 805 squares" width="200"></a>
<a href="n0814.png"><img src="n0814.png" alt="Packing of 814 squares" width="200"></a>
<a href="n0864.png"><img src="n0864.png" alt="Packing of 864 squares" width="200"></a>
<a href="n0865.png"><img src="n0865.png" alt="Packing of 865 squares" width="200"></a>
<a href="n0869.png"><img src="n0869.png" alt="Packing of 869 squares" width="200"></a>
<a href="n0918.png"><img src="n0918.png" alt="Packing of 918 squares" width="200"></a>
<a href="n0921.png"><img src="n0921.png" alt="Packing of 921 squares" width="200"></a>
<a href="n0924.png"><img src="n0924.png" alt="Packing of 924 squares" width="200"></a>
<a href="n0935.png"><img src="n0935.png" alt="Packing of 935 squares" width="200"></a>
<a href="n0970.png"><img src="n0970.png" alt="Packing of 970 squares" width="200"></a>
<a href="n0989.png"><img src="n0989.png" alt="Packing of 989 squares" width="200"></a>
<a href="n0991.png"><img src="n0991.png" alt="Packing of 991 squares" width="200"></a>
