# The search

These two programs found the table and the boxes. Nothing here is needed for the check.

`find_weights.cpp` is the search program of [s58_proof](../../s58_proof/search/), made faster. It needs a processor with AVX-512 and runs on Linux. The main changes:

* The linear program is solved only approximately, by a solution that stays away from the corners of the region. Far fewer positions then claim too little in the next round.
* Each linear program starts from the solution of the previous one.
* The search for positions that claim too little computes 16 positions at once. It also starts from the positions that are tight already.
* The search for better shifts changes one direction at a time and computes only the part that changes.

`find_tree.cpp` divides the boxes. With `PASS=0` it uses the same bound as verify.cpp.

```sh
g++ -O3 -march=native -mprefer-vector-width=512 -ffast-math -std=c++17 find_weights.cpp -o find_weights -lpthread
g++ -O3 -march=native -ffp-contract=off -std=c++17 find_tree.cpp -o find_tree -lpthread
PASS=0 COLLECT=1 TREE=tree161.bin ./find_tree ../data161.txt 2 0.999185 60 bad.txt 1000000000 6000 2500
```

Lines and pieces end at the offsets 0, .05, .1, .15, .2, .3, .4, .5, .6, .7, .8, .85, .9 and .95 from whole numbers. The start was the table for 188 squares, cut off at the middle of the smaller board.
