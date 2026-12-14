set -eu
g++ --version | head -1
date -u
sha256sum w1a/src/w1a.cpp
g++ -std=c++17 -O3 -march=native -fopenmp w1a/src/w1a.cpp -o replay/w1a
passcheck() {
 p="$1"
 shift
 echo "## $p"
 time ./replay/w1a "$@" replay/survivors_$p.txt replay/counts_$p.txt
 for f in survivors_$p.txt counts_$p.txt;do
   cmp "w1a/results/$f" "replay/$f"
   sha256sum "replay/$f"
 done
 echo "$p passed"
}
passcheck A passA 20 9
passcheck B pass 10 4 6 0 replay/survivors_A.txt
passcheck C pass 20 6 12 0 replay/survivors_B.txt
passcheck D pass 30 7 15 1 replay/survivors_C.txt
passcheck E pass 54 6 18 3 replay/survivors_D.txt
cmp replay/survivors_E.txt w1a/results/survivors.txt
date -u
echo "all five results and counts match"
