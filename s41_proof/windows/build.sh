#!/bin/bash
# Makes the programs in this folder, on Linux, with ziglang 0.17.1 (python -m pip install ziglang).
set -e
cd "$(dirname "$0")"
E=../gpt/S41-Exact-Hard
zig() { python3 -m ziglang c++ -target x86_64-windows-gnu -mcpu=x86_64_v3 -std=c++17 -ffp-contract=off -fno-fast-math -static -s -w "$@"; }
zig -O3 $E/joint.cc binary.cpp -o joint.exe
zig -O3 $E/replay/check.cpp binary.cpp -o treecheck.exe
zig -O2 $E/diamond/hull.cpp binary.cpp -o hull.exe
zig -O2 $E/united/sweep.cc binary.cpp -o sweep.exe
zig -O3 $E/nine/two/check.cpp binary.cpp -o two.exe
zig -O3 $E/nine/seven/check.cpp binary.cpp -o seven.exe
rm -f *.pdb *.lib
