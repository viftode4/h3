#!/bin/sh
# Instruction counts (callgrind) for the triple-digit encoder vs the paired encoder
# (h3-speed, 17 Dec 2026). Run on a CI runner from a checkout of viftode4/h3 at
# the paired-digit-encoder branch plus this directory's files at the repo root.
# Setup-only run (mode none) is subtracted from each mode's total.
# Prints per resolution: Ir per mode, and the triple/paired ratio of the encode-only counts.
set -u
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release >/dev/null 2>&1 || { echo "cmake failed"; exit 1; }
cmake --build build -j4 --target h3 >/dev/null 2>&1 || { echo "build failed"; exit 1; }
cc -O2 -I src/h3lib/include -I build/src/h3lib/include triple_bench.c build/lib/libh3.a -lm -o tb || exit 1
for r in 15 9; do
  base=""
  for m in none triple paired digit; do
    ir=$(valgrind --tool=callgrind --callgrind-out-file=/dev/null ./tb "$m" "$r" 2>&1 | awk '/Collected/ {print $NF}')
    echo "$m res=$r Ir=$ir"
    if [ "$m" = none ]; then base=$ir; fi
    eval "ir_$m=$ir"
  done
  echo "encode-only Ir res=$r: triple=$((ir_triple - base)) paired=$((ir_paired - base)) digit=$((ir_digit - base))"
  echo "ratio triple/paired res=$r: $(awk -v t=$((ir_triple - base)) -v p=$((ir_paired - base)) 'BEGIN{printf "%.3f", t/p}')"
done
