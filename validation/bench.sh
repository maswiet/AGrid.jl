#!/bin/bash
# Wall-clock benchmark of the time loops (run after run3d.sh and the 2D runs; machine otherwise idle).
# Writes results/bench.txt. usage: bash bench.sh
HERE=$(cd "$(dirname "$0")" && pwd); cd "$HERE"
O=results/bench.txt; : > $O
J="julia --project=$HERE/.."
for T in 1 10; do
  export OMP_NUM_THREADS=$T
  cd work3d/lamb
  for v in F FN; do
    x=$HERE/fortran3d/agrid3d.x; [ $v = FN ] && x=$HERE/fortran3d/agrid3d_nofma.x
    $x $v/case.par > $v/bench_$T.log
    echo "3D lamb $v threads=$T $(grep 'it =    420' $v/bench_$T.log)" >> $HERE/$O
  done
  $J -t $T $HERE/../bin/agrid3d.jl J/case.par > J/bench_$T.log
  echo "3D lamb J threads=$T $(grep 'time loop [0-9]' J/bench_$T.log)" >> $HERE/$O
  cd $HERE/work2d/A_J
  $J -t $T $HERE/../bin/agrid2d.jl agridpar > bench_$T.log
  echo "2D hillA J threads=$T $(grep 'time loop [0-9]' bench_$T.log)" >> $HERE/$O
  cd $HERE
done
cd work2d
# Optional external builds of Bethmann's 2D Fortran program (not redistributed in this repository)
for v in F FN; do
  x=${AGRID2D_F:-}; [ $v = FN ] && x=${AGRID2D_FN:-}
  if [ -n "$x" ] && [ -x "$x" ] && [ -d "A_$v" ]; then
    ( cd A_$v; s=$(date +%s.%N 2>/dev/null || python3 -c 'import time;print(time.time())'); $x < agridpar > bench.log; e=$(python3 -c 'import time;print(time.time())'); echo "2D hillA $v serial total $(python3 -c "print(round($e-$s,1))") s" >> $HERE/$O )
  fi
done
cat $HERE/$O
