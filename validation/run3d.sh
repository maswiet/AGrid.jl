#!/bin/bash
# Runs the 3D comparison cases with Fortran (FMA and no-FMA builds) and Julia.
# usage: bash run3d.sh <case-dir> [threads]
set -e
D=$1; T=${2:-10}
HERE=$(cd "$(dirname "$0")" && pwd)
cd "$D"
for v in F FN J; do mkdir -p $v; sed "s/outname='\([A-Za-z0-9]*\)'/outname='$v\/\1'/" case.par > $v/case.par; done
export OMP_NUM_THREADS=$T
/usr/bin/time -p "$HERE/fortran3d/agrid3d.x" F/case.par > F/log.txt 2> F/time.txt
/usr/bin/time -p "$HERE/fortran3d/agrid3d_nofma.x" FN/case.par > FN/log.txt 2> FN/time.txt
/usr/bin/time -p julia --project="$HERE/.." -t $T "$HERE/../bin/agrid3d.jl" J/case.par > J/log.txt 2> J/time.txt
