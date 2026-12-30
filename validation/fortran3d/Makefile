# Fortran reference builds of agrid3d for the comparison with AGrid.jl
all: agrid3d.x agrid3d_nofma.x
agrid3d.x: agrid3d.f90
	mkdir -p b1 && cd b1 && gfortran -O3 -march=native -fopenmp ../agrid3d.f90 -o ../$@
agrid3d_nofma.x: agrid3d.f90
	mkdir -p b2 && cd b2 && gfortran -O3 -march=native -ffp-contract=off -fopenmp ../agrid3d.f90 -o ../$@
clean:
	rm -rf b1 b2 *.x
