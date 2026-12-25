#!/bin/bash -l
# Usage: run_set.sh <runtime tag> <parallel runs> <regular expression for the run folders>; one rank per run, two for the distributed grid
W=/scratch/... export R=$W/runtime_$1
module --force purge; module load DefaultModules toolchain foss/2025b
export LD_LIBRARY_PATH=$R:/scratch/...
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,sm CP2K_DATA_DIR=$R/data
O=$W/runs/$1; mkdir -p $O; cp -rn $W/inputs/. $O/; cd $O; for d in SiO2*/* SiO2*/pme_moved/*; do cp $W/scripts/sio2.psf $d/; done 2>/dev/null
find . -name run.inp -printf '%h\n' | sed 's#^\./##' | grep -E "$3" | sort | while read d; do [ -f $d/run.out ] || echo $d; done | xargs -P $2 -I{} bash -c 'cd {}; n=1; case {} in *distributed*) n=2;; esac; s=$(date +%s); nice -n 10 mpirun --bind-to none -np $n $R/cp2k.psmp -i run.inp -o run.out < /dev/null > run.err 2>&1; echo "{} exit $? $(( $(date +%s)-s )) s"'
echo SET_DONE
