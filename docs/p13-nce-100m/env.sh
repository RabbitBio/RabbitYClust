#!/bin/bash
export LC_ALL=C
oneapi=/public1/soft/oneAPI/2022.1
source "$oneapi/mpi/latest/env/vars.sh" || return 1
source "$oneapi/tbb/latest/env/vars.sh" || return 1
gccroot=/public1/soft/gcc/12.2
export PATH=/public1/soft/cmake/3.21.2/bin:"$gccroot/bin:$PATH"
export LD_LIBRARY_PATH="$gccroot/lib64:$gccroot/lib:${LD_LIBRARY_PATH:-}"
export CC=gcc CXX=g++ I_MPI_CC=gcc I_MPI_CXX=g++
export I_MPI_PMI_LIBRARY=/opt/slurm/slurm/lib/libpmi2.so
export I_MPI_PIN=0 OMP_DYNAMIC=false OMP_PROC_BIND=close OMP_PLACES=cores
