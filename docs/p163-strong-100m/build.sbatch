#!/bin/bash
#SBATCH --job-name=ycscale-build
#SBATCH --partition=v5_192
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --time=00:20:00
#SBATCH --output=build-%j.log
#SBATCH --no-requeue
set -eo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
source ./env.sh
export LC_ALL=C
date -Is
hostname
{ lscpu; numactl --hardware; df -h /dev/shm; free -h; } > build-cpu.log
g++ --version
mpicxx -show
(cd src;sha256sum --quiet -c ../source.sha256)
build_edition() {
    local dir=$1 mode=$2
    cmake -S src -B "$dir" -DCMAKE_CXX_STANDARD_LIBRARIES=-latomic -DCMAKE_PROJECT_RabbitAAStore_INCLUDE="$PWD/codec.cmake" -DCMAKE_BUILD_TYPE=Release -DYCLUST_ENABLE_MPI="$mode" \
        -DYCLUST_ENABLE_CUDA=OFF -DYCLUST_BUILD_BENCHMARKS=OFF -DYCLUST_BUILD_TESTS=OFF \
        -DAASTORE_ENABLE_IO_URING=OFF -DTBB_DIR="$oneapi/tbb/latest/lib/cmake/tbb" \
        -DMPI_CXX_COMPILER="$(command -v mpicxx)" -DYCLUST_MARCH_NATIVE=OFF -DCMAKE_CXX_FLAGS=-march=skylake-avx512
    cmake --build "$dir" --target yclust -j 12
    ldd "$dir/yclust" > "$dir-libraries.log"
    if grep -q 'not found' "$dir-libraries.log"; then cat "$dir-libraries.log"; exit 1; fi
    grep 'CXX_FLAGS' "$dir"/CMakeFiles/{yclust_core,yclust}.dir/flags.make
}
build_edition mpi ON > mpi-build.log 2>&1 &
a=$!
build_edition omp OFF > omp-build.log 2>&1 &
b=$!
sa=0; sb=0; wait "$a" || sa=$?; wait "$b" || sb=$?
[[ $sa == 0 && $sb == 0 ]]
grep -qi 'libmpi' mpi-libraries.log
if grep -qi 'libmpi' omp-libraries.log; then exit 1; fi
sha256sum mpi/yclust omp/yclust > binary.sha256
cat binary.sha256
date -Is
