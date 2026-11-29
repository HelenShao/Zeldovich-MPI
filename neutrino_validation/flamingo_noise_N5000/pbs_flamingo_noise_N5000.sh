#!/bin/bash
#PBS -N fl_noise5000
#PBS -A Abacus
#PBS -q debug-scaling
#PBS -l select=128
#PBS -l place=scatter
#PBS -l walltime=01:00:00
#PBS -l filesystems=home:flare
#PBS -j oe
#PBS -o /home/helenshao/InitialConditions/abacus/subprojects/zeldovich_mpi/neutrino_validation/flamingo_noise_N5000/pbs_flamingo_noise_N5000.log
#
# One monofonIC run for the FLAMINGO 1 Gpc box at 8x Flagship mass resolution (NP = 5000^3): GridRes 5000 (Panphasia level 12,
# N0 = 8192), FLAMINGO's descriptor, BoxLength 673.2 Mpc/h (same realisation as the N0 = 1024 / 2048 / 4096 sets, more small-scale modes;
# the 2048 and 4096 sets agree to 1e-8 on shared modes).
# Output: $OUT/noise/output_k_space_slab_y.{0..4096} (4097 x 1 GiB = 4.0 TiB), $OUT/mono_N5000_white_noise.hdf5 (~720 GB),
# logs and provenance in $OUT. Checksums and read-only protection: pbs_flamingo_noise_N5000_sha256.sh, submitted with
#   jid=$(qsub pbs_flamingo_noise_N5000.sh); qsub -W depend=afterok:$jid pbs_flamingo_noise_N5000_sha256.sh
# Resources as the emulator N0 = 8192 run (emu_noise_N4480, 2026-10-04: 128 nodes, 1024 ranks x 12 threads, slabs done within the
# 52 min limit; 16 nodes ran out of memory at ~18 TB).
# 1024 ranks (8 per node): the slab writer's int index needs < 64 y-planes of the N0 grid per rank (here 8).
# monofonIC is stopped 8 min before walltime so the slab check still runs; the slabs are written before
# the white-noise HDF5 file.
# If the existing monofonIC binary does not resolve its libraries on this compute image, it is rebuilt
# (same source, separate build dir) with ./build_monofonic.sh. With `module load frameworks fftw/3.3.10 hdf5/1.14.6`
# ~/monofonic/build/monofonIC resolved all libraries on image 26.181.0 (checked 2026-11-16).
# Adapted 2026-11-23 from flamingo_noise_N2500/pbs_flamingo_noise_N2500.sh (GridRes, N0, node count, paths changed).
# Submit: see above
set -eo pipefail

VAL=/home/helenshao/InitialConditions/abacus/subprojects/zeldovich_mpi/neutrino_validation
HERE=$VAL/flamingo_noise_N5000
CONF=FLAMINGO_noise_N5000.conf
OUT=/flare/Abacus/helenshao/ICs/flamingo_panphasia_N8192
N0=8192
export MONO_DIR=$HOME/monofonic
RANKS_PER_NODE=8
NTHREADS=12
RUN_SECONDS=$((52 * 60))

module load frameworks fftw/3.3.10 hdf5/1.14.6
export GSL_ROOT_DIR=/home/helenshao/env
export CC=mpicc CXX=mpicxx FC=mpifort
export OMP_NUM_THREADS=$NTHREADS OMP_PLACES=cores OMP_PROC_BIND=close
NNODES=$(wc -l < "$PBS_NODEFILE")
NRANKS=$((NNODES * RANKS_PER_NODE))
image=$(basename "$(readlink -f /opt/aurora/default)")

if (( (N0 + NRANKS - 1) / NRANKS >= 64 )); then
    echo "$NRANKS ranks give >= 64 y-planes per rank of N0 = $N0: the slab writer's int index overflows" >&2
    exit 2
fi

MONO_EXE=$MONO_DIR/build/monofonIC
if ldd "$MONO_EXE" | grep -q "not found"; then
    export BUILD_DIR=build_$image
    MONO_EXE=$MONO_DIR/$BUILD_DIR/monofonIC
    if [[ ! -x $MONO_EXE ]] || ldd "$MONO_EXE" | grep -q "not found"; then
        echo "[build] monofonIC for image $image -> $HERE/build_monofonic_$image.log"
        bash "$HERE/build_monofonic.sh" > "$HERE/build_monofonic_$image.log" 2>&1
    fi
fi

[[ -e $OUT/noise ]] && { echo "$OUT/noise exists; move it aside first" >&2; exit 2; }
mkdir -p "$OUT/noise"
cp "$HERE/$CONF" "$OUT/"
{
    date
    echo "host $(hostname)  job ${PBS_JOBID:-none}  nodes $NNODES  ranks $NRANKS  threads $NTHREADS  image $image"
    echo "monofonIC: $MONO_EXE, $(git -C "$MONO_DIR" rev-parse HEAD) ($(git -C "$MONO_DIR" branch --show-current))"
} > "$OUT/provenance.txt"

cd "$OUT/noise"
echo "=== monofonIC start $(date)"
t0=$SECONDS
set +e
# Every rank aborting would leave ~1000 core files of tens of GB each.
timeout --signal=TERM --kill-after=60 $RUN_SECONDS \
    mpiexec -n $NRANKS --ppn $RANKS_PER_NODE --depth=$NTHREADS --cpu-bind depth \
    bash -c 'ulimit -c 0; exec "$0" "$@"' "$MONO_EXE" ../$CONF > ../monofonic.log 2>&1
rc=$?
set -e
echo "=== monofonIC rc=$rc after $((SECONDS - t0)) s $(date)" | tee -a ../provenance.txt
(( rc == 124 )) && echo "monofonIC stopped by the ${RUN_SECONDS} s timeout" | tee -a ../provenance.txt

nexp=$((N0 / 2 + 1))
size=$((N0 * N0 * 16))
nslab=$(ls output_k_space_slab_y.* 2>/dev/null | wc -l)
nbad=$(find . -name "output_k_space_slab_y.*" ! -size ${size}c | wc -l)
echo "slabs: $nslab (expect $nexp), wrong size: $nbad (expect 0, size $size B)" | tee -a ../provenance.txt
grep -iE "level|N0|panphasia|descriptor|memory" ../monofonic.log | head -20 >> ../provenance.txt || true
if [[ $nslab -eq $nexp && $nbad -eq 0 ]]; then
    echo "slabs complete (monofonIC rc=$rc); checksums follow in pbs_flamingo_noise_N5000_sha256.sh"
    exit 0
fi
echo "slabs incomplete" >&2
exit 1
