#!/bin/bash
# Scaling experiments for octree_bench on ONE exclusive node (std::threads = shared memory).
#
# Submit:   sbatch run_experiments.sh
# Edit the #SBATCH lines (partition / account / time) for your cluster first.
#
#SBATCH --job-name=octree-scaling
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --exclusive
#SBATCH --mincpus=128
#SBATCH --mem=0
#SBATCH --time=03:00:00
#SBATCH --output=octree-scaling-%j.out
#SBATCH --partition=nova
#SBATCH --account=liyili2-lab

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"

module load gcc        # <- uncomment / adjust: needs GCC >= 10 for C++20

# ---- build on the compute node (so -march=native matches it) ---------------
make clean >/dev/null
make octree_bench

# ---- machine info for the report ---------------------------------------------
lscpu | tee machine_info.txt
CORES=$(lscpu -p=CORE | grep -v '^#' | sort -u | wc -l)      # physical cores
echo "physical cores: $CORES" | tee -a machine_info.txt

# thread counts: 1, 2, 4, ... up to the number of physical cores (plus that exact count)
THREADS=""
p=1
while [ $p -le $CORES ]; do THREADS="$THREADS $p"; p=$((p * 2)); done
case " $THREADS " in *" $CORES "*) ;; *) THREADS="$THREADS $CORES";; esac
echo "threads:$THREADS"

REPS=5
DISTS="gaussian uniform circle"

# Pin p threads to the first p physical cores (one thread per core, no hyperthreads).
cpulist() {   # first $1 physical cores -> comma list of one logical CPU each
    lscpu -p=CPU,CORE | grep -v '^#' | sort -t, -k2,2n -u | head -n "$1" | cut -d, -f1 | paste -sd,
}

rm -f results_strong.csv results_weak.csv

# ---- strong scaling: fixed n, more threads -----------------------------------
for d in $DISTS; do
  for n in 1000000 4000000 16000000; do
    for p in $THREADS; do
      echo "strong  $d  n=$n  p=$p"
      taskset -c "$(cpulist "$p")" ./octree_bench --dist "$d" --n "$n" --threads "$p" \
          --reps $REPS --results results_strong.csv > /dev/null
    done
  done
done

# ---- weak scaling: n/p fixed ---------------------------------------------------
PER_THREAD=1000000
for d in $DISTS; do
  for p in $THREADS; do
    n=$((PER_THREAD * p))
    echo "weak    $d  n=$n  p=$p"
    taskset -c "$(cpulist "$p")" ./octree_bench --dist "$d" --n "$n" --threads "$p" \
        --reps $REPS --results results_weak.csv > /dev/null
  done
done

# ---- one correctness check at full size --------------------------------------
./octree_bench --dist gaussian --n 4000000 --threads "$CORES" --check | tail -1

# ---- trees for the slides (small n so the plots are readable) ----------------
for d in $DISTS; do
  ./octree_bench --dist "$d" --n 2000 --threads 4 --plot "slides_$d" > /dev/null
done

echo "done: results_strong.csv results_weak.csv slides_*.csv machine_info.txt"
