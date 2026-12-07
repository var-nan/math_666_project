#!/usr/bin/env bash
# Demo: build + 2:1-balance quadtrees for three point distributions and plot them.
#
# Usage:   ./demo.sh <n_points> [threads] [output_dir]
# Example: ./demo.sh 500            # 500 points, all cores, output in demo_500/
#          ./demo.sh 100000 8 big   # 100k points, 8 threads, output in big/
#
# Environment (optional):
#   SIGMA=0.12      spread of the gaussian distribution (default 0.12)
#   SEED=2          random seed
#   SHOW_POINTS=1   overlay the input points (default: on when n <= 2000)
#   OPEN=1          open the figures when done (xdg-open / open)
set -euo pipefail

if [[ $# -lt 1 || ! "$1" =~ ^[0-9]+$ ]]; then
    echo "usage: $0 <n_points> [threads] [output_dir]" >&2
    exit 1
fi

N=$1
THREADS=${2:-$( (nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 4) )}
OUT=${3:-demo_$N}
SIGMA=${SIGMA:-0.12}
SEED=${SEED:-2}
if [[ -z "${SHOW_POINTS:-}" ]]; then SHOW_POINTS=$(( N <= 2000 ? 1 : 0 )); fi

cd "$(dirname "$0")"
mkdir -p "$OUT"

# ---- build if needed ---------------------------------------------------------
if [[ ! -x ./octree_bench || main.cpp -nt ./octree_bench ]]; then
    echo "building octree_bench ..."
    make -s octree_bench
fi

echo
echo "Quadtree construction + 2:1 balancing: n = $N points, $THREADS threads"
echo "--------------------------------------------------------------------------"
printf "%-10s %12s %12s %10s %11s %10s  %s\n" \
       "dist" "leaves" "balanced" "build(ms)" "balance(ms)" "total(ms)" "check"

for d in gaussian uniform circle; do
    pre="$OUT/$d"
    row=$(./octree_bench --dist "$d" --sigma "$SIGMA" --seed "$SEED" --n "$N" \
                         --threads "$THREADS" --plot "$pre" --check 2>"$pre.check" | tail -1)
    check=$(grep -o "complete and balanced\|FAILED" "$pre.check" || echo "?")
    # columns: dist,n,nmax,threads,rep,leaves_built,leaves_balanced,
    #          t_sort,t_construct,t_blocks,t_local,t_boundary,t_total,...
    echo "$row" | awk -F, -v chk="$check" '{
        printf "%-10s %12d %12d %10.2f %11.2f %10.2f  %s\n",
               $1, $6, $7, 1000*($8 + $9), 1000*($10 + $11 + $12), 1000*$13, chk }'

    pts=()
    [[ "$SHOW_POINTS" == 1 ]] && pts=(--points "${pre}_points.csv")

    # before / after balancing, side by side
    python3 plot_tree.py "${pre}_built.csv" "${pre}_balanced.csv" "${pts[@]}" \
        --titles "$d: constructed" "$d: 2:1 balanced" \
        -o "${pre}_before_after.png" --dpi 150 >/dev/null
    # leaves coloured by the thread that produced them
    python3 plot_tree.py "${pre}_balanced.csv" --color owner \
        --titles "$d: leaves by thread ($THREADS threads)" \
        -o "${pre}_owners.png" --dpi 150 >/dev/null
done

# all three balanced trees in one figure
python3 plot_tree.py "$OUT/gaussian_balanced.csv" "$OUT/uniform_balanced.csv" \
    "$OUT/circle_balanced.csv" --titles "Gaussian" "Uniform" "Circle" \
    -o "$OUT/all_balanced.png" --dpi 150 >/dev/null

echo "--------------------------------------------------------------------------"
echo "figures in $OUT/:"
ls -1 "$OUT"/*.png | sed 's/^/  /'

if [[ "${OPEN:-0}" == 1 ]]; then
    for f in "$OUT"/*_before_after.png "$OUT"/all_balanced.png; do
        (xdg-open "$f" || open "$f") >/dev/null 2>&1 &
    done
fi