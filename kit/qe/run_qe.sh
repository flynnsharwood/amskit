#!/usr/bin/env bash
# Run a pw.x input and print what the answer needs. Usage: bash run_qe.sh co2_relax.in [np]
set -e; export HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1
IN=${1:-co2_relax.in}; NP=${2:-4}; OUT=${IN%.in}.out
if command -v mpirun >/dev/null && [ "$NP" -gt 1 ]; then mpirun -np "$NP" pw.x -in "$IN" > "$OUT"; else pw.x -in "$IN" > "$OUT"; fi
echo "final energy (Ry):"; grep '^!' "$OUT" | tail -1
E=$(grep '^!' "$OUT" | tail -1 | awk '{print $5}'); python3 -c "print('  = %.5f eV' % ($E*13.605693))"
grep 'Total force' "$OUT" | tail -1
grep -q 'Begin final coordinates' "$OUT" && { echo "final coordinates:"; sed -n '/Begin final coordinates/,/End final coordinates/p' "$OUT"; }
python3 "$(dirname "$0")/qe_geometry.py" "$OUT"
