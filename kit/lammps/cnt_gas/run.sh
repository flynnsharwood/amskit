#!/usr/bin/env bash
# Build + run the CNT/gas example from scratch. Edit the numbers here, the packmol counts, and pair_coeff in in.cnt_gas.
# Usage: bash run.sh [np]      (np = MPI ranks, default 4; max = number of cores)
set -e; export HWLOC_COMPONENTS=-gl KIT="${AMSKIT:-$HOME/amskit}"; [ -d "$KIT/kit" ] || KIT=/opt/amskit; [ -d "$(dirname "$0")/../../build" ] && KIT="$(cd "$(dirname "$0")/../../.." && pwd)"; PATH="$KIT/bin:$PATH"
B="$KIT/kit/build"; A="$KIT/kit/analysis"
NP=${1:-4}
python3 "$B/build_cnt.py" 4 4 49 cnt.xyz            # (n,m) length_A  -> length 49.19 = 20 x 2.4595
python3 "$B/make_molecule.py" O2 o2.xyz
python3 "$B/make_molecule.py" N2 n2.xyz
packmol < packmol.inp > packmol.log || true
grep -q "Success!" packmol.log && echo "packmol: perfect packing" || { grep -E "WITHOUT PERFECT|ERROR" packmol.log; echo "packmol did NOT pack perfectly: fewer molecules, bigger box, or lower tolerance"; exit 1; }
LZ=$(awk 'NR==2{for(i=1;i<=NF;i++) if($i=="length"){print $(i+1); exit}}' cnt.xyz)
python3 "$B/xyz2lammps.py" system.xyz system.data --box -25 25 -25 25 0 "$LZ" --nobond C-C --noangles
amslmp -np "$NP" -in in.cnt_gas -log log.lammps > run.out
python3 "$A/plot_thermo.py" log.lammps 1.0
python3 "$A/plot_rdf.py" rdf.dat "C-O" "C-N"
python3 "$A/plot_msd.py" msd.dat 100 1.0
ls *.png
