#!/usr/bin/env bash
# SPC/E water from nothing. Usage: bash run.sh [np]
set -e; export HWLOC_COMPONENTS=-gl KIT="${AMSKIT:-$HOME/amskit}"; [ -d "$KIT/kit" ] || KIT=/opt/amskit; [ -d "$(dirname "$0")/../../build" ] && KIT="$(cd "$(dirname "$0")/../../.." && pwd)"; PATH="$KIT/bin:$PATH"
B="$KIT/kit/build"; A="$KIT/kit/analysis"; NP=${1:-4}
python3 "$B/make_molecule.py" H2O h2o.xyz
packmol < packmol.inp > packmol.log || true
grep -q "Success!" packmol.log || { echo "packmol did NOT pack perfectly (see packmol.log)"; exit 1; }
RIG=1; amslmp -h </dev/null 2>/dev/null | grep -qw shake || { RIG=0; echo "no fix shake in this lmp: flexible water, 0.5 fs"; }
python3 "$B/xyz2lammps.py" system.xyz system.data --box 0 20 0 20 0 20 --charge O=-0.8476 H=0.4238
amslmp -np "$NP" -var rigid $RIG -in in.water -log log.lammps > run.out
DT=2.0; [ $RIG = 0 ] && DT=0.5
python3 "$A/plot_thermo.py" log.lammps $DT
python3 "$A/plot_rdf.py" rdf.dat O-O O-H
python3 "$A/plot_msd.py" msd.dat 50 $DT
