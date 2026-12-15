#!/usr/bin/env bash
set -e; export HWLOC_COMPONENTS=-gl KIT="${AMSKIT:-$HOME/amskit}"; [ -d "$KIT/kit" ] || KIT=/opt/amskit; [ -d "$(dirname "$0")/../../build" ] && KIT="$(cd "$(dirname "$0")/../../.." && pwd)"; PATH="$KIT/bin:$PATH"; A="$KIT/kit/analysis"; NP=${1:-4}
amslmp -np "$NP" -in in.lj_argon -log log.lammps > run.out
python3 "$A/plot_thermo.py" log.lammps 0.005     # units lj detected: time in tau
python3 "$A/plot_rdf.py" rdf.dat Ar-Ar --lj
python3 "$A/plot_msd.py" msd.dat 50 0.005 0.2 --lj
