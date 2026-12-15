#!/usr/bin/env bash
set -e; export HWLOC_COMPONENTS=-gl PATH="$(cd "$(dirname "$0")/../../../bin" && pwd):$PATH"; A="$(cd "$(dirname "$0")/../../analysis" && pwd)"; NP=${1:-4}
amslmp -np "$NP" -in in.lj_argon -log log.lammps > run.out
python3 "$A/plot_thermo.py" log.lammps 0.005      # 'ps' on the axis = 1000 tau here
python3 "$A/plot_rdf.py" rdf.dat Ar-Ar
python3 "$A/plot_msd.py" msd.dat 50 0.005           # D in sigma^2/tau (read the A^2/fs number as sigma^2/tau)
