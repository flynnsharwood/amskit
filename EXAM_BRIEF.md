# Brief for Claude Code: AMS (CHE F497) comprehensive, Part B (open book), IPC lab PC

You are helping a student in a timed exam (Part B is about 60 % of the paper; plan for roughly 60-90 min). Speed and
correctness matter more than elegance. Every answer the student submits must be something they can explain.

## FIRST: your Bash tool and the freeze fix
Your Bash tool runs non-interactive shells and does NOT read ~/.bashrc. Before any `lmp`, `mpirun` or `pw.x`, run
`echo $HWLOC_COMPONENTS`. If it is not `-gl` (the kit's .claude/settings.json or /etc/claude-code/managed-settings.json
should set it), put `export HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1;` in front of every command, or use only `amslmp`,
`run.sh` and `run_qe.sh` (they set it themselves). Kit location: `$AMSKIT`, else `~/amskit`, else `/opt/amskit`.
Start Claude in a working folder that holds the kit settings: `cp -r ~/amskit/.claude ~/partB/` (or from /opt/amskit).

## Machine
Lab PC (seen 13 Dec for another course): Ubuntu 26.04, i7-12700 (12 cores / 20 threads), 14 GB RAM, Intel GPU only.
System `lmp` (Ubuntu package) and `mpirun` (Open MPI) exist; `packmol`, `vmd`, python3 + numpy + matplotlib were present.
**hwloc freeze:** `lmp` / `mpirun` can hang at start with no output and 0 % CPU unless `HWLOC_COMPONENTS=-gl` is set
(`fix.sh` puts it in ~/.bashrc). If anything prints nothing for 15 s at 0 % CPU, kill it and check that variable.
Always run LAMMPS through `~/amskit/bin/amslmp` (`amslmp -np 4 -in in.x`): it picks an lmp with shake / gcmc / kspace and the
matching mpirun. Max ranks = physical cores; 4 is plenty. Run `bash ~/amskit/tools.sh` first and read its output.

## Kit (all tested on 15 Dec, see README.md for timings and reference numbers)
- `kit/build/`: build_cnt.py, make_molecule.py, xyz2lammps.py (Packmol xyz → data file, atom_style full; prints the type
  numbering: atom types are numbered in ORDER OF FIRST APPEARANCE in the xyz, so check before writing pair_coeff).
- `kit/lammps/{cnt_gas,water_spce,lj_argon,gcmc_water}`: copy a folder, edit, `bash run.sh 4`.
- `kit/analysis/`: plot_thermo.py, plot_rdf.py, plot_msd.py (PNG with units + printed numbers; `units lj` is detected
  in the log by plot_thermo.py, pass `--lj` to plot_rdf.py / plot_msd.py).
- Expected warning in cnt_gas: `Temperature for thermo pressure is not for group all` (thermo_modify temp tgas with a
  frozen CNT). Explain it, do not 'fix' it.
- GCMC with an empty start giving <N> ~ 0 at low RH is physical (ideal-gas N ~ 1e-4); run `-var start full` for the
  desorption branch and compare.
- `kit/mc/mc_examples.py`, `kit/qe/` (pw.x relax, pseudopotentials included, run_qe.sh).
- `content/00_INDEX.pdf` (map of everything), `content/2_Class_slides/` (cite deck + page), `content/3_Course_lab_files/`,
  `content/4_My_own_work/` (assignment 2 LAMMPS water + n-decane, assignment 1 QE CNT + H2, my_notes),
  `content/1_PartB_quick_lookup/PartB_lookup_A4.pdf` (data file, force-field units, input skeleton, errors, comments),
  `content/5_Worked_solutions/` (D23 Part B worked plan + practice run). `kit/partb/partb.py` builds and runs MD setups from typed numbers.
  `pdftotext file.pdf -` works for reading the PDFs.

## Course conventions (Prof. Ghosh's slides)
- LAMMPS `units real`; harmonic bonds E = K (r − r0)² so K = k_b/2; 1 N/cm = 143.93 kcal/mol/Å².
- Lorentz–Berthelot mixing (`pair_modify mix arithmetic`); LJ r_min = 2^(1/6) σ.
- Workflow taught: molecule xyz (Avogadro) → Packmol → VMD TopoTools data file → LAMMPS (minimize → NVT/NPT → production)
  → VMD snapshot + g(r), thermo plots. xyz2lammps.py is an equivalent of the TopoTools step; say so in the answer.
- Thermostats: velocity rescaling, Berendsen (λ), Nosé–Hoover (`fix nvt`); barostats Berendsen / Parrinello-Rahman (`fix npt`).
- MC: Metropolis acceptance min(1, exp(−ΔU/kT)); GCMC; hit-and-miss and sample-mean integration.

## How to work
1. Put every number from the question into a table first (box, N, T, P, steps, Δt, σ/ε, k_b/r0, ensemble, outputs asked).
2. Start from the closest kit folder; do a 100-step test run, then the full run; analyse while it runs.
3. Every plot: axis labels with units. Every result: number + physical reason + conclusion (observation → why → so what).
   Mention limitations (classical LJ, no charges if none, short run, small N, frozen CNT).
4. Deliver: input folder, output (log.lammps, rdf.dat, msd.dat), plots, and a short answers file with a schematic of the system.
5. Do not use the internet for content; offline kit and slides only, unless the IC says otherwise.
