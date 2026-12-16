# amskit: AMS (CHE F497) Part B kit for the IPC lab

## With the ADMIN account (before the exam): fixes every account on this PC
```
curl -fsSL https://is.gd/amskit26a | sudo bash          # apt (only missing), /etc fixes, /opt/amskit + content, envs, commands
```
Then log out, log in to the **exam (normal) account**, open a terminal: `amscheck` (every line OK).
In the exam account: files in `/opt/amskit/content`, templates `cp -r /opt/amskit/kit/lammps/cnt_gas ~/partB`, run LAMMPS with `amslmp`.
After the exam (optional): `sudo bash /opt/amskit/admin_setup.sh --undo`.

## Without admin (own account only)

```
curl -fsSL https://is.gd/amskit26 | bash                 # kit + lab-PC fixes + content (asks for the content password)
curl -fsSL https://is.gd/amskit26 | bash -s -- --tools   # + LAMMPS with every package, packmol, QE, VMD (micromamba, no admin), only what is missing
curl -fsSL https://is.gd/amskit26 | bash -s -- --ai      # + Claude Code, ONLY if the IC allows AI
```
Then open a **new terminal** and run `bash ~/amskit/tools.sh`. Every line should say OK.
Fallback without the shortlink: `https://github.com/flynnsharwood/amskit` → Code → Download ZIP, then `bash install.sh`.

## Lab-PC problems this fixes (`fix.sh`, run by the installer)
| Symptom | Cause | Fix |
|---|---|---|
| `lmp`, `mpirun`, `gmx mdrun` print nothing, 0 % CPU | hwloc OpenGL plugin (found on the lab PCs, 13 Dec) | `export HWLOC_COMPONENTS=-gl` (in ~/.bashrc) |
| `Unrecognized fix style shake / gcmc`, `pair style lj/cut/coul/long` unknown | that lmp lacks RIGID / MC / KSPACE | use **`amslmp`** instead of `lmp` (system lmp if complete, else env `lammps` after `--tools`) |
| `MPI_Init failed ... PMI version` | system `mpirun` with a conda `lmp` | `amslmp -np 4 -in in.x` picks the matching mpirun |
| mpirun refuses `-np 16` | more ranks than cores | use `-np 4` (enough), at most the physical cores |
| pw.x very slow | MPI × OpenMP threads | `OMP_NUM_THREADS=1` (in ~/.bashrc) |
| VMD black window / crash | Intel GPU OpenGL | `vmdsw` (software GL) or skip VMD: `kit/build/xyz2lammps.py` |
| LibreOffice (snap) cannot open the pen drive | snap confinement | `fix.sh` copies `exam_open_book/` from the pen drive to `~/amskit_files` |
| Frozen program | any of the above | **no output and 0 % CPU for 15 s = frozen**: Ctrl-C, `echo $HWLOC_COMPONENTS` must print `-gl` |

## What is where
| Path | What |
|---|---|
| `content/` | **the course files, same folders as the pen-drive `exam_open_book/`; open `content/00_INDEX.pdf` first** (where everything is and when to open it) |
| `content/1_PartB_quick_lookup/` | Part B look-up (plan, build, data file, units, input skeleton, errors, analysis, comments, DFT, MC), traps, formula sheet |
| `content/2_Class_slides/` | the 10 class decks + `00_ALL_SLIDES_compiled_bookmarked.pdf` |
| `content/3_Course_lab_files/` | MD_tutorial.pptx, QE (BURAI) tutorial, Packmol + Avogadro guides |
| `content/4_My_own_work/` | assignment 2 (LAMMPS water + decane), assignment 1 (QE CNT + H2), my_notes |
| `content/5_Worked_solutions/` .. `8_Practice_questions/` | PYQ + assignment solutions, D23 practice run, theory notes, past papers, practice questions |
| `kit/build/` | `build_cnt.py n m L` (CNT xyz, numpy only), `make_molecule.py O2/N2/CO2/H2O/CH4/Ar`, `xyz2lammps.py` (packed xyz → data file with bonds, angles, molecule IDs, charges; replaces VMD TopoTools); `chiraltube/` = ChiralTube (any (n,m) CNT, plain python3; command `chiraltube CELL.in out.xyz -indexn4m4 -r19`, parameters explained in its README; not an Avogadro extension: open the xyz in Avogadro with File > Open) |
| `kit/lammps/cnt_gas/` | frozen (4,4) CNT in O2/N2 21:79, 298 K NVT, g(r) C-O / C-N, MSD (Dec 2023 Part B type). `bash run.sh` = build + pack + data + run + plots, ~30 s |
| `kit/lammps/water_spce/` | SPC/E water, SHAKE + PPPM, NVT → NPT: density 0.99-1.00, O-O peak 2.75 Å, D 2-3e-5 cm²/s (noisy in 10 ps). ~10-20 s |
| `kit/lammps/lj_argon/` | LJ argon (reduced units), no data file: g(r) peak 1.09 σ, D 0.032 σ²/τ. ~10 s |
| `kit/lammps/gcmc_water/` | GCMC water uptake (μVT) in a 1.2 nm box: `amslmp -var RH 0.2 -in in.gcmc_water` (empty start: ⟨N⟩≈0, physical) and `-var start full` (desorption branch: RH 1.0 → 53 molecules, RH 0.2 empties) |
| `kit/analysis/` | `plot_thermo.py log.lammps dt_fs` (every column vs ps + averages), `plot_rdf.py rdf.dat labels` (peak, coordination), `plot_msd.py msd.dat x dt_fs` (D in cm²/s) |
| `kit/partb/partb.py` (command `partb`) | **offline Part B guide**: menu 1 asks the question's numbers row by row and builds + runs + plots an MD system (gas on a CNT/surface, liquid, mixture, layers; frozen solid; charges -> PPPM), writes ANSWERS.md (tables with working, results, draft comments, limitations); menu 2 calculators; menu 3 other templates |
| `kit/mc/mc_examples.py` | pi, sample-mean + importance sampling, Metropolis (step size vs acceptance), probability table → random-number ranges, LJ Metropolis NVT |
| `kit/qe/` | `co2_relax.in` + pseudopotentials (C, O, N, H PAW) + `run_qe.sh` (energy in Ry and eV, final coordinates, bonds, angles). CO2: C–O 1.175 Å, 180°, ~20 s |
| `EXAM_BRIEF.md` | brief for Claude Code if AI is allowed. Start Claude in a folder with the kit's settings (`.claude/settings.json` sets the freeze fix for its Bash tool): `mkdir -p ~/partB && cp -r $AMSKIT/.claude ~/partB/ && cd ~/partB && claude` |

## A Part B run in 6 commands (CNT + gas example; change the numbers to the question's)
```
cp -r ~/amskit/kit/lammps/cnt_gas ~/partB && cd ~/partB
nano run.sh packmol.inp in.cnt_gas        # (n,m), length, counts, box, pair_coeff/bond_coeff from the question
bash run.sh 4                             # build, pack, data file, run, plots
# read: atom types line printed by xyz2lammps -> matches pair_coeff? ; thermo_Temp.png flat? ; rdf.png ; msd.png
```
Units: `real` = Å, fs, kcal/mol, atm. Bond: LAMMPS K = k_b/2; 1 N/cm = 143.93 kcal mol⁻¹ Å⁻². LJ mixing: `pair_modify mix arithmetic`.

## Leaving
`/logout` in Claude Code (if used), then `bash ~/amskit/cleanup.sh` (asks first), sign out of the browser.
