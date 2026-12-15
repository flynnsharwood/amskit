#!/usr/bin/env bash
# Lab-PC fixes, no internet and no admin needed. Safe to run twice. Then open a NEW terminal.
#  1 hwloc OpenGL plugin freezes lmp / gmx mdrun / mpirun at start (0 % CPU, no output)  -> HWLOC_COMPONENTS=-gl
#  2 pw.x with MPI + OpenMP oversubscribes the CPU (very slow)                           -> OMP_NUM_THREADS=1
#  3 kit commands (amslmp) on the PATH; micromamba envs visible
#  4 mpirun refuses more ranks than cores / 'not enough slots'                            -> alias with --oversubscribe off, use -np 4
#  5 VMD window black / crashes on Intel graphics                                         -> LIBGL_ALWAYS_SOFTWARE=1 only for vmd (alias vmdsw)
#  6 snap LibreOffice / browsers cannot open files on a pen drive (/media)                -> copies the open-book folder to ~/amskit_files
B="$HOME/.bashrc"; touch "$B"
# at the TOP: Ubuntu's ~/.bashrc returns early for non-interactive shells (Claude Code's Bash tool), so an appended block is never read
grep -q '# amskit env' "$B" || { t=$(mktemp); cat - "$B" > "$t" <<'EOT'
# amskit env
export HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1
export PATH="$HOME/amskit/bin:$HOME/.local/bin:$PATH" MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}" AMSKIT="${AMSKIT:-$HOME/amskit}"
command -v micromamba >/dev/null && eval "$(micromamba shell hook -s bash)"
alias vmdsw='LIBGL_ALWAYS_SOFTWARE=1 vmd'
# amskit env end
EOT
cat "$t" > "$B"; rm -f "$t"; }
echo "~/.bashrc: amskit env present"
for d in /media/$USER/* /run/media/$USER/*; do
  [ -d "$d/exam_open_book" ] && { mkdir -p "$HOME/amskit_files"; cp -rn "$d/exam_open_book/." "$HOME/amskit_files/"; echo "copied $d/exam_open_book -> ~/amskit_files"; }
done
echo "Open a NEW terminal, then: bash ~/amskit/tools.sh"
