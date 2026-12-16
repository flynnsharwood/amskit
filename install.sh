#!/usr/bin/env bash
# AMS exam kit (CHE F497). Linux / WSL, no admin rights. Safe to run twice.
#   curl -fsSL https://is.gd/amskit26 | bash                    kit + fixes + content (asks for the content password)
#   curl -fsSL https://is.gd/amskit26 | bash -s -- --tools      + LAMMPS (all packages) / packmol / QE / VMD via micromamba, only if missing
#   curl -fsSL https://is.gd/amskit26 | bash -s -- --ai         + Claude Code (only if the IC allows AI)
#   bash ~/amskit/install.sh --content                          content only (again)
set -uo pipefail
export HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1
REPO=flynnsharwood/amskit; D="$HOME/amskit"; BIN="$HOME/.local/bin"; mkdir -p "$BIN" "$D"; export PATH="$D/bin:$BIN:$PATH"
get() { if command -v curl >/dev/null; then curl -fsSL "$1"; else wget -qO- "$1"; fi; }
has() { for a in "${ARGS[@]}"; do [ "$a" = "$1" ] && return 0; done; return 1; }
ARGS=("$@")
if ! has --content; then
  echo "== kit -> $D"
  get "https://github.com/$REPO/archive/refs/heads/main.tar.gz" | tar xz --strip-components=1 -C "$D" || { echo "download failed: internet on?"; exit 1; }
  chmod +x "$D"/bin/* "$D"/*.sh "$D"/kit/*/*/run.sh 2>/dev/null
  bash "$D/fix.sh" >/dev/null && echo "== fixes in ~/.bashrc (HWLOC, OMP threads, PATH)"
fi
if [ ! -f "$D/content/00_INDEX.pdf" ] || has --content; then
  echo "== content (slides, example files, own files, notes): encrypted download"
  T=$(mktemp -d)
  for p in aa ab ac ad ae af; do get "https://github.com/$REPO/releases/download/content/content.tar.enc.$p" > "$T/$p" 2>/dev/null || { rm -f "$T/$p"; break; }; done
  if ls "$T"/a? >/dev/null 2>&1; then
    for try in 1 2 3; do
      read -r -s -p "content password: " PW </dev/tty; echo
      cat "$T"/a? | openssl enc -d -aes-256-cbc -pbkdf2 -pass "pass:$PW" 2>/dev/null | tar x -C "$D" 2>/dev/null && { rm -rf "$D/content/slides" "$D/content/example_files" "$D/content/own_files" "$D/content/my_notes" "$D/content/study_pdfs"; echo "   unpacked -> $D/content (open $D/content/00_INDEX.pdf)"; break; }
      echo "   wrong password"; done
  else echo "!! content download failed (use the pen drive copy)"; fi
  rm -rf "$T"
fi
if has --tools; then
  need=()
  h=$(timeout 10 lmp -h </dev/null 2>/dev/null); { grep -qw shake <<<"$h" && grep -qw gcmc <<<"$h"; } || need+=(lammps)
  command -v packmol >/dev/null || need+=(lammps); command -v pw.x >/dev/null || need+=(qe); command -v vmd >/dev/null || need+=(vmd)
  python3 -c 'import numpy, matplotlib' 2>/dev/null || need+=(lammps)
  need=($(printf '%s\n' "${need[@]}" | sort -u))
  if [ ${#need[@]} -gt 0 ]; then
    command -v micromamba >/dev/null || get https://micro.mamba.pm/api/micromamba/linux-64/latest | tar xj -C "$HOME/.local" bin/micromamba
    export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
    for n in "${need[@]}"; do
      [ -d "$MAMBA_ROOT_PREFIX/envs/$n" ] && { echo "have env $n"; continue; }
      case $n in lammps) p="lammps packmol numpy matplotlib openmpi";; qe) p="qe";; vmd) p="vmd";; esac
      echo "== micromamba env $n ($p)"; micromamba create -y -q -n "$n" -c conda-forge $p || echo "!! $n failed"
    done
  else echo "== tools: nothing missing"; fi
fi
if has --ai; then echo "== Claude Code"; command -v claude >/dev/null || get https://claude.ai/install.sh | bash || echo "!! Claude Code did not install"; fi
echo "== check"; bash "$D/tools.sh"
echo; echo "Open a NEW terminal. Start with: cat ~/amskit/README.md"
has --ai && echo "AI: cd ~/amskit && claude   then say: read EXAM_BRIEF.md, then run tools.sh"
