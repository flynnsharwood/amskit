#!/usr/bin/env bash
# amskit, SYSTEM-WIDE setup from the ADMIN account, so that every normal account (the exam one) has the fixes,
# the programs and the files, without internet and without doing anything at exam time.
#   curl -fsSL https://is.gd/amskit26a | sudo bash               everything below
#   sudo bash admin_setup.sh --no-apt                             skip apt (no package installs)
#   sudo bash admin_setup.sh --ai                                 also Claude Code for all users (/usr/local/bin/claude)
#   sudo AMSKIT_PW=... bash admin_setup.sh                       password without a prompt
#   sudo bash admin_setup.sh --undo                               remove everything this script added (after the exam)
# Then log in to the normal account, open a terminal:  amscheck      (= bash /opt/amskit/tools.sh)
#
# What it does
#  1 apt: install only the missing ones of lammps, packmol, quantum-espresso, openmpi, python3 numpy/scipy/matplotlib,
#    avogadro, pdf viewer; nothing is upgraded or removed.
#  2 /etc/environment (read at every login, GUI too) + /etc/profile.d/amskit.sh:
#      HWLOC_COMPONENTS=-gl   (lmp / mpirun / gmx mdrun freeze at start on these PCs: hwloc OpenGL plugin, found 13 Dec)
#      OMP_NUM_THREADS=1      (pw.x MPI x OpenMP oversubscription)
#      AMSKIT=/opt/amskit  MAMBA_ROOT_PREFIX=/opt/amskit/mamba
#  3 kit + decrypted content in /opt/amskit (read-only for users; copy a template to your home to run it).
#  4 if the apt lmp lacks shake / gcmc / coul/long, or VMD / packmol / pw.x are still missing: micromamba envs in
#    /opt/amskit/mamba (conda-forge), readable by all.
#  5 commands in /usr/local/bin: amslmp, amscheck, vmdsw, chiraltube, partb, (vmd, packmol, pw.x from the envs if the system has none).
#  6 snap LibreOffice / Firefox: allow pen drives (removable-media).
#  7 runs the check as a normal user.
set -uo pipefail
[ "$(id -u)" = 0 ] || { echo "run with sudo:  sudo bash $0 $*"; exit 1; }
REPO=flynnsharwood/amskit; O=/opt/amskit; M=$O/mamba
has() { for a in "${ARGS[@]}"; do [ "$a" = "$1" ] && return 0; done; return 1; }
ARGS=("$@")
get() { if command -v curl >/dev/null; then curl -fsSL "$1"; else wget -qO- "$1"; fi; }
export HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1

if has --undo; then
  sed -i '/^# amskit begin$/,/^# amskit end$/d' /etc/environment; rm -f /etc/profile.d/amskit.sh; sed -i '/# amskit$/d' /etc/bash.bashrc
  for c in amslmp amscheck vmdsw chiraltube partb vmd packmol pw.x; do f=/usr/local/bin/$c
    { [ -L "$f" ] && readlink "$f" | grep -q "^$O"; } || grep -qs amskit "$f" && rm -f "$f"; done
  [ -f /etc/claude-code/.amskit ] && rm -f /etc/claude-code/managed-settings.json /etc/claude-code/.amskit
  [ -f /usr/local/bin/claude.amskit ] && rm -f /usr/local/bin/claude /usr/local/bin/claude.amskit
  rm -rf "$O"; echo "removed /opt/amskit, /etc/profile.d/amskit.sh, amskit lines in /etc/environment, links in /usr/local/bin."
  echo "apt packages were left installed (harmless). Remove ~/.claude* in the user accounts yourself if Claude Code was used."
  exit 0
fi

echo "== 1/7 apt (only missing packages)"
if ! has --no-apt && command -v apt-get >/dev/null; then
  pk=()
  command -v lmp >/dev/null || pk+=(lammps)
  command -v packmol >/dev/null || pk+=(packmol)
  command -v pw.x >/dev/null || pk+=(quantum-espresso)
  command -v mpirun >/dev/null || pk+=(openmpi-bin)
  python3 -c 'import numpy' 2>/dev/null || pk+=(python3-numpy)
  python3 -c 'import scipy' 2>/dev/null || pk+=(python3-scipy)
  python3 -c 'import matplotlib' 2>/dev/null || pk+=(python3-matplotlib)
  command -v avogadro2 >/dev/null || command -v avogadro >/dev/null || pk+=(avogadro)
  command -v evince >/dev/null || command -v okular >/dev/null || command -v xdg-open >/dev/null || pk+=(evince)
  command -v pdftotext >/dev/null || pk+=(poppler-utils)
  if [ ${#pk[@]} -gt 0 ]; then
    echo "   installing: ${pk[*]}"; apt-get update -qq || true
    for p in "${pk[@]}"; do DEBIAN_FRONTEND=noninteractive apt-get install -y -qq "$p" >/dev/null 2>&1 && echo "   + $p" || echo "   !! $p not installed (not in the archive?)"; done
  else echo "   nothing missing"; fi
else echo "   skipped"; fi

echo "== 2/7 system-wide environment"
touch /etc/environment
e=$(sed '/^# amskit begin$/,/^# amskit end$/d' /etc/environment); printf '%s\n' "$e" | sed '/^$/d' > /etc/environment
printf '%s\n' '# amskit begin' 'HWLOC_COMPONENTS=-gl' 'OMP_NUM_THREADS=1' "AMSKIT=$O" "MAMBA_ROOT_PREFIX=$M" '# amskit end' >> /etc/environment
cat > /etc/profile.d/amskit.sh <<EOF
# amskit (admin_setup.sh): lmp / mpirun freeze fix, one OpenMP thread for pw.x, kit location
export HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1 AMSKIT=$O MAMBA_ROOT_PREFIX=$M
EOF
grep -q 'profile.d/amskit.sh' /etc/bash.bashrc 2>/dev/null || sed -i '1i [ -r /etc/profile.d/amskit.sh ] \&\& . /etc/profile.d/amskit.sh  # amskit' /etc/bash.bashrc 2>/dev/null || echo '[ -r /etc/profile.d/amskit.sh ] && . /etc/profile.d/amskit.sh  # amskit' >> /etc/bash.bashrc
grep -E '^(HWLOC_COMPONENTS|OMP_NUM_THREADS|AMSKIT|MAMBA_ROOT_PREFIX)=' /etc/environment | sed 's/^/   /'

echo "== 3/7 kit + content -> $O"
mkdir -p "$O"
get "https://github.com/$REPO/archive/refs/heads/main.tar.gz" | tar xz --no-same-owner --strip-components=1 -C "$O" || { echo "kit download failed: internet?"; exit 1; }
if [ ! -f "$O/content/00_INDEX.pdf" ]; then
  T=$(mktemp -d)
  for p in aa ab ac ad ae af; do get "https://github.com/$REPO/releases/download/content/content.tar.enc.$p" > "$T/$p" 2>/dev/null || { rm -f "$T/$p"; break; }; done
  n=$(ls "$T" | wc -l); echo "   downloaded $n parts, $(du -sh "$T" | cut -f1)"
  if [ "$n" -gt 0 ]; then
    for try in 1 2 3; do
      PW=${AMSKIT_PW:-}; [ -z "$PW" ] && { read -r -s -p "   content password: " PW </dev/tty; echo; }
      if cat "$T"/a? | openssl enc -d -aes-256-cbc -pbkdf2 -pass "pass:$PW" 2>/dev/null | tar x --no-same-owner -C "$O"; then rm -rf "$O/content/slides" "$O/content/example_files" "$O/content/own_files" "$O/content/my_notes" "$O/content/study_pdfs"; echo "   content unpacked ($O/content/00_INDEX.pdf)"; break; fi
      echo "   wrong password (or broken download)"; unset AMSKIT_PW; done
  else echo "   !! content download failed: copy it from the pen drive"; fi
  rm -rf "$T"
else echo "   content already there"; fi
chmod -R a+rX "$O"; chmod a+x "$O"/bin/* "$O"/*.sh

echo "== 4/7 conda envs for what is still missing"
need=()
h=$(timeout 10 lmp -h </dev/null 2>/dev/null)
for s in shake gcmc coul/long pppm; do grep -qw -- "$s" <<<"$h" || { need+=(lammps); break; }; done
command -v packmol >/dev/null || need+=(lammps)
command -v pw.x >/dev/null || need+=(qe)
command -v vmd >/dev/null || need+=(vmd)
need=($(printf '%s\n' "${need[@]}" | sort -u))
if [ ${#need[@]} -gt 0 ]; then
  [ -x "$O/bin/micromamba" ] || get https://micro.mamba.pm/api/micromamba/linux-64/latest | tar xj -C "$O" bin/micromamba
  export MAMBA_ROOT_PREFIX=$M
  for n in "${need[@]}"; do
    [ -d "$M/envs/$n" ] && { echo "   have env $n"; continue; }
    case $n in lammps) p="lammps packmol numpy matplotlib openmpi";; qe) p="qe";; vmd) p="vmd";; esac
    echo "   env $n: $p (a few minutes)"; "$O/bin/micromamba" create -y -q -r "$M" -n "$n" -c conda-forge $p >/dev/null 2>&1 && echo "   + $n" || echo "   !! env $n failed"
  done
  chmod -R a+rX "$M"
else echo "   nothing missing (system lmp has shake, gcmc, coul/long, pppm)"; fi

echo "== 5/7 commands in /usr/local/bin"
ln -sf "$O/bin/amslmp" /usr/local/bin/amslmp
ln -sf "$O/bin/chiraltube" /usr/local/bin/chiraltube
ln -sf "$O/bin/partb" /usr/local/bin/partb
printf '#!/bin/sh\n# amskit\nexec bash %s/tools.sh "$@"\n' "$O" > /usr/local/bin/amscheck
printf '#!/bin/sh\n# amskit: VMD with software OpenGL (black window / crash on Intel graphics)\nLIBGL_ALWAYS_SOFTWARE=1 exec vmd "$@"\n' > /usr/local/bin/vmdsw
chmod 755 /usr/local/bin/amscheck /usr/local/bin/vmdsw
for c in "vmd vmd" "packmol lammps" "pw.x qe"; do set -- $c
  command -v "$1" >/dev/null || { [ -x "$M/envs/$2/bin/$1" ] && ln -sf "$M/envs/$2/bin/$1" "/usr/local/bin/$1" && echo "   linked $1 from env $2"; }
done

# Claude Code's Bash tool does not read ~/.bashrc and may start before /etc/environment applies: give it the env directly
mkdir -p /etc/claude-code
if [ ! -f /etc/claude-code/managed-settings.json ]; then
  printf '{\n  "env": {"HWLOC_COMPONENTS": "-gl", "OMP_NUM_THREADS": "1", "AMSKIT": "%s", "MAMBA_ROOT_PREFIX": "%s"}\n}\n' "$O" "$M" > /etc/claude-code/managed-settings.json
  touch /etc/claude-code/.amskit; echo "   /etc/claude-code/managed-settings.json (env for Claude Code, all users)"
fi
echo "== 6/7 snap apps may read pen drives"
if command -v snap >/dev/null; then for s in libreoffice firefox; do snap list "$s" >/dev/null 2>&1 && snap connect "$s:removable-media" 2>/dev/null && echo "   $s: removable-media connected"; done; fi

if has --ai; then
  echo "== Claude Code for all users"
  get https://claude.ai/install.sh | bash >/dev/null 2>&1
  b=$(readlink -f "$HOME/.local/bin/claude" 2>/dev/null)
  [ -n "$b" ] && [ -x "$b" ] && install -m 755 "$b" /usr/local/bin/claude && touch /usr/local/bin/claude.amskit && echo "   /usr/local/bin/claude (each user logs in once with /login)" || echo "   !! Claude Code did not install"
fi

echo "== 7/7 check as a normal user"
U=$(awk -F: '$3>=1000 && $3<60000 && $7 !~ /nologin|false/ {print $1; exit}' /etc/passwd)
if [ -n "$U" ]; then echo "   (as $U)"; runuser -u "$U" -- bash -lc "env HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1 MAMBA_ROOT_PREFIX=$M AMSKIT=$O bash $O/tools.sh"; else bash "$O/tools.sh"; fi
echo
echo "Done. Log out of admin. In the exam account, open a terminal:  amscheck"
echo "Files: $O/content (slides etc.), templates: cp -r $O/kit/lammps/cnt_gas ~/partB && cd ~/partB && bash run.sh 4"
