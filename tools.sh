#!/usr/bin/env bash
# What can this PC run? Each program is really started, with a time limit, so this cannot hang. About 20 s.
export HWLOC_COMPONENTS=-gl OMP_NUM_THREADS=1 PATH="$HOME/amskit/bin:$HOME/.local/bin:$PATH" MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
K="$(cd "$(dirname "$0")" && pwd)"; row() { printf '%-14s %s\n' "$1" "$2"; }
envbin() { for r in "$MAMBA_ROOT_PREFIX" /opt/amskit/mamba; do [ -x "$r/envs/$1/bin/$2" ] && { echo "$r/envs/$1/bin/$2"; return 0; }; done; return 1; }
where() { command -v "$1" 2>/dev/null || envbin "$2" "$1"; }
row "HWLOC fix" "$(grep -qs 'HWLOC_COMPONENTS=-gl' /etc/environment && echo "OK   system-wide (/etc/environment)" || { grep -qs 'HWLOC_COMPONENTS=-gl' "$HOME/.bashrc" && echo "OK   in ~/.bashrc"; } || echo "NOT set (admin: sudo bash admin_setup.sh; or user: bash fix.sh), set for this check only")"
T=$(mktemp -d); cd "$T" || exit 1
# LAMMPS: real 100-step LJ run + packages
L=$(where lmp lammps)
if [ -n "$L" ]; then
  printf '%s\n' 'units lj' 'lattice fcc 0.8442' 'region b block 0 4 0 4 0 4' 'create_box 1 b' 'create_atoms 1 box' 'mass 1 1' \
   'pair_style lj/cut 2.5' 'pair_coeff 1 1 1 1' 'velocity all create 1 1' 'fix 1 all nve' 'run 100' > in.t
  timeout 20 "$L" -in in.t </dev/null >l.out 2>&1; rc=$?
  case $rc in 0) row LAMMPS "OK   $L (100 steps ran)";; 124) row LAMMPS "HANGS: HWLOC fix missing? (bash ~/amskit/fix.sh)";; *) row LAMMPS "FAILED exit $rc: $T/l.out";; esac
  h=$(timeout 10 "$L" -h </dev/null 2>/dev/null); miss=""
  for s in harmonic "lj/cut/coul/long" pppm shake rigid gcmc msd rdf; do grep -qw -- "$s" <<<"$h" || miss="$miss $s"; done
  [ -z "$miss" ] && row "  packages" "OK   bonds, coul/long+pppm, shake, rigid, gcmc" || row "  packages" "MISSING:$miss  -> use 'amslmp' (needs env lammps: admin_setup.sh or install.sh --tools)"
else row LAMMPS "MISSING (bash ~/amskit/install.sh --tools)"; fi
timeout 40 "$K/bin/amslmp" -np 2 -in in.t </dev/null >m.out 2>&1 && row "amslmp -np 2" "OK   $("$K/bin/amslmp" --which | tr '\n' ' ')(use -np <= $(lscpu -p=core 2>/dev/null | grep -v '#' | sort -u | wc -l) physical cores)" || row "amslmp -np 2" "FAILED: $T/m.out (run serial: amslmp -in ...)"
E=$(envbin lammps lmp); [ -n "$E" ] && [ "$E" != "$L" ] && row "  env lammps" "OK   $E (amslmp uses it if the system lmp lacks packages)"
P=$(where packmol lammps); [ -n "$P" ] && { cp "$K/kit/lammps/water_spce/packmol.inp" .; python3 "$K/kit/build/make_molecule.py" H2O h2o.xyz >/dev/null 2>&1; timeout 30 "$P" < packmol.inp >p.out 2>&1 && [ -s system.xyz ] && row packmol "OK   $P" || row packmol "FAILED: $T/p.out"; } || row packmol "MISSING (install.sh --tools)"
Q=$(where pw.x qe); if [ -n "$Q" ]; then row "QE pw.x" "OK   $Q"; else row "QE pw.x" "MISSING (install.sh --tools)"; fi
V=$(where vmd vmd); if [ -n "$V" ]; then echo 'puts "VMDOK"; quit' > v.tcl; timeout 30 "$V" -dispdev text -e v.tcl </dev/null 2>&1 | grep -q VMDOK && row VMD "OK   $V (text mode works; GUI: just 'vmd')" || row VMD "FOUND but text mode failed"; else row VMD "MISSING (install.sh --tools); not needed: kit/build/xyz2lammps.py replaces TopoTools"; fi
[ -f "$K/kit/build/chiraltube/chiraltube.py" ] && { timeout 60 python3 "$K/kit/build/chiraltube/chiraltube.py" "$K/kit/build/chiraltube/graphene_a2.46.in" ct.xyz -indexn4m4 -r19 </dev/null >ct.out 2>&1; [ -s ct.xyz ] && row chiraltube "OK   (4,4) x20: $(head -1 ct.xyz) atoms ($(sed -n 2p ct.xyz | cut -c1-60))" || row chiraltube "FAILED: $T/ct.out (fallback: kit/build/build_cnt.py 4 4 49)"; } || row chiraltube "missing (update kit, or copy tools_chiraltube from the pen drive)"
python3 -c 'import numpy, matplotlib' 2>/dev/null && row python3 "OK   numpy + matplotlib" || row python3 "MISSING numpy/matplotlib: python3 -m pip install --user numpy matplotlib  (or install.sh --tools)"
for a in avogadro2 avogadro libreoffice soffice evince okular xdg-open code; do command -v $a >/dev/null && found="$found $a"; done; row "apps" "${found:-none found}"
row "content" "$( [ -f "$K/content/00_INDEX.pdf" ] && echo "OK   $K/content ($(find "$K/content" -type f | wc -l) files)" || echo "NOT unpacked: bash ~/amskit/install.sh --content")"
row "CPU / disk" "$(nproc --all) threads, $(df -h "$HOME" | awk 'NR==2{print $4}') free"
cd /; rm -rf "$T"
