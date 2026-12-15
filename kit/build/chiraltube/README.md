# ChiralTube (CNT of any chirality, plain python3, no installs)

Third-party, BSD-3 (LICENSE.txt). github.com/Chema-dac/chiraltube. Cite: J. M. de Albornoz-Caratozzolo and F. Cervantes-Sodi, Nanoscale Adv., 2023, DOI 10.1039/D3NA00301A.
It is a standalone script, not an Avogadro extension: build the xyz here, then File > Open it in Avogadro / VMD.

    C=$AMSKIT/kit/build/chiraltube/graphene_a2.46.in        # a = 2.46 A, C-C 1.42 A (the repo's own cell uses a = 2.494, C-C 1.44)
    chiraltube $C cnt44.xyz -indexn4m4 -r19                   # (4,4), 20 repeat units, about 49 A
    head -2 cnt44.xyz                                         # line 1 = atom count, line 2 = n,m, length z, radius r, T(x,y)
    head -n $(( $(head -1 cnt44.xyz) + 2 )) cnt44.xyz > cnt.xyz   # strip the trailing "alat/supercell" lines -> plain xyz

## Parameters
| Item | Meaning |
|---|---|
| input cell | 2D unit cell to roll up (QE-style .in or special .xyz; cartesian, Angstrom). Graphene: 2 C, a1, a2 at 120 deg |
| (n,m) `-indexn<n>m<m>` | chiral indices; C_h = n a1 + m a2 = circumference. d = a sqrt(n^2+nm+m^2)/pi ((4,4): 5.42 A). n=m armchair (metallic), m=0 zigzag, else chiral; angle theta = atan(sqrt3 m/(2n+m)), 0-30 deg. Without the option it asks for n and m |
| T(x,y) | translation vector: shortest lattice vector perpendicular to C_h = one repeat unit along the axis. Found automatically. Graphene: abs(T) = sqrt3 abs(C_h)/d_R, d_R = gcd(2m+n, 2n+m); atoms per unit = 4(n^2+nm+m^2)/d_R. (4,4): 2.46 A, 16 atoms; (n,0): 4.26 A |
| `-r<k>` | add k copies along z, so the tube is (k+1) units long. Length L: k = round(L/abs(T)) - 1. (4,4) about 49 A: `-r19` |
| `-E<x>` | tolerance for the integer (x,y) search (default 0.025). Raise only on "No integer solutions" |
| `-diameter` / `-radius` | list (n,m) giving a target size, then stop; `-setrad` builds from a radius |
| `-nr` / `-mw` | nanoribbon instead of tube / multi-walled (asks for layers) |
| `-p` / `-o` | print the cell it read / print the T solutions, then stop |
| `-VASPin` / `-VASPout` | POSCAR in / out |

Output: tube axis = z. The trailing "supercell" box (2r x 2r x L) is NOT a simulation box (no room for gas): make your own box.
Check where the tube axis is before writing the packmol `outside cylinder` line:
    awk 'NR>2{x+=$2;y+=$3;n++} END{print "axis at", x/n, y/n}' cnt.xyz
Tested 16 Dec: (4,4) -r19 -> 320 C, r 2.713 A (d 5.43), axis at x=y=0, z 0 to 47.97 (period 49.2), C-C 1.40-1.42 A, 304 atoms with 3 neighbours + 16 open-end atoms with 2. Same tube as build_cnt.py, so the cnt_gas template (box -23..23) fits it.
Fallback (tested): `python3 $AMSKIT/kit/build/build_cnt.py 4 4 49 cnt.xyz` (320 C, d 5.424 A).
