#!/usr/bin/env python3
"""partb.py: offline step-by-step guide for the AMS Part B (open book) MD question. No internet, no AI.

    python3 partb.py            menu
    python3 partb.py md         build + run an MD system (gas on a CNT/surface, liquid, mixture, layers)
    python3 partb.py calc       calculators (mixing, N/cm -> K, box size, r_min, D, CNT, Metropolis, units)
    python3 partb.py other      GCMC / Monte Carlo / DFT (QE) / LJ argon / SPC/E water: where to start
    python3 partb.py edit FOLDER   change some saved answers (pick by number), then rerun with the rest as saved
    python3 partb.py --config FOLDER/partb.json   rerun a saved setup without questions (edit the json first)

Every answer is saved in FOLDER/partb.json; run again with the same folder and Enter keeps the old value.
Writes FOLDER/: packmol.inp, system.xyz, system.data, in.md, log.lammps, *.png, ANSWERS.md (number table,
parameter tables with the working, box calculation, results, draft comments, limitations, zip command).
Units: LAMMPS 'real' (A, fs, kcal/mol, K, atm). Read ANSWERS.md and write the comments in your own words.
"""
import json, math, os, re, shutil, subprocess, sys

KIT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
B, AN = os.path.join(KIT, "kit", "build"), os.path.join(KIT, "kit", "analysis")
AMSLMP = os.path.join(KIT, "bin", "amslmp")
KB_KCAL = 0.0019872043          # kcal/mol/K
NA = 6.02214076e23
MASS = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "Ar": 39.948, "S": 32.06, "Si": 28.085, "F": 18.998,
        "Cl": 35.45, "Na": 22.990, "He": 4.0026, "Ne": 20.180, "Kr": 83.798, "Xe": 131.29, "P": 30.974}
BUILTIN = ["O2", "N2", "H2", "CO", "CO2", "H2O", "CH4", "Ar"]
CFG, AUTO = {}, False

# ----------------------------------------------------------------------------------------------------- helpers
def hr(t=""): print("\n" + "=" * 100 + ("\n" + t if t else ""))
def note(t): print("   > " + t)

def ask(key, prompt, default=None, kind=str, choices=None):
    """Ask once; remember in CFG[key]. Enter keeps the saved/default value."""
    saved = key in CFG
    if saved: default = CFG[key]
    if (AUTO == "all" and default is not None) or (AUTO == "saved" and saved):
        CFG[key] = default; return default
    while True:
        d = f" [{default}]" if default not in (None, "") else ""
        c = f" ({' | '.join(choices)})" if choices else ""
        try: s = input(f"?  {prompt}{c}{d}: ").strip()
        except EOFError: s = ""
        if s == "" and default is not None: s = default
        if s == "" : print("   needs a value"); continue
        if choices and str(s) not in choices: print("   choose one of", choices); continue
        try:
            v = kind(s) if not isinstance(s, kind) else s
        except ValueError: print("   not a valid", kind.__name__); continue
        CFG[key] = v; return v

def ask_row(spec, prompt):
    """Several answers on ONE line, separated by spaces. spec = [(key, label, default, kind, choices)].
    Enter = keep all [shown] values; '-' keeps one; fewer values = the rest kept. Quote a path with spaces."""
    import shlex
    vals = []
    for key, lab, d, kind, ch in spec:
        vals.append(CFG[key] if key in CFG else d)
    if (AUTO == "all" and None not in vals) or (AUTO == "saved" and all(k in CFG for k, *_ in spec)):
        for (key, *_), v in zip(spec, vals): CFG[key] = v
        return vals
    labels = "  ".join(f"{lab}" + (f"({' | '.join(ch)})" if ch else "") for _, lab, _, _, ch in spec)
    shown = " ".join("?" if v is None else str(v) for v in vals)
    while True:
        print(f"?  {prompt}\n     enter: {labels}")
        try: raw = input(f"     [{shown}]: ").strip()
        except EOFError: raw = ""
        try: toks = shlex.split(raw)
        except ValueError: toks = raw.split()
        out, bad = [], None
        for i, (key, lab, d, kind, ch) in enumerate(spec):
            t = toks[i] if i < len(toks) and toks[i] != "-" else None
            v = vals[i] if t is None else t
            if v is None: bad = f"{lab} needs a value"; break
            try: v = kind(v)
            except ValueError: bad = f"{lab}: '{v}' is not a {kind.__name__}"; break
            if ch and str(v) not in ch: bad = f"{lab}: choose {'/'.join(ch)}"; break
            out.append(v)
        if bad: print("   " + bad + ": type the whole row again"); continue
        if len(toks) > len(spec): print(f"   note: extra values ignored: {toks[len(spec):]}")
        for (key, *_), v in zip(spec, out): CFG[key] = v
        return out

def yes(key, prompt, default="y"):
    return ask(key, prompt, default, str, ["y", "n"]) == "y"

def run(cmd, cwd, log=None, show=True):
    r = subprocess.run(cmd, cwd=cwd, shell=True, capture_output=True, text=True, env=dict(os.environ, HWLOC_COMPONENTS="-gl", OMP_NUM_THREADS="1"))
    out = r.stdout + r.stderr
    if log: open(os.path.join(cwd, log), "w").write(out)
    if show and out.strip(): print("\n".join("   | " + l for l in out.strip().splitlines()[-12:]))
    return r.returncode, out

def read_xyz(p):
    L = open(p).read().split("\n"); n = int(L[0].split()[0]); at = []
    for l in L[2:2 + n]:
        s = l.split(); e = s[0]; e = e[0].upper() + e[1:].lower(); at.append((e, float(s[1]), float(s[2]), float(s[3])))
    return at, L[1]

def write_xyz(p, at, title="x"):
    with open(p, "w") as f:
        f.write(f"{len(at)}\n{title}\n")
        for e, x, y, z in at: f.write(f"{e} {x:.4f} {y:.4f} {z:.4f}\n")

def eps_conv(v, u):
    return {"kcal/mol": v, "kJ/mol": v / 4.184, "K": v * KB_KCAL, "eV": v * 23.0605}[u]

def k_conv(v, u):
    """bond constant -> kcal/mol/A^2 (textbook k, before /2)"""
    return {"N/cm": v * 143.93, "N/m": v * 1.4393, "kcal/mol/A2": v, "kJ/mol/nm2": v / 4.184 / 100, "kJ/mol/A2": v / 4.184,
            "eV/A2": v * 23.0605}[u]

def n_gas(P_atm, T):    # molecules per A^3, ideal gas
    return P_atm * 101325 / (1.380649e-23 * T) * 1e-30

# ----------------------------------------------------------------------------------------------------- calculators
def calc():
    hr("CALCULATORS (q = back)")
    while True:
        print("\n 1 Lorentz-Berthelot mixing + r_min   2 bond k -> LAMMPS K   3 box for a gas (P, T, N)   4 box for a liquid (density)\n"
              " 5 pressure of N molecules in V      6 D from MSD slope     7 CNT (n,m) diameter        8 Metropolis acceptance\n"
              " 9 epsilon units                     10 degrees of freedom  q back")
        c = input("?  choice: ").strip()
        try:
            if c == "1":
                s1, e1, s2, e2 = [float(x) for x in input("?  sigma1 eps1 sigma2 eps2 (A, kcal/mol): ").split()]
                s, e = (s1 + s2) / 2, math.sqrt(e1 * e2)
                print(f"   sigma12 = ({s1}+{s2})/2 = {s:.4f} A ; eps12 = sqrt({e1}x{e2}) = {e:.5f} kcal/mol ; r_min = 2^(1/6) sigma = {2**(1/6)*s:.3f} A")
                print(f"   eps12/kT at 298 K = {e/(KB_KCAL*298):.3f}  (<<1: weak adsorption)")
            elif c == "2":
                v = float(input("?  k value: ")); u = input("?  unit (N/cm, N/m, kcal/mol/A2, kJ/mol/nm2, kJ/mol/A2, eV/A2): ").strip()
                k = k_conv(v, u); print(f"   k = {k:.2f} kcal/mol/A^2 (textbook E = 1/2 k dr^2) -> LAMMPS bond_coeff K = k/2 = {k/2:.2f}")
                if u == "N/cm": print(f"   working: {v} N/cm x 143.93 = {k:.1f}; /2 = {k/2:.1f}   (1 N/cm = 1e-18 J/A^2 x NA / 4184)")
            elif c == "3":
                P, T, N = [float(x) for x in input("?  P(atm) T(K) N(molecules): ").split()]
                n = n_gas(P, T); V = N / n
                print(f"   n = P/kT = {n:.4e} /A^3 ; V = N/n = {V:.4e} A^3 ; cube side {V**(1/3):.2f} A ; with 30x30: z = {V/900:.1f} A ; with 60x60: z = {V/3600:.1f} A")
            elif c == "4":
                parts = input("?  per component 'count M(g/mol)' separated by commas, e.g. '400 18.015, 100 142.28': ").split(",")
                rho = float(input("?  density g/cm^3: "))
                m = sum(float(p.split()[0]) * float(p.split()[1]) for p in parts); V = m / (0.60221 * rho)
                print(f"   V = sum(N M)/(0.6022 rho) = {m:.1f}/(0.6022 x {rho}) = {V:.1f} A^3 ; cube side {V**(1/3):.2f} A")
            elif c == "5":
                N, V, T = [float(x) for x in input("?  N V(A^3) T(K): ").split()]
                print(f"   P = N kT / V = {N/V/n_gas(1,T):.1f} atm (ideal gas)")
            elif c == "6":
                v = float(input("?  slope in A^2/ps: ")); D = v / 6
                print(f"   D = slope/6 = {D:.4f} A^2/ps = {D*1e-4:.3e} cm^2/s = {D*1e-8:.3e} m^2/s (3D Einstein)")
            elif c == "7":
                n, m = [int(x) for x in input("?  n m: ").split()]
                d = 2.46 / math.pi * math.sqrt(n * n + n * m + m * m)
                kind = "armchair" if n == m else ("zigzag" if m == 0 else "chiral")
                print(f"   d = a/pi sqrt(n^2+nm+m^2) = 2.46/pi x {math.sqrt(n*n+n*m+m*m):.3f} = {d:.3f} A ({kind}); free diameter ~ d - sigma_C(3.4) = {d-3.4:.2f} A")
            elif c == "8":
                dU, T, xi = [float(x) for x in input("?  dU(kcal/mol) T(K) xi: ").split()]
                p = min(1.0, math.exp(-dU / (KB_KCAL * T)))
                print(f"   acc = min(1, exp(-dU/kT)) = {p:.4f} ; xi = {xi} -> {'ACCEPT' if xi < p else 'REJECT (count the old state again)'}")
            elif c == "9":
                v = float(input("?  value: ")); u = input("?  unit (kJ/mol, K, eV): ").strip()
                print(f"   = {eps_conv(v, u):.5f} kcal/mol")
            elif c == "10":
                N = int(input("?  atoms: ")); print(f"   3N - 3 = {3*N-3} (momentum removed); each rigid constraint removes 1 more")
            elif c in ("q", ""): return
        except Exception as ex: print("   input error:", ex)

# ----------------------------------------------------------------------------------------------------- other tasks
OTHER = {
 "1": ("GCMC adsorption / uptake at fixed mu (muVT)", "lammps/gcmc_water",
       "amslmp -var RH 0.2 -in in.gcmc_water ; also -var start full (desorption branch). <N> vs RH = isotherm. GCMC because N must change."),
 "2": ("Monte Carlo by hand or a small script (pi, integration, importance sampling, Metropolis, probability table)", "mc",
       "python3 mc_examples.py  (read its sections; change the numbers). Metropolis: acc = min(1, exp(-dU/kT)); rejected = old state counted again."),
 "3": ("DFT geometry / energy / bond length with Quantum ESPRESSO", "qe",
       "bash run_qe.sh co2_relax.in ; edit atoms, cell, ecutwfc; converge ecutwfc and k-points; energies in Ry (x13.6057 eV). Own files: content/ (or the pen-drive exam_open_book/) 4_My_own_work/assignment1_QE_CNT_H2/"),
 "4": ("LJ fluid in reduced units (argon), D from MSD, g(r)", "lammps/lj_argon",
       "bash run.sh 4 ; units lj: sigma, epsilon, tau. Argon sigma 3.405 A, eps/k 119.8 K. plot_rdf.py --lj, plot_msd.py --lj"),
 "5": ("Water with charges (SPC/E): density, O-O g(r), D", "lammps/water_spce",
       "bash run.sh 4 ; charges -> lj/cut/coul/long + kspace pppm ; SHAKE keeps water rigid (timestep 2 fs)."),
}
def other():
    hr("OTHER TASK TYPES: copy the template, then follow the note")
    for k, (t, d, _) in OTHER.items(): print(f" {k} {t}   ({d})")
    c = input("?  choice (Enter = back): ").strip()
    if c not in OTHER: return
    t, d, how = OTHER[c]; src = os.path.join(KIT, "kit", d)
    dst = input(f"?  copy {d} to folder [~/partB_{os.path.basename(d)}]: ").strip() or os.path.expanduser(f"~/partB_{os.path.basename(d)}")
    dst = os.path.expanduser(dst)
    if not os.path.exists(dst): shutil.copytree(src, dst)
    print(f"   copied to {dst}\n   HOW: {how}\n   Look-up: content/ (or exam_open_book/) 1_PartB_quick_lookup/PartB_lookup_A4.pdf (sec. 9 DFT, sec. 10 MC)")

# ----------------------------------------------------------------------------------------------------- MD wizard
SKIP_EDIT = {"comps", "keep_comps", "go", "go2"}
BOND_UNITS = ["N/cm", "N/m", "kcal/mol/A2", "kJ/mol/nm2", "kJ/mol/A2", "eV/A2", "LAMMPS-K"]
ANGLE_UNITS = ["kcal/mol/rad2", "kJ/mol/rad2", "LAMMPS-K"]
EDIT_CHOICES = [   # (key pattern, allowed values, hint shown while editing)
    (r"eps_unit$", ["kcal/mol", "kJ/mol", "K", "eV"], "unit of epsilon in the question"),
    (r"sig_unit$", ["A", "nm"], "unit of sigma"),
    (r"(bond_unit|bu_.*)$", BOND_UNITS, "LAMMPS-K = numbers already LAMMPS K (OPLS tables, assignment 2), used as is; any other unit = textbook k, converted and HALVED"),
    (r"(angle_unit|au_.*)$", ANGLE_UNITS, "LAMMPS-K = used as is; the others = textbook k, HALVED"),
    (r"layout$", ["bottom", "tube", "centre", "mixed", "layers"], "with a solid: bottom/tube/centre; without: mixed/layers"),
    (r"boxmode$", ["gas", "liquid", "given"], "gas = ideal gas at P,T; liquid = starting density rho; given = you type the sides"),
    (r"mix$", ["arithmetic", "geometric"], "arithmetic = Lorentz-Berthelot"),
    (r"tstat$", ["nose-hoover", "berendsen"], ""),
    (r"prod_ens$", ["nvt", "npt", "nve"], "production ensemble"),
    (r"(charges|minimize|msd|c\d+_solid)$", ["y", "n"], ""),
    (r"c\d+_src$", ["builtin", "cnt", "file"], "source of this molecule kind"),
    (r"c\d+_name$", None, "builtin names: " + " ".join(BUILTIN)),
]
def edit_info(k):
    for pat, ch, hint in EDIT_CHOICES:
        if re.match(pat, k): return ch, hint
    return None, ""

def flatten_comps():
    """write the molecule list into c<i>_ keys so each can be edited"""
    cs = CFG.get("comps") or []
    if not cs: return
    CFG["ncomp"] = len(cs)
    for i, c in enumerate(cs):
        for k in ("src", "name", "n", "m", "units", "path", "count"):
            if k in c: CFG[f"c{i}_{k}"] = c[k]
        CFG[f"c{i}_solid"] = "y" if c.get("solid") else "n"

def edit_answers(folder):
    """list saved answers, change the chosen ones, then rerun with everything else as saved"""
    flatten_comps()
    while True:
        keys = [k for k in CFG if k not in SKIP_EDIT]
        hr("SAVED ANSWERS (number = edit it; d NUMBER = delete it so it is asked again; Enter = done, rerun)")
        for i, k in enumerate(keys, 1):
            ch, _ = edit_info(k)
            print(f" {i:3d}  {k:16s} = {CFG[k]}" + (f"   ({' | '.join(ch)})" if ch else ""))
        note("c0_, c1_ ... = molecule kinds in order (src, name, count, solid, n, m, units, path); ncomp = number of kinds")
        note("to add a molecule kind: raise ncomp, the new kind's questions are then asked")
        c = input("?  edit which (e.g. '3' or '3 7' or 'd 5'): ").strip()
        if not c: break
        dele = c.startswith("d ")
        for tok in c[2:].split() if dele else c.split():
            k = keys[int(tok) - 1] if tok.isdigit() and 0 < int(tok) <= len(keys) else (tok if tok in CFG else None)
            if k is None: print("   no such entry:", tok); continue
            if dele: del CFG[k]; print(f"   deleted {k} (will be asked)"); continue
            old = CFG[k]; ch, hint = edit_info(k)
            if hint: print("   " + hint)
            if ch: print("   choose: " + " | ".join(ch))
            while True:
                v = input(f"?  {k} [{old}]: ").strip()
                if v == "" or not ch or v in ch: break
                print("   not allowed; choose one of: " + " | ".join(ch))
            if v == "": continue
            try: CFG[k] = type(old)(v) if not isinstance(old, bool) else v
            except ValueError: print("   kept: not a", type(old).__name__); continue
            print(f"   {k}: {old} -> {CFG[k]}")
        if any(re.match(r"c\d+_|ncomp$", k) for k in keys) or any(k not in CFG for k in keys):
            CFG.pop("comps", None); CFG.pop("keep_comps", None)
    json.dump(CFG, open(os.path.join(folder, "partb.json"), "w"), indent=1)

class Tee:
    def __init__(self, path): self.f = open(path, "a"); self.o = sys.__stdout__
    def write(self, t): self.o.write(t); self.f.write(t); self.f.flush()
    def flush(self): self.o.flush(); self.f.flush()

def read_rdf(path):
    """last complete block of a LAMMPS 'fix ave/time ... mode vector' rdf file -> array (index, r, g1, c1, g2, c2, ...)"""
    import numpy as np
    blocks, cur, n = [], [], 0
    for line in open(path):
        if line.startswith("#"): continue
        t = line.split()
        if len(t) == 2: n = int(t[1]); cur = []; continue
        if not t: continue
        cur.append([float(x) for x in t])
        if n and len(cur) == n: blocks.append(cur); cur = []
    if not blocks: raise ValueError("no complete block in rdf.dat")
    return np.array(blocks[-1])

def md(cfgpath=None, folder=None, mode=None):
    global CFG, AUTO
    if cfgpath:
        CFG = json.load(open(cfgpath)); AUTO = "all"; folder = os.path.dirname(os.path.abspath(cfgpath))
    else:
        hr("MD SETUP. Have the question open. Every number goes in once; Enter keeps the value in [brackets].")
        folder = folder or os.path.abspath(os.path.expanduser(input("?  working folder [~/partB]: ").strip() or "~/partB"))
        os.makedirs(folder, exist_ok=True)
        p = os.path.join(folder, "partb.json")
        if os.path.exists(p):
            CFG = json.load(open(p))
            if mode is None:
                print("   saved answers found in this folder:\n    e  = EDIT some answers, then rerun with the rest as saved\n"
                      "    r  = rerun with ALL saved answers (no questions)\n    Enter = go through every question (Enter keeps each)\n    n  = start NEW (forget them)")
                mode = input("?  choice [Enter]: ").strip()
            if mode == "e": edit_answers(folder); AUTO = "saved"
            elif mode == "r": AUTO = "saved"
            elif mode == "n": CFG = {}
            else: note("Enter keeps each old answer")
    os.makedirs(folder, exist_ok=True)
    if not isinstance(sys.stdout, Tee): sys.stdout = Tee(os.path.join(folder, "partb.log"))
    save = lambda: json.dump(CFG, open(os.path.join(folder, "partb.json"), "w"), indent=1)
    W = []   # working lines for ANSWERS.md

    # ---- 1. conditions
    hr("STEP 1  Conditions (write the same table in the answer book)")
    note("P in atm (1 bar = 0.987 atm); timestep 1 fs, 0.5 fs with explicit H; cutoff not given? 10-12 A (>= 2.5 sigma_max), state it")
    T, P, dt, rc = ask_row([("T", "T(K)", 298.0, float, None), ("P", "P(atm)", 1.0, float, None),
                            ("dt", "timestep(fs)", 1.0, float, None), ("rc", "cutoff(A)", 12.0, float, None)], "conditions")
    save()

    # ---- 2. components
    hr("STEP 2  Molecules. One line per kind. Sources: builtin " + "/".join(BUILTIN) + " | cnt | file (your .xyz from Avogadro)")
    note("Order matters: atom TYPES are numbered by first appearance. Put the solid (CNT/surface) first.")
    comps = CFG.get("comps")
    if comps and (AUTO or yes("keep_comps", f"keep the saved molecules {[c['name']+' x'+str(c['count']) for c in comps]}?")):
        pass
    else:
        comps = []
        nk = ask("ncomp", "how many kinds of molecule (incl. a CNT/solid)", 2, int)
        print("   one line per kind:  builtin NAME COUNT    e.g. 'builtin O2 210'   (" + " ".join(BUILTIN) + ")\n"
              "                       cnt N M UNITS         e.g. 'cnt 4 4 1'  (frozen solid, put it FIRST)\n"
              "                       file PATH COUNT [solid]  e.g. 'file ~/ndecane.xyz 100'  (quote a path with spaces)")
        for i in range(nk):
            saved = all(f"c{i}_{k}" in CFG for k in ("src",)) and AUTO == "saved"
            while True:
                src0 = CFG.get(f"c{i}_src")
                if saved: line = None
                else:
                    if src0 == "builtin": dflt = f"builtin {CFG.get(f'c{i}_name')} {CFG.get(f'c{i}_count')}"
                    elif src0 == "cnt": dflt = f"cnt {CFG.get(f'c{i}_n')} {CFG.get(f'c{i}_m')} {CFG.get(f'c{i}_units')}"
                    elif src0 == "file": dflt = f"file '{CFG.get(f'c{i}_path')}' {CFG.get(f'c{i}_count')}" + (" solid" if CFG.get(f"c{i}_solid") == "y" else "")
                    else: dflt = None
                    if AUTO == "all" and dflt: line = dflt
                    else:
                        try: line = input(f"?  kind {i+1}" + (f" [{dflt}]" if dflt else "") + ": ").strip() or dflt
                        except EOFError: line = dflt
                        if not line: print("   needs a line"); continue
                if line is not None:
                    import shlex
                    try:
                        t = shlex.split(line); src = t[0]
                        if src == "builtin":
                            if t[1] not in BUILTIN: raise ValueError(f"builtin is one of {BUILTIN}")
                            CFG.update({f"c{i}_src": src, f"c{i}_name": t[1], f"c{i}_count": int(t[2]), f"c{i}_solid": "n"})
                        elif src == "cnt":
                            CFG.update({f"c{i}_src": src, f"c{i}_n": int(t[1]), f"c{i}_m": int(t[2]), f"c{i}_units": int(t[3]), f"c{i}_solid": "y", f"c{i}_count": 1})
                        elif src == "file":
                            pth = os.path.abspath(os.path.expanduser(t[1]))
                            if not os.path.exists(pth): raise ValueError(f"no file {pth}")
                            sol = len(t) > 3 and t[3] == "solid"
                            CFG.update({f"c{i}_src": src, f"c{i}_path": pth, f"c{i}_count": 1 if sol else int(t[2]), f"c{i}_solid": "y" if sol else "n",
                                        f"c{i}_name": os.path.splitext(os.path.basename(pth))[0]})
                        else: raise ValueError("start with builtin, cnt or file")
                    except (IndexError, ValueError) as ex:
                        print(f"   could not read that line ({ex}); try again"); continue
                break
            src = CFG[f"c{i}_src"]; c = {"src": src, "count": CFG[f"c{i}_count"], "solid": CFG.get(f"c{i}_solid") == "y" or src == "cnt"}
            if src == "builtin": c["name"] = CFG[f"c{i}_name"]
            elif src == "cnt":
                c.update(n=CFG[f"c{i}_n"], m=CFG[f"c{i}_m"], units=CFG[f"c{i}_units"]); c["name"] = f"CNT({c['n']},{c['m']})"
            else: c.update(path=CFG[f"c{i}_path"], name=CFG.get(f"c{i}_name", "mol"))
            if c["solid"]: c["count"] = 1
            print(f"   kind {i+1}: {c['name']} x{c['count']}" + (" (frozen solid)" if c["solid"] else ""))
            comps.append(c)
        CFG["comps"] = comps
    save()

    # make the single-molecule xyz files
    for i, c in enumerate(comps):
        f = os.path.join(folder, f"mol{i+1}_{re.sub('[^A-Za-z0-9]', '', c['name'])}.xyz"); c["xyz"] = f
        if c["src"] == "builtin": run(f'python3 "{B}/make_molecule.py" {c["name"]} "{f}"', folder, show=False)
        elif c["src"] == "cnt":
            d = 2.46 / math.pi * math.sqrt(c["n"]**2 + c["n"]*c["m"] + c["m"]**2)
            Tlen = 2.46 * math.sqrt(3) * math.sqrt(c["n"]**2 + c["n"]*c["m"] + c["m"]**2) / math.gcd(2*c["m"]+c["n"], 2*c["n"]+c["m"]) * (1 if True else 1)
            run(f'python3 "{B}/build_cnt.py" {c["n"]} {c["m"]} {c["units"]*Tlen+0.01:.3f} "{f}"', folder, show=False)
        else: shutil.copy(c["path"], f)
        at, title = read_xyz(f); c["atoms"] = at
        c["M"] = sum(MASS.get(e, 0) for e, *_ in at)
        if c["src"] == "cnt":
            mm = re.search(r"T=([\d.]+)", title); c["T"] = float(mm.group(1)) if mm else None
            c["d"] = 2.46 / math.pi * math.sqrt(c["n"]**2 + c["n"]*c["m"] + c["m"]**2)
        print(f"   {c['name']}: {len(at)} atoms, M = {c['M']:.2f} g/mol" + (f", d = {c['d']:.3f} A, repeat T = {c['T']} A" if c["src"] == "cnt" else ""))
    solids = [c for c in comps if c["solid"]]; mob = [c for c in comps if not c["solid"]]
    if len(solids) > 1: sys.exit("only one solid is supported: merge them into one xyz (Avogadro) and use 'file'")

    # ---- 3. layout and box
    hr("STEP 3  Layout and box size")
    if solids:
        lay = ask("layout", "solid layout: bottom = solid at the bottom, molecules on top | tube = infinite tube along z, molecules around | centre = solid in the middle, molecules all around",
                  "bottom", str, ["bottom", "tube", "centre"])
    else:
        lay = ask("layout", "mixture layout: mixed = all through the box | layers = one slab per kind along z (e.g. water / decane)", "mixed", str, ["mixed", "layers"])
    bm = ask("boxmode", "box from: gas = ideal gas at P,T | liquid = target density | given = I know Lx Ly Lz", "gas" if solids else "liquid", str, ["gas", "liquid", "given"])
    Nmob = sum(c["count"] for c in mob); mass = sum(c["count"] * c["M"] for c in mob)
    if bm == "gas":
        n = n_gas(P, T); Vfree = Nmob / n
        W.append(f"Box (ideal gas): n = P/kT = {P} x 101325 / (1.380649e-23 x {T}) = {n*1e30:.4e} m^-3 = {n:.4e} A^-3; "
                 f"V = N/n = {Nmob}/{n:.4e} = {Vfree:.4e} A^3")
    elif bm == "liquid":
        rho = ask("rho", "starting density g/cm^3 (pack looser than the real liquid, e.g. 0.5-0.7; NPT then compresses)", 0.6, float)
        Vfree = mass / (0.60221 * rho)
        W.append(f"Box (density): V = sum(N M) / (0.6022 rho) = {mass:.1f} / (0.6022 x {rho}) = {Vfree:.1f} A^3")
    else:
        Vfree = None
    print("   " + W[-1] if W else "")
    min_side = 2 * rc + 1

    margin, gap = 1.0, 3.0
    regions, sol_place, Lz_fixed = [], None, None
    if solids:
        s = solids[0]; xs = [a[1] for a in s["atoms"]]; ys = [a[2] for a in s["atoms"]]; zs = [a[3] for a in s["atoms"]]
        cx, cy = (max(xs) + min(xs)) / 2, (max(ys) + min(ys)) / 2
        sw = max(max(xs) - min(xs), max(ys) - min(ys)); sh = max(zs) - min(zs)
        if lay == "tube":
            if s["src"] != "cnt": sys.exit("tube layout needs a CNT source")
            k = max(1, math.ceil(min_side / s["T"]))
            Lz = k * s["T"]; s["units"] = k
            run(f'python3 "{B}/build_cnt.py" {s["n"]} {s["m"]} {Lz+0.01:.3f} "{s["xyz"]}"', folder, show=False)
            s["atoms"], _ = read_xyz(s["xyz"]); zs = [a[3] for a in s["atoms"]]
            note(f"tube: Lz = {k} x T = {Lz:.4f} A (whole repeats, so the tube joins its image = infinite)")
            R = s["d"] / 2 + 2.5
            if bm == "given": Lx = Ly = ask("Lxy", "box Lx = Ly (A)", 50.0, float)
            else:
                Lx = max(min_side, math.sqrt(Vfree / Lz + math.pi * R * R)); Ly = Lx
            box = [-Lx/2, Lx/2, -Ly/2, Ly/2, 0.0, Lz]
            sol_place = (0.0, 0.0, 0.0)
            regions = [f"  inside box {-Lx/2+margin:.2f} {-Ly/2+margin:.2f} {margin:.2f} {Lx/2-margin:.2f} {Ly/2-margin:.2f} {Lz-margin:.2f}\n"
                       f"  outside cylinder 0. 0. {-5:.1f} 0. 0. 1. {R:.2f} {Lz+10:.1f}"] * len(mob)
            W.append(f"Tube along z, Lz = {k} x {s['T']} = {Lz:.3f} A; molecules kept out of radius {R:.2f} A (d/2 + 2.5); Lx = Ly = {Lx:.2f} A")
        elif lay == "bottom":
            if bm == "given":
                Lx = ask("Lx", "box Lx (A)", 30.0, float); Ly = ask("Ly", "box Ly (A)", Lx, float); Lzg = ask("Lzgas", "height of the gas region (A)", 40.0, float)
            else:
                Lx = ask("Lxy", f"box width Lx = Ly (A) (> 2 x cutoff = {2*rc:.0f}, > solid width {sw:.1f} + cutoff)", max(30.0, round(sw + 2 * rc + 2)), float); Ly = Lx
                Lzg = Vfree / (Lx * Ly)
            sol_place = (-cx, -cy, -min(zs))
            zlo, ztop = -2.0, sh
            zg0, zg1 = ztop + gap, ztop + gap + Lzg
            box = [-Lx/2, Lx/2, -Ly/2, Ly/2, zlo, zg1 + margin]
            if box[5] - box[4] < min_side: box[5] = box[4] + min_side
            regions = [f"  inside box {-Lx/2+margin:.2f} {-Ly/2+margin:.2f} {zg0:.2f} {Lx/2-margin:.2f} {Ly/2-margin:.2f} {zg1:.2f}"] * len(mob)
            W.append(f"Solid at the bottom (z 0 to {sh:.2f}), centred at x = y = 0; molecules packed above it: z {zg0:.2f} to {zg1:.2f} "
                     f"(height = V/(Lx Ly) = {Lzg:.1f} A); box x,y +-{Lx/2:.1f}, z {box[4]} to {box[5]:.2f}")
        else:  # centre
            L = max(min_side, (Vfree + (sw + 4) ** 3) ** (1 / 3)) if bm != "given" else ask("L", "cube side (A)", 40.0, float)
            sol_place = (-cx, -cy, -(max(zs) + min(zs)) / 2)
            box = [-L/2, L/2] * 3
            Rs = max(sw, sh) / 2 + 2.5
            regions = [f"  inside box {-L/2+margin:.2f} {-L/2+margin:.2f} {-L/2+margin:.2f} {L/2-margin:.2f} {L/2-margin:.2f} {L/2-margin:.2f}\n  outside sphere 0. 0. 0. {Rs:.2f}"] * len(mob)
            W.append(f"Solid in the centre of a cube L = {L:.2f} A; molecules outside a sphere of radius {Rs:.2f} A")
    else:
        if bm == "given":
            Lx = ask("Lx", "Lx (A)", 40.0, float); Ly = ask("Ly", "Ly (A)", Lx, float); Lz = ask("Lz", "Lz (A)", Lx, float)
        else:
            if lay == "layers":
                Lx = ask("Lxy", f"Lx = Ly (A) (>= {min_side:.0f})", max(min_side, round((Vfree) ** (1/3))), float); Ly = Lx; Lz = Vfree / (Lx * Ly)
            else:
                Lx = Ly = Lz = max(min_side, Vfree ** (1 / 3))
        box = [0, Lx, 0, Ly, 0, Lz]
        if lay == "layers":
            z = margin; tot = sum(c["count"] * c["M"] for c in mob)
            for c in mob:
                h = (Lz - 2 * margin * len(mob)) * c["count"] * c["M"] / tot
                regions.append(f"  inside box {margin} {margin} {z:.2f} {Lx-margin:.2f} {Ly-margin:.2f} {z+h:.2f}"); z += h + 2 * margin
            W.append(f"Layers along z, heights by mass fraction; box {Lx:.2f} x {Ly:.2f} x {Lz:.2f} A")
        else:
            regions = [f"  inside box {margin} {margin} {margin} {Lx-margin:.2f} {Ly-margin:.2f} {Lz-margin:.2f}"] * len(mob)
            W.append(f"Cubic box {Lx:.2f} x {Ly:.2f} x {Lz:.2f} A, molecules everywhere")
    Ls = [box[1]-box[0], box[3]-box[2], box[5]-box[4]]; V = Ls[0]*Ls[1]*Ls[2]
    if min(Ls) < 2 * rc:
        note(f"WARNING: smallest box side {min(Ls):.1f} A < 2 x cutoff = {2*rc} A (minimum image). Cutoff lowered to {min(Ls)/2-0.5:.1f}")
        rc = min(Ls) / 2 - 0.5; CFG["rc"] = rc
    Pact = Nmob / V / n_gas(1, T) if Nmob else 0
    W.append(f"Box {Ls[0]:.2f} x {Ls[1]:.2f} x {Ls[2]:.2f} A = {V:.4e} A^3; every side > 2 x cutoff ({2*rc:.1f} A). "
             f"Ideal-gas pressure of {Nmob} molecules in the whole box: {Pact:.1f} atm" + (f" (target {P})" if bm == "gas" else ""))
    print("   " + W[-1]); save()

    # ---- 4. packmol
    hr("STEP 4  Packmol")
    pk = ["# packmol.inp written by partb.py. Run: packmol < packmol.inp", "tolerance 2.0", "filetype xyz", "output system.xyz", ""]
    for c in solids:
        pk += [f"structure {os.path.basename(c['xyz'])}", "  number 1", f"  fixed {sol_place[0]:.4f} {sol_place[1]:.4f} {sol_place[2]:.4f} 0. 0. 0.", "end structure", ""]
    for c, rg in zip(mob, regions):
        pk += [f"structure {os.path.basename(c['xyz'])}", f"  number {c['count']}", rg, "end structure", ""]
    open(os.path.join(folder, "packmol.inp"), "w").write("\n".join(pk))
    rcode, out = run("packmol < packmol.inp", folder, "packmol.log", show=False)
    if "Success" not in out:
        print("\n".join(out.splitlines()[-15:])); sys.exit("packmol did NOT pack perfectly: fewer molecules, a bigger box (lower starting density), or tolerance 1.5. Rerun.")
    print("   packmol: Success (system.xyz)")

    # ---- 5. data file
    hr("STEP 5  Data file (xyz2lammps.py = what VMD TopoTools does)")
    sol_el = {a[0] for c in solids for a in c["atoms"]}; mob_el = {a[0] for c in mob for a in c["atoms"]}
    allel = []
    for c in comps:
        for a in c["atoms"]:
            if a[0] not in allel: allel.append(a[0])
    print("   elements:", ", ".join(allel))
    q = {}
    if yes("charges", "does the question give partial charges (Coulomb)? ('Coulomb may be ignored' = n)", "n"):
        for e in allel: q[e] = ask(f"q_{e}", f"charge on {e} (e)", 0.0, float)
    nobond = [f"{a}-{b}" for a in sorted(sol_el) for b in sorted(sol_el) if a <= b] if solids and not (sol_el & mob_el) else []
    anyang = any(len(c["atoms"]) >= 3 for c in mob)
    cmd = f'python3 "{B}/xyz2lammps.py" system.xyz system.data --box {" ".join(f"{v:.4f}" for v in box)}'
    if q: cmd += " --charge " + " ".join(f"{e}={v}" for e, v in q.items())
    if nobond: cmd += " --nobond " + " ".join(nobond)
    if not anyang: cmd += " --noangles"
    rcode, out = run(cmd, folder, "xyz2lammps.log")
    if rcode: sys.exit("xyz2lammps failed")
    W.append("Data file: " + cmd.replace(f'"{B}/', "kit/build/").replace('"', ""))
    def table(tag):
        m = re.search(tag + r"\s*:\s*(.*)", out); return [(int(t), v) for t, v in re.findall(r"(\d+)=([A-Za-z-]+)", m.group(1))] if m else []
    atypes, btypes, antypes = table("atom types"), table("bond types"), table("angle types")
    if solids and (sol_el & mob_el): note("solid shares an element with the molecules: its internal bonds/angles are removed in LAMMPS (delete_bonds)")
    if q and abs(sum(q[a[0]] for c in comps for a in c["atoms"] for _ in range(c["count"]))) > 1e-3: note("WARNING: total charge is not zero")

    # ---- 6. force field
    hr("STEP 6  Force field. LAMMPS: pair_coeff i j EPSILON SIGMA (epsilon FIRST)")
    lj = {}
    eu = ask("eps_unit", "unit of epsilon in the question", "kcal/mol", str, ["kcal/mol", "kJ/mol", "K", "eV"])
    su = ask("sig_unit", "unit of sigma", "A", str, ["A", "nm"])
    note(f"one line per element: sigma ({su}) then epsilon ({eu}), the way question tables list them")
    for t, e in atypes:
        s, ep = ask_row([(f"sig_{e}", "sigma", None, float, None), (f"eps_{e}", "epsilon", None, float, None)], f"{e} (atom type {t})")
        lj[e] = (s * (10 if su == "nm" else 1), eps_conv(ep, eu))
    mixr = ask("mix", "mixing rule", "arithmetic", str, ["arithmetic", "geometric"])
    kT = KB_KCAL * T
    W.append("")
    mixtab = ["| pair | sigma (A) | epsilon (kcal/mol) | r_min = 2^(1/6) sigma (A) | epsilon/kT |", "|---|---|---|---|---|"]
    for i, (ti, ei) in enumerate(atypes):
        for tj, ej in atypes[i:]:
            si, epi = lj[ei]; sj, epj = lj[ej]
            s = (si + sj) / 2 if mixr == "arithmetic" else math.sqrt(si * sj); e = math.sqrt(epi * epj)
            mixtab.append(f"| {ei}-{ej} | {s:.4f} | {e:.5f} | {2**(1/6)*s:.3f} | {e/kT:.3f} |")
    print("\n".join("   " + l for l in mixtab))
    bonds = {}
    if btypes:
        note("bond constants: the question's k is the textbook one, E = 1/2 k (r-r0)^2; LAMMPS harmonic E = K (r-r0)^2 -> K = k/2")
        note("LAMMPS-K = the numbers are ALREADY LAMMPS K (OPLS / LAMMPS tables, your assignment 2): used as is. Any other unit = textbook k (E = 1/2 k dr^2): converted and HALVED")
        u = ask("bond_unit", "unit of the bond constants", next((CFG[k] for k in CFG if k.startswith("bu_")), "N/cm"), str, BOND_UNITS)
        for t, name in btypes:
            kv, r0 = ask_row([(f"bk_{name}", f"k({u})", None, float, None), (f"br_{name}", "r0(A)", None, float, None)], f"bond {name} (type {t})")
            K = kv if u == "LAMMPS-K" else k_conv(kv, u) / 2
            bonds[t] = (K, r0, name, kv, u); print(f"     -> bond_coeff {t} {K:.3f} {r0}" + ("" if u == "LAMMPS-K" else f"   ({kv} {u} = textbook k, halved)"))
    if any(len(c["atoms"]) >= 4 and not c["solid"] for c in mob):
        note("dihedrals are NOT generated. If the question gives torsion parameters: make the data file with VMD TopoTools "
             "(topo guessdihedrals) and copy the dihedral_style/dihedral_coeff lines from 4_My_own_work/assignment2_LAMMPS_water_decane/in.water_decane")
    angs = {}
    if antypes:
        note("angles: textbook E = 1/2 k (theta-theta0)^2 -> LAMMPS K = k/2 (kcal/mol/rad^2)")
        note("angles: LAMMPS-K = use as is (OPLS tables); kcal/mol/rad2 or kJ/mol/rad2 = textbook k, HALVED")
        u = ask("angle_unit", "unit of the angle constants", next((CFG[k] for k in CFG if k.startswith("au_")), "kcal/mol/rad2"), str, ANGLE_UNITS)
        for t, name in antypes:
            kv, th = ask_row([(f"ak_{name}", f"k({u})", None, float, None), (f"at_{name}", "theta0(deg)", None, float, None)], f"angle {name} (type {t})")
            K = kv if u == "LAMMPS-K" else (kv if u == "kcal/mol/rad2" else kv / 4.184) / 2
            angs[t] = (K, th, name, kv, u)
    save()

    # ---- 7. run protocol
    hr("STEP 7  Run protocol (steps from the question)")
    if solids: note("frozen solid: no NPT (the box cannot change shape around a fixed solid); NPT steps are ignored")
    domin, nvt, npt, pens, prod = ask_row([("minimize", "minimise", "y", str, ["y", "n"]), ("nvt", "NVT_steps", 5000, int, None),
                                           ("npt", "NPT_steps", 0, int, None), ("prod_ens", "production_ensemble", "nvt", str, ["nvt", "npt", "nve"]),
                                           ("prod", "production_steps", 500, int, None)], "protocol (0 = stage not used)")
    domin = domin == "y"
    if solids: npt = 0; pens = "nvt" if pens == "npt" else pens
    tstat, tdamp, pdamp = ask_row([("tstat", "thermostat", "nose-hoover", str, ["nose-hoover", "berendsen"]), ("tdamp", "T_damping(fs)", 100 * dt, float, None),
                                   ("pdamp", "P_damping(fs)", 1000 * dt, float, None)], "thermostat/barostat (damping: 100 x dt and 1000 x dt are standard)")
    rdfp = ask("rdf", "g(r) pairs as element pairs, space separated, e.g. 'C-O C-N' or 'O-O' (Enter = skip)", " ".join(f"{atypes[0][1]}-{e}" for _, e in atypes[1:]) if solids else "", str)
    domsd, np_ = ask_row([("msd", "MSD", "y" if not solids else "n", str, ["y", "n"]), ("np", "cores", 4, int, None)], "diffusion (MSD) and CPU cores")
    domsd = domsd == "y"
    save()

    # ---- 8. input file
    T_ = {e: t for t, e in atypes}
    sol_types = sorted({T_[e] for e in sol_el}) if solids else []
    lines = [f"# in.md written by partb.py ({os.path.basename(folder)}). Units real: A, fs, kcal/mol, K, atm.",
             "# Types: " + ", ".join(f"{t}={e}" for t, e in atypes) + (" ; bonds: " + ", ".join(f"{t}={n}" for t, n in btypes) if btypes else ""),
             "units           real", "atom_style      full", "boundary        p p p", "read_data       system.data", ""]
    if q:
        lines += [f"pair_style      lj/cut/coul/long {rc:.1f}", "kspace_style    pppm 1.0e-4"]
    else:
        lines += [f"pair_style      lj/cut {rc:.1f}"]
    lines += [f"pair_modify     mix {mixr}                # {'Lorentz-Berthelot: sigma_ij = (si+sj)/2, eps_ij = sqrt(ei ej)' if mixr=='arithmetic' else 'geometric for both'}"]
    for t, e in atypes:
        s, ep = lj[e]; lines.append(f"pair_coeff      {t} {t} {ep:.5f} {s:.4f}        # {e}: epsilon (kcal/mol) FIRST, then sigma (A)")
    if btypes:
        lines.append("bond_style      harmonic                  # E = K (r-r0)^2, K = k/2")
        for t, (K, r0, n, kv, u) in bonds.items(): lines.append(f"bond_coeff      {t} {K:.3f} {r0}          # {n}: {kv} {u}" + ("" if u == "LAMMPS-K" else f" -> /2"))
    if antypes:
        lines.append("angle_style     harmonic")
        for t, (K, th, n, kv, u) in angs.items(): lines.append(f"angle_coeff     {t} {K:.3f} {th}          # {n}")
    lines += ["", "neighbor        2.0 bin", "neigh_modify    every 1 delay 0 check yes"]
    mobgrp = "all"
    if solids:
        lines += [f"group           solid type {' '.join(map(str, sol_types))}" if not (sol_el & mob_el) else f"group           solid molecule 1",
                  "group           mob subtract all solid", "neigh_modify    exclude group solid solid   # frozen solid: skip its internal pairs",
                  "fix             freeze solid setforce 0.0 0.0 0.0   # solid never moves (also during minimise)"]
        if sol_el & mob_el: lines.append("delete_bonds    solid multi remove special")
        mobgrp = "mob"
        lines += [f"compute         tmob mob temp"]
    thermo = "step temp press pe ke etotal density evdwl" + (" ebond" if btypes else "") + (" eangle" if antypes else "") + (" elong" if q else "")
    total = nvt + npt + prod
    tev = max(1, total // 1000); dev = max(1, total // 400)
    lines += [f"thermo_style    custom {thermo}", f"thermo          {tev}"]
    if solids: lines.append("thermo_modify   temp tmob                 # temperature of the moving molecules (frozen solid has none)")
    if domin: lines += ["minimize        1.0e-4 1.0e-6 1000 10000", "reset_timestep  0"]
    def fix_ens(name, ens):
        if ens == "nve": return f"fix             {name} {mobgrp} nve"
        tpart = f"temp {T} {T} {tdamp}"
        if tstat == "berendsen":
            base = f"fix             {name}n {mobgrp} nve\nfix             {name} {mobgrp} temp/berendsen {T} {T} {tdamp}"
            if ens == "npt": base += f"\nfix             {name}p {mobgrp} press/berendsen iso {P} {P} {pdamp}"
            return base
        return f"fix             {name} {mobgrp} {ens} {tpart}" + (f" iso {P} {P} {pdamp}" if ens == "npt" else "")
    def unfix(name): return "\n".join(f"unfix           {n}" for n in ([name] if tstat != "berendsen" else [name + "n", name] + ([name + "p"] if name.endswith("npt") else [])))
    lines += ["", f"velocity        {mobgrp} create {T} 4928459 dist gaussian mom yes", f"timestep        {dt}",
              f"dump            d1 all custom {dev} traj.lammpstrj id mol type x y z", "dump_modify     d1 sort id"]
    if nvt: lines += [fix_ens("eqnvt", "nvt"), f"run             {nvt}                     # NVT equilibration {nvt*dt/1000:g} ps", unfix("eqnvt")]
    if npt: lines += [fix_ens("eqnpt", "npt"), f"run             {npt}                     # NPT equilibration {npt*dt/1000:g} ps", unfix("eqnpt")]
    lines += ["", "# ---- production: averages from here on", fix_ens("prod", pens)]
    pairs = [p.split("-") for p in rdfp.split()] if rdfp else []
    pairs = [(T_[a], T_[b]) for a, b in pairs if a in T_ and b in T_]
    if pairs:
        ev = max(1, prod // 500)
        lines += [f"compute         rdf all rdf 200 {' '.join(f'{a} {b}' for a, b in pairs)}",
                  f"fix             rdfo all ave/time {ev} 1 {ev} c_rdf[*] file rdf.dat mode vector ave running   # last block = average of the production"]
    if domsd:
        me = max(1, prod // 200)
        lines += [f"compute         msd {mobgrp} msd com yes", f"fix             msdo all ave/time {me} 1 {me} c_msd[4] file msd.dat"]
    lines += [f"run             {prod}                     # production {prod*dt/1000:g} ps", "write_data      final.data", 'print           "DONE"']
    inp = "\n".join(lines) + "\n"
    open(os.path.join(folder, "in.md"), "w").write(inp)
    open(os.path.join(folder, "in.test"), "w").write(re.sub(r"^run\s+\d+", "run             50", inp, flags=re.M).replace("traj.lammpstrj", "test.lammpstrj"))
    hr("STEP 8  Input written: in.md (and in.test = same with 50-step runs). Check the pair_coeff and bond_coeff lines:")
    print("\n".join("   " + l for l in lines if l.startswith(("pair_coeff", "bond_coeff", "angle_coeff", "group", "fix ", "run"))))

    # ---- 9. run
    if not (AUTO or yes("go", "run the 50-step TEST now?", "y")): return
    rcode, out = run(f'"{AMSLMP}" -np {np_} -in in.test -log log.test', folder, "run.test.out", show=False)
    if "DONE" not in out:
        print("\n".join(out.splitlines()[-20:])); note("TEST FAILED: read the ERROR line above. Common: 'Lost atoms' = overlap/too big dt/bond K too large; "
            "'Bond atoms missing' = bond across a too-small box; 'Unknown pair style' = use amslmp. Fix, then rerun partb.py (answers are saved).")
        return
    print("   test run OK")
    if not (AUTO or yes("go2", f"run the full {total} steps now?", "y")): return
    rcode, out = run(f'"{AMSLMP}" -np {np_} -in in.md -log log.lammps', folder, "run.out", show=False)
    m = re.search(r"Total wall time: (\S+)", out); print("   wall time", m.group(1) if m else "?")
    if "DONE" not in out:
        print("\n".join(out.splitlines()[-20:])); sys.exit("full run failed: see above")
    for f in ("test.lammpstrj",):
        try: os.remove(os.path.join(folder, f))
        except OSError: pass

    # ---- 10. analysis
    hr("STEP 9  Plots and numbers")
    _, th = run(f'python3 "{AN}/plot_thermo.py" log.lammps {dt}', folder, show=True)
    res = {}
    for k in ("Temp", "Press", "PotEng", "TotEng", "Density", "E_vdwl"):
        mm = re.search(rf"{k}\s+(-?[\d.eE+-]+) \+/- ([\d.eE+-]+)", th)
        if mm: res[k] = (float(mm.group(1)), float(mm.group(2)))
    rdfinfo = []
    if pairs:
        labels = [f"{dict(atypes)[a]}-{dict(atypes)[b]}" for a, b in pairs]
        run(f'python3 "{AN}/plot_rdf.py" rdf.dat ' + " ".join(labels), folder, show=False)
        rdferr = ""
        try:
            import numpy as np
            d = read_rdf(os.path.join(folder, "rdf.dat"))[:, 1:]       # drop the index column -> r, g1, c1, ...
            r = d[:, 0]
            for j, lab in enumerate(labels):
                g = d[:, 1 + 2 * j]; gs = np.convolve(g, np.ones(3) / 3, mode="same")
                nz = np.argmax(g > 0.05); first = None
                for i in range(max(nz, 1), len(r) - 1):
                    if gs[i] >= gs[i-1] and gs[i] >= gs[i+1] and gs[i] > 0.5: first = i; break
                a, b = lab.split("-"); sa, ea = lj[a]; sb, eb = lj[b]
                s = (sa + sb) / 2 if mixr == "arithmetic" else math.sqrt(sa * sb); e = math.sqrt(ea * eb)
                rdfinfo.append((lab, r[nz], (r[first], g[first]) if first is not None else None, 2**(1/6)*s, e, g[-5:].mean()))
        except Exception as ex:
            rdferr = f"{type(ex).__name__}: {ex}"; note(f"g(r) numbers could not be read ({rdferr}); read them off rdf.png")
        for lab, r0_, fp, rm, e, gl in rdfinfo:
            print(f"   {lab}: g rises at {r0_:.2f} A; first peak " + (f"{fp[0]:.2f} A (g = {fp[1]:.2f})" if fp else "none clear") + f"; theory r_min = {rm:.2f} A; eps/kT = {e/kT:.3f}; g at large r = {gl:.2f}")
    Dtxt = ""
    if domsd:
        _, mo = run(f'python3 "{AN}/plot_msd.py" msd.dat 0 {dt}', folder, show=True)
        mm = re.search(r"= ([\d.eE+-]+) cm\^2/s", mo); Dtxt = mm.group(1) if mm else ""

    # ---- 11. ANSWERS.md
    A = [f"# Part B answer draft ({os.path.basename(folder)}): REWRITE IN YOUR OWN WORDS", "",
         "## (a) Schematic (draw this in the answer book)", "```"]
    if solids and lay == "bottom":
        A += ["  +----------------------------------+  z top (periodic)", "  |   o-o  o-o      o-o   o-o        |", "  |  " + "  ".join(f"{c['name']} x{c['count']}" for c in mob)[:30].ljust(32) + "|",
              "  |       o-o   o-o    o-o           |", "  |            ======                |  <- " + solids[0]["name"] + " (frozen)", "  +----------------------------------+  z bottom",
              f"   T = {T} K, P = {P} atm, periodic in x, y, z"]
    elif solids and lay == "tube":
        A += ["  +------------------------------+", "  |  o-o    ||      ||   o-o     |", "  |    o-o  ||  CNT ||  o-o      |  tube along z, joins its periodic image",
              "  |  o-o    ||      ||     o-o   |", "  +------------------------------+", f"   T = {T} K, P = {P} atm"]
    else:
        A += ["  +------------------------------+", "  |  " + ("layer 1" if lay == "layers" else "molecules mixed").ljust(28) + "|",
              "  |  " + ("layer 2" if lay == "layers" else "").ljust(28) + "|", "  +------------------------------+", f"   periodic in x, y, z; T = {T} K, P = {P} atm"]
    A += ["```", "", "## Number table", "| quantity | value |", "|---|---|",
          f"| T | {T} K |", f"| P | {P} atm |", f"| timestep | {dt} fs |", f"| cutoff (assumption) | {rc:.1f} A (> 2.5 sigma_max) |",
          *[f"| {c['name']} | {c['count']} ({len(c['atoms'])} atoms each, M = {c['M']:.2f})" + (" frozen" if c['solid'] else "") + " |" for c in comps],
          f"| protocol | {'minimise, ' if domin else ''}NVT {nvt}, NPT {npt}, production {pens.upper()} {prod} steps |",
          f"| thermostat | {tstat}, damping {tdamp} fs |", "",
          "## Parameters and working", "### Lennard-Jones, mixing: " + ("Lorentz-Berthelot (sigma arithmetic, epsilon geometric)" if mixr == "arithmetic" else "geometric"),
          *mixtab, f"kT at {T} K = {kT:.4f} kcal/mol.", ""]
    if bonds:
        A += ["### Bonds (LAMMPS harmonic E = K (r-r0)^2, no 1/2, so K = k/2)", "| bond | k given | k (kcal/mol/A^2) | K = k/2 | r0 (A) |", "|---|---|---|---|---|"]
        for t, (K, r0, n, kv, u) in bonds.items():
            A.append(f"| {n} | {kv} {u} | {K*2 if u!='LAMMPS-K' else '-'} | {K:.2f} | {r0} |")
        A += ["1 N/cm = 100 J/m^2 = 1e-18 J/A^2 per molecule; x 6.022e23 / 4184 = 143.93 kcal mol^-1 A^-2.", ""]
    if angs:
        A += ["### Angles", *[f"- {n}: k = {kv} {u} -> K = {K:.2f} kcal/mol/rad^2, theta0 = {th}" for t, (K, th, n, kv, u) in angs.items()], ""]
    A += ["### Box", *[f"- {w}" for w in W if w], "",
          "### Files", "- molecules: " + ", ".join(os.path.basename(c["xyz"]) for c in comps) + " ; packmol.inp -> system.xyz ; system.data ; in.md",
          f"- run: amslmp -np {np_} -in in.md -log log.lammps ; outputs log.lammps, traj.lammpstrj, rdf.dat, msd.dat, final.data", "",
          "## Results (averages over the last half of the MD, from plot_thermo.py)"]
    for k, (v, s) in res.items(): A.append(f"- {k}: {v:.4g} +/- {s:.3g}")
    for lab, r0_, fp, rm, e, gl in rdfinfo:
        A.append(f"- g(r) {lab}: rises from {r0_:.2f} A; first peak " + (f"at {fp[0]:.2f} A, height {fp[1]:.2f}" if fp else "not clear (noise)") + f"; theory r_min = {rm:.2f} A; g -> {gl:.2f} at large r")
    if pairs and not rdfinfo:
        A.append(f"- g(r) {', '.join(labels)}: see rdf.png (automatic peak reading failed: {rdferr or 'no peak found'}); read the first peak and compare with r_min in the table above")
    if Dtxt: A.append(f"- D = {Dtxt} cm^2/s (MSD slope / 6)")
    A += ["- plots: thermo_*.png (each vs time in ps, units on the axes), rdf.png" + (", msd.png" if domsd else ""), "",
          "## Draft comments (observation -> why -> so what). Check each against YOUR plots before writing it."]
    if "Temp" in res:
        A.append(f"1. Equilibration: T = {res['Temp'][0]:.1f} +/- {res['Temp'][1]:.1f} K about the target {T} K; PE levels off after the first part of the run "
                 f"(see thermo_PotEng.png). Fluctuations are expected in NVT/NPT (canonical sampling), they shrink as 1/sqrt(N).")
    if "Press" in res:
        A.append(f"2. Pressure {res['Press'][0]:.0f} +/- {res['Press'][1]:.0f} atm" + (f" vs target {P} atm: the box was sized as an ideal gas, so the mean is close; instantaneous P fluctuates strongly in a small box." if bm == "gas" else
                 ((f" (NPT target {P} atm: " + ("mean within the fluctuation of the target; large instantaneous P swings are normal for a small box)." if abs(res['Press'][0]-P) < 2*res['Press'][1] else
                  "mean still away from the target: the NPT stage was too short for the box to relax; a longer NPT run is needed).")) if (npt or pens == 'npt') else ".")))
    if "Density" in res and not solids: A.append(f"3. Density {res['Density'][0]:.3f} +/- {res['Density'][1]:.3f} g/cm^3 (real liquids: water 0.997, n-decane 0.73). "
                 "If thermo_Density.png is still rising/falling at the end, the box has not finished relaxing: NPT too short; if it fell, the liquid is not held together (e.g. no charges on water).")
    for lab, r0_, fp, rm, e, gl in rdfinfo:
        close = r0_ < 1.3 * rm
        A.append(f"4. g(r) {lab}: " + (f"zero below ~{r0_:.1f} A (repulsive r^-12 wall, about sigma); " if close else
                 f"no pair closer than {r0_:.1f} A during the averaging window (far above sigma: too few contacts in {prod*dt/1000:g} ps, i.e. poor statistics, not physics); ") + (f"first peak at {fp[0]:.2f} A near r_min = 2^(1/6) sigma = {rm:.2f} A: the first contact shell" if fp and abs(fp[0]-rm) < 1.0 else
                 f"no clear first peak at r_min = {rm:.2f} A") + f"; eps/kT = {e/kT:.2f}" + (" (<< 1: weak attraction, little ordering/adsorption at this T)" if e / kT < 0.5 else "") + f"; g -> ~1 at large r (bulk).")
    if len(rdfinfo) >= 2:
        a, b = rdfinfo[0], rdfinfo[1]
        A.append(f"5. Compare {a[0]} and {b[0]}: well depths {a[4]:.4f} vs {b[4]:.4f} kcal/mol -> expected preference for the "
                 f"{a[0] if a[4] > b[4] else b[0]} pair (Boltzmann factor ratio exp((e1-e2)/kT) = {math.exp(abs(a[4]-b[4])/kT):.3f}). "
                 "If the peaks do not show it, the difference is within the noise of this short run.")
    if Dtxt: A.append(f"6. Diffusion: D = {Dtxt} cm^2/s from the linear part of MSD (MSD = 6 D t). Liquids ~1e-5, gases ~1e-1 to 1e-2 cm^2/s. "
                      "Check msd.png: if MSD is curved (ballistic, ~t^2) over the whole run, the run is too short and D is overestimated.")
    k_ = 0
    for i_, l_ in enumerate(A):
        if re.match(r"^\d\. ", l_) and i_ > A.index("## Draft comments (observation -> why -> so what). Check each against YOUR plots before writing it."):
            k_ += 1; A[i_] = f"{k_}." + l_[2:]
    A += ["", "## Limitations (pick 3-4)", "- Classical LJ only: no polarisation" + ("; no charges/quadrupoles (Coulomb ignored as instructed)" if not q else ""),
          f"- Short run ({total*dt/1000:g} ps) and averaging over only {prod*dt/1000:g} ps: noisy averages, g(r) and D uncertain",
          f"- Small system ({sum(c['count']*len(c['atoms']) for c in comps)} atoms) and periodic images; cutoff {rc:.1f} A" + ("" if q else " without tail correction")]
    if solids: A.append("- Rigid, frozen solid: no wall vibration or heat exchange with it; finite/short solid; ideal-gas estimate of the box")
    if antypes: A.append("- Bonds and angles only: no dihedrals (torsions) in this force field" )
    A += ["- Generic parameters from the question; no validation against experiment", "",
          "## Submission", f"cd {os.path.dirname(folder)} && zip -r {os.path.basename(folder)}.zip {os.path.basename(folder)}   (rename to Name_ID; upload as told)",
          "Folder holds: molecule xyz files, packmol.inp, system.data, in.md, log.lammps, rdf.dat, *.png, this file."]
    open(os.path.join(folder, "ANSWERS.md"), "w").write("\n".join(A) + "\n")
    save()
    hr(f"DONE. Open {folder}/ANSWERS.md and the PNGs. Snapshot: VMD -> File > New Molecule > system.data (LAMMPS data) or traj.lammpstrj; "
       "Graphics > Representations; File > Render. Rewrite the comments in your own words.")

# ----------------------------------------------------------------------------------------------------- main
def main():
    a = sys.argv[1:]
    if a[:1] == ["--config"]: return md(a[1])
    if a[:1] == ["md"]: return md()
    if a[:1] == ["edit"]:
        f = os.path.abspath(os.path.expanduser(a[1] if len(a) > 1 else (input("?  folder with partb.json [~/partB]: ").strip() or "~/partB")))
        if not os.path.exists(os.path.join(f, "partb.json")): sys.exit(f"no partb.json in {f}")
        return md(folder=f, mode="e")
    if a[:1] == ["calc"]: return calc()
    if a[:1] == ["other"]: return other()
    if a[:1] in (["-h"], ["--help"]): print(__doc__); return
    while True:
        hr("AMS PART B GUIDE (offline). Open the question and 00_INDEX.pdf beside this.")
        print(" 1 MD system: gas on a CNT / surface, liquid, mixture, layers   (build -> pack -> data -> input -> run -> plots -> ANSWERS.md)\n"
              " 5 EDIT a previous answer (folder with partb.json), then rerun\n"
              " 2 calculators (mixing, N/cm -> K, box size, P, D, CNT diameter, Metropolis, units)\n"
              " 3 other tasks: GCMC, Monte Carlo, DFT (QE), LJ argon (reduced units), SPC/E water\n"
              " 4 60-minute plan and traps\n q quit")
        c = input("?  choice: ").strip()
        if c == "1": md()
        elif c == "2": calc()
        elif c == "3": other()
        elif c == "5":
            f = os.path.abspath(os.path.expanduser(input("?  folder with partb.json [~/partB]: ").strip() or "~/partB"))
            if os.path.exists(os.path.join(f, "partb.json")): md(folder=f, mode="e")
            else: print("   no partb.json there")
        elif c == "4":
            print("""
   0-5   read; number table; schematic (marks!)        5-20  this script steps 1-6 (build, pack, data, force field)
   20-30 test run, full run                             30-50 plots + comments (ANSWERS.md is a draft, rewrite it)
   50-60 snapshot (VMD), zip, upload
   TRAPS: pair_coeff = epsilon FIRST | bond K = k(N/cm) x 143.93 / 2 | types = order of first appearance (solid first)
          box side > 2 x cutoff | run a short test first | every plot: axis labels with units | comment = observation -> why -> so what
          frozen solid: thermostat only the moving group, no NPT | 'Temperature for thermo pressure is not for group all' warning is expected""")
        elif c in ("q", ""): return

if __name__ == "__main__":
    try: main()
    except KeyboardInterrupt: print("\n   stopped (answers saved in partb.json)")
