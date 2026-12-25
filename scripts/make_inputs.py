#!/usr/bin/env python3
"""Inputs for the PME test of the core-shell model. Usage: make_inputs.py <CP2K source tree> <output folder>
Every cell of tests/Fist that is used there with the core-shell model and SPME, cores and shells displaced at random (fixed seed)."""
import math, os, random, re, sys
T, OUT = sys.argv[1] + "/tests/Fist/", sys.argv[2]
SEED, SHIFT_CORE, SHIFT_SHELL, STEP = 20261225, 0.04, 0.04, 0.002  # Angstrom
UO2_FF = "regtest-7-2/UO2-2x2x2-cs-geo_opt-bfgs.inp"
# name: (input with the force field, input or xyz file with the coordinates, cell (None: from that input), topology, Ewald as reference)
SYSTEMS = {
    "U_ion": (UO2_FF, [("U", 0, 0, 0)], [30, 30, 30], "off", True),
    "UO_pair": (UO2_FF, [("O", 0, 0, 0), ("U", 5, 0, 0)], [30, 30, 30], "off", True),
    "UO2_cubic_12_atoms": (UO2_FF, "sample_xyz/uo2_displ_12.xyz", [5.468] * 3, "off", True),
    "UO2_cubic_96_atoms": (UO2_FF, "sample_xyz/uo2_displ.xyz", [10.936] * 3, "off", True),
    "UO2_sheared_96_atoms": (UO2_FF, UO2_FF, None, "off", True),
    "UO2_sheared_768_atoms": (UO2_FF, "regtest-7-1/UO2-4x4x4-core-shell-debug.inp", None, "off", True),
    "ZrO2_monoclinic_12_atoms": ("regtest-spgr/zro.inp", "regtest-spgr/zro.inp", None, "off", True),
    "ZrO2_monoclinic_96_atoms": ("regtest-opt/cell_sym_monoclinic.inp",) * 2 + (None, "off", True),
    "ZrO2_triclinic_96_atoms": ("regtest-opt/cell_sym_monoclinic_gamma_ab.inp",) * 2 + (None, "off", True),
    "Cr2O3_30_atoms": ("regtest-opt/cs_geo_opt_bfgs.inp",) * 2 + (None, "off", True),
    "H2O_dimer": ("regtest-2/H2O_cs_intra_debug.inp",) * 2 + (None, "generate", False),
    "SiO2_molecule": ("regtest-14/11_exvdw_11_exei.inp", [("Si", 0, 0, 0), ("O", 0, 1.7, 0), None], [10, 10, 10], "psf", False),
}

class Vector(tuple):
    def __add__(self, o): return Vector(a + b for a, b in zip(self, o))
    def __rmul__(self, f): return Vector(f * a for a in self)
UNIT = [Vector(float(i == j) for j in range(3)) for i in range(3)]
diagonal = lambda d: [d[i] * UNIT[i] for i in range(3)]
to_cartesian = lambda s, cell: s[0] * cell[0] + s[1] * cell[1] + s[2] * cell[2]
num = lambda s: float(eval(s.replace("[angstrom]", "")))

def section(text, name):
    return re.search(r"^ *&%s\b.*?^ *&END %s\b" % (name, name), text, re.S | re.M).group(0)

def read_cell(text):
    c, m = section(text[text.index("&SUBSYS"):], "CELL"), []
    abc = re.search(r"^ *ABC +(.*)", c, re.M)
    if abc: return diagonal([num(x) for x in abc.group(1).split()[:3]])
    for v in "ABC": m.append(Vector(num(x) for x in re.search(r"^ *%s +(.*)" % v, c, re.M).group(1).split()[:3]))
    return m

def read_atoms(source, cell):
    if isinstance(source, list): return [(a[0], Vector(map(float, a[1:]))) for a in source]
    text = open(T + source).read()
    if source.endswith("xyz"):
        L = [l.split() for l in text.split("\n")[2:] if len(l.split()) >= 4]
        return [(l[0], Vector(map(float, l[1:4]))) for l in L]
    c = section(text, "COORD"); scaled = re.search(r"^ *SCALED", c, re.M); atoms = []
    for l in c.split("\n")[1:-1]:
        w = l.split()
        if len(w) < 4 or w[0].startswith("#"): continue
        r = Vector(num(x) for x in w[1:4]); atoms.append((w[0], to_cartesian(r, cell) if scaled else r))
    return atoms

def ewald(kind, cell, edge):
    n = max(math.hypot(*v) for v in cell)
    s = "      &EWALD\n        ALPHA [angstrom^-1] %s\n        EWALD_ACCURACY 1.0E-12\n        EWALD_TYPE %s\n" % (1.2 if "narrow" in kind else 0.35, kind.split("_")[0])
    if kind.startswith("spme"): s += "        GMAX %d\n        O_SPLINE 8\n" % (32 * int(math.ceil(n / 5.6)))
    if kind.startswith("ewald"): s += "        GMAX %d\n" % (2 * int(1.35 * n * 1.1 / 1.7) + 5)
    if kind.startswith("pme"): s += "        EPSILON 1.0E-12\n        NS_MAX 35\n"
    s += "        &RS_GRID\n          DISTRIBUTION_TYPE %s\n        &END RS_GRID\n" % ("distributed" if "distributed" in kind else "replicated")
    return s + "      &END EWALD\n"

def write(d, run_type, ff, ew, cell, coord, topology, extra="", stress="ANALYTICAL", kinds=""):
    os.makedirs(d, exist_ok=True)
    c = "".join("      %s %.10f %.10f %.10f\n" % (v, *r) for v, r in zip("ABC", cell))
    debug = "&DEBUG\n  DEBUG_FORCES no\n  DEBUG_STRESS_TENSOR yes\n  DX 0.0005\n  STOP_ON_MISMATCH off\n&END DEBUG\n\n" if run_type == "DEBUG" else ""
    open(d + "/run.inp", "w").write(f"""&GLOBAL
  PRINT_LEVEL LOW
  PROJECT run
  RUN_TYPE {run_type}
&END GLOBAL

{debug}&FORCE_EVAL
  METHOD FIST
  STRESS_TENSOR {stress}
  &MM
{ff}
    &POISSON
{ew}    &END POISSON
  &END MM
  &PRINT
    &FORCES ON
      NDIGITS 10
    &END FORCES
    &GRID_INFORMATION ON
    &END GRID_INFORMATION
    &STRESS_TENSOR ON
    &END STRESS_TENSOR
  &END PRINT
{extra}  &SUBSYS
    &CELL
{c}    &END CELL
{coord}{kinds}{topology}  &END SUBSYS
&END FORCE_EVAL
""")

def lines(name, rows): return "    &%s\n" % name + "".join("      " + r + "\n" for r in rows) + "    &END %s\n" % name
fmt = lambda k, r, i="": ("%s %.10f %.10f %.10f %s" % (k, *r, i)).rstrip()

for name, (fff, src, cell, topo, use_ewald) in SYSTEMS.items():
    text = open(T + fff).read(); ff = section(text, "FORCEFIELD")
    cell = read_cell(open(T + src).read()) if cell is None else diagonal(cell)
    if topo == "psf":
        x = [l.split() for l in open(T + "sample_xyz/sio2.xyz").read().split("\n")[2:] if len(l.split()) >= 4]
        src = [({"14": "Si", "8": "O"}.get(l[0], l[0]), *map(float, l[1:4])) for l in x]
    atoms = read_atoms(src, cell)
    # shell parameters: element -> (core charge, shell charge, spring constant in eV/Angstrom^2, mass fraction of the shell)
    sh = {}
    for m in re.finditer(r"&SHELL +(\w+)(.*?)&END SHELL", ff, re.S):
        get = lambda k, d=None: (re.search(r"^ *%s .*?([-+\d.]+) *$" % k, re.sub(r"\[.*?\]", "", re.sub(r"(K2_SPRING|SPRING) .*eV\S*\]? +", "SPRING ", m.group(2))), re.M) or [None, d])[1]
        sh[m.group(1)] = (float(get("CORE_CHARGE")), float(get("SHELL_CHARGE")), float(get("SPRING")), float(get("MASS_FRACTION", 0.1)))
    rnd = random.Random(SEED); shift = lambda d: Vector(rnd.uniform(-d, d) for _ in range(3))
    core, shell = {}, {}
    for i, (k, x) in enumerate(atoms):
        core[i] = x + shift(SHIFT_CORE); shell[i] = core[i] + shift(SHIFT_SHELL)
        if k not in sh: del shell[i]
    top = {"off": "    &TOPOLOGY\n      CONNECTIVITY off\n      DISABLE_EXCLUSION_LISTS\n    &END TOPOLOGY\n",
           "generate": "    &TOPOLOGY\n      CONN_FILE_FORMAT generate\n    &END TOPOLOGY\n",
           "psf": "    &TOPOLOGY\n      CONNECTIVITY PSF\n      CONN_FILE_NAME sio2.psf\n      EXCLUDE_EI 1-2\n      EXCLUDE_VDW 1-2\n    &END TOPOLOGY\n"}[topo]
    mol = lambda i: " H2O %d" % (i // 3 + 1) if topo == "generate" else ""
    centre = lambda i, core, shell: (1 - sh[atoms[i][0]][3]) * core[i] + sh[atoms[i][0]][3] * shell[i] if i in shell else core[i]
    def coordinates(core, shell):
        s = lines("COORD", [fmt(k, centre(i, core, shell)) + mol(i) for i, (k, _) in enumerate(atoms)])
        s += lines("CORE_COORD", [fmt(atoms[i][0], core[i], i + 1) for i in shell])
        return s + lines("SHELL_COORD", [fmt(atoms[i][0], shell[i], i + 1) for i in shell])
    run = lambda sub, *a, **kw: write(f"{OUT}/{name}/{sub}", *a, **kw)
    atomic = "  &PROPERTIES\n    &ATOMIC\n      ENERGY T\n    &END ATOMIC\n  &END PROPERTIES\n"
    co = coordinates(core, shell)
    for kind in ("spme", "pme", "pme_narrow_one_rank", "pme_narrow_distributed"): run(kind, "ENERGY_FORCE", ff, ewald(kind, cell, 0), cell, co, top)
    for kind in ("spme", "pme"): run(kind + "_atomic_energies", "ENERGY_FORCE", ff, ewald(kind, cell, 0), cell, co, top, extra=atomic)
    for kind in ("spme", "pme"): run(kind + "_stress_finite_differences", "DEBUG", ff, ewald(kind, cell, 0), cell, co, top)
    # finite differences of the energy for the second atom with a shell (the first of the "second particles" of the pairs in pme.F)
    a = sorted(shell)[min(1, len(shell) - 1)]
    for part, base in (("core", core), ("shell", shell)):
        for ax in range(3):
            for sg in (-1, 1):
                moved = dict(base); moved[a] = base[a] + (sg * STEP) * UNIT[ax]
                c2 = coordinates(moved, shell) if part == "core" else coordinates(core, moved)
                run(f"pme_moved/atom{a+1}_{part}_{'xyz'[ax]}{'-+'[sg > 0]}", "ENERGY", ff, ewald("pme", cell, 0), cell, c2, top, stress="NONE")
    if not use_ewald: continue
    # plain Ewald sum: cores and shells as atoms of their own, connected by a harmonic bond; no charge interaction within a pair
    names = sorted({k for k, _ in atoms}); charges = dict(re.findall(r"&CHARGE\s+ATOM +(\w+)\s+CHARGE +(\S+)", ff)); parts = []
    for k in names: parts += [(k + "c", k, sh[k][0]), (k + "s", k, sh[k][1])] if k in sh else [(k, k, float(charges[k]))]
    out = lambda k: k + "s" if k in sh else k
    nb = section(ff, "NONBONDED"); done = set()
    def ren(m):
        p = m.group(2).split(); q = [out(x) if x in names else x for x in p]; done.add(frozenset(q)); return m.group(1) + " ".join(q)
    nb = re.sub(r"(ATOMS +)(.*)", ren, nb)
    zero = "".join(f"        &LENNARD-JONES\n          ATOMS {p[0]} {q[0]}\n          EPSILON 0.0\n          RCUT [angstrom] 10.4\n          SIGMA 1.0\n        &END LENNARD-JONES\n"
                   for i, p in enumerate(parts) for q in parts[i:] if frozenset((p[0], q[0])) not in done)
    nb = nb.replace("&NONBONDED\n", "&NONBONDED\n" + zero)
    # cores and shells are closer than the close contacts that CP2K checks for
    f2 = "    &NEIGHBOR_LISTS\n      GEO_CHECK F\n    &END NEIGHBOR_LISTS\n    &FORCEFIELD\n" + "".join(f"      &CHARGE\n        ATOM {p}\n        CHARGE {q}\n      &END CHARGE\n" for p, _, q in parts)
    f2 += "".join(f"      &BOND\n        ATOMS {k}c {k}s\n        K [eV*angstrom^-2] {sh[k][2]}\n        KIND HARMONIC\n        R0 0.0\n      &END BOND\n" for k in names if k in sh)
    f2 += nb + "\n" + (section(ff, "SPLINE") + "\n" if "&SPLINE" in ff else "") + "    &END FORCEFIELD"
    rows = []
    for i, (k, _) in enumerate(atoms): rows += [fmt(k + "c", core[i]), fmt(k + "s", shell[i])] if i in shell else [fmt(k, core[i])]
    kinds = "".join(f"    &KIND {p}\n      ELEMENT {e}\n    &END KIND\n" for p, e, _ in parts)
    pairs = [n + 1 for n, r in enumerate(rows) if r.split()[0] in {k + "c" for k in sh}]  # numbers of the cores; the shell is the next atom
    t2 = "    &TOPOLOGY\n      CONN_FILE_FORMAT generate\n      EXCLUDE_EI 1-2\n      EXCLUDE_VDW 1-2\n      &GENERATE\n        BONDLENGTH_MAX [angstrom] 0.2\n"
    t2 += "".join(f"        &BOND ADD\n          ATOMS {n} {n + 1}\n        &END BOND\n" for n in pairs) + "      &END GENERATE\n    &END TOPOLOGY\n"
    run("ewald", "ENERGY_FORCE", f2, ewald("ewald", cell, 0), cell, lines("COORD", rows), t2, kinds=kinds)
print("systems", len(SYSTEMS))
