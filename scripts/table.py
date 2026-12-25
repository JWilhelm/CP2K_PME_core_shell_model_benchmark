#!/usr/bin/env python3
"""Tables of all test cases. Usage: table.py <folder with master, charges_only, full_implementation>. SPME is the reference, energies in Ha, forces in Ha/bohr."""
import os, re, sys
O, STEP = sys.argv[1], 0.002 / 0.529177210903
def read(tag, system, run):
    f = f"{O}/{tag}/{system}/{run}/run.out"
    if not os.path.exists(f): return None
    t = open(f, errors="replace").read()
    e = re.search(r"ENERGY\| Total FORCE_EVAL.*?(\S+)\n", t)
    if not e: return None
    d = {"energy": float(e.group(1)), "done": "PROGRAM ENDED" in t}
    for name, title in (("atom", "Atomic forces"), ("core", "Core particle forces"), ("shell", "Shell particle forces")):
        m = re.search(r"FORCES\| %s.*?\n.*?\n(.*?)FORCES\| Sum" % title, t, re.S)
        d[name] = {int(l.split()[1]): [float(x) for x in l.split()[2:5]] for l in m.group(1).split("\n") if len(l.split()) > 4} if m else {}
    m = re.search(r"STRESS\| Analytical stress tensor.*?\n.*?\n(.*?)STRESS\| 1/3", t, re.S)
    if m: d["stress"] = {i: [float(x) for x in l.split()[2:5]] for i, l in enumerate(m.group(1).strip().split("\n"))}
    m = re.search(r"Mulliken Atomic Energies(.*?)Potential energy \(Atomic\): *(\S+)\s+Potential energy \(Total\) : *(\S+)", t, re.S)
    if m:
        d["atomic"] = {int(l.split()[0]): [float(l.split()[-1])] for l in m.group(1).split("\n") if re.match(r"\s*\d+ .*\d$", l)}
        d["sum"], d["total"] = float(m.group(2)), float(m.group(3))
    return d
diff = lambda a, b: max([abs(x - y) for k in a for x, y in zip(a[k], b[k])], default=0.0)
forces = lambda d, r: max(diff(d[k], r[k]) for k in ("atom", "core", "shell"))
fmt = lambda x: x if isinstance(x, str) else "%.1E" % x
def compare(d, r, what):
    if d is None: return "crash"
    if what == "energy": return abs(d["energy"] - r["energy"])
    return forces(d, r) if what == "forces" else diff(d["stress"], r["stress"])
def ewald_forces(system, r):  # the Ewald run has cores and shells as atoms of their own
    e = read("full_implementation", system, "ewald")
    if e is None: return None, None
    n, worst = 0, 0.0
    for i in sorted(r["atom"]):
        parts = ("core", "shell") if i in r["core"] else ("atom",)
        for p in parts:
            n += 1; worst = max(worst, max(abs(x - y) for x, y in zip(e["atom"][n], r[p][i])))
    return abs(e["energy"] - r["energy"]), worst
S = sorted(os.listdir(f"{O}/full_implementation")); T = ("master", "charges_only", "full_implementation")
print("### Energy, forces and stress tensor: largest difference between PME and SPME\n")
print("| System | " + " | ".join(f"{q}, {t}" for q in ("energy", "forces") for t in T) + " | stress (bar), full_implementation |\n|" + "---|" * 8)
for s in S:
    r = read("full_implementation", s, "spme"); d = {t: read(t, s, "pme") for t in T}
    print(f"| {s} | " + " | ".join(fmt(compare(d[t], r, q)) for q in ("energy", "forces") for t in T) + f" | {fmt(compare(d['full_implementation'], r, 'stress'))} |")
print("\n### Real-space grid distributed over two MPI ranks (Ewald parameter 1.2 1/Angstrom; cells that are too small keep the replicated grid): largest difference from PME on one rank with this pull request\n")
print("| System | grid | " + " | ".join(f"{q}, {t}" for q in ("energy", "forces") for t in T) + " |\n|" + "---|" * 8)
for s in S:
    r = read("full_implementation", s, "pme_narrow_one_rank"); d = {t: read(t, s, "pme_narrow_distributed") for t in T}
    t = open(f"{O}/full_implementation/{s}/pme_narrow_distributed/run.out").read()
    print(f"| {s} | {'distributed' if 'Real space distribution over' in t else 'replicated'} | " + " | ".join(fmt(compare(d[t], r, q)) for q in ("energy", "forces") for t in T) + " |")
print("\n### PME with the pull request against references that do not use SPME\n")
print("| System | energy, plain Ewald | forces, plain Ewald | force on a core, finite differences | force on a shell, finite differences | virial, finite differences | the same for SPME |\n|" + "---|" * 7)
for s in S:
    r = read("full_implementation", s, "pme"); e, f = ewald_forces(s, r); row = [e, f] if e is not None else ["not run"] * 2
    moved = f"{O}/full_implementation/{s}/pme_moved"; a = int(re.match(r"atom(\d+)_", sorted(os.listdir(moved))[0]).group(1))
    for part in ("core", "shell"):
        E = lambda x, g: read("full_implementation", s, f"pme_moved/atom{a}_{part}_{x}{g}")["energy"]
        row.append(max(abs(-(E(x, "+") - E(x, "-")) / (2 * STEP) - r[part][a][i]) for i, x in enumerate("xyz")))
    for kind in ("pme", "spme"):
        t = open(f"{O}/full_implementation/{s}/{kind}_stress_finite_differences/run.out", errors="replace").read()
        v = re.search(r"DEBUG\| Difference pv_virial.*?\n(.*?)DEBUG\| Sum", t, re.S).group(1)
        row.append(max(abs(float(x)) for x in re.findall(r"-?\d+\.\d+", v)))
    print(f"| {s} | " + " | ".join(fmt(x) for x in row) + " |")
print("\n### Atomic energies with PME: difference between their sum and the total energy, and largest difference from SPME\n")
print("| System | " + " | ".join(f"sum, {t}" for t in T) + " | single atoms, full_implementation |\n|" + "---|" * 5)
for s in S:
    r = read("full_implementation", s, "spme_atomic_energies"); row = []
    for t in T:
        d = read(t, s, "pme_atomic_energies"); row.append("crash" if d is None else abs(d["sum"] - d["total"]) if "sum" in d else "?")
    print(f"| {s} | " + " | ".join(map(fmt, row)) + f" | {fmt(diff(d['atomic'], r['atomic']) if d and 'atomic' in d else '?')} |")
