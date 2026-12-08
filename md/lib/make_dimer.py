#!/usr/bin/env python3
"""Disulfide-linked dimer from a martinize monomer: topology (.itp) and coarse-grained structure (.pdb).

The dimer topology is the one martinize.py writes with "-cys auto" for two chains linked through Cys:
chain A and chain B as one moleculetype "<name>_A+<name>_B", every bonded term duplicated for chain B,
and a 0.24 nm constraint between the two Cys side-chain beads (SC1). Chain B is placed by a 180 degree
rotation of chain A about an axis through the point 0.12 nm beyond Cys SC1, so the two SC1 beads sit
0.24 nm apart and the chains extend in opposite directions.

    python3 md/lib/make_dimer.py --itp X_A.itp --pdb X_CG_monomer.pdb --name X --out-itp X_A+X_B.itp --out-pdb X_CG.pdb
"""
import argparse
import math
import re

SECTIONS_ATOMIDX = {"bonds": 2, "constraints": 2, "angles": 3, "dihedrals": 4, "pairs": 2, "exclusions": 100}


def parse_itp(path):
    head, sections, order, cur = [], {}, [], None
    for line in open(path):
        m = re.match(r"\s*\[\s*(\w+)\s*\]", line)
        if m:
            cur = m.group(1); order.append(cur); sections[cur] = []; continue
        if cur is None: head.append(line)
        else: sections[cur].append(line.rstrip("\n"))
    return head, order, sections


def shift(line, n_idx, off):
    body, _, comment = line.partition(";")
    f = body.split()
    if not f: return line
    for i in range(min(n_idx, len(f))): f[i] = str(int(f[i]) + off)
    return "  ".join(f) + ("  ;" + comment if comment else "")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--itp", required=True); ap.add_argument("--pdb", required=True); ap.add_argument("--name", required=True)
    ap.add_argument("--cys", type=int, default=0, help="Cys residue number for the disulfide (default: first Cys)")
    ap.add_argument("--out-itp", required=True); ap.add_argument("--out-pdb", required=True)
    a = ap.parse_args()
    head, order, sec = parse_itp(a.itp)
    atoms = [l for l in sec["atoms"] if l.strip() and not l.strip().startswith(";")]
    natom = len(atoms); nres = max(int(l.split()[2]) for l in atoms)
    cys_sc = [int(l.split()[0]) for l in atoms if l.split()[3] == "CYS" and l.split()[4] == "SC1"
              and (a.cys == 0 or int(l.split()[2]) == a.cys)]
    if not cys_sc: raise SystemExit("no Cys SC1 bead in " + a.itp)
    sc = cys_sc[0]
    mol = f"{a.name}_A+{a.name}_B"
    out = [f'; MARTINI coarse-grained topology for "{mol}": two chains of {a.name} linked through Cys (written by make_dimer.py)\n',
           "\n[ moleculetype ]\n; Name         Exclusions\n", f"{mol}   1\n"]
    for s in order:
        if s == "moleculetype": continue
        out.append(f"\n[ {s} ]\n")
        lines = [l for l in sec[s] if l.strip()]
        if s == "atoms":
            b = []
            for l in lines:
                if l.strip().startswith(";"): b.append(l); continue
                body, _, com = l.partition(";"); f = body.split()
                f[0] = str(int(f[0]) + natom); f[2] = str(int(f[2]) + nres); f[5] = str(int(f[5]) + natom)
                b.append("  ".join(f) + ("  ;" + com if com else ""))
            out += [l + "\n" for l in lines] + [l + "\n" for l in b if not l.strip().startswith(";")]
        else:
            n_idx = SECTIONS_ATOMIDX.get(s, 2) or 0
            data = [l for l in lines if not l.strip().startswith(";")]
            out += [l + "\n" for l in lines] + [shift(l, n_idx, natom) + "\n" for l in data]
            if s == "constraints":
                out.append(f"  {sc}  {sc + natom}  1  0.24000 ; Cys-bonds/special link\n")
    if "constraints" not in order:
        out.append(f"\n[ constraints ]\n  {sc}  {sc + natom}  1  0.24000 ; Cys-bonds/special link\n")
    open(a.out_itp, "w").writelines(out)

    # coordinates
    beads = [l for l in open(a.pdb) if l.startswith(("ATOM", "HETATM"))]
    xyz = [[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in beads]
    s_i = sc - 1; bb_i = s_i - 1
    v = [xyz[s_i][k] - xyz[bb_i][k] for k in range(3)]; nv = math.sqrt(sum(x * x for x in v)); v = [x / nv for x in v]
    P = [xyz[s_i][k] + 1.2 * v[k] for k in range(3)]
    t = [1.0, 0.0, 0.0] if abs(v[0]) < 0.9 else [0.0, 1.0, 0.0]
    u = [v[1] * t[2] - v[2] * t[1], v[2] * t[0] - v[0] * t[2], v[0] * t[1] - v[1] * t[0]]
    nu = math.sqrt(sum(x * x for x in u)); u = [x / nu for x in u]
    def rot(p):
        d = [p[k] - P[k] for k in range(3)]; du = sum(d[k] * u[k] for k in range(3))
        return [P[k] + 2 * du * u[k] - d[k] for k in range(3)]
    lines = []
    for chain, coords in (("A", xyz), ("B", [rot(p) for p in xyz])):
        for l, p in zip(beads, coords):
            lines.append(l[:21] + chain + l[22:30] + "%8.3f%8.3f%8.3f" % tuple(p) + l[54:].rstrip("\n"))
        lines.append("TER")
    lines.append("END")
    open(a.out_pdb, "w").write("\n".join(lines) + "\n")
    print(f"{mol}: {2 * natom} beads; SC1 {sc} - SC1 {sc + natom} constraint 0.24 nm")


if __name__ == "__main__":
    main()
