#!/usr/bin/env python3
"""Write an extended poly-glycine backbone (N, CA, C, O) of a given length as a PDB file.

The backbone is the scaffold on which md/lib/build_aa.tcl places the side chains of the requested
sequence (psfgen mutate + guesscoord). Geometry: standard peptide bond lengths and angles, beta-strand
torsions (phi = -139, psi = 135, omega = 180 degrees).

    python3 md/lib/build_backbone.py --length 5 --out backbone.pdb
"""
import argparse
import math

BOND = {"N-CA": 1.458, "CA-C": 1.525, "C-N": 1.329, "C-O": 1.231}
ANGLE = {"N-CA-C": 111.2, "CA-C-N": 116.2, "C-N-CA": 121.7, "CA-C-O": 120.5}


def sub(a, b): return [a[i] - b[i] for i in range(3)]
def add(a, b): return [a[i] + b[i] for i in range(3)]
def mul(a, s): return [a[i] * s for i in range(3)]
def norm(a):
    n = math.sqrt(sum(x * x for x in a)); return [x / n for x in a]
def cross(a, b): return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def place(a, b, c, bond, angle, torsion):
    """Position of atom d bonded to c, with angle b-c-d and torsion a-b-c-d (degrees)."""
    angle, torsion = math.radians(angle), math.radians(torsion)
    bc = norm(sub(c, b)); n = norm(cross(sub(b, a), bc)); m = cross(n, bc)
    d = [-bond * math.cos(angle), bond * math.sin(angle) * math.cos(torsion), bond * math.sin(angle) * math.sin(torsion)]
    return add(c, add(mul(bc, d[0]), add(mul(m, d[1]), mul(n, d[2]))))


def backbone(length, phi=-139.0, psi=135.0, omega=180.0):
    N = [0.0, 0.0, 0.0]; CA = [BOND["N-CA"], 0.0, 0.0]
    a = math.radians(180.0 - ANGLE["N-CA-C"])
    C = add(CA, [BOND["CA-C"] * math.cos(a), BOND["CA-C"] * math.sin(a), 0.0])
    res = [[N, CA, C]]
    for _ in range(1, length):
        n0, ca0, c0 = res[-1]
        N1 = place(n0, ca0, c0, BOND["C-N"], ANGLE["CA-C-N"], psi)
        CA1 = place(ca0, c0, N1, BOND["N-CA"], ANGLE["C-N-CA"], omega)
        C1 = place(c0, N1, CA1, BOND["CA-C"], ANGLE["N-CA-C"], phi)
        res.append([N1, CA1, C1])
    out = []
    for i, (n, ca, c) in enumerate(res):
        o = place(n, ca, c, BOND["C-O"], ANGLE["CA-C-O"], psi + 180.0)
        out.append((n, ca, c, o))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--length", type=int, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    lines, k = [], 1
    for i, atoms in enumerate(backbone(a.length), start=1):
        names = ["N", "CA", "C", "OT1" if i == a.length else "O"]
        for name, xyz in zip(names, atoms):
            lines.append("ATOM  %5d %-4s GLY A%4d    %8.3f%8.3f%8.3f  1.00  0.00      A    %s" %
                         (k, name if len(name) == 4 else " " + name, i, xyz[0], xyz[1], xyz[2], name[0]))
            k += 1
    lines.append("END")
    open(a.out, "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
