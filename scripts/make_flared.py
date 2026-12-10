#!/usr/bin/env python3
"""Flare the plus end of a MADDY microtubule: bend the top monomers of every protofilament
outward, as in a curled GDP protofilament, keeping all longitudinal contacts closed.

Monomer k from the top of each PF (k = 1 .. n, counted from the first flared one) gets the
outward tilt theta = k * dtheta; positions follow the curled chain, so each monomer's bottom
site sits on the top site of the one below (site offset R_MON along the monomer axis).

usage: make_flared.py xyz.pdb ang.pdb out_xyz.pdb out_ang.pdb [--monomers 2] [--dtheta 0.2]
Angle PDB columns: x = fi, y = psi (PF azimuth), z = theta (outward tilt), radians.
"""
import argparse
import math

R_MON = 2.0


def read(path):
    lines = open(path).read().splitlines()
    atoms = {}
    for n, line in enumerate(lines):
        if line.startswith("ATOM"):
            key = (line[21], int(line[22:26]), line[12:16].strip())
            atoms[key] = (n, [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return lines, atoms


def axis(fi, psi, theta):
    """Third column of M = Rz(psi) Ry(theta) Rx(fi): the monomer's long axis."""
    cf, sf, ct, st, cp, sp = (math.cos(fi), math.sin(fi), math.cos(theta), math.sin(theta),
                              math.cos(psi), math.sin(psi))
    return (cp * st * cf + sp * sf, sp * st * cf - cp * sf, ct * cf)


def put(lines, n, v):
    line = lines[n]
    lines[n] = line[:30] + "".join(f"{c:8.3f}" for c in v) + line[54:]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("xyz")
    ap.add_argument("ang")
    ap.add_argument("out_xyz")
    ap.add_argument("out_ang")
    ap.add_argument("--monomers", type=int, default=2)
    ap.add_argument("--dtheta", type=float, default=0.2)
    a = ap.parse_args()
    xl, xyz = read(a.xyz)
    al, ang = read(a.ang)
    for chain in sorted({c for c, _, _ in xyz if c != "X"}):
        # monomers of this PF from bottom to top: alpha (CA) below beta (CB) in each dimer
        mons = sorted((k for k in xyz if k[0] == chain), key=lambda k: (k[1], k[2] != "CA"))
        first = len(mons) - a.monomers
        below = mons[first - 1]
        r = xyz[below][1]
        fi, psi, th = ang[below][1]
        top = [r[i] + R_MON * e for i, e in enumerate(axis(fi, psi, th))]
        for k, key in enumerate(mons[first:], start=1):
            fi, psi, _ = ang[key][1]
            theta = th + k * a.dtheta
            e = axis(fi, psi, theta)
            r = [top[i] + R_MON * e[i] for i in range(3)]
            top = [r[i] + R_MON * e[i] for i in range(3)]
            put(xl, xyz[key][0], r)
            put(al, ang[key][0], (fi, psi, theta))
    open(a.out_xyz, "w").write("\n".join(xl) + "\n")
    open(a.out_ang, "w").write("\n".join(al) + "\n")


if __name__ == "__main__":
    main()
