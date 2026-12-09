#!/usr/bin/env python3
"""Frame-by-frame max |difference| between two DCD files (pure Python, no numpy).

usage: compare_dcd.py a.dcd b.dcd [--every N]
"""
import struct
import sys


def read_dcd(path):
    data = open(path, "rb").read()
    pos = 0

    def block():
        nonlocal pos
        (n,) = struct.unpack_from("i", data, pos)
        b = data[pos + 4 : pos + 4 + n]
        pos += n + 8
        return b

    block()  # header
    block()  # title
    (natoms,) = struct.unpack("i", block())
    frames = []
    while pos < len(data):
        xyz = [struct.unpack("%df" % natoms, block()) for _ in range(3)]
        frames.append(xyz)
    return natoms, frames


def main():
    a, b = sys.argv[1], sys.argv[2]
    every = int(sys.argv[sys.argv.index("--every") + 1]) if "--every" in sys.argv else 1
    na, fa = read_dcd(a)
    nb, fb = read_dcd(b)
    if na != nb:
        sys.exit("atom counts differ: %d vs %d" % (na, nb))
    n = min(len(fa), len(fb))
    print("%d atoms, %d/%d frames" % (na, len(fa), len(fb)))
    worst = 0.0
    for k in range(0, n, every):
        d = max(abs(u - v) for c in range(3) for u, v in zip(fa[k][c], fb[k][c]))
        worst = max(worst, d)
        print("frame %5d  max|diff| = %.3e" % (k, d))
    print("worst max|diff| = %.3e" % worst)


if __name__ == "__main__":
    main()
