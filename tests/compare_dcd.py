#!/usr/bin/env python3
"""Frame-by-frame max |difference| between two DCD files (pure Python, no numpy).

usage: compare_dcd.py a.dcd b.dcd [--every N]
"""

import argparse
import math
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
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("a")
    parser.add_argument("b")
    parser.add_argument("--every", type=int, default=1)
    parser.add_argument(
        "--atol",
        type=float,
        default=None,
        help="fail if any coordinate differs by more than this tolerance",
    )
    args = parser.parse_args()
    if args.every < 1 or (args.atol is not None and args.atol < 0):
        parser.error("--every must be positive and --atol nonnegative")
    a, b, every = args.a, args.b, args.every
    na, fa = read_dcd(a)
    nb, fb = read_dcd(b)
    if na != nb:
        sys.exit("atom counts differ: %d vs %d" % (na, nb))
    if len(fa) != len(fb) or not fa:
        sys.exit("frame counts differ or empty: %d vs %d" % (len(fa), len(fb)))
    if not all(
        math.isfinite(v) for fs in (fa, fb) for f in fs for axis in f for v in axis
    ):
        sys.exit("nonfinite coordinate in DCD")
    n = len(fa)
    print("%d atoms, %d/%d frames" % (na, len(fa), len(fb)))
    worst = 0.0
    for k in range(0, n, every):
        d = max(abs(u - v) for c in range(3) for u, v in zip(fa[k][c], fb[k][c]))
        worst = max(worst, d)
        print("frame %5d  max|diff| = %.3e" % (k, d))
    print("worst max|diff| = %.3e" % worst)
    if args.atol is not None:
        # Never let display subsampling hide a failure between displayed frames.
        worst_all = max(
            abs(u - v)
            for x, y in zip(fa, fb)
            for ax, ay in zip(x, y)
            for u, v in zip(ax, ay)
        )
        if worst_all > args.atol:
            sys.exit("tolerance exceeded: %.6g > %.6g" % (worst_all, args.atol))


if __name__ == "__main__":
    main()
