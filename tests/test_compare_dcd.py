"""Validation must fail closed: missing frames, NaNs, and undisplayed errors count."""

from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).with_name("compare_dcd.py")


def write(path, frames):
    def block(data):
        return struct.pack("i", len(data)) + data + struct.pack("i", len(data))

    data = block(b"CORD" + bytes(80)) + block(bytes(164)) + block(struct.pack("i", 1))
    for value in frames:
        for axis in range(3):
            data += block(struct.pack("f", value))
    path.write_bytes(data)


class ComparisonChecks(unittest.TestCase):
    def check_pair(self, a, b, expected, extra=()):
        with tempfile.TemporaryDirectory() as folder:
            x, y = Path(folder) / "a.dcd", Path(folder) / "b.dcd"
            write(x, a)
            write(y, b)
            p = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(x),
                    str(y),
                    "--atol",
                    "0.001",
                    *extra,
                ],
                capture_output=True,
            )
            self.assertEqual(p.returncode == 0, expected, p.stderr.decode())

    def test_equal(self):
        self.check_pair([1, 2], [1, 2], True)

    def test_missing_frame(self):
        self.check_pair([1, 2], [1], False)

    def test_empty(self):
        self.check_pair([], [], False)

    def test_nonfinite(self):
        self.check_pair([1], [float("nan")], False)

    def test_subsample_cannot_hide_error(self):
        self.check_pair([1, 2, 3], [1, 2.1, 3], False, ("--every", "2"))


if __name__ == "__main__":
    unittest.main()
