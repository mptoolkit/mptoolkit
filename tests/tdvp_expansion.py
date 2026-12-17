#!/usr/bin/env python3
"""Check that one-site TDVP uses -m only as a truncation ceiling."""

import argparse
from pathlib import Path
import re
import subprocess
import tempfile
import unittest


class TDVPExpansion(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="mptk-tdvp-expansion-")
        self.addCleanup(self.temp.cleanup)
        self.run_tool(ARGS.model, "-o", "lat")

    def run_tool(self, program, *args):
        result = subprocess.run([program, *args], cwd=self.temp.name, text=True,
                                capture_output=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return result.stdout

    def check_expansion(self, program, state, cap, *options):
        limit = [] if cap is None else ["-m", str(cap)]
        # Disable the per-sector minimum so we can test the proportional
        # request at every site, independent of the sampled symmetry sectors.
        output = self.run_tool(program, "-w", state, "-H", "lat:H_J1", "-o", f"out-{cap}",
                               "-t", "0.1", "-r", "1e-8", "-v", "-v", "--post-sector", "0",
                               "--post-factor", "0.1", *limit, *options)
        rows = [tuple(map(int, row)) for row in re.findall(
            r"Site=(-?\d+) StatesOld=(\d+) StatesTrunc=(\d+) StatesPostExp=(\d+)", output)]
        self.assertTrue(rows, output)
        for site, old, kept, expanded in rows:
            self.assertLessEqual(kept, old if cap is None else min(old, cap), f"site {site}")
            self.assertLessEqual(expanded, kept + (old + 9) // 10, f"site {site}, old={old}, kept={kept}")
        self.assertTrue(any(expanded > kept for _, _, kept, expanded in rows), output)
        sites = [site for site, *_ in rows]
        steps = set(zip(sites, sites[1:]))
        self.assertIn((2, 1), steps)
        self.assertIn((1, 2), steps)
        return steps

    def test_finite(self):
        self.run_tool(ARGS.construct, "-l", "lat", "-o", "psi", "--finite",
                      ":".join(["0.5:-0.5"] * 10))
        for cap in (None, 1000, 2):
            with self.subTest(cap=cap):
                self.check_expansion(ARGS.tdvp, "psi", cap, "-n", "2", "-s", "2")

    def test_infinite(self):
        # Sites 0 and 3 exercise the two additional iTDVP boundary SVDs.
        self.run_tool(ARGS.construct, "-l", "lat", "-o", "psi", "0.5:-0.5:0.5:-0.5")
        for cap in (None, 1000):
            with self.subTest(cap=cap):
                steps = self.check_expansion(ARGS.itdvp, "psi", cap, "-n", "1", "-s", "1")
                self.assertIn((1, 0), steps)
                self.assertIn((2, 3), steps)

    def test_ibc(self):
        self.run_tool(ARGS.construct, "-l", "lat", "-o", "psi", "0.5:-0.5:0.5:-0.5")
        self.run_tool(ARGS.ibc_create, "psi", "-o", "ibc", "--boundary-lambda")
        for cap in (None, 1000):
            with self.subTest(cap=cap):
                self.check_expansion(ARGS.ibc_tdvp, "ibc", cap, "-n", "1", "-s", "1",
                                     "--fixed-window", "--ewleft", "-4", "--ewright", "3")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for tool in ("model", "construct", "tdvp", "itdvp", "ibc-create", "ibc-tdvp"):
        parser.add_argument("--" + tool, type=lambda path: Path(path).resolve(), required=True)
    ARGS, remaining = parser.parse_known_args()
    unittest.main(argv=[__file__, *remaining])
