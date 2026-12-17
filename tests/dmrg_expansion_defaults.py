#!/usr/bin/env python3
"""Check DMRG expansion settings and the growth of the environment basis."""

import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile
import unittest


class ExpansionDefaults(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="mptk-dmrg-expansion-")
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
                        MKL_NUM_THREADS="1", MP_PRECISION="17")
        self.run_tool(ARGS.model, "-o", "lat")
        self.serial = 0

    def run_tool(self, program, *args):
        result = subprocess.run([str(program), *map(str, args)], cwd=self.root,
                                env=self.env, text=True, capture_output=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return result.stdout

    def dmrg(self, *options):
        self.serial += 1
        state = f"psi-{self.serial}"
        self.run_tool(ARGS.construct, "-l", "lat", "-o", state, "--finite", "0.5:-0.5:0.5:-0.5")
        return self.run_tool(ARGS.dmrg, "-w", state, "-H", "lat:H_J1", "-m", "4x2", *options)

    def check_settings(self, output, side, algorithm, factor, sector):
        match = re.search(rf"^Using {side}-expansion algorithm: {algorithm} with "
                          r"increment: (\S+) expansion factor: (\S+) per sector: (\d+)$",
                          output, re.MULTILINE)
        self.assertIsNotNone(match, output)
        self.assertEqual(float(match[1]), 1.0)
        self.assertAlmostEqual(float(match[2]), float(factor), delta=1e-14)
        self.assertEqual(int(match[3]), sector)

    def test_default_post_factor(self):
        self.check_settings(self.dmrg(), "post", "rsvd", "0.1", 1)

    def test_keeping_zero_eigenvalues_does_not_enable_expansion(self):
        for algorithm in ("rsvd", "range", "mixing", "fullsvd", "random"):
            with self.subTest(algorithm=algorithm):
                output = self.dmrg("-r", "-1", "-d", "-1", "--post", algorithm,
                                   "--post-factor", "0", "--post-sector", "1")
                rows = re.findall(r"^Sweep=\d+ .* States=(\d+) Extra=(\d+)", output, re.MULTILINE)
                self.assertEqual({int(extra) for _, extra in rows}, {0}, output)
                if algorithm == "fullsvd":
                    self.assertTrue(any(int(kept) > 1 for kept, _ in rows), output)

    def sweep_counts(self, schedule, *options):
        self.serial += 1
        state = f"psi-{self.serial}"
        self.run_tool(ARGS.construct, "-l", "lat", "-o", state, "--finite",
                      ":".join(["0.5:-0.5"] * 8))
        output = self.run_tool(ARGS.dmrg, "-w", state, "-H", "lat:H_J1", "-m", schedule,
                               "--pre", "none", "--post-factor", "0.1", "--post-sector", "0", *options)
        rows = re.findall(r"^Sweep=(\d+) .* States=(\d+) Extra=(\d+) Truncrror=(\S+)", output, re.MULTILINE)
        self.assertTrue(rows, output)
        return [(int(s), int(k), int(x), float(err)) for s, k, x, err in rows]

    def test_sweep_target_drives_growth_in_both_directions(self):
        # The factor alone requests ceil(0.1 * 8) = 1 extra state. Both sweeps
        # should also use the shortfall from the scheduled bond dimension.
        rows = self.sweep_counts("8x2")
        self.assertEqual({s for s, _, x, _ in rows if x > 1}, {1, 2}, rows)

    def test_cutoff_limits_growth_even_before_a_schedule_increase(self):
        for algorithm in ("rsvd", "range", "mixing"):
            with self.subTest(algorithm=algorithm):
                rows = self.sweep_counts("20x3,40", "-r", "1e-4", "--post", algorithm)
                # A small bond that exhausted its spectrum can still grow.
                self.assertTrue(any(s == 2 and err == 0 and x > 2 for s, _, x, err in rows))
                # Once the cutoff discards weight, only ceil(0.1 * m) remains.
                for sweep, allowance in ((3, 2), (4, 4)):
                    extras = [x for s, _, x, err in rows if s == sweep and 0 < err <= 1e-4]
                    self.assertTrue(extras, rows)
                    self.assertEqual(max(extras), allowance, rows)

    def test_eigenvalue_filter_leaves_scheduled_growth_enabled(self):
        # A single-weight filter can stop the SVD with more discarded
        # weight than requested by -r. Sweep 3 still prepares for 40.
        for options in ((), ("-r", "1e-12")):
            with self.subTest(options=options):
                rows = self.sweep_counts("20x3,40", "-d", "1e-4", *options)
                self.assertTrue(any(s == 3 and k < 20 and err > 1e-12 and x > 2
                                    for s, k, x, err in rows), rows)

    def test_taper_scales_the_target_without_changing_truncation(self):
        rows = self.sweep_counts("8x2,8x2z,8")
        # The half-weight sweep can keep eight, but only fills a shortfall
        # to four in addition to its one proportional extra state.
        half = [(k, x) for s, k, x, _ in rows if s == 3]
        self.assertTrue(any(k > 4 for k, _ in half))
        self.assertTrue(all(x <= 1 + max(4 - k, 0) for k, x in half), half)
        self.assertEqual({x for s, _, x, _ in rows if s == 4}, {0})
        self.assertTrue(any(s == 5 and x > 0 for s, _, x, _ in rows))

    def test_zero_taper_also_stops_pre_expansion(self):
        self.run_tool(ARGS.construct, "-l", "lat", "-o", "psi", "--finite",
                      ":".join(["0.5:-0.5"] * 4))
        output = self.run_tool(ARGS.dmrg, "-w", "psi", "-H", "lat:H_J1", "-m", "8z,8",
                               "--pre", "rsvd", "--pre-factor", "0", "--pre-sector", "0", "--post", "none")
        self.assertIn("Number of half-sweeps: 2\n", output)
        rows = re.findall(r"^Sweep=(\d+) .* Env=(\d+)", output, re.MULTILINE)
        self.assertEqual({int(env) for s, env in rows if s == "1"}, {1}, output)
        self.assertTrue(any(s == "2" and int(env) > 1 for s, env in rows), output)

    def test_algorithm_sector_defaults(self):
        for algorithm, sector in (("fullsvd", 1), ("rsvd", 1), ("range", 0), ("random", 0)):
            with self.subTest(algorithm=algorithm):
                output = self.dmrg("--pre", algorithm, "--post", algorithm)
                for side in ("pre", "post"):
                    self.check_settings(output, side, algorithm, "0.1", sector)

    def test_explicit_settings_override_defaults(self):
        for algorithm, sector in (("fullsvd", 0), ("rsvd", 0), ("range", 1), ("random", 1)):
            with self.subTest(algorithm=algorithm):
                output = self.dmrg("--pre", algorithm, "--post", algorithm,
                                   "--pre-sector", sector, "--post-sector", sector,
                                   "--pre-factor", "0.25", "--post-factor", "0.25")
                for side in ("pre", "post"):
                    self.check_settings(output, side, algorithm, "0.25", sector)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for tool in ("model", "construct", "dmrg"):
        parser.add_argument("--" + tool, type=Path, required=True)
    ARGS, remaining = parser.parse_known_args()
    ARGS.model = ARGS.model.resolve()
    ARGS.construct = ARGS.construct.resolve()
    ARGS.dmrg = ARGS.dmrg.resolve()
    unittest.main(argv=[__file__, *remaining])
