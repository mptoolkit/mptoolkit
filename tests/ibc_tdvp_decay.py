"""Check the IBC energy reference when a geometric decay is close to unity."""

from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest


class IBCDecay(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="mptk-ibc-decay-")
        self.addCleanup(self.temp.cleanup)
        self.run_tool(model, "-S", "1", "-o", "lat")

    def run_tool(self, *args, status=0):
        result = subprocess.run(args, cwd=self.temp.name, capture_output=True, text=True, timeout=20)
        self.assertEqual(result.returncode, status, result.stdout + result.stderr)
        return result

    def evolve(self, wall, h, out, *args, status=0):
        return self.run_tool(tdvp, "-w", wall, "-H", h, "-o", out, "-t", "0.1",
                             "-n", "1", "-s", "1", "-m", "4", "--fixed-window", *args,
                             status=status)

    def check_energy(self, result, expected):
        energies = re.findall(r" E=(\S+)", result.stdout)
        self.assertEqual(len(energies), 2, result.stdout)
        for energy in energies:
            self.assertAlmostEqual(float(energy), expected, delta=1e-10)

    def test_cell_gap(self):
        self.run_tool(construct, "-l", "lat", "-o", "right", "0:1")
        for length, spins in ((1, "0"), (2, "0:0")):
            left, wall = f"left{length}", f"wall{length}"
            self.run_tool(construct, "-l", "lat", "-o", left, spins)
            self.run_tool(create, left, "right", "-o", wall, "--boundary-lambda")
            # For q = 1 - 2^-40 the one-site gap is below 1e-12, while
            # 1 - q^2 is resolvable. Even a real decay within a few
            # ulps of unity (n = 50) can carry the full wall energy.
            for n in (39, 40, 41, 50):
                with self.subTest(length=length, n=n):
                    h = (f"lat:2^(-{2*n})*sum_string_inner(Sz(0),(1-2^(-{n}))*I(0),"
                         "Sz(0)*Sz(0)-Sz(0))")
                    out = f"out{length}-{n}"
                    unresolved = n >= 41 or (n == 40 and length == 1)
                    result = self.evolve(wall, h, out, status=1 if unresolved else 0)
                    if unresolved:
                        self.assertIn("unresolved MPO decay", result.stderr)
                        self.assertIn(f"{length}-site cell", result.stderr)
                        self.assertFalse(Path(self.temp.name, out + ".t0.1").exists())
                    else:
                        # The traceless decomposition gives d/6 at distance d.
                        # Summing (1-q)^2 d q^(d-1) over d >= 1 gives one.
                        self.check_energy(result, 1/6)

        # Charged channels have zero trace source, but the Hamiltonian
        # environments still use their diagonal factors.
        q = "(1-2^(-40))*I(0)"
        exchange = f"sum_string_inner(Sp(0),{q},Sp(0))+sum_string_inner(Sm(0),{q},Sm(0))"
        result = self.evolve("wall1", "lat:" + exchange, "exchange", status=1)
        self.assertIn("unresolved MPO decay", result.stderr)

    def test_commensurate_phases(self):
        for length, factors in ((2, ["-1", "exp(i*pi)"]), (3, ["exp(i*2*pi/3)"])):
            # Sz annihilates this background, so the string contributes
            # nothing and the local window identity supplies all the energy.
            state, wall = f"zero{length}", f"wall{length}"
            self.run_tool(construct, "-l", "lat", "-o", state, ":".join(["0"] * length))
            self.run_tool(create, state, "-o", wall, "--boundary-lambda")
            for i, factor in enumerate(factors):
                with self.subTest(factor=factor):
                    h = f"lat:sum_string_inner(Sz(0),({factor})*I(0),Sz(0))"
                    result = self.evolve(wall, h, f"out{length}-{i}", "-W", "lat:I(0)")
                    self.check_energy(result, 1.0)


if __name__ == "__main__":
    model, construct, create, tdvp = [Path(p).resolve() for p in sys.argv[1:]]
    unittest.main(argv=[sys.argv[0]])
