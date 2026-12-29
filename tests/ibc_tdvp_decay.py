"""Check the IBC energy reference when a geometric decay is close to unity."""

from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest


class IBCDecay(unittest.TestCase):
    def test_cell_gap(self):
        with tempfile.TemporaryDirectory(prefix="mptk-ibc-decay-") as tmp:
            def run(*args, status=0):
                result = subprocess.run(args, cwd=tmp, capture_output=True, text=True, timeout=20)
                self.assertEqual(result.returncode, status, result.stdout + result.stderr)
                return result

            run(model, "-S", "1", "-o", "lat")
            run(construct, "-l", "lat", "-o", "right", "0:1")
            for length, spins in ((1, "0"), (2, "0:0")):
                left, wall = f"left{length}", f"wall{length}"
                run(construct, "-l", "lat", "-o", left, spins)
                run(create, left, "right", "-o", wall, "--boundary-lambda")
                # For q = 1 - 2^-40 the one-site gap is below 1e-12, while
                # 1 - q^2 is resolvable. The adjacent powers test both sides.
                for n in (39, 40, 41):
                    with self.subTest(length=length, n=n):
                        h = (f"lat:2^(-{2*n})*sum_string_inner(Sz(0),(1-2^(-{n}))*I(0),"
                             "Sz(0)*Sz(0)-Sz(0))")
                        out = f"out{length}-{n}"
                        unresolved = n == 41 or (n == 40 and length == 1)
                        result = run(tdvp, "-w", wall, "-H", h, "-o", out, "-t", "0.1",
                                     "-n", "1", "-s", "1", "-m", "4", "--fixed-window",
                                     status=1 if unresolved else 0)
                        if unresolved:
                            self.assertIn("unresolved MPO decay", result.stderr)
                            self.assertIn(f"{length}-site cell", result.stderr)
                            self.assertFalse(Path(tmp, out + ".t0.1").exists())
                        else:
                            # The traceless decomposition gives d/6 at distance d.
                            # Summing (1-q)^2 d q^(d-1) over d >= 1 gives one.
                            energies = re.findall(r" E=(\S+)", result.stdout)
                            self.assertEqual(len(energies), 2, result.stdout)
                            for energy in energies:
                                self.assertAlmostEqual(float(energy), 1/6, delta=1e-10)

            # Charged channels have zero trace source, but the Hamiltonian
            # environments still use their diagonal factors.
            q = "(1-2^(-40))*I(0)"
            exchange = f"sum_string_inner(Sp(0),{q},Sp(0))+sum_string_inner(Sm(0),{q},Sm(0))"
            result = run(tdvp, "-w", "wall1", "-H", "lat:" + exchange, "-o", "exchange",
                         "-t", "0.1", "-n", "1", "-s", "1", "-m", "4", "--fixed-window", status=1)
            self.assertIn("unresolved MPO decay", result.stderr)


if __name__ == "__main__":
    model, construct, create, tdvp = [Path(p).resolve() for p in sys.argv[1:]]
    unittest.main(argv=[sys.argv[0]])
