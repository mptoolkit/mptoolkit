"""Check the IBC energy reference for geometric strings and phases."""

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

    def run_tool(self, *args, status=0):
        result = subprocess.run(args, cwd=self.temp.name, capture_output=True, text=True, timeout=20)
        self.assertEqual(result.returncode, status, result.stdout + result.stderr)
        return result

    def evolve(self, wall, h, out, *args, status=0):
        return self.run_tool(tdvp, "-w", wall, "-H", h, "-o", out, "-t", "0.1",
                             "-n", "1", "-s", "1", "-m", "4", "--fixed-window", *args,
                             status=status)

    def check_energy(self, result, expected, steps=1):
        energies = re.findall(r" E=(\S+)", result.stdout)
        self.assertEqual(len(energies), steps + 1, result.stdout)
        for energy in energies:
            self.assertAlmostEqual(float(energy), expected, delta=1e-10)

    def make_wall(self, left, right, spin="1"):
        self.run_tool(model, "-S", spin, "-o", "lat")
        self.run_tool(construct, "-l", "lat", "-o", "L", "--", left)
        self.run_tool(construct, "-l", "lat", "-o", "R", "--", right)
        self.run_tool(create, "L", "R", "-o", "wall", "--boundary-lambda")

    def test_staggered_field(self):
        # Each spin contributes +1 in the Neel state. Joining it to itself
        # must cost zero even when a window edge cuts the two-site cell.
        self.make_wall("0.5:-0.5", "0.5:-0.5", spin="0.5")
        fields = ("sum_k(pi,2*Sz(0))", "sum_kink(-I(0),2*Sz(0))",
                  "sum_unit(sites=2,2*Sz(0)-2*Sz(1))")
        windows = [("--fixed-window",),
                   ("--fixed-window", "--ewleft", "-1", "--ewright", "0"),
                   ("--fixed-window", "--ewleft", "0", "--ewright", "1"),
                   ("--n-expand", "1")]
        for i, field in enumerate(fields):
            for j, args in enumerate(windows):
                with self.subTest(field=field, window=args):
                    out = f"staggered{i}-{j}"
                    result = self.run_tool(tdvp, "-w", "wall", "-H", "lat:" + field,
                                           "-o", out, "-t", "0.1", "-n", "2", "-s", "2",
                                           "-m", "4", *args)
                    self.check_energy(result, 0.0, steps=2)
                    result = self.run_tool(overlap, "--quiet", "--real", "--imag",
                                           "wall", out + ".t0.2")
                    z = complex(*map(float, result.stdout.split()))
                    self.assertAlmostEqual(z, 1.0, delta=1e-10)

    def test_complex_boundary_phase(self):
        # The leading diagonal advances by i per site, so the right
        # environment must use -i. The odd sites have Sz = 0, giving
        # real site energies (1, 0, 1, 0) on this product state.
        self.make_wall("1:0:-1:0", "1:0:-1:0")
        result = self.evolve("wall", "lat:sum_kink(i*I(0),Sz(0))", "out")
        self.check_energy(result, 0.0)
        result = self.run_tool(overlap, "--quiet", "--real", "--imag", "wall", "out.t0.1")
        z = complex(*map(float, result.stdout.split()))
        self.assertAlmostEqual(z, 1.0, delta=1e-10)

    def test_geometric_field(self):
        # g sum_n (1-g)^n = 1. Averaging three identical diagonal
        # entries can change the denominator by one bit and E by one.
        self.make_wall("0", "1")
        g = "(2^(-27)+2^(-52))"
        field = "sum_unit(Sz(0))"
        string = f"sum_string_inner(Sz(0),(1-{g})*I(0),{g}*I(0))"
        for i, h in enumerate((field, string, f"{string}-{field}")):
            with self.subTest(h=h):
                out = f"field{i}"
                self.check_energy(self.evolve("wall", "lat:" + h, out), 0.0)
                result = self.run_tool(overlap, "--quiet", "--real", "--imag", "wall", out + ".t0.1")
                z = complex(*map(float, result.stdout.split()))
                self.assertAlmostEqual(z, 1.0, delta=1e-10)

    def test_rounded_cell_product(self):
        # (1+2d)(1-d)^2 = 1-g. At distance n the n crossing pairs
        # give -2 n g^2 (1-g)^(n-1), summing to -2 for every g > 0.
        self.make_wall("1:1:1", "-1:-1:-1")
        for i, d in enumerate(("2^(-10)", "(2^(-27)-3*2^(-52))", "2^(-27)", "2^(-37)")):
            g = f"((3-2*{d})*{d}*{d})"
            for pos in (0, 2):
                with self.subTest(d=d, pos=pos):
                    factors = [f"1-{d}"] * 3
                    factors[pos] = f"1+2*{d}"
                    p = "*".join(f"(({f})*I({j}))" for j, f in enumerate(factors))
                    h = f"lat:sum_unit(I(0))+{g}*{g}*sum_string_inner(sites=3,Sz(0),{p},Sz(0))"
                    out = f"product{i}-{pos}"
                    if i == 0:
                        self.check_energy(self.evolve("wall", h, out), -2.0)
                    else:
                        result = self.evolve("wall", h, out, status=1)
                        self.assertIn("unresolved MPO decay", result.stderr)
                        self.assertFalse(Path(self.temp.name, out + ".t0.1").exists())

    def test_nonuniform_diagonal(self):
        # Changing only the unoccupied spin-zero entry leaves the wall
        # energy at -2, but can round the cell trace to exactly one.
        self.make_wall("1:1:1", "-1:-1:-1")
        d = "(2^(-27)-3*2^(-52))"
        g = f"((3-2*{d})*{d}*{d})"
        a = f"((1+2*{d})*I(0)-2^(-52)*(I(0)-Sz(0)*Sz(0)))"
        p = f"{a}*((1-{d})*I(1))*((1-{d})*I(2))"
        h = f"lat:sum_unit(I(0))+{g}*{g}*sum_string_inner(sites=3,Sz(0),{p},Sz(0))"
        result = self.evolve("wall", h, "out", status=1)
        self.assertIn("unresolved MPO decay", result.stderr)
        self.assertFalse(Path(self.temp.name, "out.t0.1").exists())

    def test_exact_cell_product(self):
        self.make_wall("0:0", "0:0")
        for i, (a, b) in enumerate((("2", "0.5"), ("1+i", "(1-i)*0.5"))):
            with self.subTest(a=a, b=b):
                p = f"(({a})*I(0))*(({b})*I(1))"
                h = f"lat:sum_string_inner(sites=2,Sz(0),{p},Sz(0))"
                result = self.evolve("wall", h, f"exact{i}", "-W", "lat:I(0)")
                self.check_energy(result, 1.0)

    def test_cell_gap(self):
        self.run_tool(model, "-S", "1", "-o", "lat")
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
        for spin, length, factors in ((1, 2, ["-1", "exp(i*pi)"]),
                                      (1, 3, ["exp(i*2*pi/3)"]),
                                      (7, 3, ["exp(-i*2*pi/3)", "exp(i*4*pi/3)"])):
            # Sz annihilates this background, so the string contributes
            # nothing and the local window identity supplies all the energy.
            label = f"{spin}-{length}"
            lat, state, wall = f"lat{label}", f"zero{label}", f"wall{label}"
            self.run_tool(model, "-S", str(spin), "-o", lat)
            self.run_tool(construct, "-l", lat, "-o", state, ":".join(["0"] * length))
            self.run_tool(create, state, "-o", wall, "--boundary-lambda")
            for i, factor in enumerate(factors):
                with self.subTest(spin=spin, factor=factor):
                    h = f"{lat}:sum_string_inner(Sz(0),({factor})*I(0),Sz(0))"
                    result = self.evolve(wall, h, f"out{label}-{i}", "-W", f"{lat}:I(0)")
                    self.check_energy(result, 1.0)

    def test_damped_cosine(self):
        # Averaging seven identical diagonal entries can halve a gap of
        # 2^-51. The resulting phase error is of order one.
        self.run_tool(model, "-S", "3", "-o", "lat")
        self.run_tool(construct, "-l", "lat", "-o", "L", "1:1:-1:-1")
        self.run_tool(construct, "-l", "lat", "-o", "R", "--", "-1:-1:1:1")
        self.run_tool(create, "L", "R", "-o", "wall", "--boundary-lambda")
        cases = [(10, "i"), (51, "i"), (53, "i"), (53, "exp(i*pi/2)")]
        for i, (n, phase) in enumerate(cases):
            with self.subTest(n=n, phase=phase):
                factor = f"{phase}*(1-2^(-{n}))*I(0)"
                a = f"sum_string_inner(Sz(0),{factor},Sz(0))"
                b = f"sum_string_inner(Sz(0),-{factor},Sz(0))"
                h = f"lat:sum_unit(I(0))+2^(-{2*n+1})*(i*{a}-i*{b})"
                out = f"cos{i}"
                if n == 10:
                    # Only even distances 2m contribute. The 2m pairs
                    # across the wall give -4m (1-r)^2 r^(2m-1).
                    r = 1 - 2**(-n)
                    self.check_energy(self.evolve("wall", h, out), -4*r/(1+r)**2)
                else:
                    result = self.evolve("wall", h, out, status=1)
                    self.assertIn("unresolved MPO decay", result.stderr)
                    self.assertFalse(Path(self.temp.name, out + ".t0.1").exists())

    def test_decay_hidden_by_trace(self):
        # With 51 equal entries the averaged factors can multiply to
        # exactly one. Check the stored factors even for a zero trace gap.
        self.run_tool(model, "-S", "25", "-o", "lat")
        self.run_tool(construct, "-l", "lat", "-o", "zero", "0:0:0:0:0")
        self.run_tool(create, "zero", "-o", "wall", "--boundary-lambda")
        factor = "(1-2^(-50))*exp(-i*4*pi/5)"
        h = f"lat:sum_string_inner(Sz(0),{factor}*I(0),Sz(0))"
        result = self.evolve("wall", h, "out", "-W", "lat:I(0)", status=1)
        self.assertIn("unresolved MPO decay", result.stderr)


if __name__ == "__main__":
    model, construct, create, tdvp, overlap = [Path(p).resolve() for p in sys.argv[1:]]
    unittest.main(argv=[sys.argv[0]])
