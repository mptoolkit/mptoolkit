"""Check that refusing a second scalar fixed point preserves existing files."""

import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


class IApplyDegeneracy(unittest.TestCase):
    def test_rejection_before_save(self):
        with tempfile.TemporaryDirectory(prefix="mptk-iapply-") as tmp:
            # Force scratch pages to spill even for the two-site cell.
            env = dict(os.environ, MP_PAGESIZE="8192", MP_CACHESIZE="8192")

            def run(*args, status=0):
                result = subprocess.run(args, cwd=tmp, env=env, capture_output=True, text=True, timeout=20)
                self.assertEqual(result.returncode, status, result.stdout + result.stderr)
                return result.stderr

            # Entangle each pair across the seam. The projector then
            # forces every cell to choose the same Neel orientation.
            run(model, "-o", "lat")
            run(construct, "-l", "lat", "-o", "neel", "0.5:-0.5")
            run(apply, "lat:prod_unit(cells=2,I(1)+Sp(1)*Sm(2))", "neel", "dimers")
            projector = "lat:prod_unit(cells=2,0.5*I(0)-2*Sz(0)*Sz(1))"
            source = Path(tmp, "dimers")
            target = Path(tmp, "neel")
            original = source.read_bytes(), target.read_bytes()
            for output in ("fresh", "dimers", "neel"):
                with self.subTest(output=output):
                    error = run(apply, "-f", projector, "dimers", output, status=1)
                    self.assertIn("second scalar +1", error)
                    self.assertNotIn("--legacy-canonical", error)
                    self.assertEqual((source.read_bytes(), target.read_bytes()), original)
                    self.assertFalse(Path(tmp, "fresh").exists())

            # Forced replacement still works, and the new heap can be read.
            identity = "lat:prod_unit(I(0))"
            run(apply, "-f", identity, "dimers", "neel")
            self.assertNotEqual(target.read_bytes(), original[1])
            run(apply, identity, "neel", "neel")
            run(apply, identity, "neel", "copy")


if __name__ == "__main__":
    model, construct, apply = [Path(p).resolve() for p in sys.argv[1:]]
    unittest.main(argv=[sys.argv[0]])
