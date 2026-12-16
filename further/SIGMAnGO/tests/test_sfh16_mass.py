"""Exercise the mass pipeline's split SFH16 inputs with a stand-in Mass.py."""

import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


LAUNCHER = Path(__file__).resolve().parents[1] / "Mass.sh"
DRIVER = """
from pathlib import Path
import os
import sys

def arg(flag):
    return sys.argv[sys.argv.index(flag) + 1]

gal = arg("-g")
run = gal + "_SFH16"
view = Path(arg("--root")) / gal
refit = Path(os.environ["PRODUCTS"]) / run
assert Path(arg("--ngist-config")) == refit / "CONFIG"
assert (view / (run + "_spatial_binning_maps.fits.gz")).read_bytes() == b"regular bins"
for suffix in ("sfh_maps", "sfh_weights"):
    name = run + "_" + suffix + ".fits"
    assert (view / name).samefile(refit / name)
if os.environ.get("SIMULATE_FAILURE"):
    print("simulated mass failure")
    sys.exit(1)
(view / (run + "_spatial_binning_maps_further.fits")).write_bytes(b"new mass")
"""


class MassLauncherTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.products = self.root / "input runs" / "v3tk_v7.6.8_7000"
        self.scratch = self.root / "scratch"
        self.scratch.mkdir()
        self.script = self.root / LAUNCHER.name
        shutil.copyfile(LAUNCHER, self.script)
        (self.root / "Mass.py").write_text(DRIVER)
        self.gal = "NGC4567_8"
        self.run = self.gal + "_SFH16"
        refit = self.products / self.run
        refit.mkdir(parents=True)
        regular = self.products / self.gal
        regular.mkdir()
        (regular / (self.gal + "_SPATIAL_BINNING_maps.fits.gz")).write_bytes(b"regular bins")
        self.ordinary_mass = regular / (self.gal + "_spatial_binning_maps_further.fits")
        self.ordinary_mass.write_bytes(b"regular mass")
        for name in ("CONFIG", "LOGFILE", self.run + "_sfh_weights.fits", self.run + "_sfh_maps.fits"):
            (refit / name).write_text(name)
        self.mass = refit / (self.run + "_spatial_binning_maps_further.fits")

    def launch(self, *args, fail=False):
        env = dict(PATH=os.environ["PATH"], PYTHON_BIN=sys.executable,
                   PRODUCT_PARENT=str(self.products.parent), PRODUCTS=str(self.products),
                   TMPDIR=str(self.scratch), MPLCONFIGDIR=str(self.root / "matplotlib"))
        if fail:
            env["SIMULATE_FAILURE"] = "1"
        result = subprocess.run(
            ["bash", str(self.script), "7000_SFH16", *args, self.run],
            cwd=self.root, env=env, capture_output=True, text=True,
        )
        self.assertEqual(list(self.scratch.iterdir()), [])
        self.assertEqual(self.ordinary_mass.read_bytes(), b"regular mass")
        return result

    def test_split_inputs_without_plotting_scripts(self):
        result = self.launch("--dry-run")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("PLAN 7000_SFH16 / " + self.gal, result.stdout)
        self.assertFalse(self.mass.exists())
        result = self.launch()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(self.mass.read_bytes(), b"new mass")
        self.assertFalse((self.root / "QC").exists())

    def test_failed_rerun_preserves_existing_mass(self):
        self.mass.write_bytes(b"old mass")
        result = self.launch(fail=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("simulated mass failure", result.stdout)
        self.assertEqual(self.mass.read_bytes(), b"old mass")

    def test_refit_requires_its_own_configuration(self):
        (self.products / self.run / "CONFIG").unlink()
        (self.products / self.gal / "CONFIG").write_text("ordinary configuration")
        self.assertNotEqual(self.launch().returncode, 0)
        self.assertFalse(self.mass.exists())


if __name__ == "__main__":
    unittest.main()
