import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


class Regression(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.reference = Path(tmp.name)
        subprocess.run(
            [
                sys.executable,
                str(ROOT / "experiments/convergence/qrun.py"),
                "--build-only",
                tmp.name,
            ],
            check=True,
        )

    def test_backends(self):
        for name, old in [("WoStSolver", "star"), ("wos", "mirror"), ("drw", "drw")]:
            with self.subTest(solver=name), tempfile.TemporaryDirectory() as tmp:
                out = Path(tmp) / "run"
                cmd = [
                    sys.executable,
                    str(ROOT / "main.py"),
                    "--solver",
                    name,
                    "--histories",
                    "768",
                    "--seed",
                    "43568",
                    "--output",
                    str(out),
                ]
                subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
                ref = subprocess.run(
                    [str(self.reference / old), "280", "768", "40", "43568", ".05", "1", "2"],
                    check=True,
                    capture_output=True,
                )
                self.assertEqual(len(ref.stdout.splitlines()), 936)
                self.assertTrue((out / "raw.csv").read_bytes() == ref.stdout, old)
                self.assertGreater(json.loads((out / "summary.json").read_text())["k_eff"], 0)
                with (out / "profiles.csv").open() as f:
                    self.assertEqual(len(list(csv.DictReader(f))), 76)
                self.assertEqual(subprocess.run(cmd, capture_output=True).returncode, 2)
