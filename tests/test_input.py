import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CLI = [sys.executable, str(ROOT / "main.py")]


class CaseInput(unittest.TestCase):
    def test_override_and_replay(self):
        with tempfile.TemporaryDirectory() as tmp:
            first = Path(tmp) / "first"
            replay = Path(tmp) / "replay"
            cmd = CLI + ["--input", ROOT / "input/IAEA-PWR-3D_300.json", "--output", first]
            cmd += ["--solver", "DRWSolver", "--histories", "768", "--seed", "0"]
            subprocess.run(cmd, cwd=tmp, check=True, capture_output=True)
            snapshot = first / "input.json"
            self.assertEqual(
                json.loads(snapshot.read_text()),
                {
                    "case": "IAEA-PWR-3D",
                    "tip_cm": 300,
                    "solver": "drw",
                    "histories": 768,
                    "seed": 0,
                },
            )
            subprocess.run(
                CLI + ["--input", snapshot, "--output", replay],
                cwd=tmp,
                check=True,
                capture_output=True,
            )
            for name in ("raw.csv", "profiles.csv"):
                self.assertEqual((first / name).read_bytes(), (replay / name).read_bytes())

    def test_legacy_case_name(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = Path(tmp) / "legacy.json"
            out = Path(tmp) / "run"
            data = json.loads((ROOT / "input/IAEA-PWR-3D_280.json").read_text())
            data.update(case="Q9", histories=768, seed=43568)
            config.write_text(json.dumps(data))
            subprocess.run(
                CLI + ["--input", config, "--output", out], check=True, capture_output=True
            )
            for name in ("input.json", "summary.json"):
                self.assertEqual(json.loads((out / name).read_text())["case"], "IAEA-PWR-3D")

    def test_invalid_inputs_fail_before_output(self):
        base = json.loads((ROOT / "input/IAEA-PWR-3D_280.json").read_text())
        invalid = ["{", "[]", "{}", '{"seed": 0, "seed": 1}']
        for key, value in [
            ("case", "unknown"),
            ("tip_cm", 290),
            ("solver", "bad"),
            ("seed", True),
            ("histories", 0),
            ("seed", 2**63),
            ("typo", 1),
        ]:
            invalid.append(json.dumps({**base, key: value}))
        with tempfile.TemporaryDirectory() as tmp:
            config = Path(tmp) / "case.json"
            out = Path(tmp) / "result"
            for text in invalid:
                with self.subTest(text=text):
                    config.write_text(text)
                    result = subprocess.run(
                        CLI + ["--input", config, "--output", out], check=False, capture_output=True
                    )
                    self.assertEqual(result.returncode, 2)
                    self.assertIn(b"case.json", result.stderr)
                    self.assertFalse(out.exists())
