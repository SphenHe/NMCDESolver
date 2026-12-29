import subprocess
import csv
import time
import os
from pathlib import Path

os.chdir(Path(__file__).resolve().parent)
with open("memory.csv", "w") as out:
    w = csv.writer(out)
    w.writerow(["N", "cv", "VmHWM_KiB"])
    for n in [1024, 4096]:
        for cv in [0, 1]:
            p = subprocess.Popen(
                ["./walk", ".3", str(n), "3000", str(cv)], stdout=subprocess.DEVNULL
            )
            peak = 0
            while p.poll() is None:
                try:
                    for line in Path(f"/proc/{p.pid}/status").read_text().splitlines():
                        if line.startswith("VmHWM:"):
                            peak = max(peak, int(line.split()[1]))
                except (FileNotFoundError, ProcessLookupError):
                    pass
                time.sleep(0.01)
            assert p.returncode == 0 and peak > 0
            w.writerow([n, cv, peak])
with open("../WoSt-3D/audit/data.csv") as f:
    expected = next(csv.DictReader(f))
p = subprocess.Popen(["./walk", ".6", "65536", "0", "0"], stdout=subprocess.PIPE, text=True)
try:
    got = next(csv.DictReader(p.stdout))
    for k in expected:
        assert abs(float(got[k]) - float(expected[k])) < 1e-11, (k, got[k], expected[k])
    print("Original first point regression passed:", got)
finally:
    p.terminate()
    p.wait()
