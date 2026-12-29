import csv
import subprocess
import time
import random
import os
from pathlib import Path

os.chdir(Path(__file__).resolve().parent)
subprocess.run(["g++", "-O3", "-std=c++17", "walk.cpp", "-o", "walk"], check=True)
jobs = [(d, n, k) for d in [0.6, 0.3, 0.15] for n in [1024, 4096] for k in range(6)]
random.Random(123).shuffle(jobs)
with open("raw.csv", "w") as out:
    w = csv.writer(out)
    w.writerow("cv rep wall cpu rssKiB delta x y z seed N mean1 se1 mean2 se2 hits cross".split())
    for idx, (d, n, k) in enumerate(jobs):
        for cv in [k % 2, 1 - k % 2]:
            start = time.perf_counter()
            with open("last.csv", "w") as tmp:
                p = subprocess.Popen(
                    ["./walk", str(d), str(n), str(1000 + idx * 10), str(cv)], stdout=tmp
                )
                _, status, r = os.wait4(p.pid, 0)
                p.returncode = os.waitstatus_to_exitcode(status)
                if p.returncode:
                    raise RuntimeError(status)
            wall = time.perf_counter() - start
            with open("last.csv") as f:
                rows = list(csv.reader(f))[1:]
            assert len(rows) == 8
            for row in rows:
                w.writerow([cv, k, wall, r.ru_utime + r.ru_stime, r.ru_maxrss, *row])
            out.flush()
