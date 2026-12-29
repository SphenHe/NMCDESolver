import random
import subprocess as sp
import time
import concurrent.futures
import os
from pathlib import Path

os.chdir(Path(__file__).resolve().parent)
Path("validation").mkdir(exist_ok=True)


def task(job):
    m, t, n, r = job
    f = Path(f"validation/{m}_{t}_{n}_{r}")
    start = time.monotonic()
    with f.with_suffix(".csv").open("w") as out, f.with_suffix(".log").open("w") as log:
        sp.run(
            ["./" + m, str(t), str(n), "40", str(831705 + 100 * t + r), ".05", "1", "2"],
            stdout=out,
            stderr=log,
            check=True,
        )
    f.with_suffix(".wall").write_text(str(time.monotonic() - start))


jobs = [
    (m, t, n, r)
    for m, n in [("drw", 16384), ("mirror", 3072), ("star", 3072)]
    for t in [280, 300]
    for r in range(8)
]
random.Random(4091).shuffle(jobs)
with concurrent.futures.ThreadPoolExecutor(4) as pool:
    list(pool.map(task, jobs))
