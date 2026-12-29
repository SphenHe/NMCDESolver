"""Build independent legacy baselines and optionally run the IAEA-PWR-3D budget sweep."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import random
import subprocess
import time

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT.parent / "WoSt-IAEA-PWR-3D/variance/pair.cpp"
VARIANTS = {"star": [], "mirror": ["-DREFERENCE_MIRROR"], "drw": ["-DREFERENCE_DRW"]}


def build(directory):
    directory.mkdir(parents=True, exist_ok=True)
    for method, flags in VARIANTS.items():
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-march=native",
                "-O3",
                "-DCHECKPOINT_INTERVAL=10",
                *flags,
                SOURCE,
                "-o",
                directory / method,
            ],
            check=True,
        )


def run_case(job):
    method, tip, histories, repeat = job
    stem = ROOT / "q" / f"{method}_{tip}_{histories}_{repeat}"
    seed = 40000 + repeat * 100 + histories + 10 * tip
    command = [ROOT / method, str(tip), str(histories), "40", str(seed), ".05", "1", "2"]
    start = time.monotonic()
    with stem.with_suffix(".csv").open("w") as out, stem.with_suffix(".log").open("w") as log:
        subprocess.run(command, stdout=out, stderr=log, check=True)
    stem.with_suffix(".wall").write_text(str(time.monotonic() - start))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--build-only", type=Path, metavar="DIR", help="Compile without running the sweep"
    )
    destination = parser.parse_args().build_only
    build(destination or ROOT)
    if destination is not None:
        return
    (ROOT / "q").mkdir(exist_ok=True)
    jobs = [
        (method, tip, n, repeat)
        for method in VARIANTS
        for tip in (280, 300)
        for n in (768, 1536, 3072, 6144)
        for repeat in range(6)
    ]
    random.Random(8172).shuffle(jobs)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(run_case, jobs))


if __name__ == "__main__":
    main()
