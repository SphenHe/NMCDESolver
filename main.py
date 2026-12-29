"""NMCDESolver: run the IAEA-PWR-3D benchmark with a selected C++ backend."""

import argparse
import csv
import json
import math
import subprocess
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CASE_NAME = "IAEA-PWR-3D"
DEFAULT_INPUT = ROOT / "input/IAEA-PWR-3D_280.json"
SOLVERS = {"wost": "WoStSolver", "wos": "WoSSolver", "drw": "DRWSolver"}


GENERATIONS = 40
HEIGHTS = 76
CHANNELS = ("fast", "thermal", "p3")
GLOBAL_IDS = range(-6, 0)
CHECKPOINTS = (10, 20, 30, GENERATIONS)


def solver_name(value: str) -> str:
    key = value.lower().removesuffix("solver")
    if key not in SOLVERS:
        raise argparse.ArgumentTypeError("choose wost, wos or drw")
    return key


def build(name: str) -> Path:
    """Build one backend directly with g++, without requiring CMake."""
    src = ROOT / "src"
    include = ROOT / "include"
    folder = ROOT / "build" / "cli"
    folder.mkdir(parents=True, exist_ok=True)
    binary = folder / name
    sources = [
        src / f"{unit}.cpp"
        for unit in ("main", "Geometry", "Iteration", "IAEAPWR3D", "Random", name)
    ]
    if name != SOLVERS["drw"]:
        sources.append(src / "Sphere.cpp")
    files = [*sources, *include.glob("*.hpp"), Path(__file__)]
    if not binary.exists() or any(p.stat().st_mtime_ns > binary.stat().st_mtime_ns for p in files):
        with tempfile.TemporaryDirectory(dir=folder) as tmp:
            exe = Path(tmp) / name
            subprocess.run(
                ["g++", "-std=c++17", "-O3", "-march=native", "-I", include, *sources, "-o", exe],
                check=True,
            )
            exe.replace(binary)
    return binary


def profiles(folder: Path) -> float:
    """Normalize final detector responses and return the 20-generation growth estimate."""
    with (folder / "raw.csv").open() as f:
        data = {(int(i), int(g)): float(x) for i, g, x in csv.reader(f)}
    expected = (len(GLOBAL_IDS) + HEIGHTS * len(CHANNELS)) * len(CHECKPOINTS)
    if len(data) != expected or not all(map(math.isfinite, data.values())):
        raise ValueError("Incomplete or non-finite response data")

    def global_mean(generation):
        return sum(data[i, generation] for i in GLOBAL_IDS) / len(GLOBAL_IDS)

    previous = global_mean(20)
    final = global_mean(GENERATIONS)

    if min(previous, final) <= 0:
        raise ValueError("Cannot normalize non-positive global integrals")
    with (folder / "profiles.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["z_cm", *CHANNELS])
        for height in range(HEIGHTS):
            first = len(CHANNELS) * height
            fast, thermal, power = (
                data[first + offset, GENERATIONS] / final for offset in range(3)
            )
            writer.writerow([2.5 + 5 * height, fast / 0.135, thermal / 0.135, power])
    return (final / previous) ** (1 / 20)


def unique_fields(pairs: list) -> dict:
    fields = {}
    for key, value in pairs:
        if key in fields:
            raise ValueError(f"duplicate field: {key}")
        fields[key] = value
    return fields


def load_input(path: Path) -> dict:
    """Validate the entire case before applying any command-line overrides."""
    data = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique_fields)
    if not isinstance(data, dict):
        raise TypeError("expected a JSON object")
    required = {"case", "solver", "tip_cm", "histories", "seed"}
    if missing := required - data.keys():
        raise ValueError(f"missing fields: {', '.join(sorted(missing))}")
    if extra := data.keys() - required:
        raise ValueError(f"unknown fields: {', '.join(sorted(extra))}")
    if data["case"] not in (CASE_NAME, "Q9"):
        raise ValueError(f"only case {CASE_NAME} is supported")
    data["case"] = CASE_NAME
    if not isinstance(data["solver"], str):
        raise TypeError("solver must be a string")
    data["solver"] = solver_name(data["solver"])
    for key in ("tip_cm", "histories", "seed"):
        if type(data[key]) is not int:
            raise TypeError(f"{key} must be an integer")
    if data["tip_cm"] not in (280, 300):
        raise ValueError("tip_cm must be 280 or 300")
    validate_budget(data["histories"], data["seed"])
    return data


def validate_budget(histories: int, seed: int) -> None:
    if not 1 <= histories <= 2147483647 or not 0 <= seed < 2**63:
        raise ValueError("histories must be a positive int32 and seed a nonnegative int64")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="3D two-group Monte Carlo neutron diffusion solver (IAEA-PWR-3D)"
    )
    parser.add_argument("--list-solvers", action="store_true")
    parser.add_argument(
        "--input",
        type=Path,
        default=DEFAULT_INPUT,
        help="IAEA-PWR-3D JSON file (default: input/IAEA-PWR-3D_280.json); explicit options override file values",
    )
    parser.add_argument("--solver", type=solver_name, choices=SOLVERS)
    parser.add_argument("--tip", type=int, choices=[280, 300])
    parser.add_argument("--histories", type=int, help="initial histories per group")
    parser.add_argument("--seed", type=int)
    parser.add_argument("--output", type=Path, help="new output directory; must not already exist")
    args = parser.parse_args()
    if args.list_solvers:
        return args
    try:
        config = load_input(args.input)
    except (OSError, TypeError, ValueError, argparse.ArgumentTypeError) as exc:
        parser.error(f"{args.input}: {exc}")
    for option in ("solver", "tip", "histories", "seed"):
        if getattr(args, option) is None:
            setattr(args, option, config["tip_cm" if option == "tip" else option])
    try:
        validate_budget(args.histories, args.seed)
    except ValueError as exc:
        parser.error(str(exc))
    if args.output and args.output.exists():
        parser.error("output directory already exists; refusing to overwrite")
    return args


def create_output(args, name: str) -> Path:
    if args.output:
        folder = args.output.resolve()
        folder.mkdir(parents=True)
    else:
        root = ROOT / "output" / name
        root.mkdir(parents=True, exist_ok=True)
        folder = Path(tempfile.mkdtemp(prefix=f"{args.tip}_", dir=root))
    return folder


def run_backend(exe: Path, args, folder: Path) -> float:
    """Measure only the backend process, not compilation or postprocessing."""
    start = time.perf_counter()
    with (folder / "raw.csv").open("w") as raw, (folder / "run.log").open("w") as log:
        subprocess.run(
            [str(exe), str(args.tip), str(args.histories), str(GENERATIONS), str(args.seed)],
            stdout=raw,
            stderr=log,
            check=True,
        )
    return time.perf_counter() - start


def main() -> None:
    args = parse_args()
    if args.list_solvers:
        for key, name in SOLVERS.items():
            print(key, name)
        return
    name = SOLVERS[args.solver]
    exe = build(name)
    folder = create_output(args, name)
    effective = {
        "case": CASE_NAME,
        "tip_cm": args.tip,
        "solver": args.solver,
        "histories": args.histories,
        "seed": args.seed,
    }
    (folder / "input.json").write_text(json.dumps(effective, indent=2) + "\n", encoding="utf-8")
    print(folder, flush=True)
    wall = run_backend(exe, args, folder)
    lines = (folder / "run.log").read_text().splitlines()
    result = {
        "solver": name,
        "case": CASE_NAME,
        "tip_cm": args.tip,
        "histories": args.histories,
        "generations": GENERATIONS,
        "seed": args.seed,
        "k_eff": profiles(folder),
        "wall_s": wall,
        "cpu_s": float(lines[-1].split()[0]),
        "peak_MiB": int(lines[-2].split()[1]) / 1024,
    }
    text = json.dumps(result, indent=2, allow_nan=False)
    (folder / "summary.json").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
