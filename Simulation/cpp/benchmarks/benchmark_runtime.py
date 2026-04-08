#!/usr/bin/env python3
"""
Benchmark plague_rats_cpp by timing runs across multiple t_end values.

Fits total_wall_time = setup_cost + days_per_second * t_end to separate
fixed startup overhead from per-day simulation cost.

Usage:
    python benchmark_runtime.py [--binary PATH] [--config PATH]
                                [--t-end-values D [D ...]]
                                [--repeats N] [--output-dir PATH]
"""

import argparse
import subprocess
import tempfile
import time
import shutil
import sys
from pathlib import Path

import numpy as np
import yaml


DEFAULT_BINARY = Path(__file__).parent.parent / "build" / "plague_rats_cpp"
DEFAULT_CONFIG = Path(__file__).parent.parent / "configs" / "run.yaml"
DEFAULT_T_END_VALUES = [10, 30, 60, 120, 180, 365]
DEFAULT_REPEATS = 5


def run_simulation(binary: Path, config_path: Path) -> float:
    """Run the simulation once and return wall-clock time in seconds."""
    t_start = time.perf_counter()
    result = subprocess.run(
        [str(binary), str(config_path)],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.PIPE,
        check=False,
    )
    elapsed = time.perf_counter() - t_start
    if result.returncode != 0:
        stderr_text = result.stderr.decode().strip()
        raise RuntimeError(f"Simulation failed (exit {result.returncode}):\n{stderr_text}")
    return elapsed


def make_temp_config(base_config: dict, t_end: float, output_dir: Path) -> Path:
    """Write a temp YAML config with the given t_end, redirecting output to a scratch dir."""
    config = yaml.safe_load(yaml.dump(base_config))  # deep copy via round-trip
    config["simulation"]["t_end"] = float(t_end)
    config["output"]["directory"] = str(output_dir) + "/"

    temp_file = Path(tempfile.mktemp(suffix=".yaml"))
    temp_file.write_text(yaml.dump(config))
    return temp_file


def benchmark_t_end(
    binary: Path,
    base_config: dict,
    t_end: float,
    repeats: int,
    scratch_dir: Path,
) -> tuple[float, float]:
    """Return (mean_seconds, std_seconds) over `repeats` runs at t_end days."""
    output_dir = scratch_dir / f"t{t_end}"
    output_dir.mkdir(parents=True, exist_ok=True)

    config_path = make_temp_config(base_config, t_end, output_dir)
    times = []
    try:
        for i in range(repeats):
            # Clear output so disk flush cost is consistent
            for f in output_dir.iterdir():
                f.unlink()
            elapsed = run_simulation(binary, config_path)
            times.append(elapsed)
            print(f"  t_end={t_end:6.0f}d  run {i+1}/{repeats}: {elapsed:.3f}s")
    finally:
        config_path.unlink(missing_ok=True)

    return float(np.mean(times)), float(np.std(times))


def fit_linear(t_end_values: list[float], mean_times: list[float]) -> tuple[float, float]:
    """Fit wall_time = setup_cost + time_per_day * t_end via least squares."""
    days = np.array(t_end_values, dtype=float)
    times = np.array(mean_times, dtype=float)
    A = np.column_stack([np.ones_like(days), days])
    setup_cost, time_per_day = np.linalg.lstsq(A, times, rcond=None)[0]
    return float(setup_cost), float(time_per_day)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=DEFAULT_BINARY)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--t-end-values", type=float, nargs="+", default=DEFAULT_T_END_VALUES)
    parser.add_argument("--repeats", type=int, default=DEFAULT_REPEATS)
    parser.add_argument("--output-dir", type=Path, default=None)
    args = parser.parse_args()

    if not args.binary.exists():
        sys.exit(f"Binary not found: {args.binary}\nDid you build with cmake?")
    if not args.config.exists():
        sys.exit(f"Config not found: {args.config}")

    base_config = yaml.safe_load(args.config.read_text())

    scratch_root = args.output_dir or Path(tempfile.mkdtemp(prefix="plague_rats_bench_"))
    scratch_root.mkdir(parents=True, exist_ok=True)
    owns_scratch = args.output_dir is None

    t_end_values = sorted(args.t_end_values)
    mean_times = []
    std_times = []

    print(f"Binary : {args.binary}")
    print(f"Config : {args.config}")
    print(f"t_end values : {t_end_values}")
    print(f"Repeats      : {args.repeats}")
    print()

    try:
        for t_end in t_end_values:
            mean_s, std_s = benchmark_t_end(
                args.binary, base_config, t_end, args.repeats, scratch_root
            )
            mean_times.append(mean_s)
            std_times.append(std_s)
    finally:
        if owns_scratch:
            shutil.rmtree(scratch_root, ignore_errors=True)

    setup_cost, time_per_day = fit_linear(t_end_values, mean_times)

    print()
    print("── Results ─────────────────────────────────────────────")
    print(f"  {'t_end (days)':>14}  {'mean (s)':>10}  {'std (s)':>10}")
    for t_end, mean_s, std_s in zip(t_end_values, mean_times, std_times):
        print(f"  {t_end:>14.0f}  {mean_s:>10.3f}  {std_s:>10.3f}")
    print()
    print("  Linear fit:  wall_time = setup_cost + time_per_day × t_end")
    print(f"    setup_cost   = {setup_cost:.3f} s")
    print(f"    time_per_day = {time_per_day:.4f} s/day")
    if time_per_day > 0:
        sim_rate = 1.0 / time_per_day
        print(f"    simulation rate = {sim_rate:.1f} sim-days/s")
    print("─────────────────────────────────────────────────────────")


if __name__ == "__main__":
    main()
