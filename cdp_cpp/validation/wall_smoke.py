from __future__ import annotations

import argparse
import csv
import json
import runpy
import sys
from pathlib import Path

from shell_smoke import OPENSEESPY, load_interpreter


def arguments(output: Path, max_targets: int, resume: bool):
    args = [
        "run_layered_shell.py", "--output", str(output.resolve()),
        "--max-targets", str(max_targets), "--rows", "20",
        "--step-mm", "0.05", "--initial-step-mm", "0.005", "--minimum-step-mm", "0.001",
        "--physical-loading-beam", "--concrete-model", "cdp", "--concrete-integration", "tangent",
        "--compressive-scale", "1", "--compression-damage-scale", "0", "--compression-recovery", "0.8",
        "--eta", "0.05", "--cdp-fd-tangent", "--steel-model", "usteel02", "--steel-strength-scale", "1",
        "--shell-element", "Shell", "--algorithm", "KrylovNewton", "--fallback-algorithm", "Newton",
        "--convergence-tolerance", "1", "--max-iterations", "200", "--system", "UmfPack",
        "--skip-material-probes", "--checkpoint", "--progress-every", "50",
    ]
    if resume:
        args.append("--resume")
    return args


def run(module: Path, output: Path, max_targets: int, resume: bool):
    load_interpreter(module)
    sys.argv = arguments(output, max_targets, resume)
    runpy.run_path(str(OPENSEESPY / "run_layered_shell.py"), run_name="__main__")


def compare(continuous: Path, resumed: Path):
    def rows(path):
        with path.open(encoding="utf-8-sig", newline="") as stream:
            return list(csv.DictReader(stream))

    expected = rows(continuous / "cyclic_response.csv")
    actual = rows(resumed / "cyclic_response.csv")
    if len(expected) != len(actual) or not expected:
        raise RuntimeError(f"Checkpoint row count mismatch: {len(expected)}, {len(actual)}")
    maximum = 0.0
    for expected_row, actual_row in zip(expected, actual):
        if expected_row["stage"] != actual_row["stage"]:
            raise RuntimeError("Checkpoint stage mismatch")
        for key in expected_row:
            if key != "stage":
                maximum = max(maximum, abs(float(expected_row[key]) - float(actual_row[key])))
    summary = {
        "continuous_states": len(expected),
        "resumed_states": len(actual),
        "maximum_absolute_response_difference": maximum,
        "continuous_analysis": json.loads((continuous / "analysis_settings.json").read_text(encoding="utf-8")),
        "resumed_analysis": json.loads((resumed / "analysis_settings.json").read_text(encoding="utf-8")),
    }
    print(json.dumps(summary, indent=2))
    if maximum > 1.0e-10:
        raise RuntimeError("Checkpoint responses differ from the continuous analysis")
    print("PASS: short wall analysis and checkpoint resume match the continuous run")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    subparsers = parser.add_subparsers(dest="command", required=True)
    run_parser = subparsers.add_parser("run")
    run_parser.add_argument("--module", type=Path, required=True)
    run_parser.add_argument("--output", type=Path, required=True)
    run_parser.add_argument("--max-targets", type=int, default=2)
    run_parser.add_argument("--resume", action="store_true")
    compare_parser = subparsers.add_parser("compare")
    compare_parser.add_argument("continuous", type=Path)
    compare_parser.add_argument("resumed", type=Path)
    args = parser.parse_args()
    if args.command == "run":
        run(args.module, args.output, args.max_targets, args.resume)
    else:
        compare(args.continuous, args.resumed)
