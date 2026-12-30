from __future__ import annotations

import argparse
import json
import subprocess
from pathlib import Path

from compare_material import PROJECT, real_properties, recorded_case, synthetic_cases


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--suite", choices=("smoke", "full"), default="smoke")
    parser.add_argument("--tangent", choices=("analytic", "fd"), default="fd")
    parser.add_argument("--history-limit", type=int)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    properties = real_properties(args.tangent == "fd")
    cases = synthetic_cases()
    if args.suite == "full":
        cases["recorded_wall_toe"] = recorded_case(args.history_limit)
    work = PROJECT / "build" / "fortran"
    work.mkdir(parents=True, exist_ok=True)
    input_path = work / "reference_input.txt"
    response_path = work / "reference_output.txt"
    with input_path.open("w", encoding="utf-8") as stream:
        stream.write(f"{len(properties)}\n")
        stream.write(" ".join(f"{value:.17g}" for value in properties) + "\n")
        stream.write(f"{len(cases)}\n")
        for path in cases.values():
            stream.write(f"{len(path)}\n")
            for strain in path:
                stream.write(" ".join(f"{value:.17g}" for value in strain) + "\n")
    subprocess.run([str(args.executable.resolve()), str(input_path), str(response_path)], check=True, cwd=work)
    values = [float(value) for line in response_path.read_text(encoding="utf-8").splitlines() for value in line.split()]
    if len(values) % 42 != 0:
        raise RuntimeError("Malformed Fortran response stream")
    responses = [values[index:index + 42] for index in range(0, len(values), 42)]
    result = {
        "implementation": "fortran",
        "module": "direct psumat_cdp.f / cdp_DCM.f",
        "properties": properties,
        "tangent": args.tangent,
        "time_increment": 0.05,
        "cases": {},
    }
    cursor = 0
    for name, path in cases.items():
        records = []
        for strain in path:
            values = responses[cursor]
            cursor += 1
            if len(values) != 42:
                raise RuntimeError(f"Malformed Fortran output at {name}:{len(records)}")
            records.append({
                "strain": values[:3],
                "stress": values[3:6],
                "tangent": values[6:15],
                "statev": values[15:42],
            })
        result["cases"][name] = records
        print(f"fortran: {name}: {len(records)} states", flush=True)
    if cursor != len(responses):
        raise RuntimeError("Unexpected extra Fortran response states")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, separators=(",", ":")), encoding="utf-8")


if __name__ == "__main__":
    main()
