from __future__ import annotations

import argparse
import importlib
import json
import math
import subprocess
import sys
from pathlib import Path


PROJECT = Path(__file__).resolve().parents[1]


def strain_path():
    anchors = (0.0, 0.001, 0.002, 0.0025, -0.001, -0.0025, 0.001, 0.003, 0.0,
               -0.003, 0.002, 0.0, 0.004, -0.004, 0.001, -0.001, 0.004)
    path = [anchors[0]]
    for target in anchors[1:]:
        start = path[-1]
        intervals = max(1, math.ceil(abs(target - start) / 1.0e-4))
        for index in range(1, intervals + 1):
            fraction = index / intervals
            path.append(start + fraction * (target - start))
    return path


def run_case(module: Path, executable: Path, work: Path, modulus: float, strength: float, path: list[float]):
    work.mkdir(parents=True, exist_ok=True)
    input_path = work / f"qdlib_{int(strength / 1e6)}.txt"
    response_path = work / f"qdlib_{int(strength / 1e6)}_response.txt"
    with input_path.open("w", encoding="utf-8") as stream:
        stream.write(f"{modulus:.17g} {strength:.17g} 0.001\n{len(path)}\n")
        for strain in path:
            stream.write(f"{strain:.17g}\n")
    subprocess.run([str(executable.resolve()), str(input_path.resolve()), str(response_path.resolve())], check=True, cwd=work)
    values = [[float(value) for value in line.split()] for line in response_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if len(values) != len(path) or any(len(row) != 7 for row in values):
        raise RuntimeError("Malformed qdlib response")

    sys.path.insert(0, str(module.resolve()))
    ops = importlib.import_module("openseespywin.opensees")
    ops.wipe()
    ops.uniaxialMaterial("USTEEL02", 1, modulus, strength, 0.001)
    ops.testUniaxialMaterial(1)
    records = []
    maximum_stress = 0.0
    maximum_tangent = 0.0
    for expected in values:
        strain = expected[0]
        ops.setStrain(strain)
        stress = ops.getStress()
        tangent = ops.getTangent()
        if ops.getStrain() != strain or not math.isfinite(stress) or not math.isfinite(tangent):
            raise RuntimeError(f"Invalid OpenSees response at strain {strain}")
        stress_error = abs(stress - expected[1])
        tangent_error = abs(tangent - expected[2])
        maximum_stress = max(maximum_stress, stress_error)
        maximum_tangent = max(maximum_tangent, tangent_error)
        records.append({"strain": strain, "fortran_stress": expected[1], "cpp_stress": stress,
                        "fortran_tangent": expected[2], "cpp_tangent": tangent})
    if maximum_stress > 0.05 or maximum_tangent > 1.0:
        raise RuntimeError(f"qdlib mismatch: stress={maximum_stress}, tangent={maximum_tangent}")
    return {"states": len(records), "modulus": modulus, "yield_strength": strength,
            "maximum_absolute_stress_error_Pa": maximum_stress,
            "maximum_absolute_tangent_error_Pa": maximum_tangent,
            "records": records}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--module", type=Path, required=True)
    parser.add_argument("--fortran-exe", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    path = strain_path()
    work = args.output.parent / "qdlib"
    cases = [run_case(args.module, args.fortran_exe, work, E, fy, path)
             for E, fy in ((203.0e9, 435.0e6), (205.0e9, 450.0e6))]
    summary = {"path_states_per_case": len(path), "cases": [{key: value for key, value in case.items() if key != "records"} for case in cases]}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({"summary": summary, "cases": cases}, separators=(",", ":")), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    print(f"PASS: {sum(case['states'] for case in cases)} USTEEL02 states match qdlib.for")


if __name__ == "__main__":
    main()
