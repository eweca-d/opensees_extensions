from __future__ import annotations

import argparse
import csv
import importlib
import json
import math
import sys
from pathlib import Path


PROJECT = Path(__file__).resolve().parents[1]
OPENSEESPY = PROJECT.parent / "openseespy"
INPUT = PROJECT.parent / "csw" / "RCSW-L1-0952-096-C17P7-R020-TR00-0001.inp"


def real_properties(finite_difference: bool) -> list[float]:
    sys.path.insert(0, str(OPENSEESPY))
    curves = importlib.import_module("materials").concrete_curves(INPUT)
    define = importlib.import_module("layered_shell_model").define_shell_concrete

    class Capture:
        __file__ = str(OPENSEESPY / "_build" / "opensees_recovery")
        material = None

        def nDMaterial(self, name, *args):
            if name in ("CDPConcrete", "PlaneStressUserMaterial"):
                self.material = (name, args)

    capture = Capture()
    define(
        capture, 1, curves, concrete_model="cdp", compression_recovery=0.8,
        eta=0.05, cdp_fd_tangent=finite_difference,
    )
    if capture.material is None:
        raise RuntimeError("Could not construct the real C45_NEW property array")
    name, args = capture.material
    return list(args[3:] if name == "PlaneStressUserMaterial" else args[1:])


def interpolate_path(targets: list[tuple[float, float, float]], maximum_step: float = 2.0e-5):
    path = [(0.0, 0.0, 0.0)]
    for target in targets:
        start = path[-1]
        intervals = max(1, math.ceil(max(abs(a - b) for a, b in zip(target, start)) / maximum_step))
        for index in range(1, intervals + 1):
            fraction = index / intervals
            path.append(tuple(a + fraction * (b - a) for a, b in zip(start, target)))
    return path


def synthetic_cases() -> dict[str, list[tuple[float, float, float]]]:
    tension_compression = [
        (7.0e-5, 0.0, 0.0), (1.5e-4, 0.0, 0.0), (5.0e-4, 0.0, 0.0),
        (1.0e-3, 0.0, 0.0), (0.0, 0.0, 0.0), (-5.0e-4, 0.0, 0.0),
        (-2.0e-3, 0.0, 0.0), (-8.0e-3, 0.0, 0.0), (-1.0e-3, 0.0, 0.0),
        (0.0, 0.0, 0.0), (5.0e-4, 0.0, 0.0), (0.0, 0.0, 0.0),
    ]
    shear = [
        (0.0, 0.0, 2.0e-4), (0.0, 0.0, 8.0e-4),
        (0.0, 0.0, -8.0e-4), (0.0, 0.0, 2.0e-4), (0.0, 0.0, 0.0),
    ]
    biaxial = [
        (7.0e-5, 7.0e-5, 0.0), (2.5e-4, 1.0e-4, 2.0e-4),
        (-5.0e-4, -1.0e-3, -3.0e-4), (1.5e-4, -2.0e-4, 2.0e-4),
        (0.0, 0.0, 0.0),
    ]
    transverse = [(0.0, strain[0], strain[2]) for strain in tension_compression]
    return {
        "tension_compression": interpolate_path(tension_compression),
        "transverse_cycles": interpolate_path(transverse),
        "biaxial_cycles": interpolate_path(biaxial),
        "cyclic_shear": interpolate_path(shear, 4.0e-5),
    }


def recorded_case(limit: int | None) -> list[tuple[float, float, float]]:
    path = OPENSEESPY / "results" / "csw_static_plan" / "material_umat_plane_stress_cyclic" / "plane_stress_comparison.csv"
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if limit is not None:
        rows = rows[:limit]
    return [(float(row["xx"]), float(row["yy"]), float(row["xy"])) for row in rows]


def run(module: Path, implementation: str, output: Path, suite: str, tangent: str, history_limit: int | None):
    sys.path.insert(0, str(module.resolve()))
    ops = importlib.import_module("openseespywin.opensees")
    properties = real_properties(tangent == "fd")
    cases = synthetic_cases()
    if suite == "full":
        cases["recorded_wall_toe"] = recorded_case(history_limit)
    response_names = (
        "equivalentPlasticStrain", "viscousDamage", "stiffnessRecovery",
        "principalStress", "principalStrain", "plasticStrain", "outOfPlaneStrain",
    )
    result = {
        "implementation": implementation,
        "module": str(ops.__file__),
        "properties": properties,
        "tangent": tangent,
        "time_increment": 0.05,
        "cases": {},
    }
    for case_index, (name, path) in enumerate(cases.items()):
        tag = 100 + case_index
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        if implementation == "fortran":
            ops.nDMaterial("PlaneStressUserMaterial", tag, 27, len(properties), *properties)
        else:
            ops.nDMaterial("CDPConcrete", tag, *properties)
        initial_stress = ops.NDTest("GetStress", tag)
        if len(initial_stress) != 3:
            raise RuntimeError(f"Material construction failed for {implementation} case {name}")
        records = []
        for step, strain in enumerate(path):
            ops.NDTest("UpdateDoubleParameter", tag, 2000, 0.05)
            ops.NDTest("SetStrain", tag, *strain)
            ops.NDTest("CommitState", tag)
            stress = ops.NDTest("GetStress", tag)
            tangent_matrix = ops.NDTest("GetTangentStiffness", tag)
            state = ops.NDTest("GetResponse", tag, "statev")
            if len(stress) != 3 or len(tangent_matrix) != 9 or len(state) != 27:
                raise RuntimeError(f"Invalid material response at {name}:{step}")
            if not all(math.isfinite(value) for value in (*stress, *tangent_matrix, *state)):
                raise RuntimeError(f"Non-finite material response at {name}:{step}")
            total_strain = (state[10], state[11], state[13])
            if max(abs(a - b) for a, b in zip(total_strain, strain)) > 1.0e-11:
                raise RuntimeError(f"Material update failed at {name}:{step}: target={strain}, committed={total_strain}")
            record = {"strain": strain, "stress": stress, "tangent": tangent_matrix, "statev": state}
            if implementation == "cpp":
                responses = {response: ops.NDTest("GetResponse", tag, response) for response in response_names}
                if len(responses["outOfPlaneStrain"]) != 1 or abs(responses["outOfPlaneStrain"][0] - state[12]) > 1.0e-14:
                    raise RuntimeError(f"Out-of-plane response mismatch at {name}:{step}")
                if not all(math.isfinite(value) for values in responses.values() for value in values):
                    raise RuntimeError(f"Non-finite extended response at {name}:{step}")
                record["responses"] = responses
            records.append(record)
        if implementation == "cpp":
            damage = ops.NDTest("GetResponse", tag, "damage")
            if len(damage) != 3:
                raise RuntimeError(f"Damage response mismatch at {name}")
            records[-1]["responses"]["damage"] = damage
        result["cases"][name] = records
        print(f"{implementation}: {name}: {len(records)} states", flush=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, separators=(",", ":")), encoding="utf-8")


def compare(reference_path: Path, candidate_path: Path):
    reference = json.loads(reference_path.read_text(encoding="utf-8"))
    candidate = json.loads(candidate_path.read_text(encoding="utf-8"))
    if reference["properties"] != candidate["properties"] or reference["tangent"] != candidate["tangent"]:
        raise RuntimeError("Reference and candidate material definitions differ")
    maximum = {"stress_Pa": 0.0, "tangent_Pa": 0.0, "state_nondimensional": 0.0, "state_effective_stress_Pa": 0.0, "strain": 0.0}
    locations = {}
    states = 0
    for case, expected_records in reference["cases"].items():
        actual_records = candidate["cases"][case]
        if len(expected_records) != len(actual_records):
            raise RuntimeError(f"State count mismatch for {case}")
        for index, (expected, actual) in enumerate(zip(expected_records, actual_records)):
            states += 1
            for key, field in (("strain", "strain"), ("stress_Pa", "stress")):
                error = max(abs(a - b) for a, b in zip(expected[field], actual[field]))
                if error > maximum[key]:
                    maximum[key] = error
                    locations[key] = f"{case}:{index}"
            for key, indices in (("state_nondimensional", (*range(20), 26)), ("state_effective_stress_Pa", range(20, 26))):
                error = max(abs(expected["statev"][i] - actual["statev"][i]) for i in indices)
                if error > maximum[key]:
                    maximum[key] = error
                    locations[key] = f"{case}:{index}"
            error = max(abs(a - b) for a, b in zip(expected["tangent"], actual["tangent"]))
            if error > maximum["tangent_Pa"]:
                maximum["tangent_Pa"] = error
                locations["tangent_Pa"] = f"{case}:{index}"
    E = reference["properties"][0]
    strength = reference["properties"][14]
    limits = {
        "stress_Pa": max(0.05, 2.0e-8 * strength),
        "tangent_Pa": 2.0e-8 * E,
        "state_nondimensional": 2.0e-10,
        "state_effective_stress_Pa": max(0.05, 2.0e-8 * strength),
        "strain": 1.0e-13,
    }
    failed = {key: value > limits[key] for key, value in maximum.items()}
    print(json.dumps({"states": states, "maximum_absolute_errors": maximum, "limits": limits, "locations": locations}, indent=2))
    if any(failed.values()):
        raise RuntimeError(f"C++/Fortran comparison exceeded tolerance: {failed}")
    print(f"PASS: {states} C++ material states match the Fortran reference")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    subparsers = parser.add_subparsers(dest="command", required=True)
    run_parser = subparsers.add_parser("run")
    run_parser.add_argument("--module", type=Path, required=True)
    run_parser.add_argument("--implementation", choices=("fortran", "cpp"), required=True)
    run_parser.add_argument("--output", type=Path, required=True)
    run_parser.add_argument("--suite", choices=("smoke", "full"), default="smoke")
    run_parser.add_argument("--tangent", choices=("analytic", "fd"), default="fd")
    run_parser.add_argument("--history-limit", type=int)
    compare_parser = subparsers.add_parser("compare")
    compare_parser.add_argument("reference", type=Path)
    compare_parser.add_argument("candidate", type=Path)
    args = parser.parse_args()
    if args.command == "run":
        run(args.module, args.implementation, args.output, args.suite, args.tangent, args.history_limit)
    else:
        compare(args.reference, args.candidate)
