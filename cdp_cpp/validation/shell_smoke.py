from __future__ import annotations

import argparse
import csv
import importlib
import json
import math
import sys
import types
from pathlib import Path

import numpy as np

from compare_material import INPUT, OPENSEESPY, PROJECT


def load_interpreter(module: Path):
    sys.path.insert(0, str(module.resolve()))
    ops = importlib.import_module("openseespywin.opensees")
    package = types.ModuleType("openseespy")
    package.__path__ = []
    sys.modules["openseespy"] = package
    sys.modules["openseespy.opensees"] = ops
    sys.path.insert(0, str(OPENSEESPY))
    return ops


def run(module: Path, implementation: str, output: Path):
    ops = load_interpreter(module)
    if implementation == "fortran":
        native_factory = ops.nDMaterial

        def compatible_factory(name, *args):
            if name == "CDPConcrete":
                return native_factory("PlaneStressUserMaterial", args[0], 27, len(args) - 1, *args[1:])
            return native_factory(name, *args)

        ops.nDMaterial = compatible_factory
    native_element = ops.element

    def shell_element(name, *args):
        return native_element("Shell" if name == "ShellMITC4" else name, *args)

    ops.element = shell_element
    native_fix = ops.fix

    def constrained_fix(node, *args):
        if node in (3, 4) and len(args) == 6:
            args = (*args[:5], 1)
        return native_fix(node, *args)

    ops.fix = constrained_fix
    E = 32938.0e6
    curves = {
        "E": E,
        "nu": 0.2,
        "cdp": np.array([35.0, 0.1, 1.16, 2.0 / 3.0, 0.05]),
        "Te": np.array([0.0, 2.51e6 / E, 2.0e-4, 8.0e-4]),
        "Ts": np.array([0.0, 2.51e6, 2.0e6, 0.2e6]),
        "Td": np.array([0.0, 0.0, 0.4, 0.9]),
        "Ce": np.array([0.0, 0.4 * 29.6e6 / E, 29.6e6 / E + 1.0e-3, 29.6e6 / E + 3.0e-3, 5.0e6 / E + 9.0e-3]),
        "Cs": np.array([0.0, 0.4 * 29.6e6, 29.6e6, 20.0e6, 5.0e6]),
        "Cd": np.array([0.0, 0.0, 0.0, 0.3, 0.8]),
    }
    validate = importlib.import_module("validate_concrete_tension")
    output.mkdir(parents=True, exist_ok=True)
    result = validate.run_case(
        output, curves, concrete_model="cdp", algorithm="KrylovNewton",
        linear_system="UmfPack", convergence_tolerance=1.0,
        max_strain_increment=1.0e-6, max_iterations=200,
        compression_recovery=0.8, eta=0.05, cdp_fd_tangent=True,
        protocol_path=[
            (5.0e-5, "tension"), (1.0e-4, "tension"), (1.5e-4, "tension"),
            (0.0, "unload"), (-1.0e-4, "compression"), (1.0e-4, "reload"), (0.0, "final_unload"),
        ],
    )
    extended = {}
    if implementation == "cpp":
        for name, size in (("viscousDamage", 2), ("stiffnessRecovery", 2), ("principalStress", 3),
                           ("principalStrain", 3), ("plasticStrain", 4), ("outOfPlaneStrain", 1)):
            values = ops.eleResponse(1, "section", 1, "fiber", 1, name)
            if len(values) != size or not all(math.isfinite(value) for value in values):
                raise RuntimeError(f"Invalid layered-shell {name} response: {values}")
            extended[name] = values
    summary = {key: value for key, value in result.items() if key != "rows"}
    summary["implementation"] = implementation
    summary["material"] = "Synthetic tension/compression tables with zero initial damage"
    summary["extended_layer_responses"] = extended
    summary["module"] = str(ops.__file__)
    (output / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)


def compare(fortran_dir: Path, cpp_dir: Path):
    def rows(path):
        with path.open(encoding="utf-8-sig", newline="") as stream:
            return list(csv.DictReader(stream))

    reference = rows(fortran_dir / "material_response.csv")
    candidate = rows(cpp_dir / "material_response.csv")
    if not reference or len(candidate) != len(reference):
        raise RuntimeError(f"Unexpected shell state counts: {len(reference)}, {len(candidate)}")
    fields = (
        "displacement_mm", "strain_xx", "strain_yy", "stress_xx_MPa", "stress_yy_MPa",
        "shear_xy_MPa", "damage_tension", "damage_compression",
        "plastic_strain_tension", "plastic_strain_compression",
    )
    maximum = {field: 0.0 for field in fields}
    for expected, actual in zip(reference, candidate):
        if expected["stage"] != actual["stage"]:
            raise RuntimeError("Shell protocol mismatch")
        for field in fields:
            if expected[field] and actual[field]:
                maximum[field] = max(maximum[field], abs(float(expected[field]) - float(actual[field])))
            elif expected[field] != actual[field]:
                raise RuntimeError(f"Missing response in {field}")
    limits = {field: 1.0e-8 for field in fields}
    for field in ("stress_xx_MPa", "stress_yy_MPa", "shear_xy_MPa"):
        limits[field] = 1.0e-6
    limits["displacement_mm"] = 1.0e-7
    print(json.dumps({"states": len(reference), "maximum_absolute_errors": maximum, "limits": limits}, indent=2))
    failed = [field for field in fields if maximum[field] > limits[field]]
    if failed:
        raise RuntimeError(f"Shell comparison exceeded tolerance: {failed}")
    print(f"PASS: {len(reference)} layered-shell states match the Fortran model")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    subparsers = parser.add_subparsers(dest="command", required=True)
    run_parser = subparsers.add_parser("run")
    run_parser.add_argument("--module", type=Path, required=True)
    run_parser.add_argument("--implementation", choices=("fortran", "cpp"), required=True)
    run_parser.add_argument("--output", type=Path, required=True)
    compare_parser = subparsers.add_parser("compare")
    compare_parser.add_argument("fortran_dir", type=Path)
    compare_parser.add_argument("cpp_dir", type=Path)
    args = parser.parse_args()
    if args.command == "run":
        run(args.module, args.implementation, args.output)
    else:
        compare(args.fortran_dir, args.cpp_dir)
