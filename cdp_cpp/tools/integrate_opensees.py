from __future__ import annotations

import argparse
from pathlib import Path


PROJECT = Path(__file__).resolve().parents[1]


def replace_once(path: Path, old: str, new: str) -> None:
    text = path.read_text(encoding="utf-8")
    if new in text:
        return
    if text.count(old) != 1:
        raise RuntimeError(f"Expected one integration point in {path}: {old!r}")
    path.write_text(text.replace(old, new), encoding="utf-8", newline="")


def remove_line(path: Path, content: str) -> None:
    text = path.read_text(encoding="utf-8")
    lines = text.splitlines(keepends=True)
    retained = [line for line in lines if line.strip() != content]
    if len(retained) != len(lines):
        path.write_text("".join(retained), encoding="utf-8", newline="")


def integrate(opensees: Path, python_model: Path, keep_fortran: bool) -> None:
    opensees = opensees.resolve()
    source = opensees / "SRC"
    project_cmake = (PROJECT / "cmake" / "OpenSeesMaterial.cmake").as_posix()
    material_cmake = source / "material" / "nD" / "CMakeLists.txt"
    include_line = f'include("{project_cmake}")\n'
    if include_line not in material_cmake.read_text(encoding="utf-8"):
        old = "target_compile_definitions(OPS_Material PRIVATE _HAVE_PSUMAT)\n"
        if old in material_cmake.read_text(encoding="utf-8"):
            replace_once(material_cmake, old, include_line)
        else:
            anchor = "target_include_directories(OPS_Material PUBLIC ${CMAKE_CURRENT_LIST_DIR})\n"
            replace_once(material_cmake, anchor, anchor + include_line)
    if not keep_fortran:
        remove_line(material_cmake, "cdp_DCM.f")
        remove_line(material_cmake, "psumat_cdp.f")
        remove_line(material_cmake, "target_compile_definitions(OPS_Material PRIVATE _HAVE_PSUMAT)")

    replace_once(
        source / "classTags.h",
        "#define ND_TAG_PlaneStressUserMaterial          28\n",
        "#define ND_TAG_PlaneStressUserMaterial          28\n"
        "#define ND_TAG_CDPConcreteMaterial              999903\n",
    )
    commands = source / "interpreter" / "OpenSeesNDMaterialCommands.cpp"
    replace_once(
        commands,
        "void* OPS_PlaneStressUserMaterial();\n",
        "void* OPS_PlaneStressUserMaterial();\nvoid* OPS_CDPConcreteMaterial();\n",
    )
    replace_once(
        commands,
        'nDMaterialsMap.insert(std::make_pair("PlaneStressUserMaterial", &OPS_PlaneStressUserMaterial));\n',
        'nDMaterialsMap.insert(std::make_pair("PlaneStressUserMaterial", &OPS_PlaneStressUserMaterial));\n'
        '\t\tnDMaterialsMap.insert(std::make_pair("CDPConcrete", &OPS_CDPConcreteMaterial));\n',
    )
    for relative in (
        "actor/objectBroker/FEM_ObjectBrokerAllClasses.cpp",
        "runtime/runtime/TclPackageClassBroker.cpp",
    ):
        broker = source / relative
        replace_once(
            broker,
            '#include "PlaneStressUserMaterial.h"\n',
            '#include "PlaneStressUserMaterial.h"\n#include "CDPConcreteMaterial.h"\n',
        )
        replace_once(
            broker,
            "case ND_TAG_PlaneStressUserMaterial:\n    return new PlaneStressUserMaterial();",
            "case ND_TAG_PlaneStressUserMaterial:\n    return new PlaneStressUserMaterial();\n"
            "  case ND_TAG_CDPConcreteMaterial:\n    return new CDPConcreteMaterial();",
        )
    tcl_material = source / "material" / "nD" / "TclModelBuilderNDMaterialCommand.cpp"
    replace_once(
        tcl_material,
        "extern  void *OPS_PlaneStressUserMaterial(void);\n",
        "extern  void *OPS_PlaneStressUserMaterial(void);\nextern  void *OPS_CDPConcreteMaterial(void);\n",
    )
    replace_once(
        tcl_material,
        "    //end Yuli Huang & Xinzheng Lu PlaneStressUserMaterial\n",
        "    //end Yuli Huang & Xinzheng Lu PlaneStressUserMaterial\n\n"
        "     else if (strcmp(argv[1],\"CDPConcrete\") == 0) {\n"
        "       void *theMat = OPS_CDPConcreteMaterial();\n"
        "       if (theMat != 0)\n"
        "         theMaterial = (NDMaterial *)theMat;\n"
        "       else\n"
        "         return TCL_ERROR;\n"
        "     }\n",
    )
    if python_model.exists():
        replace_once(
            python_model,
            'if compression_recovery != 1.0 and "opensees_recovery" not in str(getattr(ops, "__file__", "")):',
            'if compression_recovery != 1.0 and concrete_model != "cdp" and "opensees_recovery" not in str(getattr(ops, "__file__", "")):',
        )
        replace_once(
            python_model,
            'ops.nDMaterial("PlaneStressUserMaterial", material_tag, 27, len(props), *props)',
            'ops.nDMaterial("CDPConcrete", material_tag, *props)',
        )


if __name__ == "__main__":
    default_openseespy = PROJECT.parent / "openseespy"
    parser = argparse.ArgumentParser(description="Register CDPConcrete in an OpenSees 3.8.0 source tree")
    parser.add_argument("--opensees", type=Path, default=default_openseespy / "_src" / "OpenSees-3.8.0")
    parser.add_argument("--python-model", type=Path, default=default_openseespy / "layered_shell_model.py")
    parser.add_argument("--keep-fortran", action="store_true")
    args = parser.parse_args()
    integrate(args.opensees, args.python_model, args.keep_fortran)
