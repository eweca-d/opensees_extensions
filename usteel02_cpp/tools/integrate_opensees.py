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


def main(opensees: Path) -> None:
    opensees = opensees.resolve()
    source = opensees / "SRC"
    external_include = f'include("{(PROJECT / "cmake" / "OpenSeesMaterial.cmake").as_posix()}")\n'
    cmake_path = source / "material" / "uniaxial" / "CMakeLists.txt"
    anchor = "target_include_directories(OPS_Material PUBLIC ${CMAKE_CURRENT_LIST_DIR})\n"
    replace_once(cmake_path, anchor, anchor + external_include)

    replace_once(
        source / "classTags.h",
        "#define MAT_TAG_ExternalUniaxialMaterial 999901\n",
        "#define MAT_TAG_USTEEL02Material 999902\n#define MAT_TAG_ExternalUniaxialMaterial 999901\n",
    )

    commands = source / "interpreter" / "OpenSeesUniaxialMaterialCommands.cpp"
    replace_once(
        commands,
        "void* OPS_Steel02();\n",
        "void* OPS_Steel02();\nvoid* OPS_USTEEL02Material();\n",
    )
    old = '  uniaxialMaterialsMap.insert(\n      std::make_pair("Steel02", &OPS_Steel02));\n'
    replace_once(
        commands,
        old,
        old + '  uniaxialMaterialsMap.insert(\n      std::make_pair("USTEEL02", &OPS_USTEEL02Material));\n',
    )

    brokers = (
        (
            source / "actor/objectBroker/FEM_ObjectBrokerAllClasses.cpp",
            "\tcase MAT_TAG_Steel02:  \n\t     return new Steel02();\n",
            "\tcase MAT_TAG_USTEEL02Material:\n\t     return new USTEEL02Material();\n",
        ),
        (
            source / "runtime/runtime/TclPackageClassBroker.cpp",
            "  case MAT_TAG_Steel02:\n    return new Steel02();\n",
            "  case MAT_TAG_USTEEL02Material:\n    return new USTEEL02Material();\n",
        ),
    )
    for broker, steel_case, usteel_case in brokers:
        replace_once(
            broker,
            '#include "Steel02.h"\n',
            '#include "Steel02.h"\n#include "USTEEL02Material.h"\n',
        )
        replace_once(broker, steel_case, steel_case + "\n" + usteel_case)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Register USTEEL02 in an OpenSees 3.8.0 source tree")
    parser.add_argument("--opensees", type=Path, required=True)
    args = parser.parse_args()
    main(args.opensees)
