> **LLM-Powered Development Notice & Disclaimer**
>
> This repository (`cdp_cpp` and `usteel02_cpp` C++ material models, OpenSees wrappers, integration scripts, and verification tools) was developed with substantial assistance from Large Language Models (LLM-powered coding tools). It is an independent community port and is **not** an official release of OpenSees, Abaqus, or the upstream authors.
>
> **Disclaimer of Warranty and Liability:** All code and documentation are provided **"AS IS"**, without warranty of any kind, express or implied, including but not limited to warranties of accuracy, numerical stability, convergence, completeness, or fitness for a particular purpose. Constitutive models and finite element simulations can produce incorrect or non-conservative results if misused or applied outside their validated range. **Users bear sole responsibility for independently verifying, validating, and peer-checking all results** (e.g., against reference Fortran implementations or analytical solutions) before relying on them in research or structural engineering design. The authors and contributors accept no liability for any direct or indirect damages, losses, or engineering failures arising from the use or inability to use this software. See `cdp_cpp/LICENSE` for the license terms governing `cdp_cpp`.

# OpenSees Material Extensions (`cdp_cpp` and `usteel02_cpp`)

C++17 constitutive material models with native OpenSees 3.8.0 / OpenSeesPy wrappers and material-point verification scripts:

- **`cdp_cpp` — `CDPConcrete`**: Concrete Damaged Plasticity (CDP) plane-stress `NDMaterial` for layered shell and wall elements (`getOrder() = 3`, strain vector `[eps11, eps22, gamma12]`). Supports tensile and compressive stress–strain and damage tables, stiffness recovery on unloading/reloading (`wt`, `wc`), viscosity regularization, and optional finite-difference tangent evaluation.
- **`usteel02_cpp` — `USTEEL02`**: Uniaxial steel `UniaxialMaterial` implementing a Clough-type hysteretic law (linear unloading to zero stress, reloading toward historical peak stress/strain, and kinematic hardening governed by the ratio `b`).

## Origin and attribution (`cdp_cpp`)

`CDPConcrete` is a C++ reimplementation of the Fortran subroutine `cdp_DCM.f` from the upstream repository [wmdcorte/Abaqus-material-models](https://github.com/wmdcorte/Abaqus-material-models) by **Wouter De Corte** and **Petr Miarka** (`wmdcorte`), originally written as an Abaqus UMAT. When integrated into OpenSees via `cdp_cpp/tools/integrate_opensees.py`, the C++ implementation replaces the original Fortran CDP path (`cdp_DCM.f` and `psumat_cdp.f`) in the `OPS_Material` target by default (pass `--keep-fortran` to keep the Fortran sources in the build).

If you use `CDPConcrete` in published work, please cite the original publication (also noted in `cdp_cpp/LICENSE`):

> W. De Corte and P. Miarka, "A user-material subroutine for the Abaqus concrete damaged plasticity model: implementation and systematic verifications," *Applied Sciences*, 2026, 16(21), 10798. https://doi.org/10.3390/app162110798

## Repository layout

Each material subdirectory follows the same structure:

```
cdp_cpp/ (and usteel02_cpp/)
├── include/            Public standalone C++ API (no OpenSees headers needed)
├── src/                Framework-independent C++17 constitutive kernels
├── opensees/           OpenSees NDMaterial / UniaxialMaterial wrappers and OPS_* factories
├── cmake/              OpenSeesMaterial.cmake fragment injecting sources into OPS_Material
├── tests/              Standalone C++ material-point unit tests (CTest)
├── tools/              Python script to patch and register the model in an OpenSees source tree
├── validation/         Fortran reference drivers and Python comparison / smoke scripts
└── build_*.bat         Windows helper scripts (contain machine-specific paths; see notes below)
```

## 1. Standalone C++ build and unit tests

Requirements: CMake >= 3.20 and a C++17 compiler. These targets do **not** require an OpenSees installation.

```bash
# CDP concrete
cmake -S cdp_cpp -B cdp_cpp/build/standalone -DCMAKE_BUILD_TYPE=Release
cmake --build cdp_cpp/build/standalone
ctest --test-dir cdp_cpp/build/standalone --output-on-failure

# USTEEL02 steel
cmake -S usteel02_cpp -B usteel02_cpp/build/standalone -DCMAKE_BUILD_TYPE=Release
cmake --build usteel02_cpp/build/standalone
ctest --test-dir usteel02_cpp/build/standalone --output-on-failure
```

Exported CMake targets for downstream C++ projects (via `install()` + `find_package`):

- `CDP::Concrete` (library target `cdp_concrete`, C++ header `cdp/CDPModel.h`)
- `USTEEL02::Clough` (library target `usteel02`, C++ header `usteel02/CloughSteel.h`)

## 2. Integrating into OpenSees 3.8.0 / OpenSeesPy

The `tools/integrate_opensees.py` scripts patch a **specific OpenSees 3.8.0 source tree in place** (other versions may fail the exact-string anchor checks). The scripts are idempotent: re-running them on an already-patched tree skips edits that are already present.

What each script modifies:

- Adds `cmake/OpenSeesMaterial.cmake` to the `OPS_Material` CMake target (`SRC/material/nD/CMakeLists.txt` for CDP, `SRC/material/uniaxial/CMakeLists.txt` for USTEEL02), which compiles the `src/` kernels and `opensees/` wrappers with C++17.
- Registers class tags in `SRC/classTags.h` (`ND_TAG_CDPConcreteMaterial = 999903`, `MAT_TAG_USTEEL02Material = 999902`).
- Registers factory functions in `SRC/interpreter/OpenSeesNDMaterialCommands.cpp` (or `OpenSeesUniaxialMaterialCommands.cpp`) and the Tcl command path `TclModelBuilderNDMaterialCommand.cpp` (CDP).
- Registers deserialization cases in `FEM_ObjectBrokerAllClasses.cpp` and `TclPackageClassBroker.cpp`.
- For CDP: by default removes `cdp_DCM.f`, `psumat_cdp.f`, and `_HAVE_PSUMAT` from the OpenSees build so the Fortran and C++ implementations do not collide. It can also optionally update an external Python model script via `--python-model`.

Run the scripts with Python 3:

```bash
# CDP (defaults: --opensees ../openseespy/_src/OpenSees-3.8.0, --python-model ../openseespy/layered_shell_model.py)
python cdp_cpp/tools/integrate_opensees.py \
    --opensees /path/to/OpenSees-3.8.0 \
    --python-model /path/to/layered_shell_model.py
# Use --keep-fortran to keep cdp_DCM.f / psumat_cdp.f in the OpenSees build.

# USTEEL02
python usteel02_cpp/tools/integrate_opensees.py --opensees /path/to/OpenSees-3.8.0
```

After patching, build OpenSees or OpenSeesPy using your normal OpenSees CMake workflow (OpenSees 3.8.0 uses Conan + CMake and a Fortran compiler such as Intel `ifort`).

> **Note on `.bat` files**: `build_windows.bat`, `build_opensees_windows.bat`, and `build_fortran_reference.bat` were written for the original Windows development workstation. They hardcode Visual Studio 2022 Community paths, Intel oneAPI (`setvars.bat`, `ifort`), local Conan and Python virtualenv locations, and specific Python include/library paths. Treat them as reference recipes and edit the paths for your environment before running them.

## 3. Material commands and parameters

### `USTEEL02` (uniaxial steel)

Syntax:

- Tcl: `uniaxialMaterial USTEEL02 $tag $E $fy $b`
- OpenSeesPy: `ops.uniaxialMaterial('USTEEL02', tag, E, fy, b)`

| Parameter | Meaning | Notes |
|---|---|---|
| `tag` | Material tag | Integer |
| `E` | Elastic modulus | Must be nonzero (`!= 0`) |
| `fy` | Yield strength | Initial peak stresses set to `+fy` / `-fy` |
| `b` | Hardening ratio | Post-yield tangent is `b * E` |

Behavior: unloading is elastic with modulus `E` down to zero stress; reloading targets the previous peak stress and strain (`maximumStress`/`maximumStrain` or `minimumStress`/`minimumStrain`) along a secant-like line, then continues along the hardening branch. Standard `UniaxialMaterial` recorders (`stress`, `strain`, `tangent`) apply.

### `CDPConcrete` (plane-stress `NDMaterial`)

Syntax:

- Tcl: `nDMaterial CDPConcrete $tag $p0 $p1 ...` (at least 14 property values after `tag`)
- OpenSeesPy: `ops.nDMaterial('CDPConcrete', tag, *props)` — pass `tag` followed directly by the property values (do **not** insert the `27, len(props)` PlaneStressUserMaterial header).

The OpenSees wrapper constructs the point with `characteristicLength = 1.0` by default. From C++, `cdp::PlaneStressPoint(props, characteristicLength)` and `CDPConcreteMaterial(tag, properties, characteristicLength)` accept a custom value.

Fixed property block (indices 0–13 of `props`):

| Index | Symbol / name | Meaning and default handling |
|---|---|---|
| 0 | `E` | Young's modulus |
| 1 | `nu` | Poisson's ratio |
| 2 | `psi` | Dilation angle in degrees (clamped to `[0, 89.9]`) |
| 3 | `ecc` | Flow potential eccentricity (default `0.1` if `<= 0` or `> 1`) |
| 4 | `fb0/fc0` | Biaxial-to-uniaxial compressive strength ratio (default `1.16` if `<= 1.0`) |
| 5 | `Kc` | `Kc` ratio (default `2/3` if `<= 0.5` or `> 1.0`) |
| 6 | `mu` | Viscosity parameter (clamped to `>= 0`) |
| 7 | `wt` | Tensile stiffness recovery factor `wt` in `[0, 1]` (default `0.0` outside range) |
| 8 | `wc` | Compressive stiffness recovery factor `wc` in `[0, 1]` (default `1.0` outside range) |
| 9 | `itype` | Tension softening type (`int(itype + 0.5) % 10`). When `itype == 1` and `characteristicLength > 1e-12`, table strains are divided by `characteristicLength`. |
| 10 | `ntt` | Number of tension stress–strain rows (rounded to nearest int, minimum 1) |
| 11 | `ntc` | Number of compression stress–strain rows (minimum 1) |
| 12 | `ntdt` | Number of tension damage rows (minimum 0) |
| 13 | `ntdc` | Number of compression damage rows (minimum 0) |

Followed immediately by four variable-length table blocks, in this exact order (max **400 rows** per table):

1. **Tension stress–strain** (`ntt` pairs): `stress_t1, strain_t1, stress_t2, strain_t2, ...`
2. **Compression stress–strain** (`ntc` pairs): `stress_c1, strain_c1, stress_c2, strain_c2, ...`
3. **Tension damage** (`ntdt` pairs, note reversed order): `damage_t1, damage_strain_t1, damage_t2, damage_strain_t2, ...` — if `ntdt == 0`, a zero-damage table is used automatically.
4. **Compression damage** (`ntdc` pairs): `damage_c1, damage_strain_c1, damage_c2, damage_strain_c2, ...` — if `ntdc == 0`, a zero-damage table is used automatically.

If one extra numeric value is present after the fourth table, `value > 0.5` enables the finite-difference material tangent instead of the analytic tangent (`itang`).

Minimum property count is `14 + 2*(ntt + ntc + ntdt + ntdc)`; passing fewer values raises a material initialization error.

Custom OpenSees element recorder responses supported by `CDPConcrete` (in addition to standard `NDMaterial` responses such as `stress` and `strain`):

- `damage` (`Damage`): 3 values
- `equivalentPlasticStrain`: 2 values
- `statev`: all 27 internal state variables
- `viscousDamage`: 2 values
- `stiffnessRecovery`: 2 values
- `principalStress`: 3 values
- `principalStrain`: 3 values
- `plasticStrain`: 4 values
- `outOfPlaneStrain`: 1 value

## 4. Fortran reference validation

The scripts in `validation/` compare the C++ kernels against their Fortran counterparts:

- **CDP**
  - `validation/fortran_driver.f90` is a small Fortran driver linked against `psumat_cdp.f` and `cdp_DCM.f` (expected in OpenSees `SRC/material/nD/`). `cdp_cpp/build_fortran_reference.bat` compiles it with `ifort` into `build/fortran/cdp_reference.exe` and runs `validation/fortran_reference.py` to generate reference response JSON.
  - `validation/compare_material.py` compares material-point responses produced by an OpenSeesPy module (`--module ... --implementation fortran|cpp`) or compares two JSON outputs (`compare_material.py <reference.json> <candidate.json>`). It reads reference curve definitions from `../openseespy` and the test input `../csw/RCSW-L1-0952-096-C17P7-R020-TR00-0001.inp` relative to the parent workspace directory.
  - `validation/shell_smoke.py` and `validation/wall_smoke.py` run layered-shell and wall-model smoke tests in OpenSeesPy and compare Fortran vs. C++ results (or continuous vs. resumed analyses). They import `openseespywin.opensees` from the module path you pass via `--module` (i.e., a custom-built OpenSeesPy `opensees.pyd` with the material compiled in).
- **USTEEL02**
  - `validation/qdlib_driver.f90` is linked with `qdlib.for`, which is **not bundled in this repository**. `build_fortran_reference.bat` expects it at `<repo_root>/qdlib.for` and compiles `build/fortran/qdlib_reference.exe` with `ifort`.
  - `validation/compare_material.py --module <path> --fortran-exe <path/to/qdlib_reference.exe> --output <result.json>` runs a cyclic strain path through both implementations and checks agreement.

These scripts assume the original development workspace layout (sibling `openseespy/` and `csw/` directories, Windows paths, and a locally built `openseespywin` package). Running them on another machine requires adjusting paths and supplying the external Fortran reference sources.

## License

- **`cdp_cpp`**: Distributed under the **BSD 3-Clause License**, Copyright (c) 2026 `wmdcorte` (original Fortran author), with the additional attribution/citation note appended to the license text. See [`cdp_cpp/LICENSE`](cdp_cpp/LICENSE).
- **`usteel02_cpp`**: No separate license file is currently included in `usteel02_cpp/`. Refer to the repository owner for licensing terms of `usteel02_cpp` and the integration scripts.
