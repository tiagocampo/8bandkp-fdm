# Application Entrypoints

This directory owns the four Fortran programs. Inherit the repository guide, then
read `src/core/AGENTS.md` for orchestration/configuration changes and
`src/physics/AGENTS.md` for physics behavior.

| Source | Program | Role |
|---|---|---|
| `main.f90` | `kpfdm` | Band-structure calculations for the supported confinement modes |
| `main_gfactor.f90` | `gfactor` | Gamma-point g-factor calculations |
| `main_optics.f90` | `opticalProperties` | Absorption, gain, emission, and intersubband spectra |
| `main_topology.f90` | `topologicalAnalysis` | Topological and BdG analysis selected by `[topology]` |

## Contracts

Each program reads `input.toml` through the shared parser and writes results under
`output/`. The parser performs preconstruction and structural validation; the
application then performs its semantic validation before the computational path.
Keep this order and use the schema in `docs/reference/input-reference.md` when
adding or changing an input field.

`main.f90` and the other applications reuse shared setup where appropriate.
`main_topology.f90` also dispatches directly to topology/BdG routines, so it is not
accurately described as a thin delegate to `simulation_setup.f90` for every mode.
Check the selected mode's branch before changing orchestration.

## Build and run

Target definitions are authoritative in `src/CMakeLists.txt`; the normal CMake
outputs are under `build/src/` when configured in the repository build tree.
Verify the target exists before scripting around it:

```bash
cmake --build build --target bandStructure
./build/src/bandStructure
./build/src/gfactorCalculation
./build/src/opticalProperties
./build/src/topologicalAnalysis
```

Use a checked-in regression configuration rather than a personal `input.toml`.
For completion, build the affected target, exercise its parser/semantic path or
focused test, and confirm the expected `output/` artifact or explicit error.
