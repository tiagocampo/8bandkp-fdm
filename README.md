# 8bandkp-fdm

Fortran 2018 finite-difference solver for the **8-band zinc-blende k·p
Hamiltonian**. It supports bulk crystals, quantum wells, quantum wires, and
Landau levels, with effective Landé g-factors from second-order Löwdin
partitioning, commutator/k-derivative velocity operators, optical spectra,
strain, self-consistent Schrödinger–Poisson calculations, excitons, phonon
scattering, and topological/BdG analyses.

The optional Foreman renormalization path is disabled by default. The code is
based on Chuang–Chang and Winkler formalisms. It is GPL v3.0, authored by
Tiago de Campos.

If you use this code, please cite
[10.1021/acsaelm.0c00269](https://doi.org/10.1021/acsaelm.0c00269).

## Build

### Requirements

The supported build system is CMake. It requires:

- a Fortran compiler with Fortran 2018 support (gfortran is tested);
- Intel oneAPI MKL, including its CMake package (required by
  `CMakeLists.txt`);
- FFTW3, OpenMP, CMake 3.15 or newer, and Ninja for the commands below;
- the vendored `toml-f` submodule;
- Python 3, plus NumPy/PyYAML for some integration and coverage scripts;
  SciPy is optional generally and is required only to generate canonical
  wire-oracle preflight/runtime evidence on the 11², 21², and 31² grids;
- pFUnit when enabling CMake's test suite (`BUILD_TESTING=ON`); the test
  configuration currently requires its CMake package.

`fortran-stdlib` is optional for the CMake build. MKL uses the LP64 interface
and sequential threading by default; this avoids oversubscription in OpenMP
k-point sweeps and parallel tests.

SciPy is a Python-side dependency for canonical wire-oracle generation only;
it is not a CMake, Fortran, or production-runtime dependency, and this project
does not add a global Python dependency manager. Bounded diagnostic wire-oracle
runs use full NumPy `eigh` and do not require SciPy. Canonical preflight uses
SciPy dense `eigh(..., driver="evr")` with the exact uniform-offset identities
`H(V) = H(0) - V*I` and `E(V) = E(0) - V`: one zero-potential solve per fixed
grid and `kpar` over the expanded `[-2.25, 6.0]` eV base interval is shifted
and filtered for the −0.5, 0, and +0.5 eV offsets. Canonical fixed-point
runtime uses a separate independent CSR assembly and SciPy sparse
`eigsh` shift-invert solve with capacities 173/273/378, exact inclusive
filtering, all-k Ritz checks, and fail-closed endpoint/completeness gates. No
base solve is reused across different `kpar` values or nonuniform
self-consistent potentials.

Set `MKLROOT` using the Intel oneAPI environment before configuring, so
`$MKLROOT/lib/cmake/mkl` resolves to the installed MKL package.

After cloning, initialize the parser submodule if needed:

```bash
git submodule update --init --recursive
```

Configure and build:

```bash
cmake -G Ninja -B build -DMKL_DIR="$MKLROOT/lib/cmake/mkl"
cmake --build build
```

The four CMake executables are:

| Executable | Purpose |
|---|---|
| `build/src/bandStructure` | Bulk, QW, wire, and Landau band structures |
| `build/src/gfactorCalculation` | Bulk, QW, and wire effective g-factors at `k=0` |
| `build/src/opticalProperties` | Bulk, QW, and wire absorption, gain, emission, and ISBT spectra |
| `build/src/topologicalAnalysis` | Chern/Z2, BdG/Majorana, spectral, and conductance analyses |

For a standalone, large g-factor calculation, a threaded-MKL build can be
configured explicitly:

```bash
cmake -G Ninja -B build-threaded \
  -DMKL_DIR="$MKLROOT/lib/cmake/mkl" \
  -DMKL_THREADING=gnu_thread
cmake --build build-threaded --target gfactorCalculation
OMP_NUM_THREADS=24 MKL_NUM_THREADS=24 ./build-threaded/src/gfactorCalculation
```

The wire Schrödinger--Poisson certificate keeps its self-consistent outer
OpenMP workers on MKL-local serial calls.  Its canonical DENSE31 final kz sweep
can use threaded MKL in an isolated process when the executable was configured
with `-DMKL_THREADING=gnu_thread`:

```bash
WIRE_CERTIFICATE_DENSE_LAPACK_THREADS=24 \
  OMP_NUM_THREADS=8 MKL_NUM_THREADS=24 \
  ./build-threaded/src/bandStructure
```

The certificate reports the effective phase policy and rejects a threaded
request from a sequential-MKL executable.  The verifier records that policy
in each run binding; keep the requested count at or below the available CPU
count (and 24).

The `make` targets (`all`, `run`, `gfactor`, `baseline`, `test`, `clean`) are convenience
wrappers around CMake. They expect `MKLROOT` and the local oneAPI compiler
environment to be configured; use the direct CMake commands above when in
doubt.

`fpm.toml` is experimental and incomplete: it does not declare the MKL,
FFTW3, or `toml-f` build requirements and does not define the
`topologicalAnalysis` executable. Use CMake for supported builds.

`make clean` and its compatibility alias `make clean_all` use CMake’s clean
target. Both preserve the build configuration, source files and simulation data.

## Application baseline

From the repository root, after building the four executables, run

```bash
python3 tests/regression/check_baseline.py build
```

Each case runs in a fresh temporary directory with two OpenMP threads and
one MKL thread. The runner stops at the first failure. Add `--quick` to
skip only the 201-node quantum well. The runner uses the Python standard
library and works with `BUILD_TESTING=OFF`.

| Input under `tests/regression/configs/` | Regression check |
|---|---|
| `bulk_gaas_kx.toml` | 11-point dispersion against stored data |
| `gfactor_bulk_gaas_cb.toml` | Signed conduction g near −0.315004 on all axes and certified status |
| `bulk_gaas_optics.toml` | Finite TE/TM spectra with increasing energy and positive peaks |
| `wire_gaas_full_5x5.toml` | Six ordered doublets at Γ |
| `topology_bhz_z2_topological.toml` | BHZ Z₂ = 1 |
| `qw_gaas_algaas.toml` | 21 points and Γ conduction spacing of 144.36 ± 0.2 meV |

These checks track specific numerical results. Absolute optical normalization,
mesh convergence, sparse solver parity and finite-wire Majorana certification
require separate evidence.

Once the pinned toml-f submodule is initialized, configuring the applications
uses its local source list without downloading test-drive.

### Stabilization results (2026-12-12)

The six application cases above passed on clean builds with sequential MKL.
With pFUnit enabled, the following two commands reproduce the wider checks.
Run them separately to retain the failure status of each group.

```bash
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=1
ctest --test-dir build -j3 --output-on-failure -R '^(regression_(sc_qw_inas_alsb|sc_bulk_gaas_doped|wire_dense_sparse_consistency)|verification_(wire_gfactor_dense_feast|gfactor_thread_determinism|qw_dense_modes|qw_gfactor_dense_feast|qw_optics_dense_feast|qw_bandstructure_dense_feast|landau_dense_feast))$'
ctest --test-dir build -j3 --output-on-failure -L '^unit$'
```

All ten selected checks passed. Of 93 unit targets, 92 passed. The remaining
target failed one of 48 tests in the controlled Majorana suite.
At 200 sites, 100 Å spacing and Bx = 0.631 T, the isolation ratio was 39.14
against a required value above 100. Treat this point as uncertified.
See the [operating point test](tests/unit/test_controlled_majorana_stage1.pf#L1397).
The rest of the CTest inventory was outside this run.

## Quick start

The programs read `input.toml` from the current working directory. They create
`output/` automatically. Start with the canonical bulk dispersion config:

```bash
install -m 0644 tests/regression/configs/bulk_gaas_kx.toml input.toml
./build/src/bandStructure
```

Results are written under `output/`; common files include
`eigenvalues.dat`, `eigenfunctions_k_*_ev_*.dat`, and `parts.dat`.
Confined runs also write `potential_profile.dat`. Energies are in eV, lengths in Angstrom, and
wave-vectors in Å⁻¹. See the [output reference](docs/reference/output-reference.md)
for core file formats and units.

Choose the executable and configuration section together:

| Task | Executable | Configuration requirement | Canonical example |
|---|---|---|---|
| Bulk/QW/wire band structure | `bandStructure` | `confinement = "bulk"`, `"qw"`, or `"wire"` | [`bulk_gaas_kx.toml`](tests/regression/configs/bulk_gaas_kx.toml), [`qw_gaas_algaas.toml`](tests/regression/configs/qw_gaas_algaas.toml), [`wire_gaas_rectangle.toml`](tests/regression/configs/wire_gaas_rectangle.toml) |
| Landau levels | `bandStructure` | `confinement = "landau"` and `[landau]`; add `[b_field]` for a nonzero field | [`landau_bulk_GaAs.toml`](tests/regression/configs/landau_bulk_GaAs.toml) |
| Effective g-factor | `gfactorCalculation` | `k=0` (`mode = "k0"`), plus `which_band` and `band_idx`; bulk/QW/wire only | [`gfactor_bulk_gaas_cb.toml`](tests/regression/configs/gfactor_bulk_gaas_cb.toml) |
| Optical spectra | `opticalProperties` | `[optics]` and at least three wave-vector points; bulk/QW/wire only | [`qw_gaas_algaas_optics_full.toml`](tests/regression/configs/qw_gaas_algaas_optics_full.toml) |
| Self-consistent SP | `bandStructure` | Add `[sc]` and matching `[[doping]]` entries | [`sc_gaas_alas_qw.toml`](tests/regression/configs/sc_gaas_alas_qw.toml) |
| Chern/Z2/topological analysis | `topologicalAnalysis` | `[topology]`; add `[bdg]` for superconducting cases | [`topology_qhe_qwz.toml`](tests/regression/configs/topology_qhe_qwz.toml) |

The complete schema and additional examples are in the
[input reference](docs/reference/input-reference.md). TOML sections are
order-independent; optional physics sections are enabled by their presence.
Material names are case-sensitive and must exist in
[`src/core/parameters.f90`](src/core/parameters.f90).

## Testing

Configure a test build with pFUnit installed:

```bash
cmake -G Ninja -B build \
  -DMKL_DIR="$MKLROOT/lib/cmake/mkl" \
  -DBUILD_TESTING=ON \
  -DPFUNIT_DIR="$HOME/.local/pfunit/PFUNIT-<ver>/cmake"
cmake --build build
```

Run the full suite or focus on a category:

```bash
ctest --test-dir build --output-on-failure
ctest --test-dir build -L unit
ctest --test-dir build -L regression
ctest --test-dir build -L verification
ctest --test-dir build -L standard-star
ctest --test-dir build -L strain-validation
make coverage BUILD_DIR=build
ctest --test-dir build -L convergence
ctest --test-dir build -L validation
```

The coverage gate is post-CTest: `make coverage BUILD_DIR=build` runs the
configured suite, writes JUnit results, and evaluates the coverage matrix from
those results.

Label filters can overlap; use `ctest --test-dir build -N` to inspect the
current selection before running a long category.

CTest exercises registered executable paths and assertions. For end-to-end
evidence that a user-facing simulation produces meaningful output, follow the
[real-simulation checklist](docs/reference/real-simulation-checklist.md). It
uses checked-in configurations in isolated work directories and records the
solver path, output files, physical sanity checks, and intentional rejection
cases.

For parallel CTest runs, cap OpenMP to avoid one test process spawning a full
machine's worth of workers:

```bash
OMP_NUM_THREADS=$(( $(nproc)/4 )) ctest --test-dir build -j4 --output-on-failure
```

`make test` is the equivalent convenience wrapper. The integration suite uses
shell and Python verifiers; pFUnit is required for the unit-test targets.
Cross-code and analytical checks under `validation/` use a separate
`validation/kdotpy_env` environment; after setting it up, run
`python3 validation/run_all.py`.

## Documentation and source layout

- [Input parameters](docs/reference/input-reference.md)
- [Output files](docs/reference/output-reference.md)
- [Physics benchmarks](docs/reference/benchmarks.md)
- [Lecture chapters](docs/lecture/00-quickstart.md) (00–14; files under `docs/lecture/`)
- [Tests overview](tests/README.md)
- [Domain terminology](UBIQUITOUS_LANGUAGE.md) and [ambiguity glossary](CONTEXT.md)

The source is organized into `src/core` (configuration and orchestration),
`src/math` (finite differences, sparse matrices, linear algebra, eigensolvers),
`src/io` (TOML and output I/O), `src/physics` (Hamiltonians and observables),
and `src/apps` (the four entry points). The authoritative source manifest and
target wiring are in [`src/CMakeLists.txt`](src/CMakeLists.txt).

Before changing a source directory, read its local `AGENTS.md` together with
the root guidance. The single-source-of-truth contracts for k·p, strain, and
Zeeman block tables are documented there and in the domain glossaries above.

## License

GNU General Public License v3.0
