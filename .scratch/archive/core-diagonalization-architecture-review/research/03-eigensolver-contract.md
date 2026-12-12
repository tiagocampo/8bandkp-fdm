# Eigensolver contract audit

Date: 2026-08-15
Scope: issue `03-eigensolver-contract.md`, with `CONTEXT.md` and
`UBIQUITOUS_LANGUAGE.md` treated as the contract vocabulary.

## Executive conclusion

The low-level eigensolver contract is substantially coherent: both concrete
backends implement both matrix-format entry points, the three selection modes
map correctly to LAPACK/FEAST primitives, result eigenvectors are returned as
`(N, M)` columns aligned with sorted eigenvalues, and `AUTO` resolution is
centralized and method-aware. The unit tests and focused QW/Landau integration
checks pass.

The main remaining risks are at consumer boundaries rather than in the LAPACK
or FEAST wrappers:

1. `main.f90`'s QW DENSE branch copies the first returned states and skips the
   shared `[il,iu]` reconciliation. Explicit QW `DENSE+FULL` or `DENSE+ENERGY`
   therefore does not implement the documented requested-band contract.
2. FEAST `info=2` is reported as `converged=.true.` while simultaneously
   warning that results may be inaccurate. Callers that gate only on
   `converged` can consume a non-fully-converged spectrum.
3. `reconcile_band_slice` infers that an ENERGY result starts at global
   eigenvalue 1 from its count alone. A user window can contain enough states
   while still omitting lower states, producing a wrong offset.
4. Wire setup derives one auto window from `kz=0`, although ADR 0005 defines a
   sweep window as the endpoint envelope. QW and Landau main sweeps implement
   the envelope; the wire band/optics path does not.
5. FEAST `FULL` overwrites the incoming `emin/emax` with a fresh Gershgorin
   window, even though the shared window contract says a nonzero user window
   is authoritative. This is harmless only when `FULL` is deliberately defined
   as “ignore the window and auto-enclose the spectrum”; it is surprising for a
   caller that expects an explicit window to be honored.
6. The factory has a compile-time fallback that turns an explicit FEAST request
   into dense LAPACK when `USE_MKL_FEAST` is absent. The normal CMake target
   defines that macro, but other builds can silently change the backend after a
   warning.

## Contract evidence

### Interface, backend dispatch, and result layout

The abstract type exposes exactly one deferred procedure per held matrix
format, `solve_dense` and `solve_sparse`; the backend is a property of the
constructed object, not of the call signature (`src/math/eigensolver.f90:94-133`).
Both directions are implemented:

- FEAST's `solve_dense` converts dense to CSR and delegates to sparse FEAST
  (`src/math/eigensolver.f90:789-802`).
- DENSE-LAPACK's `solve_sparse` converts CSR to a dense square buffer and
  delegates to LAPACK (`src/math/eigensolver.f90:820-844`).

The result contract is `eigenvalues(M)` and `eigenvectors(N,M)`; FEAST copies
columns from `X(N,M0)` and sorts eigenvalues while applying the same permutation
to eigenvector columns (`src/math/eigensolver.f90:425-445`, `:654-687`). Dense
LAPACK copies the selected `Z(N,nb)` columns with the same shape
(`src/math/eigensolver.f90:945-953`). Unit tests consume the layout as
`res%eigenvectors(:,i)` and verify orthonormality
(`tests/unit/test_eigensolver.pf:177-219`).

The LAPACK interfaces are centralized and explicit for `zheev` and `zheevx`
(`src/math/linalg.f90:13-75`). FEAST uses `iso_c_binding` `bind(C)` interfaces
for `feastinit` and `zfeast_hcsrev`, including CSR arrays and `X(n,m0)`
(`src/math/linalg.f90:207-236`). The source explicitly limits the ABI
assumption to x86-64 Linux (`src/math/linalg.f90:208-210`).

### Matrix-format × backend matrix

The low-level matrix-format/backend cross-product is implemented as follows
(facts from the dispatch code):

| Matrix held by caller | DENSE-LAPACK object | FEAST object |
| --- | --- | --- |
| Dense `complex(:,:)` | Native `zheev`/`zheevx` solve (`src/math/eigensolver.f90:849-959`) | Dense-to-CSR conversion, then native sparse FEAST (`src/math/eigensolver.f90:792-802`) |
| CSR `csr_matrix` | CSR-to-dense conversion, then the same LAPACK solve (`src/math/eigensolver.f90:825-844`) | Native upper-triangle CSR FEAST (`src/math/eigensolver.f90:766-787`, `:232-445`) |

The factory selects the backend only from `config%method`; the solver object
then exposes both format entry points (`src/math/eigensolver.f90:160-183`,
`:1014-1032`). This is the intended independent-axis design stated in
`CONTEXT.md:36-43`. The production `bandStructure` caller does not use the
cross-product uniformly, however: its QW branch chooses dense construction for
non-FEAST and CSR construction for FEAST (`src/apps/main.f90:831-919`), while
wire always constructs CSR and Landau always constructs dense. Thus the
cross-product exists in the factory, but the main band-structure geometry
dispatch still couples format selection to backend for QW.

The FEAST type is conditional on `USE_MKL_FEAST`; without it, the factory's
`case ('FEAST')` prints a warning and allocates the dense type instead
(`src/math/eigensolver.f90:1021-1027`). The repository's primary CMake target
defines `USE_MKL_FEAST` (`src/CMakeLists.txt:51-52`), so this is a portability
fallback rather than the normal configured build.

### FULL, INDEX, and ENERGY semantics

The DENSE backend maps:

- `FULL` to `zheev`, returning all `N` eigenpairs;
- `INDEX` to `zheevx` range `I`, using `il:iu`;
- `ENERGY` to `zheevx` range `V`, using `[emin,emax]`.

These dispatches are visible at `src/math/eigensolver.f90:887-943`, with the
result count taken from LAPACK `nb` at `:945-958`. The FEAST backend maps
`ENERGY` directly to its contour window and maps `FULL` to a Gershgorin-derived
window; `INDEX` is rejected (`src/math/eigensolver.f90:766-786`). Thus FEAST
`FULL` is “all states in an automatically enclosing window,” not an index-range
operation.

The unit test exercises DENSE FULL, INDEX, and ENERGY on the same matrix and
checks counts and values (`tests/unit/test_eigensolver.pf:537-599`). Valid
combinations include DENSE FULL/INDEX/ENERGY and FEAST ENERGY/FULL; FEAST INDEX
is intentionally absent/rejected (`tests/unit/test_eigensolver.pf:601-637`,
`src/math/eigensolver.f90:692-710`).

**Inference:** “FULL” has backend-dependent strength. DENSE FULL is an exact
all-`N` request when LAPACK converges. FEAST FULL is an ENERGY search over an
automatically generated enclosing interval; the FEAST result object can still
contain fewer than `N` states if the call fails, the subspace remains too small,
or the interval is not physically enclosing. The callers therefore have to
enforce full-spectrum requirements themselves; the low-level mode name does
not prove `nev_found == N` (`src/math/eigensolver.f90:777-781`, `:398-443`).

### `nev` and FEAST `m0`

`nev` is not an output cap in either implementation. LAPACK ignores
`config%nev` after the mode/range is chosen; its returned count is `nb`.
FEAST uses `nev` only to seed the subspace, with
`M0 = max(config%m0 or 2*nev, nev+1)` capped at `N`
(`src/math/eigensolver.f90:269-272`). FEAST returns `M`, the number of states
found in the energy window, which may be greater than `nev`
(`src/math/eigensolver.f90:432-443`). This matches the glossary distinction
between the requested band window and solver-internal returned `nev`
(`CONTEXT.md:15-25`).

The derivation seam clamps only the upper side, `nev=min(nev,N)`, and carries
`il`, `iu`, and `m0` through to the validated config
(`src/core/simulation_setup.f90:138-172`). User-level validation bounds an
explicit `m0` to 1000 and allows non-positive `m0` as the auto sentinel
(`src/core/defs.f90:799-809`). There is no equivalent internal validation of
`nev`, `iu<=N`, or matrix squareness; production callers supply valid geometry
dimensions, but direct users of the lower-level module can bypass those
assumptions.

The FEAST `m0` rule is a lower bound rather than an exact requested count:
explicit `m0` is raised to at least `nev+1` and then capped at `N`; `info=3`
retries can double it again (`src/math/eigensolver.f90:269-296`). Conversely,
the dense INDEX implementation clamps `il`/`iu` to the matrix dimension before
calling `zheevx` (`src/math/eigensolver.f90:905-911`), so a direct low-level
caller with `iu>N` can receive fewer states without a config-level range error.
This is an API robustness fact, not a production-config failure: the geometry
derivation supplies the dimensions and the parser validation rejects malformed
user-level structure before the solve (`src/core/simulation_setup.f90:152-172`,
`src/core/defs.f90:829-857`).

### AUTO resolution and validation

`resolve_solver_defaults` resolves the method first, then resolves an AUTO mode
against that method. Current source mapping is:

| Confinement | AUTO method | AUTO mode after DENSE | AUTO mode after FEAST |
| --- | --- | --- | --- |
| bulk | DENSE | FULL | not offered (explicit FEAST rejected) |
| QW | DENSE | INDEX | ENERGY |
| wire | FEAST | ENERGY | ENERGY |
| Landau | DENSE | INDEX | ENERGY |

The implementation and invariant are documented in
`src/core/defs.f90:1120-1198`; `AUTO` cannot produce FEAST+INDEX. The common
derivation seam calls this resolver, maps the mode string, propagates window
and subspace settings, validates, and constructs the solver
(`src/core/simulation_setup.f90:98-173`). Parser input is normalized to upper
case (`src/io/input_parser.f90:858-886`). Raw validation rejects invalid method
or mode strings, partial windows, bulk FEAST, and explicit FEAST+INDEX
(`src/core/defs.f90:811-857`).

ADR 0004 records the same method-first/method-aware decision and its table-driven
test requirement (`docs/adr/0004-auto-resolves-method-aware.md:15-25`, `:33-37`).
The resolver test covers all 48 confinement/method/mode combinations, the
no-FEAST+INDEX invariant, and case normalization
(`tests/unit/test_eigensolver.pf:769-926`).

One documentation mismatch remains in the current working tree: the input
reference says QW AUTO may select FEAST based on a size threshold and says
Landau AUTO is DENSE+FULL (`docs/reference/input-reference.md:589-606`), while
the executable source currently implements QW AUTO as DENSE and Landau AUTO as
INDEX (`src/core/defs.f90:1151-1188`).

### Energy-window authority

The primitive Gershgorin bound uses row sums plus a 10%/0.5-eV margin
(`src/math/eigensolver.f90:449-495`). `apply_solver_window` has three explicit
sources: a two-endpoint sweep envelope, a single CSR, and an eigenvalue-array
extent; a nonzero user window overrides each source verbatim
(`src/math/eigensolver.f90:497-601`). The tests cover override and single-k
behavior and document the stable endpoint-envelope invariant
(`tests/unit/test_eigensolver.pf:963-1015`).

There are two different window authorities at this boundary (facts from source):

- FEAST `ENERGY` passes `config%emin/emax` directly to `solve_feast`
  (`src/math/eigensolver.f90:773-776`). The shared `apply_solver_window`
  contract and caller-side envelope logic populate those values for production
  sweeps; the low-level ENERGY backend does not auto-compute a window by itself.
- FEAST `FULL` copies the config and unconditionally calls
  `auto_compute_energy_window`, replacing both bounds before solving
  (`src/math/eigensolver.f90:777-781`). This is an intentional implementation
  of “Gershgorin-bounded FULL,” but it bypasses the module-level statement that
  nonzero user windows are honored verbatim (`src/math/eigensolver.f90:34-54`,
  `:497-503`).

**Inference:** an explicit nonzero window is reliable for FEAST ENERGY but is
ignored for FEAST FULL. No current unit test sets a nonzero window with
FEAST+FULL; `test_feast_full_mode` relies on the type defaults and only checks
that a small diagonal matrix returns all states
(`tests/unit/test_eigensolver.pf:493-530`). The production derivation preserves
the type default `[-1,+1]` when the parser window is the `[0,0]` auto sentinel
and later geometry code must replace it
(`src/core/simulation_setup.f90:159-168`, `:270-292`, `:326-347`).

The intended architecture is one stable envelope per sweep, not a moving
per-k window (`docs/adr/0005-feast-parity-everywhere-except-bulk.md:58-70`).
Current usage is mixed:

- QW band structure builds CSR at both sweep endpoints and applies the envelope
  (`src/apps/main.f90:771-806`).
- Landau does the same for its dense endpoint matrices converted to CSR
  (`src/apps/main.f90:436-486`).
- QW optics also uses the endpoint envelope
  (`src/apps/main_optics.f90:314-345`).
- Wire setup builds only the `kz=0` CSR and applies the single-k authority;
  that window is reused by the wire sweep (`src/core/simulation_setup.f90:326-343`,
  `src/apps/main.f90:268-329`). This is inconsistent with ADR 0005's sweep
  contract and can omit finite-`kz` states.

### Convergence and error handling

Dense LAPACK reports `converged=.true.` only for `info==0`; workspace-query
failures are fatal and solve failures print the LAPACK `info`
(`src/math/eigensolver.f90:887-958`). Dense results use `iterations=1`.

FEAST maps `info=0` and `info=2` to `converged=.true.` and retries `info=3` up
to three times with a larger `M0` (`src/math/eigensolver.f90:288-409`). It
returns the converged-so-far `M` states for `info=3` but marks that result
false (`src/math/eigensolver.f90:425-443`). The problem is `info=2`: the code
marks it true at `:398-400` but prints “results may be inaccurate” at
`:411-415`. This is an ambiguous public contract. Some consumers hard-fail on
false convergence, while wire band/SC paths warn and continue when enough
states were returned (`src/apps/main.f90:281-290`, `:330-339`,
`src/physics/sc_loop.f90:730-750`).

### Band-window reconciliation

`reconcile_band_slice` is correct for its two intended result shapes: a global
FEAST ENERGY spectrum with `nev_found>=iu` is sliced at `il`, while a
DENSE+INDEX pre-sliced result with exactly `iu-il+1` states is copied from 1
(`src/math/eigensolver.f90:713-747`). A partial count is rejected.

However, the `nev_found>=iu` branch proves only a count, not that the FEAST
window contains the global lowest eigenvalue. A user-supplied ENERGY window can
start above the lowest state and still contain at least `iu` states, making the
inferred offset wrong. The integration documentation recognizes the narrower
limitation—narrow ENERGY windows are incompatible with global-index extraction
(`tests/integration/verify_dense_sparse_all_geometries.py:99-111`)—but there is
no validation or result metadata enforcing that the window covers the global
lower spectrum.

## Call-site audit

`main.f90` does obey the polymorphic solver interface at every diagonalization
call: dense arrays use `%solve_dense`, CSR matrices use `%solve_sparse`, and
there are no direct LAPACK/FEAST calls in the application
(`src/apps/main.f90:279`, `:328`, `:521`, `:615`, `:813`, `:851`, `:906`).
The format/backend conversion paths are therefore exercised in both directions:
wire calls sparse even for a DENSE object, and Landau calls dense even for a
FEAST object. The QW builder, however, chooses dense versus CSR by resolved
backend (`src/core/simulation_setup.f90:270-292`, `:422-432`;
`src/apps/main.f90:829-919`). The call boundary is valid, but this construction
choice leaks the backend into the format axis, contrary to the glossary's
stronger “backend invisible at the call site” design rule
(`CONTEXT.md:36-43`).

The principal consumer behavior is:

| Consumer | Held format / call | Contract result |
| --- | --- | --- |
| `main.f90`, wire | CSR / `solve_sparse` | Correct format dispatch; allows partial FEAST results after warning if count is sufficient (`src/apps/main.f90:279-290`, `:328-339`). |
| `main.f90`, Landau | dense / `solve_dense` | Correct format dispatch; hard-gates convergence and count, then reconciles `[il,iu]` (`src/apps/main.f90:512-546`). |
| `main.f90`, QW FEAST | CSR / `solve_sparse` | Uses count guard plus `reconcile_band_slice` (`src/apps/main.f90:848-870`). |
| `main.f90`, QW DENSE | dense / `solve_dense` | **Gap:** copies result columns 1..M without reconciliation (`src/apps/main.f90:873-919`). AUTO DENSE+INDEX is safe; explicit FULL/ENERGY is not generally safe. |
| `main.f90`, bulk | dense / `solve_dense` | AUTO FULL is correct. Explicit DENSE ENERGY can return fewer than 8; the caller only writes the returned prefix and leaves the zero-initialized tail (`src/apps/main.f90:808-818`, `:691-692`). |
| g-factor | wire CSR; QW/bulk through `setup_solve_gamma_point` | Gamma helper forces FULL for DENSE or full-spectrum ENERGY for FEAST, gates count, and uses the format-appropriate entry point (`src/core/simulation_setup.f90:461-540`; `src/apps/main_gfactor.f90:104-131`). |
| optics | bulk DENSE+INDEX; QW dense-held for both backends; wire CSR | QW uses endpoint window and reconciliation (`src/apps/main_optics.f90:304-400`). Bulk intentionally hardcodes DENSE+INDEX (`:149-166`); wire uses setup's single-k window and warns/skips on insufficient results (`:546-569`). |
| SC loop | QW dense DENSE+INDEX; wire CSR using passed solver | QW hard-gates convergence; wire warns and pads missing states (`src/physics/sc_loop.f90:206-233`, `:718-757`). |
| Green functions | QW/bulk DENSE+FULL; wire FEAST+ENERGY | Explicit modes match each observable; wire uses the eigenvalue-grid window and hard-gates convergence/count (`src/physics/green_functions.f90:144-179`, `:206-233`, `:272-319`). |
| topology | dense QW FULL or CSR wire/BdG dispatches | Uses the same polymorphic entry points; examples are `src/physics/topological_analysis.f90:1312-1347` and `src/apps/main_topology.f90:328-340`, `:810-822`. |

## Findings and recommended follow-up

- **Material correctness:** make the main QW DENSE branch use the same
  `reconcile_band_slice`/count contract as the FEAST branch, or reject explicit
  QW DENSE FULL/ENERGY for band-structure extraction. Add regression coverage
  for both explicit modes; current QW integration coverage exercises the
  default DENSE INDEX versus FEAST path, not this case
  (`tests/integration/verify_qw_bandstructure_dense_feast.py:103-122`).
- **Material numerical contract:** decide whether FEAST `info=2` is genuinely
  acceptable. If not, report it as non-converged or attach a residual/error
  criterion rather than exposing a true `converged` flag alongside an
  “inaccurate” warning.
- **Material selection contract:** do not infer a global `[il,iu]` offset from
  count alone. Carry window provenance/coverage, or require an explicitly
  enclosing lower bound before using `idx_lo=il`.
- **Architecture consistency:** change wire auto-window setup to use the
  endpoint envelope, or explicitly document why wire is exempt from ADR 0005.
- **Contract maintenance:** reconcile `input-reference.md` with the current
  resolver and add direct-config guards for invalid `nev`, `iu>N`, and
  nonsquare matrices if the low-level API is intended to be public beyond the
  current production call paths.

## Verification performed

Fresh commands on the current build:

- `ctest --test-dir build -R '^(test_eigensolver|test_solver_derivation|verification_solver_defaults)$' --output-on-failure`: **3/3 passed**.
- `OMP_NUM_THREADS=6 ctest --test-dir build -R '^(verification_qw_window_envelope|verification_qw_bandstructure_dense_feast|verification_landau_dense_feast)$' --output-on-failure`: **3/3 passed**.

These results verify the implemented low-level mode/resolution/window paths and
the covered QW/Landau integrations; they do not close the untested QW DENSE
FULL/ENERGY slicing or FEAST `info=2` semantic gaps identified above.
