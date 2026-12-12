# Entry-point diagonalization dispatch: evidence report

## Scope and conclusion

This report answers the question in
.scratch/core-diagonalization-architecture-review/issues/01-entrypoint-dispatch.md.
I read CONTEXT.md, UBIQUITOUS_LANGUAGE.md, the local AGENTS.md files for
src/apps, src/core, src/math, src/physics, and tests/integration, and
ADRs 0001-0006 before tracing the code. The evidence below is from the current
source and integration/unit tests. No production source, test, input, ticket,
or map file was changed by this investigation; pre-existing worktree changes
were left untouched.

The key conclusion is:

* The solver API correctly has two independent axes: the caller holds either a
  dense matrix or CSR, while the solver object is constructed as either dense
  LAPACK or FEAST. solve_dense and solve_sparse perform the opposite-format
  conversion when necessary (src/math/eigensolver.f90:96-132,
  src/math/eigensolver.f90:790-802, src/math/eigensolver.f90:820-844).
* The ordinary defaults are coherent: bulk is DENSE+FULL, QW is DENSE+INDEX,
  and wire is FEAST+ENERGY (src/core/defs.f90:1120-1198).
* The entrypoint nevertheless couples format construction to the configured
  method. QW uses CSR only on the method == FEAST branch and dense only on
  the other branch (src/apps/main.f90:829-919). Wire always holds CSR even
  when the backend is dense LAPACK (src/apps/main.f90:271-279,
  src/apps/main.f90:327-328, src/math/eigensolver.f90:820-844).
* The most concrete correctness risk is the QW dense sweep: it copies the
  lowest returned columns instead of reconciling the requested global
  [il,iu] band slice. DENSE+INDEX is correct by construction, but explicit
  DENSE+FULL or DENSE+ENERGY is accepted by validation and can silently put
  the wrong states, or zero-filled states, in the QW output
  (src/apps/main.f90:873-927, src/math/eigensolver.f90:887-953).
* Wire has a separate count risk: the requested num_cb + num_vb is only
  checked when the solver reports non-convergence. A converged energy-window
  solve returning zero or fewer states is accepted and written as zero or
  variable-width output (src/apps/main.f90:279-306,
  src/apps/main.f90:327-369).

The repository's default-path tests cover the safe DENSE+INDEX QW path and
the FEAST QW reconciliation path, and they deliberately accept a variable
number of wire energy-window states. They do not exercise the explicit
DENSE+FULL/DENSE+ENERGY QW band-structure branches or a converged wire
under-delivery.

## Terminology used in the trace

The repository glossary makes format and backend independent:

* Matrix format is what the caller holds: dense complex arrays or CSR.
* Backend is who diagonalizes: dense LAPACK or FEAST; it is fixed when
  make_eigensolver constructs the polymorphic object.
* A requested band window is the global index interval [il,iu] for QW
  extraction, not merely the number nev. Wire stores il=1 and iu=Ntot as
  bookkeeping, but its normal ENERGY solve selects states by energy rather
  than by that index interval. Bulk computes all eight states and filters
  only for display (CONTEXT.md:19-42).
* Wire is a 2D x-y confined structure with free z propagation. Its
  conf_direction value is the sentinel w, not an axis and not bulk
  (CONTEXT.md:69-78, src/core/defs.f90:1091-1118).

The source-level solver result has these relevant semantics:

* Dense FULL calls LAPACK zheev and returns all N states.
* Dense INDEX calls zheevx with the requested il:iu range and returns
  nb states, normally exactly iu-il+1.
* Dense ENERGY calls zheevx with [emin,emax] and returns however many
  states lie in that interval.
* FEAST ENERGY returns all states found in the energy interval, so
  nev_found can be greater than the requested nev; FEAST FULL translates
  to a Gershgorin-derived ENERGY solve. FEAST INDEX is rejected.
  FEAST info=3 retains the converged-so-far M states but sets
  converged = .false. (src/math/eigensolver.f90:269-272,
  src/math/eigensolver.f90:332-443, src/math/eigensolver.f90:766-802,
  src/math/eigensolver.f90:887-958).

Configuration resolution and validation are centralized, but only for the
configuration values. derive_eigensolver resolves method/mode, copies the
caller-supplied N, il, iu, nev, and any user energy window, validates,
and constructs the solver (src/core/simulation_setup.f90:98-173).
Raw validation rejects explicit FEAST+INDEX, explicit FEAST for bulk, and
partial energy windows, but it does not reject DENSE+FULL or DENSE+ENERGY
for QW, nor DENSE+ENERGY for bulk (src/core/defs.f90:811-857).
If FEAST was requested without USE_MKL_FEAST, make_eigensolver retains
the method string but constructs dense LAPACK after printing a warning
(src/math/eigensolver.f90:1014-1031). backend_name() is therefore the
authoritative runtime backend diagnostic.

## Entrypoint control flow

main.f90 reads and validates the TOML configuration before any solve
(src/apps/main.f90:59-63). For bulk/QW it first calls
simulation_setup_init(..., skip_sc=.true.); for QW it moves the profile and
kp terms out of the temporary setup object, then later builds the wave-vector
array and derives the actual band-structure solver
(src/apps/main.f90:65-79, src/apps/main.f90:756-769). This means the
solver built by that initial setup call is not the solver used by the common
bulk/QW sweep.

The wire branch is an explicit top-level branch at
src/apps/main.f90:126-141; after its sweep and cleanup it executes stop at
src/apps/main.f90:364-390. Landau similarly exits at
src/apps/main.f90:395-654. Thus the later conf_direction == n and
conf_direction == z tests are reached only for bulk and QW; a wire cannot
fall through and be mistaken for QW. This matches ADR 0006.

## Band-structure dispatch matrix

This is the compact answer to the requested format/backend/window/count
ledger. “Returned count” is the count in `eigensolver_result`; “stored count”
is what `main.f90` copies into its output arrays.

| Path predicate | Matrix held by caller and builder | Solver object/backend | Window passed to solve | Returned and stored count | Output assumption |
|---|---|---|---|---|---|
| `conf_direction(cfg%confinement) == 'n'` in the common sweep, therefore bulk after the wire/Landau early exits | Dense `HTmp(8,8)`, from dense `ZB8bandBulk` | `solver_bs`; AUTO resolves to dense LAPACK | `N=8`, `il=1`, `iu=8`, `nev=8`; FULL by default, INDEX or ENERGY if explicitly requested | FULL: 8; INDEX: the `1:8` slice; ENERGY: however many fall in `[emin,emax]`. Main stores exactly the returned count without requiring 8 | `eig`/`eigv` are eight-wide and bulk `writeEigenfunctions` is always called for eight states; a short ENERGY result leaves zero-filled tail columns (`src/apps/main.f90:662-689,808-826`). |
| QW, `trim(ecfg_bs%method) == 'FEAST'` | CSR `HT_csr_loc`, from `ZB8bandQW_csr` | `solver_bs`; FEAST when compiled, with dense-LAPACK fallback only in a build without `USE_MKL_FEAST` | Normally ENERGY with the endpoint-envelope `[emin,emax]`; explicit user window is copied verbatim. Explicit FEAST+FULL is accepted but recomputes a per-matrix Gershgorin window inside the backend | FEAST returns every state in its window, potentially more than `nev`; main requires at least the target and stores exactly `iuu-il+1` after `reconcile_band_slice` | Output is interpreted as the global QW gap slice; this is safe only when the result shape really supports the helper’s offset decision (`src/apps/main.f90:771-871`). |
| QW, the `else` paired with the FEAST test | Dense `HT_loc(N,N)`, from `ZB8bandQW` | Per-OpenMP-thread `solver_loc`; normally dense LAPACK | `il=6*Ngrid-num_vb+1`, `iu=6*Ngrid+num_cb`, `nev=iu-il+1`; default INDEX, but explicit FULL/ENERGY is accepted | INDEX: target count; FULL: `N`; ENERGY: interval count. Main stores the first `min(returned,target)` columns, with no slice reconciliation or minimum-count check | QW output unconditionally expects target columns and maps them as the requested subbands; explicit FULL/ENERGY can therefore write wrong states or zero-filled tails (`src/apps/main.f90:873-927`). |
| Top-level `trim(cfg%confinement) == 'wire'` | CSR `setup%HT_csr_ptr`, from `ZB8bandGeneralized` | `setup%eigen_solver`; AUTO resolves to FEAST, explicit DENSE gives dense LAPACK even though the input remains CSR | `il=1`, `iu=Ntot`, `nev_wire=num_cb+num_vb`; normal mode is ENERGY. Auto window is computed at `kz=0` and reused; explicit window is verbatim | ENERGY returns all states in the window, not necessarily `nev_wire`; main copies all returned states, tracks the maximum count, and enforces the requested minimum only on a non-converged result | `eig_wire` is Ntot-wide, 2-D wavefunctions use the actual count, and `eigenvalues.dat` is written at the maximum width across k-points; zero/missing columns have no per-k count marker (`src/apps/main.f90:212-369`). |

The exact construction and dispatch sites behind the matrix are
`src/apps/main.f90:756-919`, `src/core/simulation_setup.f90:196-347`,
`src/core/simulation_setup.f90:409-447`, and
`src/math/eigensolver.f90:766-844`. The table also exposes the central
architectural split: QW's caller format is currently selected from the
configured method, while wire's caller format is fixed to CSR and the
backend remains an independent solver-object choice.

## Branch ledger

### Bulk

The common bulk/QW section sets N=8 for bulk and chooses the full index
range il=1, iu=8 (src/apps/main.f90:662-678). It allocates eight
eigenvalue columns and an 8 x 8 x nsteps eigenvector array
(src/apps/main.f90:681-697). The k-sweep branch is
conf_direction(cfg%confinement) == n:

1. Build a dense 8 x 8 Hamiltonian with ZB8bandBulk.
2. Call solver_bs%solve_dense.
3. Require only result_bs%converged.
4. Copy 1:result_bs%nev_found into the eight-column storage.

Evidence: src/apps/main.f90:808-817.

With the default AUTO configuration, resolution gives DENSE+FULL, so the
result count is eight and this is coherent. Explicit FEAST is rejected for
bulk before setup; explicit DENSE+INDEX with 1:8 is also coherent.
However, explicit DENSE+ENERGY is accepted. A user window that returns fewer
than eight states passes the convergence check, leaves the remaining
eigenvalue/eigenvector columns at their initialization zero, and still
reaches the bulk output path. The output path always asks for up to eight
eigenvectors (src/apps/main.f90:820-826). This is a latent under-delivery
path rather than a default-path failure.

simulation_setup_init independently derives bulk as N=8, il=1, iu=8,
nev=8 (src/core/simulation_setup.f90:196-204). Its Hamiltonian builder
requires a dense output array (src/core/simulation_setup.f90:415-422).
The g-factor gamma consumer also uses the dense full-spectrum path
(src/core/simulation_setup.f90:488-498).

### Quantum well

The common main path treats QW as conf_direction == z. It builds the
8N x 8N dense Hamiltonian dimension N=8*grid%npoints() and selects the
gap-straddling global index interval:

* il = NUM_VB_STATES*npoints - num_vb + 1
* iu = NUM_VB_STATES*npoints + num_cb
* target count iu-il+1 = num_vb+num_cb

Evidence: src/apps/main.f90:662-689.

Before the sweep, only the FEAST+AUTO-window case gets a
dispersion-aware envelope. The guard is resolved method FEAST plus the raw
user window still being the [0,0] auto sentinel
(src/apps/main.f90:771-805). It builds QW CSR matrices at both endpoints,
unions their Gershgorin windows with apply_solver_window, validates the
updated config, and reconstructs the solver. A user-supplied window is
honored verbatim. This is the intended one-window-per-sweep behavior
(src/math/eigensolver.f90:521-553).

There are then two materially different QW paths.

#### QW FEAST branch

The branch predicate is only trim(ecfg_bs%method) == FEAST
(src/apps/main.f90:829-846). The caller holds CSR built by
ZB8bandQW_csr and calls solve_sparse
(src/apps/main.f90:848-851). With a normal FEAST+ENERGY result:

1. Non-convergence is a hard error.
2. nev_found < nev_target is a hard error.
3. reconcile_band_slice chooses the copy offset.
4. Exactly nev_target eigenvalues and eigenvectors are copied.

Evidence: src/apps/main.f90:852-869.

The reconciliation contract is:

* nev_found >= iu: treat the result as a full global spectrum and copy
  from offset il.
* nev_found == iu-il+1: treat it as an already pre-sliced DENSE+INDEX
  result and copy from offset 1.
* Any other count is an error.

Evidence: src/math/eigensolver.f90:713-747. The auto endpoint envelope
normally makes the first case true; the DENSE+INDEX case is used by callers
that route through the helper, notably optics.

The branch is mode-blind after the method test. Explicit FEAST+FULL is
valid (only FEAST+INDEX is rejected), and it enters the same CSR branch,
but FEAST FULL recomputes a per-matrix Gershgorin ENERGY window inside
feast_solve_sparse_dispatch (src/math/eigensolver.f90:773-787). That
means the endpoint envelope computed by src/apps/main.f90:771-805 is not
the authoritative window for explicit FEAST+FULL. The normal FEAST+AUTO
path resolves to ENERGY and does not have this mismatch.

There is also a count-based ambiguity in reconcile_band_slice: it does
not receive the backend or mode. A FEAST ENERGY window that happens to
return exactly iu-il+1 states is classified as the DENSE+INDEX
pre-sliced shape, even if those states are not the global [il,iu] states.
The current tests describe narrow user ENERGY windows as incompatible with
global-index extraction because they usually return fewer than iu
(tests/integration/verify_dense_sparse_all_geometries.py:99-111), but the
exact-count case is not structurally distinguished.

#### QW dense branch

The other branch is selected by else, not by resolved mode:

* The caller holds a dense HT_loc built by ZB8bandQW.
* It calls solver_loc%solve_dense.
* It checks convergence only.
* It sets M = min(nev_found, target) and copies result columns
  1:M into output columns 1:M.

Evidence: src/apps/main.f90:873-919.

This is correct only for the default DENSE+INDEX resolution. LAPACK INDEX
returns the requested global range already pre-sliced, so result column 1 is
the desired il state. It is not correct for the other accepted dense
modes:

* DENSE+FULL returns the entire spectrum sorted from the deepest valence
  state. Copying its first target columns loses the requested
  gap-straddling offset il.
* DENSE+ENERGY returns all states in [emin,emax], not a global index slice.
  Copying its first target columns is valid only if the energy window was
  independently chosen to make those columns exactly the desired states.
* If either mode returns fewer than target, the min avoids an out of
  bounds write but silently leaves the rest of eig and eigv at their zero
  initialization. There is no hard count check and no call to
  reconcile_band_slice.

The subsequent output unconditionally passes exactly target columns to
writeEigenfunctions (src/apps/main.f90:921-927). The writer interprets
the columns as the requested QW states and maps each state vector from
the band-major 8N layout (src/io/outputFunctions.f90:22-80). Therefore
this is an output correctness problem, not merely a solver-count
convention.

The setup path reinforces the distinction between setup and the actual
band-structure sweep. simulation_setup_init stores QW metadata as
setup%il = num_vb + 1 and setup%iuu = N, then derives its solver with
that interval (src/core/simulation_setup.f90:206-210,
src/core/simulation_setup.f90:260-268). If FEAST is selected, setup also
builds one preliminary CSR Hamiltonian at k=0 and applies a single-k
window (src/core/simulation_setup.f90:270-292). Main subsequently
discards that solver with the temporary setup object and derives the
band-structure solver with the actual global QW interval and, for FEAST,
the two-endpoint envelope. The setup interval is intentional for full
gamma-point consumers, but it is not the band-structure interval.

The shared gamma-point consumer makes this intent explicit: it overwrites
the solver config to 1:N, selects FULL for an actual dense backend or
ENERGY for an actual FEAST backend, and requires the full QW spectrum for
g-factor work (src/core/simulation_setup.f90:461-486,
src/core/simulation_setup.f90:500-540).

### Wire

The top-level wire branch delegates initialization to
simulation_setup_init, which computes Ngrid, Ntot=8*Ngrid, and
nev_wire=num_cb+num_vb; it stores il=1, iu=Ntot, not a global
gap-slice interval (src/core/simulation_setup.f90:316-329). The wire
Hamiltonian is always built as CSR by ZB8bandGeneralized
(src/core/simulation_setup.f90:433-435).

The setup initializer builds a preliminary CSR Hamiltonian at kz=0 and
calls the single-CSR form of apply_solver_window
(src/core/simulation_setup.f90:330-347). Thus auto wire FEAST uses a
single-k Gershgorin window. It is not the endpoint envelope used by the QW
band sweep; apply_solver_window documents the one-CSR form as the
single-k authority (src/math/eigensolver.f90:555-572). Main then reuses
the same setup%eigen_cfg window for every kz
(src/apps/main.f90:271-279, src/apps/main.f90:324-328). This is the
specific dispersion risk identified by ADR 0005: a finite-k state can
leave a window derived only at kz=0.

At k=1 and every subsequent k-point, main calls solve_sparse
unconditionally on the CSR held by setup
(src/apps/main.f90:268-299, src/apps/main.f90:324-360). The backend
depends on method:

* Default AUTO resolves wire to FEAST+ENERGY, so this is CSR held by the
  caller and FEAST operating natively on the sparse representation.
* Explicit DENSE+ENERGY still holds CSR and calls solve_sparse; the dense
  LAPACK solver converts CSR to dense internally
  (src/math/eigensolver.f90:820-844). This is exercised by
  tests/regression/configs/wire_gaas_dense_sparse_dense.toml:33-37 and
  compared with FEAST+ENERGY in
  tests/integration/test_wire_dense_sparse_consistency.sh:1-51.

The requested count is not the result count in wire ENERGY mode. FEAST or
dense ENERGY returns every state in the configured energy window, potentially
more than num_cb+num_vb, up to the matrix dimension. Main allocates
eig_wire(Ntot,nsteps), copies all found states, tracks the maximum count
across k-points, and writes that maximum number of columns
(src/apps/main.f90:229-232, src/apps/main.f90:294-306,
src/apps/main.f90:341-369). This is an intentional variable-count
contract, but it differs from the diagnostic “Requesting nev_wire
eigenvalues” and from the issue's requested-band-window wording.

The convergence/count condition is asymmetric:

* If converged is false and nev_found < nev_wire, main stops.
* If converged is false but enough states were found, main only warns.
* If converged is true, there is no count check at all, including no
  nev_found == 0 check.

Evidence: src/apps/main.f90:279-292 and src/apps/main.f90:328-339.
Consequently a valid-looking converged FEAST result with an empty or narrow
window can be accepted, leaving zero-filled rows. With multiple k-points,
the previous branch state is updated only when states are found, while
eig_wire is still written using the maximum count
(src/apps/main.f90:341-369). reorder_wire_branches can match
min(previous_count,current_count) and append unmatched current states
(src/apps/main.f90:971-1059), so it tolerates changing cardinality rather
than enforcing a stable requested set.

Wire eigenfunction output is intentionally based on the actual result count
at each selected k-point (writeEigenfunctions2d caps by the vector-column
count; src/io/outputFunctions.f90:203-270). Eigenvalue output, however,
uses one global maximum-width array and writes every column supplied
(src/io/outputFunctions.f90:140-182), so missing states at a particular
k-point are indistinguishable from zero-filled values in the file.

### Landau side path (included to close every `main.f90` solve call)

Landau is not one of the three requested geometries, but it exits before the
bulk/QW block and has four additional diagonalization calls. The top-level
condition is `trim(cfg%confinement) == 'landau'` at
`src/apps/main.f90:395-402`; setup creates a dense `N=8*nx` Hamiltonian and
the global selected interval
`il=6*nx-num_vb+1`, `iuu=6*nx+num_cb`
(`src/core/simulation_setup.f90:387-401`). The normal AUTO resolution is
DENSE+INDEX, while an explicit FEAST request resolves to FEAST+ENERGY.

For the fixed-B k sweep, the caller holds dense `HT_loc` from
`ZB8bandLandau` and each OpenMP thread constructs a solver from
`landau_cfg`; it calls `solve_dense` at every k-point
(`src/apps/main.f90:488-521`). The path requires convergence, requires at
least the target count, then uses `reconcile_band_slice` and stores exactly
the target selected states (`src/apps/main.f90:530-546`). With FEAST, the
preceding auto-window branch converts dense endpoint Hamiltonians to CSR and
applies an endpoint envelope before reconstructing the solver
(`src/apps/main.f90:436-486`); the actual solve still receives the dense
matrix, so a FEAST object performs its documented dense-to-CSR conversion.

If `cfg%landau%sweep == 'B'`, the fan-diagram branch deliberately replaces
the configured method/mode with DENSE+INDEX, builds dense `HT_B`, and calls
`fan_solver%solve_dense` at each B value
(`src/apps/main.f90:573-623`). It stores the first `min(nev_found,nL)`
values and writes exactly `nL` columns, relying on INDEX to return the full
requested interval (`src/apps/main.f90:594-640`). This is an explicit
application-layer policy, not part of bulk/QW/wire dispatch.

## Other direct diagonalization call sites sharing this contract

A source grep found the following direct polymorphic solve calls. The
topology/BdG calls are listed for completeness but are outside this issue's
bulk/QW/wire scope.

* main.f90: wire CSR at :279 and :328; Landau dense at :521 and :615;
  bulk dense at :813; QW CSR at :851; QW dense at :906.
* simulation_setup.f90: bulk gamma dense at :493; QW gamma CSR at
  :518 or dense at :534.
* sc_loop.f90: QW SC hard-coded DENSE+INDEX at :214; wire SC uses the
  passed solver config on CSR at :730.
* main_gfactor.f90: wire CSR at :111; bulk/QW use
  setup_solve_gamma_point at src/apps/main_gfactor.f90:273-286.
* main_optics.f90: bulk dense at :166; QW always calls solve_dense
  at :375 even when the constructed backend is FEAST, which then uses
  dense-to-CSR internally; wire CSR at :553.
* green_functions.f90: QW spectral dense FULL at :159, bulk spectral
  dense FULL at :216, and wire spectral FEAST ENERGY on CSR at :299.
* Topology/BdG: src/apps/main_topology.f90:339,515,815,1424,1574 and
  src/physics/topological_analysis.f90:1336; not analyzed further here
  because the issue map explicitly excludes topology/BdG.

Two shared-consumer inconsistencies are relevant to the architecture review:

1. QW self-consistent Schrödinger-Poisson does not use the configured
   solver method. It unconditionally constructs DENSE+INDEX using the
   caller's il:iu (src/physics/sc_loop.f90:174-187) and calls
   solve_dense (src/physics/sc_loop.f90:206-233). Main's QW SC call
   passes the actual gap window (src/apps/main.f90:704-711), but the
   QW SC performed inside simulation_setup_init passes 1:N
   (src/core/simulation_setup.f90:235-251). A QW run can therefore use
   FEAST for its final sweep but silently use dense index diagonalization
   for SC, with a different requested interval.
2. Wire SC does honor the passed method/backend and CSR format, but it
   warns rather than stopping on non-convergence, stores
   min(nev_found,nev_sc), pads missing eigenvalues with 1.0e10, and
   zeroes missing eigenvectors (src/physics/sc_loop.f90:700-755). This
   is a deliberate soft-failure policy unlike the main QW path.

The optics consumers show the intended independent-axis design more clearly
than main.f90: QW optics always holds a dense matrix and calls solve_dense,
but an explicit FEAST object converts that dense matrix to CSR internally
and then reconciles the global slice
(src/apps/main_optics.f90:304-345, src/apps/main_optics.f90:350-400).
That proves that selecting a dense builder is not inherently a DENSE-LAPACK
requirement. Conversely, wire optics holds CSR and calls solve_sparse, but
uses only the first num_cb+num_vb returned states after checking only the
minimum count (src/apps/main_optics.f90:538-576).

## Concrete suspicious conditions

### S1 — QW dense sweep is mode-blind after method dispatch

Condition: confinement == qw, resolved method DENSE, and raw mode
explicitly FULL or ENERGY.

Effect: main copies result columns starting at one rather than extracting
global [il,iu]; a short result is silently zero-filled. These modes are
accepted by validation, so this is reachable through input and is not
protected by the default resolver. The output always presents the columns
as the requested gap states. Evidence:
src/apps/main.f90:873-927, src/core/defs.f90:820-827,
src/math/eigensolver.f90:887-953.

Severity: high for explicit non-default QW mode; the default
AUTO -> DENSE+INDEX path is not implicated.

### S2 — QW reconciliation infers mode from count alone

Condition: an ENERGY solver returns exactly iu-il+1 states but those states
are not the global [il,iu] slice.

Effect: reconcile_band_slice chooses offset one, the same interpretation
used for DENSE+INDEX. The helper has no method/mode argument, so the result
shape is treated as evidence of provenance. This is safe for the tested
FEAST auto-envelope/full-spectrum case and DENSE INDEX case, but not a
general guarantee for arbitrary explicit energy windows.

Evidence: src/math/eigensolver.f90:713-747,
src/apps/main.f90:858-867, and the test's warning that narrow ENERGY
windows do not generally provide the global slice
tests/integration/verify_dense_sparse_all_geometries.py:99-111.

Severity: medium/high for manually sized FEAST ENERGY windows; the usual
auto-envelope path normally returns at least iu.

### S3 — Wire count validation is nested under non-convergence

Condition: wire solve_sparse returns converged == true with
nev_found < num_cb+num_vb, including zero states.

Effect: main accepts the result, does not stop, may leave a k-point row
zero-filled, and writes a maximum-width eigenvalue file with no per-k count.
For a non-converged result, the same under-delivery stops, while a
non-converged result with enough states is only a warning. This is an
observable policy inconsistency with the QW/bulk hard gates.

There is a second consequence at the branch-tracking boundary: the previous
wire arrays are allocated only when the first result has `nev_found > 0`
(src/apps/main.f90:308-313), but a later positive result calls
`reorder_wire_branches` without checking that those arrays are allocated
(src/apps/main.f90:341-350). Thus a converged empty first result followed by a
positive result is not merely an incomplete output row; it can reach branch
reordering with no previous state to compare against.

Evidence: src/apps/main.f90:279-306, src/apps/main.f90:328-369,
src/io/outputFunctions.f90:140-182.

Severity: high for custom or under-covering wire windows; default/manual
windows with enough states are unaffected.

### S4 — Wire auto ENERGY window is derived at one k-point

Condition: wire with an auto window (solver.emin = solver.emax = 0) and
a multi-point kz sweep.

Effect: the window is computed from the kz=0 CSR and reused at every kz;
it is not the two-endpoint envelope used by QW. Finite-k dispersion can
cause missing states, which feeds S3 and variable branch cardinality.

Evidence: src/core/simulation_setup.f90:330-347,
src/apps/main.f90:324-328, src/math/eigensolver.f90:521-572,
and ADR 0005's one-stable-window requirement.

Severity: medium/high for auto-window wire sweeps. Existing wire
regressions use an explicit [-1.5,2.0] window or only inspect the
deterministic first k-point
(tests/regression/configs/wire_gaas_dense_sparse_dense.toml:33-37,
tests/integration/test_wire_bandstructure.sh:35-41).

### S5 — Main's format selection is still method-coupled

Condition: any caller expects method and matrix format to be independent.

Effect: the solver module supports all four format/backend combinations
through conversion, but main chooses QW CSR + solve_sparse only for
method == FEAST, and dense QW + solve_dense otherwise. Wire chooses CSR
for both DENSE and FEAST. The result is functional for the tested wire
DENSE+ENERGY path, but the entrypoint architecture does not expose the
full independent matrix/backend product. The section comment still calls
the entire bulk/QW section the “dense LAPACK path” despite the QW FEAST
branch (src/apps/main.f90:658-660, src/apps/main.f90:829-919).

The compile-time FEAST fallback adds a second source of apparent
conflation: a config method of FEAST can construct dense LAPACK, while
the caller still chooses the FEAST/CSR branch because it tests the config
method rather than backend_name()
(src/math/eigensolver.f90:1018-1028, src/apps/main.f90:831-851).

Severity: architectural/maintainability risk; not a failure of the
polymorphic solver interface.

### S6 — QW setup and SC have different requested-window contracts

Condition: a caller uses simulation_setup_init or enables QW SC and
also reasons from the final band-structure il:iu.

Effect: setup's QW metadata/solver is derived with il=num_vb+1,
iu=N, and its internal SC call solves 1:N; main's final QW sweep uses
the gap-straddling [4*npoints-num_vb+1,4*npoints+num_cb] range.
QW SC also hardcodes DENSE+INDEX, ignoring a user FEAST method.

Evidence: src/core/simulation_setup.f90:206-210,
src/core/simulation_setup.f90:235-251,
src/core/simulation_setup.f90:260-292,
src/apps/main.f90:674-711, and src/physics/sc_loop.f90:181-214.

Severity: medium; the full-spectrum setup/gamma use is intentional for
g-factor, but the same type carries metadata that looks like a band window
and the SC solver policy is not shared with the final sweep.

### S7 — Bulk permits a partial DENSE energy result but outputs eight states

Condition: bulk with explicit DENSE+ENERGY and an energy interval containing
fewer than eight eigenvalues.

Effect: main checks convergence but not nev_found == 8, then
writeEigenfunctions consumes the eight-column storage, including
zero-filled trailing columns.

Evidence: src/apps/main.f90:808-826 and the absence of a DENSE+ENERGY
bulk rejection in src/core/defs.f90:839-846.

Severity: low/medium because bulk AUTO is DENSE+FULL and explicit FEAST is
rejected, but the accepted explicit mode does not honor the bulk
all-eight output contract.

## Test evidence and gaps

The tests establish several intended contracts:

* Default solver resolution checks bulk DENSE+FULL with exactly eight
  states, QW DENSE+INDEX with at least the requested count, and wire
  FEAST+ENERGY with at least the requested count
  (tests/integration/verify_solver_defaults.py:175-231).
* The QW FEAST-vs-DENSE test explicitly documents the historical
  lowest-M FEAST bug and verifies reconcile_band_slice through the
  FEAST/CSR k-sweep
  (tests/integration/verify_qw_bandstructure_dense_feast.py:1-25,
  tests/integration/verify_qw_bandstructure_dense_feast.py:256-285).
* The QW window-envelope test checks non-zero count, not only file column
  count, and requires a stable requested count at every k-point
  (tests/integration/verify_qw_window_envelope.py:135-181).
* Wire dense-versus-FEAST uses the same explicit ENERGY window and compares
  every output column (tests/integration/test_wire_dense_sparse_consistency.sh:23-51).
* Validation tests reject FEAST+INDEX, bulk FEAST, partial energy windows,
  and bulk band requests smaller than eight
  (tests/integration/test_validate_rejects_bad_configs.sh:204-313).

The remaining coverage gaps are exactly the suspicious paths above:

* No band-structure test exercises QW explicit DENSE+FULL or DENSE+ENERGY.
  The existing QW DENSE side is DENSE+INDEX.
* No test proves that a QW FEAST ENERGY window returning exactly the target
  count is a global [il,iu] slice rather than an offset-one result.
* Wire tests accept >= num_cb+num_vb because ENERGY mode intentionally
  returns all in-window states; the Rung 4 docstring says “matches” but the
  implementation verifies only “at least” and matrix-dimension consistency
  (tests/integration/verify_8band_rung4_wire.py:1-16,
  tests/integration/verify_8band_rung4_wire.py:365-390).
* The wire band-structure regression inspects only the first k-point because
  higher-k FEAST results are considered non-deterministic
  (tests/integration/test_wire_bandstructure.sh:35-41); it does not
  exercise the converged-under-delivery branch.
* QW SC's forced DENSE+INDEX and setup's full-spectrum SC interval are not
  covered by the final-sweep backend-equivalence tests.

## Final classification

Safe and internally consistent under the shipped defaults:

* bulk: dense 8 x 8, DENSE+FULL, all eight states;
* QW: dense 8N x 8N, DENSE+INDEX, global [il,iu] slice;
* QW explicit FEAST+ENERGY with a correctly covering window: CSR,
  solve_sparse, count guard, and reconciliation;
* wire explicit DENSE+ENERGY versus FEAST+ENERGY: CSR held by the caller,
  backend selected by the solver object, with variable all-in-window count.

Conditionally unsafe or inconsistent:

* QW DENSE+FULL/DENSE+ENERGY in the band-structure sweep;
* QW FEAST+FULL or arbitrary narrow FEAST ENERGY windows;
* wire auto windows across multi-point kz sweeps and converged under-delivery;
* bulk DENSE+ENERGY partial windows;
* QW SC and setup solver metadata when interpreted as the same requested
  band window as the final band-structure sweep.
