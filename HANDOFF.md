# Release handoff · 1 January 2027

**Branch** `stabilization/recovered-baseline` · **State** release candidate under validation.
The default branch predates recovery. Keep the original inputs and rejection
criteria for unresolved research cases. The local recovery archive is not a
build dependency. The supported build and first calculation are in the
[README](README.md#quick-start).

## Installation check · 1 January 2027

In a clean Linux clone with the pinned local toml-f checkout, CMake 4.5.1,
gfortran 16.2.1, dynamic MKL 2026.2 and Python 3.14.10, the
[installation check](README.md#install) passed all four examples after
moving the prefix to a path with spaces. The six application baseline cases
also passed. The test uses host runtime libraries and a local submodule
because GitHub DNS was unavailable. Other platforms and dependency versions
remain untested here.

## Wire Bx correction · 30 December 2026

The [orbital control](docs/reference/bdg-field-controls.md) failed at g = 0
on 905686d. The wire now uses a local longitudinal kinetic momentum in
both sectors. Only Bx has orbital coupling. The fixed pairing phase assumes
a symmetric section. In the isolated orbital build five unit suites passed.
The extended PHS suite also passed directly (10 tests, GaAs and GaAs/InAs).
Test 148 remains inconclusive despite valid spectral artifacts.

Keep the projection ledger below separate. Its field-dependent wire results
precede this model change. Tests 284, 287, 291, 293 and 294 use
Bx = 0.005 T. The old regional LDOS references differ by up to
3.030e−8 eV⁻¹. Direct LU on blocks exported from c3dc4f5
reproduced all six recursive means within 4.29e−14 eV⁻¹ with a maximum
absolute solve residual of 6.35e−14. The 1e−10 tolerance is unchanged.
Use the three-cell procedure below. For the electron traces at zero,
solve for channels 1–968 of each cell and restrict each trace to those
channels. Twice each electron trace matches the full Nambu trace within
4.49e−14 eV⁻¹. Both solves share the production block builder.

All five LDOS tests passed in the orbital build. Tests 287, 291 and 294
previously failed there. Tests 284 and 293 were first runs in this build.
After two 50-case batches passed, 47 of the next 50 passed, including
strain response (149) and byte-identical default and explicit nk_par = 1
outputs (152). The Schur and wire batch passed 47 of 50 cases.

### Orbital regression review · 1 January 2027

The last two batches passed 49/50 and 39/46 on first attempt. Test 79
required seven workers with a four-thread cap. Raising only the OpenMP
limit to seven passed all 48 checks on the same binary. Across batches,
302 of 309 distinct tests passed by latest result (323 observations,
14 repeats). Tests 110, 111 and 307 remain under investigation.
Only 178 lacks a result. With SciPy 1.18.0 the verifier reused four
orbital runs (DENSE and FEAST on grids 11 and 21) without launching
a solver. FEAST 31 left no completion marker, exit record or JUnit.
The host boot time follows the last output. The cause remains unknown.

A simulated interruption left no child process group. A fresh verifier
process required a new run for both the simulated partial and a copy
of the FEAST 31 partial. The four complete runs remained unchanged.
This diagnostic gives no CTest credit. Recovery works between whole
runs only. In `src/apps/main.f90`, FEAST tracks branches using the
previous eigenvectors in memory. The final signed-k identity requires
the full sweep. The SC potential file alone cannot restore that state.

Preserve the partial separately. Resume only on a stable worker with
the same executable, inputs and thread policy, durable logs and exit
records, and the original 14400 s per-process timeout. Check that all
four complete runs still validate before starting either grid 31 job.

Tests 110 and 111 originally printed energies 1 µeV higher in columns
10–11 and 4–5 respectively. Both passed the unchanged CTest wrappers
on rerun with the same orbital binary. All 12 energies per case matched
the references at printed precision. The 25 and 40 SC iterations and
19 output files per case matched the direct runs requesting one and two
OpenMP threads. Each rerun showed one thread with CPUs 0–23 allowed.
The direct runs did not record affinity.

For 111 the original final |dPhi| was 8.385146e−7 versus 8.455200e−7
on rerun, both at iteration 40. The original histories were discarded,
so the first divergence and cause remain unknown. Reopen the comparison
when a failing run retains its SC history and numerical environment.

Seven failures block release. Preserve the original checks.

- Tests 224 and 233 failed on GaAs/AlAs. Test 224 timed out after
  884.69 s with iteration 76 last logged. In 233, grids 51 and 81
  passed but grid 101 ended at |dPhi| = 6.803581e−7 after 100 iterations
  (limit 1e−8). Both 101-point inputs differ only by a trailing newline.
  A standalone orbital run of grid 101 reached 5.323745e−9 in 62
  iterations (656 s). All 62 printed iteration records and five output
  files matched the projection diagnostic (658.59 s). This leaves both
  CTest failures open. The 233 reports already differ on grid 51
  (38 iterations in projection, 37 in orbital) and grid 81 (60 vs 39).
  The orbital timeout log begins at iteration 65 and the failed 233
  report lacks an iteration history. Resume SC analysis with a retained
  failing trace from iteration one, including the actual run settings.
- Tests 148 and 161 remain open. Test 150 confirmed the 5 T discrepancy
  below. In tests 166 and 167 at 6 T, aligned and detuned gaps were
  0.153907 and 2.840692 meV, respectively, versus 0.294606 and
  2.993152 meV from the isolated-doublet model (tolerance 0.010 meV).
  A 3528-state normal-block ZHEEV control gives a 211.732 µeV
  center shift from 0 to 6 T. Correcting only the center misses the
  two gaps by 41.740 and 268.082 µeV. Using the normal splitting too
  (426.091 µeV versus bare 694.606 µeV) reduces those errors to
  2.442 and 0.433 µeV without fitting either gap. Full BdG ZHEEV
  spectra (7056 levels each) reproduce both FEAST gaps within
  2.19e−13 eV. Each has four levels in ±10 meV and maximum
  particle-hole mismatch below 2.28e−12 eV. Both controls share
  the Hamiltonian builder. Tests 166 and 167 still fail. Replacing
  the bare-spin prediction in `verify_rashba_detuning.py` with the
  6 T normal doublet requires approval. Keep both chemical potentials,
  the aligned gap bounds and the 10 µeV tolerance.

After the orbital correction, tests 45, 151, 283 and 304 passed with
reviewed numerical references and unchanged acceptance thresholds.

Test 283 checks electron LDOS on the first of two cells at E = 0 and
η = 100 µeV. The API gives 0.16655556611020436 eV⁻¹, within 7.4e−15 of
direct LU but 2.91e−9 from the old value (limit 1e−10).
The direct solve shares the block builder. Both the Fortran and Python
checks now use its result, 0.16655556611021174 eV⁻¹.

Test 304 originally failed only the zero-angle TRIM gap. Diagonalizing the 1936-state
FD2 blocks with SciPy EVR reproduces the frozen value on pre-fix blocks
within 3.3e−15 eV. On current blocks the CLI gives 0.0005358722698372785 eV
at zero (7.61e−8 eV above the old reference, limit 1e−10) and 0.05705181430523314 eV
at π. EVR agrees within 2.8e−14 eV at both endpoints. This shares the
block builder and establishes no global gap. Only the zero-angle
constant changed, to the EVR result of 0.0005358722698255532 eV.

Test 307 found a
DENSE Γ band decomposition mismatch between single and repeated runs.
An unchanged rerun passed in 2.45 s. Ten single and ten five-row
DENSE runs gave identical printed spectra, byte-identical parts.dat
and 480 matching amplitude files. The original pair was discarded,
and magnitudes alone cannot establish equality of complex projectors.
Keep 307 open. The failure log now preserves both parts.dat byte
strings and hashes. The instrumented rerun also passed (2.52 s).

Tests 132 and 133 passed after a fresh FEAST preflight with the source
manifest from c3dc4f5. The original failures correctly rejected stale
provenance. All 369 cases matched by grid, momentum and potential offset,
including total, conduction and valence counts. The maximum remains 150
and capacity 188. Only provenance metadata changed in the record and
33 fragments. The diagnostic comparison is separate from the CTest tally.

Test 45 originally failed only the GaAs wire Krylov snapshot at Bx = 1 T and g = 0.
A dense control rebuilt the normal block from zero-field matrices at
kz = 0 and ±0.02 Å⁻¹, symmetrizing the linear term with local momentum.
With the project ℏ, all six vectors match production within 5.72e−16
under the original scaled maximum error (limit 1e−12). Replaying the old
transverse phase reproduces the old vectors within 5.72e−16. Production
differs from that snapshot by 1.63e−4 at the first multiplication.
The control shares the zero-field builder. The snapshot now uses its
six vectors. The initial vector was already identical.

### Fixed-kz diagnostic · 31 December 2026

Tests 150 and 161 share `verify_wire_bdg_topological.py`. At μ = 649.2 meV
and kz = 0, full ZHEEV returned 2704 states at each field, four within
±5 meV. The central pairs passed the 1e−10 eV symmetry check. Gaps at
0, 2.8, 5, 5.5 and 6 T were 4761.941, 2439.310, 486.477, 26.966 and
438.351 µeV. All agree with the FEAST output from 161 within 8.1e−10 eV
including rounding, below the 1e−8 eV limit. Both solvers share the model.

The three frozen gaps at 5–6 T differ by +63.136, +16.446 and −6.030 µeV
(new minus frozen). Updating them alone would still fail the historical
2.8 T control retained in `d5812bf`. Suppression is 48.775% and must exceed
50%. Review that physical requirement before changing the fixture. Preserve
the original controls. The sampled minimum at 5.5 T establishes no transition.
This diagnostic adds no CTest verdict.

For test 151, full ZHEEV covered the ten original grid points, reusing
both 5 T results. Each spectrum had 2704 finite levels, four within
±5 meV, and a central pair symmetric within 1e−10 eV. Both zero-field
gaps match the original fixture within 1e−8 eV. All eight nonzero-field gaps
exceed it by 63.050–104.266 µeV. Both curves decrease strictly from
0 to 5 T, with suppression factors of 15.882 and 7.235 at μ = 649.1
and 649.3 meV respectively (required >5).

CTest 151 originally failed after 306.84 s. All ten FEAST gaps agree with ZHEEV
within 4.75e−12 eV. The summary minimum is 287.283 µeV at 5 T and
μ = 649.1 meV. Z2 remains undetermined. The grid and projected signs
are unchanged. Only the eight nonzero-field gaps in column four of
`tests/regression/data/wire_inas_gaas_bdg_topological_2d_phase.dat`
changed to the ZHEEV values at the existing precision. The retest matched
all ten printed gaps. The 2.8 T requirement in tests 150 and 161 remains
unresolved.

## Wire projection review · pre-correction baseline

**Release on hold.** The new RelWithDebInfo build passed all six
application baselines and CTest 177 and 185. The previous binary failed
the stricter projection check at row 193. Both directions now report
overlap and projection from the same bounded probability. Invalid scores
outside the roundoff bound are rejected before assignment. The certificate
verifier uses the supplied source directory for out-of-tree builds.

With SciPy 1.18.0, the recorded preflight and five production runs passed
the resume checks for source, executable, inputs, output hashes and thread
policy. DENSE and FEAST each returned at most 94 candidates on grids 11
and 21. FEAST returned at most 102 on grid 31. The DENSE 31 run ended
without a completion marker, exit record or JUnit. The cause is unknown.
Test 178 has no final certificate. Preserve the five completed runs and
establish a durable execution path before retrying the missing calculation.

The latest results from the projection build show 307 passes in 309
distinct CTest cases. Only 178 lacks a result among 310 registered tests.
This combines 327 observations across batches in one build tree,
including 18 repeats. A clean checkout run is still pending.

Of 71 tests labeled regression, only Lecture 13 (161) failed. The QW and
two wire estimates were 3.9, 5.5 and 5.5 T. Their 1.6 T spread exceeds
the 1 T limit. Both 148 and 161 lack evidence for a Majorana certificate.

The Lecture 13 wire map can return only 5.5 T. Its three fields are
5, 5.5 and 6 T and both chemical potentials must have a unique interior
minimum. Even without the 1D curve, this forces a spread of at least
1.6 T against the observed QW minimum. The empty FEAST window at μ = 0
is a separate rejection control.

A diagnostic FEAST sweep at kz = 0 reproduced both 5 T reference gaps
and the coarse 5.5 T minimum. Adding 5.25 and 5.75 T separated the
sampled minima. At μ = 0.6491 eV the gap reached 7.119 µeV at 5.25 T.
At μ = 0.6493 eV it reached 28.102 µeV at 5.75 T. The map verifier
rejected the refined grid because the minima differ. Both fields exceed
the QW estimate by more than 1 T. No transition follows from these
finite gaps.

On the same input, `wire_bdg_gap_reference` used ZHEEV to compute
all 2704 eigenvalues per point. The ten gaps agreed with FEAST to
within 5.06e-13 eV (limit 1e-8 eV). The ±5 meV window contained four
levels except at 6 T and μ = 0.6493 eV, where it contained two.
The solvers share the Hamiltonian. This rules out an empty window
as the cause of the split minima.

Keep 161 open. The QW and 1D wire zero-field gaps divided by their
respective Zeeman slopes predict field scales about 1.59 T apart.
The [field and orbital controls](docs/reference/bdg-field-controls.md)
trace the 1 T rule to grid resolution and identify a transverse phase
inconsistent with the declared gauge. Check the normal orbital coupling
before further field sweeps. The impact on the gaps remains unknown.
Section 13.5 still requires independent evidence for a Majorana certificate.

The self-consistent benchmark (224) passed all five checks in 661.48 s
through CTest after two timeouts at 600 s. Sharing the existing 900 s
budget between the flat-band and SC stages allowed 62 iterations
(|dPhi| = 5.32e-9 V). Test 243 passed the deadline and timeout checks.

Regional LDOS checks 287 and 294 passed in 38.14 and 70.28 s with
direct LU references and the original absolute tolerance of 1e-10.
The Python values in `2da6bdf` differ from LU by 5.89e-10 to
7.28e-10 eV⁻¹. Before replacement, 287 and 294 reproduced the
corresponding values from 291 within 2.70e-14 eV⁻¹ of LU.

To reproduce the full-Nambu reference, load
`tests/regression/configs/wire_inas_bdg_schur_export.toml` and call
`build_full_wire_blocks(cfg, .2_dp, 100._dp, A, T, status)`. Assemble
three 1936-channel cells with A on the diagonal, T above and T† below.
Solve `((E + iη)I − H)G = I` with ZGETRF/ZGETRS at 0 and 50 µeV
(η = 100 µeV). For each cell j take −Im Tr(Gⱼⱼ)/π over all channels,
then average over cells 1–2, 2 and 2–3 respectively. The maximum
absolute residual entry was 7.72e-14. This checks recursion
independently but shares the block builder.

The coverage matrix reports ten required gaps. Test 224 exercises
GaAs/AlAs. Its four GaAs/AlGaAs credits were incorrect. The potential
profile check still runs, but the matrix has no GaAs/AlAs entry for it.
Test 225 checks the annotations against the rendered input. The other
six gaps cover three InAs wire spectra from 148, the GaAs hexagonal
wire ground state, QW Rashba phase and InAsW QW Majorana number.

A separate GaAs/Al30Ga70As trial passed four of five checks. The
CB1 shift was 3.252 meV versus the 87.670 meV estimate. The ratio
of 0.0371 fell below the 0.1 lower bound. This trial earns no CTest
or coverage credit. Obtain an independent finite-barrier shift for
this 100 Å well before revisiting the discrepancy.

The 13 × 13 GaAs hexagon has 65 full, 42 cut and 62 empty cells by
independent geometry checks. The application rejects cut cells before
solving. Keep this guard until oblique Dirichlet confinement is validated
against the independent P2 reference. The rectangular control and the
interior box (134) cannot certify the hexagonal ground state.

## Candidate review at `14aa30f` · 27 December 2026

The corrected RelWithDebInfo tree initially lacked the g-factor and
optics applications. An incremental build completed all four README
targets. All six cases in `tests/regression/check_baseline.py` passed,
including the 201-node GaAs/AlGaAs well. Building `qw_gamma_pfaffian`
resolved the last missing regression command. Test 308 passed and the
four application hashes stayed unchanged. CTest resolves all 71 regression
commands, which does not establish that their scripts or assertions pass.

The follow-up review at `b63a4c8` verified the same four executable
hashes. The GaAs bulk regression (93) and command-line runner (306)
both passed. Users with the README prerequisites can build and run
the example locally. Full validation also needs pFUnit and the
remaining test drivers.

All 71 regression names now have JUnit results on the corrected build.
**70 passed and Lecture 13 (161) failed.** The audit at `394aca9` matched
the exact CTest label against individual batches, with no skips. Tests
157 and 158 ran twice with matching outcomes and count once. All four
application hashes remained unchanged. This supersedes the older
66/71 result for release tracking.

The 2D wire map (151) matched all ten reference gaps. The four-momentum
sweep (153) found its sampled minimum at Gamma and rejected the incomplete
FEAST window. Tests 154–156 passed the projected witness and output
checks. All 18 phase rows reported Z2 = −1 (undetermined). These outputs
cannot certify a Majorana phase.

The next 45 tests (41–83 and 191–192) all passed in 402 seconds.
The candidate now has 161 passes in 162 distinct tests, up from 116 in
117 at `d8bcad0`. All four application hashes still match. Of 148 tests
left to run, 22 lack a resolved command, down from 64. The other 126
include wrappers that may require additional binaries.

Both solver provenance checks are green. The following 48 tests and
focused retries bring the total to **207 passes in 210 distinct tests**.
100 remain unrun. Coverage reports 83 passing cells in 87 executed out
of 122. Test 185 now checks both the original degenerate control and a
measured doublet order reversal. Test 187 passed after building
`gfactor_field_oracle`. Test 186 timed out under load but passed in
580 seconds in isolation with `GFAC_MATRIX_OMP_THREADS=4`.

The FEAST preflight was regenerated from the current source closure.
All 369 cases ran with unchanged settings. Counts changed in 100, 101
and 72 cases on grids 11, 21 and 31 respectively. Dense LAPACK on the
same Hamiltonian reproduced all 123 new grid-11 rows. The larger grids
have no equivalent independent check yet. Maximum count 150 still gives
capacity 188. Both preflight checks (132–133) passed.

Keep release on hold. Test 178 rejects the separate oracle provenance
(SciPy 1.18.0 recorded vs 1.18.1 installed). Reproduce in the recorded
environment before assessing the numerical certificate. Tests 148 and
161 remain inconclusive for Majorana physics. Continue pending checks
from 208 onward and preserve the failed runs separately from retries.

## Corrective runs · 26 December 2026

**Release remains on hold.** These are focused reruns on a new
RelWithDebInfo build. The 71-test report below describes the earlier
candidate. No solver, material parameters or acceptance tolerances changed.

- **111, InAs/AlSb SC.** The input is byte-identical to the configuration
  used for the explicit reference update at `351089f`. A fresh run converged
  at iteration 40 with |dPhi| = 8.4552e-7 (limit 1e-6). All 12 printed
  energies matched that version with zero relative error (limit 1e-8).
  Restored its numeric values with approval. Recovery commit `7c374a9`
  had changed columns 4 and 5 from −0.454836 to −0.454835 eV. The cause
  of that 1 µeV difference remains unknown. The shared SC verifier now
  checks the summary against the log, configured stopping criteria,
  band counts and finite k=0 spectrum.
- **150, strained wire.** The original fields 0, 2.8 and 5 T still give
  4.761941, 2.332327 and 0.423341 meV. The signed Zeeman slope predicts
  a minimum near 5.49 T. At 5.5 and 6 T we measured 0.010520 and
  0.444381 meV. The three highest fields agree with the independent
  [full-spectrum control](tests/regression/wire_bdg_gap_reference.md)
  within 1e-8 eV. The empty FEAST window at μ=0 is still rejected.
- **157, dense QW.** Retained all nine historical samples. At g=6 the
  full-gap slope is about 0.347 meV/T. The 1.3521 meV initial gap
  predicts a minimum near 3.9 T and half-gap recovery near 5.84 T.
  Measured 0.0015 and 0.7303 meV at 3.9 and 6 T. All 14 fields
  passed the pairing and gap-shape checks using 128 levels each.
- **166 and 167, InAs wire.** At the independently measured normal
  doublet (μ=0.636095 eV) the gap was 0.297901 meV, inside the original
  0.05–2 meV interval. The historical μ=0.637928 eV still produced
  2.993131 meV. Both points must agree with the isolated-doublet
  calculation within 10 µeV. These two checks share a verifier.
- **161, Lecture 13 still fails.** The driver checks the Kitaev executable
  before simulating and computes a fresh 5, 5.5 and 6 T wire map. Both
  chemical potentials have their sampled minimum at 5.5 T, consistent
  with the 1D wire. The 3.9 T QW result puts the spread at 1.6 T
  (maximum 1 T). The spectra remain insufficient for a Majorana
  certificate. Neither a projected sign nor gap recovery resolves this.
  Next, establish whether a common absolute field is justified for
  different zero-field gaps and g factors. Independently require a
  physical invariant and localization evidence before making a phase claim.

Focused CTest results were 10 passes and one failure across 110, 111,
120, 121, 150, 157–159, 161, 166 and 167. All four SC cases passed.
The 12 lecture parser and exit checks passed separately. The complete
regression label and coverage matrix still need a single-revision run.

## Earlier release review · 26 December 2026

**Hold the full release.** The candidate at `e7c240c` completed all 71
tests with the exact `regression` label. Sixteen JUnit batches matched
the CTest inventory by name with no duplicates or skips. The coverage
reader confirmed 66 passes and five failures (111, 150, 157, 161 and
166). None timed out. This covers the regression subset of 310 tests.
It predates the updated verifier in `f2aa697`.

The nonfinite input and optical bounds guards passed alongside the BHZ
and QW topology sweeps. The final wire batch (154–156) also passed.
The standard witness file contained five finite, nonnegative values.
The phase fixture wrote six witness rows and 18 phase rows. All 18
reported Z2 = −1 (undetermined). The projection check scanned source
code. These results do not establish a topological phase.

Lecture 13 (161) found an additional build dependency. Its script
could not start `test_kitaev_majorana` in the application-only build.
After `cmake --build build --target test_kitaev_majorana`, test 77
and the isolated section 13.2 passed (12 pFUnit checks). The original
gate result remains failed. It also recorded both gap failures,
inconclusive spectral evidence and missing critical fields. Run the
whole gate again with the test targets built. Tests 162–164 passed.

The README quick start passed on this RelWithDebInfo candidate.
Direct `bandStructure` and `scripts/run_case.py --bands-csv` produced
identical eigenvalue files for `bulk_gaas_kx.toml`. The CSV matched all
eight finite energies at each of 11 points. At k=0 the levels were
−0.341, 0 and 1.519 eV with multiplicities 2, 4 and 2. Both recorded
exits were zero, the input and executable hashes matched, and neither
log showed warnings. The runner integration test (306) passed separately
and is excluded from the regression totals.

CTest initially could not start 308 because the application-only build
omitted its executable. After `cmake --build build --target qw_gamma_pfaffian`,
both 307 and 308 passed and all four application hashes were unchanged.
CTest now resolves the commands for all 71 regressions. This does not
verify dependencies inside scripts or the rest of the 310-test suite.
Users can build the four applications and run the README example with
the listed prerequisites. Full testing additionally needs pFUnit and
the test targets. CTest still lists 89 distinct missing executable
paths across the full suite in this partial build. Absolute optical
normalization remains uncertified.

A clean local clone at `e7c240c` fetched toml-f `889e68e9` from GitHub.
Both README configurations worked, with pFUnit 4.16 for testing.
The RelWithDebInfo build completed with
`cmake --build build --target bandStructure gfactorCalculation opticalProperties topologicalAnalysis -j4`.
Ninja reported no pending work for those targets.
`python3 -B tests/regression/check_baseline.py build` passed GaAs bulk
dispersion, conduction g-factor, bulk optics, GaAs 5×5 wire, BHZ Z2
and GaAs/AlGaAs QW. The DENSE/FULL wire returned six ordered pairs
at zero momentum. This baseline does not test BdG gap recovery.

On this build, wire regressions 122–130 passed. Test 150 reproduced
4.762, 2.332 and 0.423 meV at 0, 2.8 and 5 T. Its early return hid
the independent zero-chemical-potential check. A separate run with
μ=0 exited 1 with zero eigenvalues and FEAST info 1. Replaying the
four captured results through the updated verifier reported both
the failed recovery and the expected rejection. The combined test
failed on that grid. The original JUnit run predates the verifier change.

At `bd685b9`, all 122 targets were executable, Ninja had no pending
work and the four application hashes matched the post-fix baseline.
All 310 CTest names were unchanged. Seventeen JUnit batches covered
all 71 distinct regressions across revisions. The selected batch
results include 65 passes and six failures. Scattering passed on
focused replay. Five tests failed there (111, 150, 157, 161, 166).
Lecture 13 depends on the two gap checks and on spectral evidence.
A full run on a single revision is still required.

The clean candidate at `e7c240c` reproduced the Rashba result from
`e8260bc`. Test 166 returned four eigenvalues and a full gap of
2.993131118 meV, outside the required 0.05–2.0 meV range. The detuning
control (167) passed in the same JUnit batch as 150 and 166.

On the same four application hashes, all five Landau tests passed
(`ctest --test-dir build -I 105,109 --output-junit landau.xml`).
The InAs sweep covered 20 fields. The conduction ground state differed
from the analytical value by 2.09% (limit 5%). The maximum deviation
across ky was 8 µeV.

The same candidate passed all six g-factor and bulk InAs regressions
(99–104). Both QW targets produced certified g-factors. The bulk GaAs
valence case correctly rejected an unresolved target, and disabling
optics produced only g-factor outputs. Bulk InAs matched its reference
at the original 1e-8 tolerance.

Cases 93–98 passed together, including scattering and qualitative
TE/TM ordering with and without strain.

The five topology regressions (136–140) passed on the same binaries.
The QWZ Chern numbers were +1, −1 and 0 at u = −0.8, 0.5 and 2.5.
The Hall, BHZ, Fu–Kane and conductance checks also passed.

Tests 141–146 passed on the same binaries, including rejection of an
unknown material. The two BdG wire checks covered one and three slices
respectively, each with 21 energies and 144 Nambu rows. Both explicitly
reported inconclusive evidence for a Majorana certificate.

All four self-consistent runs on `e7c240c` reported convergence below
1e-6 and passed the benchmark checks. Only 111 failed the separate
eigenvalue comparison. Its DENSE result reproduced the Debug mismatch
below. The comparison log records the failing values. The temporary
output directory was removed before the raw spectrum could be archived.

| Test | Iterations | Final absolute potential change | Eigenvalue comparison |
| --- | ---: | ---: | --- |
| 110 GaAs/AlAs | 25 | 9.4280e-7 | Pass |
| 111 InAs/AlSb | 40 | 8.4552e-7 | Fail at relative error 2.20e-6 (limit 1e-8) |
| 120 Modulation-doped GaAs/AlGaAs | 63 | 9.9626e-7 | Pass |
| 121 Doped bulk GaAs | 26 | 7.2056e-7 | Pass |

Tests 112–116 passed on 26 December, including QW optical matrix
ordering at k=0, the commutator check, field conversion and Stark shift
direction. Absolute optical normalization remains open.

Both GaAs wire spectra (134–135) matched their references with zero
reported relative error at a 1e-8 tolerance. Test 134 covers the
interior box only. The grid never intersects the hexagon boundary.
The undoped 11×11 wire (135) converged in one step with |dPhi| =
3.7683e-17, below 0.001. All 121 potential magnitudes were below 1e-12.

The BdG wire controls (149, 151–153) passed. Strain shifted the
spectrum, all ten fixed-kz gaps matched the reference and omitting
`nk_par` produced byte-identical output to setting it to one. The
four-point sweep returned complete spectra and rejected unsupported
FEAST input. These checks do not establish gap recovery in 150.

## Release priorities

1. **Prepare the remaining test executables incrementally.** Start
   with `ldos_batch_driver`, `bdg_spectral_solver_failure` and
   `spectral_dense_solver_failure` for tests 1–4 and 10–11. Capture
   separate JUnit results and preserve the completed regression batches.
   Keep the dense QW gap open pending independent evidence or a scope decision.
   Include the updated verifier from `f2aa697` in the final single-revision run.
   Preserve the wire failures until independent evidence or an explicit
   scope decision justifies reopening them.
2. **Resolve the InAs/AlSb self-consistent regression.** The 21 December
   Debug replay at `33b4ce6` reproduced the 19 December failure. Both
   loops converged below 1e-6. GaAs/AlAs passed (iteration 25, |dPhi|
   9.4280e-7). InAs/AlSb (iteration 40, |dPhi| 8.4552e-7) passed the
   benchmark checks but failed the eigenvalue comparison at row 1,
   column 4 (−0.454836 vs −0.454835 eV, relative error 2.20e-6,
   limit 1e-8). Reopen the investigation when independent information
   about reference generation becomes available. See the parallel SC
   section for prior checks.
3. **Close scientific acceptance.** Reassess the four open historical
   regressions below, the inconclusive InAs spectral checks and the three
   unmapped requirements. A narrower release would need an explicit scope
   decision and documented limitations. Keep all current gates intact.
4. **Verify the candidate end to end.** On the same proposed revision,
   verify a clean build and the [direct simulations](docs/reference/real-simulation-checklist.md).
   The quick start covers the first calculation only. The full test
   build and the remaining direct simulations still need verification.
   Run the full CTest inventory with JUnit and the post-CTest matrix via
   `make coverage`. Require both exit codes to pass before merging.

## Candidate evidence across revisions

At `e596577`, the BHZ sweep, Lecture 05 certification gate and both
lecture evidence audits passed. Lecture 13 (161) reproduced the
QW and wire gap failures from tests 157 and 150. The spectral check
remained inconclusive and the lecture lacked critical fields for
comparison. The script exited before the independent field-spread
check. Keep this gate open pending new physical evidence.

The `e7c240c` candidate reproduced the `c525156` outcome in tests
157–159. All nine dense QW samples passed particle-hole pairing
(maximum residual 1e-12 eV). The minimum gap of 0.036 meV occurred
at the last field, 4 T. Test 157 therefore cannot establish reopening.
The splitting and Zeeman controls passed. The latter measured 1.451 µeV
at 3.9 T and 730.270 µeV at 6 T. Neither point belongs to the original
grid, so the control cannot satisfy the Lecture 13 prerequisite.

At `4ffb39f`, direct `opticalProperties` with
`qw_gaas_algaas_optics_full.toml` exited successfully without warnings
(QW, 201 sites, 51 kx points, DENSE/INDEX 1199–1210). Legacy and
represented TE/TM absorption and gain files each contained 300 finite
samples from 1.3 to 2.0 eV. Absorption stayed positive and both gain
polarizations changed sign. The variational binding energy in
`exciton.dat` was 9.179011 meV. Absolute normalization and continuum
response remain uncertified.

At `409d753`, all three wire phase and Pfaffian regressions (154–156)
passed in 528.30 s. The two sweeps produced five and six finite
witness rows respectively. All 18 phase rows in the second run had
Z2 = −1. Both solver logs explicitly left transitions undetermined
for the fixed-kz projection. These checks do not certify a phase.

The first batch at `aa4c732` had ten passes and one index-zero
failure in `regression_scattering_transition_sanity`. Its focused
replay passed after `293c2d6`. Both the original batch and the
94/94 unit run at `a298373` predate that fix. The seven cases
at `fb5e866` passed. A single-revision suite run remains open.

The previous review reproduced a false pass in the wire parity test when both
files contained only headers. The comparator now requires nine rows
from each fixture. It rejected matching empty and eight-row inputs.
The real sweep passed at all nine points with the original 1e-8 limit.

At `d56f9ed`, wire tests 128–130 and 134 passed in 15.47 s with no
skips. Dense and FEAST sweeps agreed within 1e-8. Block selection passed
its source check. Optics, SC and g-factor rejected invalid inputs or
inexact results as expected. The GaAs interior box matched its reference
with zero reported relative error. It contains no cut cells, so full
hexagonal confinement remains unverified.

At `41ea8ec`, the two QW optical tests, both
GaAs/AlGaAs QCSE tests and the Stark shift test passed in 91.08 s.
The five JUnit names matched the selection with no skips.

At `262e74b`, both doped SC regressions passed in 340.42 s.
The modulation-doped GaAs/AlGaAs well converged at iteration 63
(|dPhi| 9.9626e-7) and uniformly doped GaAs at iteration 26
(|dPhi| 7.2056e-7), both below 1e-6. Maximum relative eigenvalue
errors were 7.60e-6 and 1.31e-6 respectively (limit 1e-5).

At `840ad16`, direct `bandStructure` with `qw_gaas_algaas.toml` ran
without warnings (dense LAPACK, indices 1199–1210, 201 sites, 21 kx
points from 0 to 0.1 Å⁻¹). At Γ, the 12 ordered energies in
`eigenvalues.dat` fell inside the respective confinement windows in
`potential_profile.dat`. The two conduction doublets were 144.364 meV
apart. The saved eigenfunctions placed 75.1–99.3% of each state's
weight inside GaAs (|z| ≤ 50 Å). The strengthened six-case baseline
passed, including a majority-weight check specific to this fixture.

At `5061e99`, the three-point wire sweep in test 127 read past the
last sample while checking for branch crossings. After guarding the
neighbor lookup, all six wire regressions (122–127) passed in 39.26 s
and the six application baselines passed. The dense sweep now checks
24 distinct branches at each of three kz points in `wire_kz_identity.dat`.
The InSb test verifies rejection of an incomplete spectrum. It does
not certify a numerical g-factor.

At `e7cefc9`, `regression_sc_wire_gaas` passed (DENSE/INDEX).
The undoped 11×11 control converged in one iteration with |dPhi|
3.77e-17 below 0.001. All 121 potential magnitudes were below 1e-12
and the reported maximum relative eigenvalue error was zero. Debug
logged array temporary warnings. This control covers zero doping only.

At `557f16c`, all five topology regressions (136–140) passed in
0.56 s, covering QHE, QWZ Chern number and conductance, BHZ Z2 and
QW Fu–Kane Z2. JUnit matched the selection with no skipped cases.

At `b65a3ee`, the bulk, QW and wire topology spectral regressions
(141–143) passed in 3.07 s without skips. The independent InAs
spectral acceptance checks remain open.

At `982456f`, tests 144–146 passed in 0.68 s. An unknown material
produced the expected error and left unrelated output intact. The
BdG wire checks validated one spectral slice and three InAsW slices,
each with 21 energies and 144 Nambu rows. Both checks explicitly
reported inconclusive evidence for a Majorana certificate.

At `a925a43`, direct `gfactorCalculation` runs at Γ certified the
leading conduction doublet for all three [checklist](docs/reference/real-simulation-checklist.md)
inputs. Each dense LAPACK FULL solve certified a complete complement.
All three signed spin-projection coefficients in `gfactor.dat` agreed
with `gfactor_certificate.dat` and the x and y values agreed within
1e-10. Debug reported array temporaries in `gfactor_certification.f90`
for bulk and QW. The wire log had no warnings.

| Input | Grid | CB weight | g_x, g_y | g_z |
|---|---|---:|---:|---:|
| `gfactor_bulk_gaas_cb.toml` | bulk | 100% | −0.315004 | −0.315004 |
| `gfactor_qw_gaas_algaas_20nm_81.toml` | 81 | 99.49% | −0.206584 | −0.242169 |
| `wire_gaas_k0_complete.toml` | 7×7 | 95.95% | 1.681559 | 1.737487 |

At `4148229`, the wire BdG batch (149–151) reproduced the historical
1D gap recovery failure. The gaps at 0, 2.8 and 5 T were 4.762, 2.332
and 0.423 meV. The gap decreased at both steps. Keep the original
recovery criterion open. The strain shift passed and all ten fixed-kz
2D gaps matched the reference, with Z2 undetermined. Revisit the 1D
case only with independent evidence or a scope decision.

At `daa3223`, both BdG sampling tests (152–153) passed in 445.84 s.
Omitting `nk_par` produced byte-identical output to setting it to 1.
The four-slice check verified complete spectra, a sampled minimum at
Γ and explicit rejection of the unsupported FEAST case. These checks
leave the separate field-dependent gap recovery failure open.

At `2f23625`, direct `bandStructure` runs (Landau, DENSE/INDEX,
100 sites) returned zero without warnings. Both `eigenvalues.dat`
files matched the references with zero reported relative error.
For `landau_bulk_GaAs.toml` at 5 T, all ten ky points had finite,
ordered levels with two separated conduction pairs. At ky=0 the
pair splittings were 0.870 and 0.842 meV. For
`landau_bulk_InAs_Bsweep.toml`, `landau_fan.dat` matched both Γ
anchors (0.5 and 5 T). The lowest conduction energy rose monotonically
from −0.170883 to −0.133597 eV over 20 fields from 0.5 to 10 T.

## Verification order

1. Initialize the pinned toml-f submodule. Configure and build the four applications
   with CMake, Intel MKL LP64 sequential, FFTW3 and OpenMP. Run
   `python3 tests/regression/check_baseline.py build` in the repository root.
2. Enable pFUnit using the [testing instructions](README.md#testing).
   Run the groups below separately. Preserve failures and compare the same
   solver, state window, grid and field before updating a reference.
3. Check the actual application files and physical flags. A spectrum alone
   cannot certify localization, topology or self-consistency.

```bash
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ctest --test-dir build -j3 -L '^unit$' --output-on-failure
ctest --test-dir build -j3 -L '^regression$' --output-on-failure
ctest --test-dir build -j2 -L '^verification$' --output-on-failure
```

## Coverage inventory · 20 December 2026

At `97012ea` the Debug CTest inventory listed 310 tests. The matrix
linked 112 of 122 declared cells to registered, enabled tests. Registration
does not check whether the binary exists or the test passed.
Seven of the ten unmapped cells are aspirational. Three are required:

- GaAs hexagonal wire conduction ground state (`CB_ground_state`)
- Quantum-well Rashba phase boundary (`rashba_phase`)
- InAsW quantum-well Majorana number (`majorana_number`)

All annotations mapped to registered tests. This inventory used no JUnit
results and says nothing about which tests passed.

### InAsW quantum-well invariant

In `run_bdg_qw`, the negative-momentum matrix serves only to check
particle-hole symmetry. The driver diagonalizes one momentum per run.
At Γ the two momentum arguments coincide. The transverse grid size
does not define a second in-plane invariant momentum. The Kitaev unit
tests use chain fixtures. Keep the QW cell open until a specified
in-plane model and momentum domain support an independent invariant
comparison on the actual InAsW Hamiltonian.

[regression_qw_gamma_pfaffian](tests/integration/qw_gamma_pfaffian.f90)
checks the Γ sign bracket using the QW builder. With zero hopping
both endpoints represent Γ, so the test compares the first sign across
fields and ignores the endpoint product. With the dense
InAsW fixture, EF = 0.0001 V/Å and μ = 0.054 eV, the sign was +1 at
Bx = 3.879 T and −1 at 3.883 T. Both matrix PHS residuals were zero.
The original probe matched the unmodified driver's eigenvalue files byte for byte.
On the Debug build, the minimum absolute eigenvalues were 0.491273
and 0.202841 µeV, respectively. Both agreed with the probe gaps
within 1.1 × 10⁻¹⁵ eV. The sign bracket is a local regression target.
At μ = 53.9 and 54.1 meV, the regression also checks opposite signs
at 99% and 101% of the bare Zeeman estimates (4.29535 and 3.50825 T,
respectively). These estimates use twice the lowest positive energy
from separate zero-field driver runs divided by g μB. The Γ checks
supply no independent second momentum or global invariant.

At 3.883 T, `regression_qw_field_splitting` finds a smaller sampled
minimum |E| away from Γ. At |kx| = (3.00, 3.36, 4.00) × 10⁻⁵ Å⁻¹
the minima over both momentum signs are (0.063228, 0.049089, 0.095737)
µeV. At 3.879 T the same samples all exceed the Γ value. The samples
do not establish a positive lower bound between momenta.

For this fixed profile, `ZB8bandQW` uses only constant, linear and
quadratic kx terms. The BdG hole block reverses kx. Reconstructing
H(k) = A + kB + k²C from 0 and ±0.001 Å⁻¹ reproduced the sampled
matrices to 9 × 10⁻¹⁶ eV per entry. A local feasibility check split
[3, 4] × 10⁻⁵ Å⁻¹ into three equal cells with radius r = 1.667 × 10⁻⁶ Å⁻¹.
At each center m use eigenvectors V and eigenvalues D to form
W = V |D|⁻¹ᐟ². The Frobenius norm sum
`||W†H(m)W − sign(D)|| + r ||W†(B + 2mC)W|| + r² ||W†CW||`
stayed below 0.057 at 3.879 T and 0.584 at 3.883 T. A verified
upper bound below one would exclude zero throughout those cells by
invertibility of the transformed matrix. These are floating-point
estimates. The [QW interval tests](tests/integration/qw_center_residual.f90)
use one quadratic per field through the stored matrices at 0, m and 2m
with m = 3.5 × 10⁻⁵ Å⁻¹. They translate the coefficients with outward
rounding to three adjacent cells of radius r = 1.667 × 10⁻⁶ Å⁻¹.
The Debug upper bounds on the sum, rounded up, were

| Bx (T) | m − 2r | m | m + 2r |
| --- | ---: | ---: | ---: |
| 3.879 | 0.056059 | 0.056485 | 0.056679 |
| 3.883 | 0.515182 | 0.583817 | 0.432511 |

All six bounds are below one, excluding zero for each interpolant over
[3, 4] × 10⁻⁵ Å⁻¹. This interpolant bound alone does not cover assembly errors,
fields between the two endpoints or the full momentum domain.
For a uniform error ε in each complex entry at all three nodes, the
absolute Lagrange weights sum to at most 5/4. The additional weighted
Frobenius norm is at most `(5/4) × 128 × ||W||_F² × ε`. Dividing the
remaining margin by this factor with outward rounding gave minimum
budgets above 1.968 × 10⁻⁹ eV at 3.879 T and 6.754 × 10⁻¹¹ eV at
3.883 T. The test requires more than 10⁻¹¹ eV of headroom per entry.
The earlier 9 × 10⁻¹⁶ eV reconstruction discrepancy is about 75,000
times smaller than the tighter budget. Shared assembly errors could
cancel in that comparison.

A separate interval check holds the stored profile, kpterms and μ fixed.
It reconstructs the two conduction A blocks in each Nambu sector at
all three nodes, including the diagonal profile and μ shifts. Across
both fields the Debug upper bound was 2.665 × 10⁻¹⁵ eV per entry.
For conduction spin mixing, bands 7 and 8 have equal QW phases.
The electron on-site coupling is −g μB Bx/2 and the hole coupling
has the opposite sign. With the stored parameters the error bound
was 2.169 × 10⁻¹⁹ eV per entry. All off-site couplings were zero.

The same tests reconstruct the real pairing tensor from the oriented
band pairs (1,4), (2,3), (5,6) and (7,8) at each site. Both pairing
blocks match exactly, including all zeros, for the stored Δ. This
checks the implementation of ADR 0008. The physical choice of tensor
remains open below.

At ky = 0 the conduction–valence check uses phases times square roots
of rational weights. It checks both directions and both Nambu sectors,
with the in-plane terms odd in kx and the confinement term even.
The Debug error bound was 2.221 × 10⁻¹⁶ eV per entry. Together the
checks cover 512 conduction, 8,192 pairing and 3,072 conduction–valence
entries per matrix. The remaining 4,608 entries are in the valence blocks.

Run both cases with `ctest --test-dir build -R '^verification_qw_center_residual' --no-tests=error`.

### InAsW pairing convention at Γ

The open question is whether `delta_0` represents uniform pairing of
time-reversed QW states or a fixed real interband pairing tensor.
[ADR 0007](docs/adr/0007-bdg-hole-block-canonical-convention.md) fixes the
hole block. [ADR 0008](docs/adr/0008-bdg-p1-invariants.md) centralizes the
real signs. Both candidate spectra have ±E symmetry, so that check alone
cannot settle the physical choice.

To reproduce the matrix comparison at `1154be2`, use the eight-point
[InAsW fixture](tests/regression/configs/topology_dense_qw_bdg.toml).
For the normal calculation omit the topology and BdG sections, add
`[external_field]` with `type = "EF"` and `value = 0.001`, and call
`simulation_setup_init` with `skip_sc=.true.`. Evaluate `ZB8bandQW` at
Γ and zero magnetic field. Subtract 0.027 eV from the diagonal to form
`h`. With Δ = 0.0005 eV, diagonalize `[[h, ΔP], [ΔP†, −conj(h)]]`.
Lift each band matrix P with the eight-site identity. For the real
case set `P(i, pairing_partner(i)) = pairing_sign(i)`. For the QW case
set `P(kramers_partner(i), i) = qw_kramers_phase(i)` from
[kramers_convention](src/physics/kramers_convention.f90). Other entries
are zero.

Uniform pairing of time-reversed partners predicts the sorted levels
`±hypot(eigvalsh(h), Δ)`. The full gap is twice the smallest positive level.

| Pairing matrix | Full gap (µeV) | Maximum level error vs uniform pairing (eV) |
| --- | ---: | ---: |
| Current real signs | 1004.743 | 1.0543e-5 |
| QW time reversal | 1025.830 | 2.84e-14 |

Keep the existing convention pending a physical derivation of the intended
tensor in the confined basis. This comparison does not locate a phase boundary.

### Hexagonal wire blocker

As of `2dd5ece`, all four applications reject hexagonal wires with
partially filled cells during semantic validation. The oblique wall
still lacks a validated Dirichlet treatment. Geometry construction
remains available for testing. Keep this guard until the spectrum
converges on the full hexagon.

Both focused tests passed. `validation_rejects_bad_configs` checks the
specific rejection for a 17 × 13 GaAs grid. `regression_wire_gaas_hexagon`
uses an interior box with zero cut cells and still runs. The quick
baseline also passed all five cases on 17 December (`bulk_gaas_kx`,
`gfactor_bulk_gaas_cb`, `bulk_gaas_optics`, `wire_gaas_full_5x5` and
`topology_bhz_z2_topological`). Full hexagon coverage remains open.

The 4 December matrix audit found a 0.351021 eV
Hermiticity defect at Γ for the fully contained hexagon with 42 cut cells.
The conduction kinetic term reproduced the defect. The independent
quadratic finite-element reference for a 50 Å side with transverse
Dirichlet boundaries gave a CB doublet at 0.987286 eV (10 subdivisions).
Before claiming coverage, verify Hermiticity of the native operator and
convergence toward the independent reference on the same physical domain.
Local evidence is in `docs/recovery/forensics/2026-12-04-hexagon-cut-cell/`
(`matrix-comparison.json`, `term/term.stdout.txt`, `p2-wire/verification.json`).

In `confinement_init.f90`, Laplacian terms 5, 7 and 8 pass face fractions
to `csr_apply_variable_coeff`. For the audited edge, the shared aperture
is 0.34375. The two row averages are 0.171875 and 0.671875. Dividing the
respective entries by these factors recovers the same coefficient to
within 1e-14 eV. This explains the archived asymmetry on that edge.

FD2 now averages the two traces of the shared face in terms 5, 7, 8
and 16. The two-cell test verifies reciprocal weights and the existing
zero-row-sum diagonal on both axes. Higher orders retain the row average.
At `f4f4aa8`, rebuilding the 13 × 13 matrices at kz = −0.01, 0 and
+0.01 Å⁻¹ eliminated the defect within the material-labelled submatrix.
The full defect was 0.351021 eV at all three points (band 7,
cells 5 and 18, respectively outside and inside the material).
Ten positive-volume cells lack a material ID. Restricting to positive
volume gave a 0.340052 eV defect.

The zero-profile row bypassed face weighting even when the average
coefficient across the bond was nonzero. Applying the shared FD2 face
on both rows reduced the maximum full-matrix Hermiticity defect to
0 eV at all three sampled momenta on the same grid. For a single region covering the
hexagon's circumdisk, material assignment now includes clipped fragments
whose cell centers lie outside the disk. All 107 positive-volume cells
carry GaAs, recovering 38.280 Å² of previously unassigned area. The
labelled area matches the analytic 6495.191 Å² and the full Hermiticity
defect remains zero at all three momenta. Dirichlet convergence is still
unverified.

FEAST still reads the upper triangle. Before accepting its eigenpairs,
sparse certification now checks conjugate symmetry across the entire
matrix and requires strictly sorted CSR rows. The four-state regression
rejects an asymmetric block outside the selected energy window even
when the selected residuals are tiny. This guard does not repair the
cut-cell discretization.

At `effb59f`, a full dense diagonalization of the updated 1352 × 1352
CSR at Γ gave CB1 at 0.779965 eV (ranks 1015–1016, 97.167% weight in
bands 7–8, both residual norms below 1e-12 eV). This is 207.321 meV
below the independent P2 doublet. Hermiticity alone did not recover
the reference spectrum. Keep the coverage cell open. At Γ, subtracting the stored GaAs
conduction edge from each active diagonal in blocks 7 and 8 leaves
a kinetic operator that annihilates the constant active-cell vector
(maximum residual 3.34e-16 eV, including all 42 cut cells). The
zero-row-sum diagonal supplies no Dirichlet penalty in these blocks.
For both CB1 states, 99.18% of the conduction weight projects onto
spatially constant spin components in the Euclidean norm. This does
not isolate the contribution of interband terms to the energy error.

The 4 December archive provides two separate checks for the 50 Å hexagon.
The extrapolated scalar Dirichlet ground eigenvalue in `scalar-dirichlet`
is 0.002862138 Å⁻². Multiplying by 56.865403 eV Å² gives a kinetic
shift of 162.757 meV for the isolated scalar operator. For the coupled
eight-band problem at Γ, all archived `cut-cell-conforming` P2 meshes
with n ≥ 12 differ from the `p2-wire` CB1 reference (0.987286143 eV)
by at most 5.065 µeV. The differences vary nonmonotonically. These
comparisons establish diagnostic targets only. Native finite-difference
coverage remains open.

With zero Dirichlet values on clipped faces, the archived
`scalar-hybrid-face` kinetic error falls from −1.890 to −0.035 meV
as n doubles from 13 to 104. The anisotropic `scalar-hybrid-tensor`
case needs its own extrapolated P1 reference (0.003121653 Å⁻²).
Its absolute relative error falls from 1.161% to 0.0212% over the
same meshes. The coupled face tests give a different result.

At Γ the normalized valence face block is indefinite despite the
negative directional valence bound in `hybrid-symbol-review`. The
dense n = 7 control counts 40 positive and 368 negative levels.
At n = 52 the Kramers-reduced solve has relative residual 6.00 × 10⁻¹⁴,
yet a recovered level lies just 2.78 × 10⁻⁴ from zero in normalized
units. The interior probe residual also drops from 0.250 to 0.064
between n = 13 and 52. These results leave stability under refinement
unresolved. They establish neither exact singularity nor a safe basis
for eliminating face variables across meshes.

A direct replay of the original 4 December matrices through `certify_sparse_eigenpairs` at −0.01, 0 and
+0.01 Å⁻¹ confirmed strict column ordering in all six archived matrices.
The Hermiticity check rejected all three full hexagons. All three interior
boxes reached the residual check, which rejected the deliberately invalid
trial pair (zero energy, first basis vector). This isolates the structural
check without running FEAST or claiming any eigenvalues.

## Regression triage · 14 December 2026

The 12 December partial JUnit run recorded 15 failures in 62 tests.
Later focused runs account for eleven passes across different builds.
These results cannot be combined into a release verdict.

| Count | Evidence | Cases |
| --- | --- | --- |
| 8 | Passed in the later snapshot | Three Landau checks, rectangular GaAs and core/shell InAs/GaAs wires, InSb g-factor, undoped GaAs wire SC and GaAs spectral files |
| 1 | Passed separately in 477.51 s after a 900 s timeout | Modulation-doped GaAs/AlGaAs SC. See the parallel run below. |
| 1 | Passed in 288.63 s at `e5b1efd`. All ten fixed-kz gaps matched the printed full-spectrum reference. The summary and map report the phase as undetermined. | `regression_wire_bdg_topological_2d` |
| 1 | Passed in 508.67 s at `fba5645`. Four complete spectra, minimum at Gamma and explicit FEAST rejection. This does not certify the phase. | `regression_bdg_u13_nk_par_sweep` |
| 4 | Scientific acceptance still open | 1D wire reopening, dense QW reopening, Lecture 13 and the Rashba wire gap |

## Parallel SC check · 19 December 2026

At `f5b3cbf` (Debug), CTest ran the following subset with `-j3 --timeout 900`
and the thread settings above. The modulation-doped test passed in 343.58 s
with maximum relative error 7.60e-6 (limit 1e-5). Both controls ran alongside
it for the first 261 s. The GaAs/AlAs control passed in 261.17 s.

The InAs/AlSb control converged but failed its eigenvalue comparison in
291.93 s. Row 1, columns 4 and 5 gave −0.454836 eV against −0.454835 eV
(relative error 2.20e-6, limit 1e-8). See the corrective runs above.
The run does not isolate the cause or establish full-suite performance.

The two observed values match the parent of recovery commit `7c374a9`.
That commit changed only those two numeric entries in the reference.
The recovered file matches the SHA-256 in the [recovery inventory](docs/recovery/2026-10-04-snapshot-recovery.md).
The TOML fixture and test script are unchanged since that parent.
The QW writer uses `G14.6`, a step of 1 µeV here. The comparison allows
about 0.00455 µeV at this energy.

An isolated Debug run with the same TOML and thread settings, changing
only the eigenvalue output to `ES24.16`, converged at iteration 40.
Columns 4 and 5 were −0.45483553856972214 and −0.45483553856969627 eV.
All 12 energies round to the values in the parent of `7c374a9`.
Assuming the stored reference was rounded to nearest with `G14.6`,
the closest possible original value for either entry is bounded by
−0.4548355 eV. The measured distances to that boundary are both
38.57 neV, at least 8.47 times the allowed difference. Formatting alone
cannot account for the failure under this assumption. The original
unrounded values and the cause of the shift remain unknown.

Changing only `sc.tolerance` from 1e-6 to 1e-8 in a temporary copy
reproduced the first 40 printed iteration records and converged at
iteration 61 (|dPhi| = 8.1049e-9). Columns 4 and 5 shifted by +54.02 neV
and rounded to the reference. However, columns 10 and 11 shifted by
+2.67006 µeV. At six significant digits the comparator rejected those
two entries (0.174908 versus 0.174905 eV, relative error 1.72e-5).
Tightening the stopping criterion alone did not recover the full
spectrum. The corrective run kept the original fixture and comparison limit.

For both converged runs, `self_consistent_loop` retains the potential
used for the charge calculation when the proposed update is below
tolerance. The final dense QW sweep rebuilds the Hamiltonian from that
profile. At all 101 sites, all three exported band edges equal the
initial edges minus the exported potential at double precision.
As a separate check, weight the difference `phi_40 − phi_61` by the
normalized sum of squared amplitudes over the eight components at
each site for each state. Using either run's wavefunctions, these
first-order estimates match all 12 energy shifts within 0.003 neV.
This accounts for the change between stopping criteria without
establishing the provenance of the historical potential.

A trace of the 12 certified Γ energies at every iteration of the
1e-8 run rules out an intermediate stopping point on this trajectory.
The spectra at iterations 40 and 61 matched the two standalone outputs
within 5.1e-14 eV. None of the 61 rows reproduced the entire reference
at six significant digits. Between iterations 40 and 61, column 10
matched only at 40–41 and column 4 only at 49–61. The original
reference generation conditions still need independent verification.

```bash
ctest --test-dir build -j3 --timeout 900 --output-on-failure \
  -R '^regression_sc_(mod_doped_gaas_algaas|gaas_alas_qw|qw_inas_alsb)$'
```

## What the evidence supports

- The application baseline checks bulk GaAs, QW subband spacing, wire
  doublets, g-factor, optical output and BHZ Z₂. The runner retains a
  separate input, log, binary fingerprint and output for every invocation.
- Clean builds used GNU Fortran 16.2.1 and MKL 2026.0.0. The four ELF
  applications had read/write, non-executable stacks after replacing
  compiler-generated callback trampolines.
- [Landau controls](tests/regression/data/landau.md) isolate the change to
  the signed Zeeman term. [Wire controls](tests/regression/data/wire_gamma.md)
  compare DENSE and FEAST. The [undoped SC fixture](tests/regression/data/sc_wire_gaas/README.md)
  checks the zero-potential limit only.
- The 101-row, 51-node broken-gap QW test took 4.675 s before and 0.114 s
  after reusing the single certified Γ solve, with identical DENSE files.
  This is a local single-thread measurement. Only explicit k0 repeats share
  the solve, after any self-consistent loop. In a degenerate FEAST subspace
  the repeated rows now preserve the same basis as the first sample.
- Direct comparison with kdotpy 1.4.1 passed the 14 material sets in
  [bulk Γ](validation/bulk/test_bulk_k0.py) at 0.01 meV tolerance and the
  five [near-Γ effective-mass fits](validation/bulk/test_bulk_dispersion.py)
  within 0.06% as printed. Reproduce with these scripts from a checkout
  built in `build/` using Python with kdotpy installed. Agreement with
  mapped parameters is separate from calibration to measurements.
- The [kdotpy calculation tutorial](https://git.physik.uni-wuerzburg.de/kdotpy/kdotpy/-/wikis/tutorials/Setting-up-a-calculation)
  demonstrates per-run output directories, CSV and replottable output.
  [nextnano++ input diagnostics](https://www.nextnano.com/docu/nextnanoplus/latest/getting_started/input_file_basics.html)
  provide a second usability reference. This project offers isolated runs,
  native diagnostics and optional CSV for dispersion. No comparative
  throughput or full feature-parity claim has been established.

## Release blockers and scientific limits

- The original 2 µm wire at 0.631 T remains **rejected**. Isolation is
  39.14 (required >100), both half-wire weights are 0.9402 (required
  >0.95), and overlap is 0.2857 (required <0.05). The verifier must
  reject that point. The 4 µm isolation control is a separate test.
- A separate dense QW control at `0444986` used the same fixture at 0 T
  and 4–8 T in 0.5 T steps. The gap fell from 1.352 meV at zero to
  0.036 meV at 4 T and rose at every subsequent sample, reaching 0.730
  meV at 6 T and 1.424 meV at 8 T. All ten spectra had 128 levels
  with pairing residual below 1.1e-12 eV. This locates recovery beyond
  the historical interval without establishing a phase transition.
  Recomputing the full gap `G = 2 min |E|` (bdg_observables) gives a
  4–8 T slope of 0.347056 meV/T. With the half-factor in the Zeeman
  block and g = 6, the simple estimate `abs(G(0) - g mu_B B)` has slope
  magnitude 0.347303 meV/T and differs by less than 0.002 meV across
  all ten samples. Its estimated zero at 3.893 T falls between historical
  samples. The 4 T endpoint leaves too little field for 50% recovery.
  A finer control at 3.88, 3.89, 3.90 and 3.91 T gave full gaps of
  5.490, 2.019, 1.451 and 4.922 µeV from the 128 eigenvalues at Γ.
  The sampled minimum at 3.90 T is finite. These points alone cannot
  distinguish a crossing from an avoided crossing.
- The historical dense QW sweep ends at its minimum at 4 T. The 1D
  wire gaps at 0, 2.8 and 5 T are 4.762, 2.332 and 0.423 meV.
  The wire passes suppression (2.332 < 2.381 meV) but fails recovery
  (0.423 < 2.332 meV). The two measured decreases per tesla are 0.86786
  and 0.86773 meV/T, within 0.1% of the g = 15 full-gap Zeeman estimate
  (0.86826 meV/T). Extrapolating from zero field gives 5.485 T, beyond
  the final sample. An independent kz = 0 control at 5.4, 5.5 and 5.6 T
  gave 76.252, 10.520 and 97.292 µeV respectively. The sampled minimum
  is finite and does not establish a crossing or a topological phase.
  Neither historical sweep demonstrates reopening. Keep both tests open
  and avoid assigning a critical field in Lecture 13.
- Coverage separates the InAs wire gap (`rashba_gap`) from the required
  quantum-well phase check (`rashba_phase`). The latter lacks a registered
  test. The single-field wire test cannot satisfy either the QW requirement
  or the independent wire transition check. The dense QW regression checks
  spectral pairing and gap recovery. The QW matrix symmetry and polarization
  tests do not measure a Rashba phase boundary either. The explicit Rashba
  Schur export in `src/core/full_bdg_schur_export.f90` requires a wire.
  In the dense QW path, `run_bdg_qw` passes `[bdg].kz` as in-plane kx
  to `build_bdg_hamiltonian_qw`. Both QW BdG fixtures set it to zero,
  use a single symmetric layer and omit `[external_field]`. They cannot
  probe a term linear in kx at that point. The separate
  `regression_qw_field_splitting` varies momentum and electric field in
  temporary copies of the dense fixture. With the mean potential offset
  removed, the first positive doublet splits by 11.68008 µeV at
  |kx| = 0.003 Å⁻¹ and |E| = 0.0001 V/Å. The test checks both signs of
  each input at zero magnetic field. At E = 0.0001 V/Å it also checks
  suppression of the Γ gap near the bare Zeeman estimate (3.879 T),
  recovery at 6 T and particle-hole pairing across opposite momenta
  at both fields. The sampled Γ gap remains finite (0.954 µeV at the
  estimate). This does not establish a phase boundary.
  Keep the QW cell uncovered pending a QW-specific phase comparison.
- `regression_topology_rashba_phase` reported four eigenvalues and a
  2.993 meV gap at Bx = 6 T, kz = 0 (μ = 637.928 meV, Δ = 0.2 meV,
  g = 2). Calibration commit `7c7e9af` attributes μ to the InAs
  conduction ground state from `bandStructure`. The current fixture
  retains the 21 × 21 grid, 3 Å spacing and nominal 50 × 50 Å dimensions.
  Both revisions use the same `grid_init_rect` with all 441 cells active
  (63 × 63 Å grid, centers from 1.5 to 61.5 Å). Setting only width and
  height to 63 Å in the normal Γ control below produced byte-identical
  `potential_profile.dat` and `eigenvalues.dat` in the current build.
  At `7c7e9af`, the wire BdG calls in `main_topology.f90` passed kz = 0
  explicitly. The normal-state fixture requested 21 points from 0 to
  0.1 Å⁻¹ (`main.f90`, step 0.005 Å⁻¹). Repeating the normal FEAST
  control below with wave-vector mode `kz`, max 0.005 and three steps
  gives 0.636095 eV at Γ and 0.640642 eV at both endpoints. Neither
  reproduces μ = 0.637928 eV in the current build. This excludes a
  one-step indexing shift alone here, without reconstructing the old build.
  At `7c7e9af`, the only tracked occurrence of `0.637928` was the input
  fixture. The historical FEAST path (`src/math/eigensolver.f90`, lines
  298–324) marked iteration exhaustion (`info=2`) as converged and
  discarded the residuals. The wire driver (`src/apps/main.f90`, lines
  349–374) also allowed unconverged output with enough eigenvalues.
  No archived residual was found to certify the original pair. This
  does not establish which solver status the calibration run returned.
  The merged fixture in `720ba28`
  explicitly set kz = 0. Its 0.05–2.0 meV interval used Bz = 6 T and
  diagonal conduction shifts ±g μB |B|. Commit `782ac03` switched to Bx.
  The current vector operator uses −g μB **B**·**σ** / 2. Neither field
  convention explains a zero-field offset.
- The normal Γ control places μ **1.833 meV above** a conduction-like
  doublet at 0.636095 eV. Each state has 97.9263% CB weight in
  `parts.dat`. To reproduce, copy the Rashba fixture up to (excluding)
  `[topology]`, set the wave vector to k0 (max 0, one step), set both
  band counts to 1 and run `bandStructure` with FEAST ENERGY over
  [0.627928, 0.647928] eV. Both states were certified. The run logged
  IEEE_DENORMAL. This window alone cannot establish the global band edge.
  The isolated-pair estimate √((E − μ)² + Δ²) gives 1.843879 meV,
  within 0.15 μeV of the zero-field BdG half-gap using the printed E.
  This supports detuning as the source of the large initial gap.
- The BdG gap is twice the minimum absolute eigenvalue. A direct
  FEAST run (±10 meV) reproduced pairs at ±1.496566 and ±2.190909 meV
  with absolute pair sums below 10⁻¹² eV. The resulting 2.993131 meV
  gap exceeds the limit before summary rounding. With only B_vec set to
  zero, the positive pair coincides at 1.843738 meV (gap 3.687476 meV).
  At 6 T the positive levels split by 0.694344 meV while their midpoint
  moves by less than 0.000001 meV. The gap decreases by 0.694345 meV
  between these samples. Keep the rejection. These two points cannot
  locate a phase boundary or isolate the effect of field orientation.
- The isolated-doublet model predicts the size of the rejection without
  fitting the 6 T data. Subtracting g μB B = 0.694606 meV from the
  measured zero-field gap gives 2.992870 meV, within 0.27 µeV of FEAST.
  For this model, the 2 meV upper limit at 6 T requires
  `|E − μ| ≤ sqrt(((2 meV + g μB B)/2)² − Δ²) = 1.332 meV`.
  The measured detuning exceeds that estimate by 0.501 meV. This is a
  diagnostic for the historical calibration, not a new acceptance limit.
- A separate 6 T control changed only `[bdg].mu` in
  `topology_rashba_phase.toml` to 0.636095 eV. With the same FEAST
  window, `topologicalAnalysis` returned ±0.148951 and ±0.545393 meV
  (absolute pair sums below 10⁻¹² eV). The full gap fell from 2.993131
  to 0.297901 meV. The isolated-doublet estimate |splitting − 2Δ|
  gives 0.294344 meV using the original 6 T splitting, a difference of
  3.56 μeV. This supports sensitivity to μ. The control neither replaces
  the rejected historical input nor establishes a topological phase.
- The 2.8 T probe in `regression_wire_bdg_topological` dates to
  `782ac03` (μ = 0.6601 eV, diagonal Zeeman shifts ±g μB |B| in the
  conduction block). By `7c374a9` the fixture used μ = 0.6492 eV and
  the vector operator −g μB **B**·**σ** / 2. The verifier plots the
  three sampled gaps at the configured μ, including on a failed shape
  check. The gap at 5 T remains smaller than at 2.8 T. The separate
  [extended sweep](tests/regression/wire_bdg_gap_reference.md#extended-field-control-at-kz--0)
  shows an increase beyond 5.5 T without establishing a transition.
  Disregard older S1/S2 figures derived from the same gap curve.
- Keep spectral file validation separate from a Majorana claim.
  The default single-run spectral verifier reports inconclusive with code 2.
  Its artifact-only mode checks the configured grids and data.
  The separate `verification_bdg_spectral_topological` test returns 2
  even for valid plots and 1 for invalid files. Its three InAs coverage
  requirements remain unmet until physical evidence is available.
  Passing GaAs or InAsW artifact tests cannot satisfy these requirements.
- **Why the InAs/GaAs peak at zero energy is inconclusive.** At
  `32b5de3`, the spectral test at 5.6 T and kz = 0 sampled 11 energies
  spaced 200 µeV apart with Lorentzian width η = 100 µeV. The independent
  full gap of 97.292 µeV above places the nearest pair at ±a, where
  a = 48.646 µeV. With the [solver normalization](src/physics/spectral_bdg_wire.f90),
  the pair contributes `2η / (π(a² + η²))` at zero. Using eV throughout
  gives 5147.966 eV⁻¹, or 99.947% of the measured 5150.719 eV⁻¹ in
  `bdg_ldos.dat`. The two equal Lorentzians have a central maximum when
  a < η/√3 (57.735 µeV here). Broadening therefore explains the peak
  even with a finite gap. This single momentum provides no evidence of
  localization at the ends of the wire.
- The [historical optical archive](docs/lecture/evidence/qw-optical-certificate-artifacts/README.md)
  lacks eight outputs. A new QW optical certificate run passed, but cannot
  replace missing historical hashes. Absolute normalization, finite-grid
  convergence and the validity range of material fits remain separate work.
- Run the complete inventory on the proposed merge commit before release.
  The previous partial runs and independently rerun groups are not a full pass.
