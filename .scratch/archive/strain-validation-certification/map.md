# Wayfinder Map — Deep strain and self-consistent validation

> **Historical snapshot (superseded):** Current Strain/SP status is recorded by
> the [completed closeout](../strain-sp-certification-leftovers/remaining-work.md)
> and [published evidence](../../../docs/lecture/evidence/strain-validation.json).

## Destination

Produce an evidence-backed certification handoff for the Bir–Pikus strain
pipeline and the self-consistent Schrödinger–Poisson (SP) loop before optical
property certification. The strain track covers bulk, quantum well (QW), and
quantum wire (wire) confinements. The SP track starts with the QW reference
case and certifies the conservation, electrostatic, occupation, and
convergence contracts needed by downstream optical consumers.

The strain destination must establish that the strain tensor, elastic
response, deformation-potential shifts, strain table insertion, and certified
energy eigenpairs agree with independent physics references and preserve the
same contracts in dense and CSR representations. The SP destination must
establish that doping → charge density → Poisson potential → eigensolve →
Fermi level forms a reproducible fixed point, rather than merely reaching an
iteration-count or log-message condition.

The primary axis is **physical publicability**: every quantitative claim must
have a named analytical, cross-code, asymptotic, conservation, or convergence
reference. Operational gates are included only where they protect that
evidence: Hermiticity, finite values, state identity, backend parity, and
hard failure for incomplete or ambiguous results.

The destination is deliberately upstream of optical-property certification.
Optical absorption, gain, spontaneous emission, ISBT, and spin-resolved
accumulation remain out of scope here, but strained and SP-certified fixtures
must be available as later optical consumers. The first SP certificate is a
QW baseline; wire SP and a full multi-geometry SC matrix remain explicitly
deferred unless the contract ticket proves that they can be added without a
new reference model.

## Starting context

- The diagonalization handoff explicitly places strain certification after
  g-factor certification and before external-field/BdG work:
  `.scratch/core-diagonalization-architecture-review/HANDOFF.md`.
- The g-factor map leaves full optical-property certification as the next
  downstream physics effort, while marking strain as a separate upstream
  consumer contract: `.scratch/gfactor-velocity-certification/map.md`.
- Existing evidence is strong but uneven: bulk compressive strain has a
  kdotpy comparison at sub-meV agreement; QW strain is within an 8.4%
  analytical-shift tolerance; wire strain still relies on wider tolerances and
  partially qualitative edge identification.
- Existing SP evidence proves useful behavior but is not yet deep evidence:
  one QW case uses an approximate CB1 anchor, while the stronger integration
  checks use broad factor-of-5/factor-of-10 physical sanity bounds. The
  multi-grid result also records non-monotonic CB1/charge observables while
  exempting them from failure.
- The persisted `validation/strain/results/strain_bandedge.json` currently
  contains only the compressive row even though the test declares a tensile
  GaAs/InP case. That evidence ledger gap must be resolved rather than treated
  as a passing two-regime certification.
- The current worktree is dirty and contains unrelated local changes. This
  map creation does not modify source code, lecture text, build artifacts,
  configs, or existing results.

## Decisions so far

- **Scope:** certify the existing strain implementation and its consumers;
  do not change material parameters, finite-difference stencils, the fixed
  eight-band basis, or the Bir–Pikus formulas/strain table.
- **Reference hierarchy:** use the Bir–Pikus scalar contract and published
  material constants as the formula reference; use kdotpy for homogeneous
  bulk cross-code comparison; use the QW bulk/asymptotic limit and the
  wide-core wire limit only where the structure makes those limits physically
  applicable.
- **State identity:** compare strain-induced shifts of certified edge
  subspaces or physical band-character targets, not blindly sorted positions.
  A Kramers doublet or unresolved HH/LH cluster must not be split by
  convention.
- **Observable:** report both absolute strained energy eigenvalues and
  strain-induced shifts relative to a matched unstrained fixture. Shifts are
  the primary comparison quantity because common energy-reference offsets are
  not physical strain errors.
- **Matrix representation:** dense and CSR paths are separate representation
  axes. Where both implement the same strained confinement, parity and
  Hermiticity are evidence gates, not assumed consequences of shared source.
- **Evidence status:** every row is classified as `physically validated`,
  `numerically certified`, `benchmark-only`, or `expected-rejection`, matching
  the lecture evidence vocabulary. A plot or golden output alone is not a
  physical certification.
- [**What is the authoritative physical contract for deep Bir–Pikus strain certification?**](issues/01-reference-matrix-and-contract.md) — bulk requires matched compressive and tensile rows with analytical and kdotpy agreement; QW starts with compressive plus a zero-mismatch/analytical control; wire uses wide-core asymptotic and finite-core rows, with state identity by subspace character and no blanket 15% physical tolerance.
- [**Can the homogeneous bulk strain route be certified for both mismatch signs?**](issues/02-bulk-compressive-tensile.md) — InAs/GaAs compressive and GaAs/InP tensile rows pass analytical and kdotpy shift gates, Kramers/sign/order checks, and common-offset reporting; the persisted ledger is complete.
- [**What evidence certifies strained QW subbands beyond a single CB1 shift?**](issues/03-qw-identity-convergence-parity.md) — matched QW edge shifts now use `num_vb` for the manifold boundary and `parts.dat` for HH/CB/LH-SO identity, with zero-mismatch, FD refinement, and one reduced strained dense-vs-FEAST parity row.
- [**What is sufficient quantitative evidence for strain in a 2D-confined wire?**](issues/04-wire-pde-asymptotic-limit.md) — the current free-boundary wire route cannot use the homogeneous biaxial limit as its physical oracle; keep sign-only/loose-tolerance rows benchmark-only or expected-rejection until a boundary-matched elasticity reference is found.
- [**Can a boundary-matched primary or reproducible continuum model reference the wire strain tensor and Bir–Pikus response?**](issues/10-wire-elasticity-reference.md) — yes: `[100]` Fourier and FEM/analytical wire references exist, but the homogeneous `[001]` biaxial tensor is a QW control rather than a valid oracle for the current free-sidewall route; select a matched fixture before physical certification.
- [**Which boundary-matched reference fixture should become the repository's first physical wire certificate?**](issues/11-wire-reference-fixture-selection.md) — select the De Caro `[100]` rectangular fixed-axial fixture; the current wire PDE is not physically certifiable because its tensor axes and free-traction boundary treatment are wrong, so existing wire rows remain benchmark-only or expected-rejection.
- [**What is the authoritative physical contract for deep SP validation?**](issues/07-sp-contract-and-reference-matrix.md) — certify the existing GaAs/AlAs QW baseline with charge-neutrality primary, fixed-Fermi secondary, DD zero boundaries, integrated charge balance, raw `sc_phi.dat`, independently recomputed Poisson residual, and grid/k_parallel refinement; parabolic/Bastard estimates remain benchmark context.
- [**Can the QW SP baseline satisfy conservation, electrostatic, and numerical convergence gates at once?**](issues/08-sp-qw-conservation-electrostatics-convergence.md) — all required spatial grids and k_parallel controls pass finite-spectrum, charge-neutrality, raw-potential, independently recomputed Poisson, zero-doping, fixed-Fermi repeatability, and mixing gates; non-monotonic observables remain diagnostic uncertainty.
- [**What exactly may a downstream optical calculation consume after strain and SP validation?**](issues/09-strain-sp-downstream-readiness.md) — strain-only QW is the first eligible downstream route; SP requires a separate certified handoff with summary, profile, raw potential, charge, and residual artifacts; direct `[sc]`, combined strain+SP, and strained wire remain benchmark-only or expected-rejection.
- [**Which shared insertion and representation gates are needed before a strain route can feed downstream observables?**](issues/05-dense-csr-hermiticity-and-insertion-gates.md) — Existing dense-QW/CSR-QW insertion and edge-parity gates pass at `1e-12`, zero-mismatch additivity is exact, dense-QW and CSR-wire Hermiticity pass, and incomplete or ambiguous evidence fails closed; wire remains physically unresolved pending its matched reference.
- [**How should accepted strain evidence be published to tests, coverage, and lecture material?**](issues/06-evidence-ledger-and-lecture-handoff.md) — Published an 11-row machine-readable strain/SP matrix, a `strain-validation` CTest publication gate, accepted bulk/QW provenance, explicit SP controls, and benchmark-only/expected-rejection wire and combined-route boundaries.
- **Order:** establish the reference contract first; close bulk, QW, and wire
  strain routes in that order. In parallel after the shared contract, define
  and close the QW SP baseline; then assemble the evidence matrix and the
  strain/SP-to-optics handoff.
- **SP boundary:** the SP track owns physical invariants and reproducibility,
  not DIIS redesign. Charge neutrality, Poisson residual/boundary behavior,
  flat-band controls, Fermi-level policy, and grid/k∥ convergence are gates;
  iteration count alone is not.
- [**Evidence Ledger and Fail-Closed Publication Gate**](issues/12-evidence-ledger-publication-gate.md) — published the schema/status contract and fail-closed metadata gate for accepted and expected-rejection rows.
- [**Bulk Strain Two-Sign Certificate**](issues/13-bulk-strain-two-sign-certificate.md) — certified matched InAs/GaAs compressive and GaAs/InP tensile bulk shifts against labelled Bir–Pikus and kdotpy references.
- [**QW Strain Identity, Convergence, and Backend Certificate**](issues/14-qw-strain-identity-convergence-parity.md) — certified character-defined QW targets, zero/additive control, FD refinement, and reduced dense/FEAST parity.
- [**QW SP Fixed-Point Certificate**](issues/15-qw-sp-fixed-point-certificate.md) — implementation and rejection gates are complete; blocked awaiting the `num_kpar=81` runtime control before publication.
- [**Wire Strain Boundary and Reference Contract**](issues/16-wire-boundary-reference-contract.md) — resolved; closes the current wire evidence boundary and records the De Caro–Tapfer future fixture.
- [**Strain/SP Downstream and Lecture Handoff**](issues/17-strain-sp-downstream-lecture-handoff.md) — blocked/awaiting ticket 15 runtime verification; the accepted-row handoff, fail-closed SP intake, downstream gate, and explicit optical/wire/combined-route boundaries are implemented.

## Frontier and dependencies

```text
01 reference matrix and acceptance contract [resolved]
 ├──> 02 bulk compressive/tensile certification [resolved]
 ├──> 03 QW shift, identity, convergence, and backend parity [resolved]
 └──> 04 wire PDE/asymptotic and quantitative certification [resolved]
04 ──> 10 independent wire-elasticity reference
10 ──> 11 wire-reference fixture selection
02, 03, 04 ──> 05 cross-representation/Hermiticity gates [resolved]
01 ──> 07 SP contract and reference matrix
07 ──> 08 QW conservation, electrostatics, and convergence
05, 08 ──> 09 strain/SP downstream-readiness gate [resolved]
02, 03, 04, 05, 08, 09, 11 ──> 06 evidence report and lecture handoff
06, 12, 13, 14, 16 ──> 17 downstream lecture handoff [blocked: awaiting 15]
```

Tickets 01, 02, 03, 04, 05, 06, 07, 08, 09, 10, 11, 12, 13, 14, and 16
are resolved. Ticket 15 remains blocked pending runtime verification, and
ticket 17 is blocked on it. The selected De Caro fixture remains a future wire
target; current wire outputs stay benchmark-only or expected-rejection until
the PDE defects are resolved in a separately scoped effort.

## Acceptance matrix

| Route | Required physical evidence | Required numerical/operational evidence | Initial status |
|---|---|---|---|
| Bulk | InAs/GaAs compressive and GaAs/InP tensile; analytical shifts and kdotpy parity | certified k=0 spectrum, HH/LH/SO/CB identity, sign and reference-offset checks | certified for both rows |
| QW | InAs/GaAs compressive plus a tensile or zero-mismatch control; bulk-shift relation and confinement response | matched strained/unstrained runs, grid/FD convergence, physical target tracking, reduced dense/FEAST parity | certified: compressive edge shifts, stable HH/CB/LH-SO identity, zero control, grid refinement, and reduced backend parity |
| Wire | De Caro `[100]` rectangular fixed-axial reference plus finite-core profile; homogeneous biaxial comparison is not accepted by itself | explicit axis map, strain tensor sanity, exact-count/finite eigenpairs, state-character tracking, total-traction/PDE residual artifact, Hermiticity, grid/domain refinement | reference selected; current implementation benchmark-only or expected-rejection |
| Shared insertion | Bir–Pikus table and sign convention | dense/CSR QW operator and edge parity, dense-QW/CSR-wire Hermiticity, additive unstrained limit, no silent zero/fallback | QW numerically certified; wire operationally gated and physically unresolved |
| SP QW baseline | GaAs/AlAs doped QW; charge-neutrality primary and fixed-Fermi control; flat-band/no-doping limit | charge conservation, raw potential and independently recomputed Poisson residual, boundary conditions, Fermi-level reproducibility, grid/k∥/mixing convergence, hard non-convergence | implementation and rejection gates present; publication blocked awaiting ticket 15 runtime payload |
| Strain/SP boundary | strain-only QW is the first eligible route; SP is a separate certified handoff | exact fixture provenance, certified state identity/eigenpairs, final profile and Fermi policy, raw SP artifacts/residual, rebuilt valid velocity operators, explicit unsupported-combination failures | contract fixed; direct `[sc]`, combined strain+SP, and strained wire are benchmark-only or expected-rejection |

## Not yet specified

- How to repair the wire strain axis mapping, total-traction boundary
  condition, cut-cell discretization, and residual artifact is a separate
  implementation effort. It is not part of this evidence-handoff map because
  re-deriving or replacing the wire Navier–Cauchy route is out of scope.
- Whether a future tensile QW row can acquire a direct external reference;
  the first certificate is limited to the accepted analytical/zero-mismatch
  control.

## Out of scope

- Changing `compute_bp_scalar`, `get_strain_table`, Bir–Pikus signs, material
  parameters, elastic constants, or the fixed basis ordering.
- Re-deriving or replacing the Navier–Cauchy wire PDE.
- Full multi-geometry self-consistent Schrödinger–Poisson certification,
  DIIS redesign, or charge-density model changes. The bounded QW SP baseline
  and its physical gates are in scope.
- Optical spectra, velocity normalization, excitonic corrections, gain,
  spontaneous emission, ISBT, or spin-resolved optical accumulation.
- New strain physics such as piezoelectricity beyond the existing configured
  path.

## Closure criteria

The map closes when the repository contains a reproducible certification
matrix with complete compressive/tensile bulk coverage, accepted QW and wire
physical references, a hard-gated QW SP baseline, explicit expected
rejections, stable state identity, representation/Hermiticity gates,
convergence evidence, and lecture claims that cite only accepted rows. The
strain/SP-to-optics boundary must say exactly which profiles and eigenpairs
are eligible for optical consumption. Any unresolved comparison remains
labelled benchmark-only or physically unresolved rather than being promoted
by a passing regression.
