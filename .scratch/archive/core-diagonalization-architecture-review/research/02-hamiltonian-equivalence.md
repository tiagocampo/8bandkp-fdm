# Hamiltonian equivalence: bulk, dense QW, sparse QW, and sparse wire

## Scope and verdict

This is a source, test, and repository-document audit of the Hamiltonian
construction paths reached from `src/apps/main.f90`. No production source,
test, input, ticket, or map file was changed. The report treats the ticket as
unstarted; its stale `Status: claimed` line was not edited.

The four paths are not four storage representations of one matrix. The
confinement geometry changes the discrete operator:

| Path | Matrix built by `bandStructure` | Equivalence finding |
|---|---|---|
| Bulk | Homogeneous 8x8 dense scalar matrix | A distinct bulk operator. It shares the 8-band block topology, but has no FD grid or spatial material profile and retains all three continuous k components. |
| Dense QW | 8N x 8N dense matrix | Reference construction for the 1D z-confined QW path. |
| Sparse QW | 8N x 8N CSR matrix | Equivalent to dense QW for the same initialized `profile`, `kpterms`, strain, field configuration, and current block-table descriptors, subject to the CSR sparsity threshold. |
| Sparse wire | 8N x 8N CSR matrix | A distinct 2D x-y-confined/free-z operator, not a CSR encoding of the QW operator. Its cached and uncached CSR paths are directly compared by unit tests. |

The strongest positive result is dense-QW/CSR-QW agreement. The strongest
remaining uncertainty is not an observed QW numerical mismatch: it is that
the CSR derived-block helper resolves the centralized descriptor but then
ignores its operands and hardcodes Q/T. There is also a confirmed
documentation/source divergence for electric fields in wire mode.

## 1. Entry-point boundary: what is actually compared

The common setup seam dispatches bulk to `ZB8bandBulk`, QW to either
`ZB8bandQW` or `ZB8bandQW_csr`, and wire to `ZB8bandGeneralized`
(`src/core/simulation_setup.f90:409-435`). The application then has separate
branches:

- Bulk allocates an 8x8 working matrix, builds `ZB8bandBulk`, and calls the
  dense solver (`src/apps/main.f90:658-697,808-818`).
- QW chooses CSR only when the resolved method is FEAST; that branch calls
  `ZB8bandQW_csr` and `solve_sparse`, while the other branch calls
  `ZB8bandQW` and `solve_dense` (`src/apps/main.f90:829-918`).
- Wire exits before the bulk/QW sweep and calls `setup_build_H`, which always
  reaches `ZB8bandGeneralized`; both the first and later k-points call
  `solve_sparse` (`src/apps/main.f90:123-141,264-328,383-388`;
  `src/core/simulation_setup.f90:433-435`).

Therefore a wire input selecting a DENSE solver method does not cause a dense
wire Hamiltonian to be constructed. The caller still holds CSR, and the
solver method/backend is a separate axis from matrix format. The repository's
cross-geometry verifier records this explicitly: both wire comparisons
operate on the same CSR Hamiltonian (`tests/integration/verify_dense_sparse_all_geometries.py:19-26,172-176`).
The wire shell regression compares two eigenvalue outputs, not two different
wire builders (`tests/integration/test_wire_dense_sparse_consistency.sh:1-5,23-51`).

There is no CSR bulk builder in this entry point and no dense wire builder in
this entry point. Consequently, “bulk vs QW/wire equivalence” can only mean
agreement of the common 8-band algebra after the appropriate partial Fourier
transform and FD substitution; it cannot mean equality of matrix dimensions
or of the full discrete matrices.

## 2. Band-major indexing and shared block topology

The k.p table documents zero-based band offsets 0--7, with bands 0/3 = HH,
1/2 = LH, 4/5 = SO, and 6/7 = CB (`src/physics/hamiltonian_blocks.f90:80-97`).
The same cached 52-entry table is returned to every builder
(`src/physics/hamiltonian_blocks.f90:109-143`). Dense QW applies each table
entry to a block beginning at `band_offset*N+1`, and resolves identity,
difference, and half-sum entries through the descriptor
(`src/physics/hamiltonianConstructor.f90:662-700`). Bulk uses the same table
with scalar row/column indices `row_band+1` and `col_band+1`
(`src/physics/hamiltonianConstructor.f90:740-770`). CSR insertion reads the
same table and maps a local CSR block to global indices
`alpha_off*N+row`, `beta_off*N+col`
(`src/physics/hamiltonian_wire.f90:983-1010,1133-1175`).

The diagonal material mapping is also shared: bands 1--4 use profile column
1 (EV), bands 5--6 use column 2 (EV-DeltaSO), and bands 7--8 use column 3
(EC). Dense QW writes those entries at `(band-1)*N+site`
(`src/physics/hamiltonianConstructor.f90:144-154`); the CSR helper uses the
same global index formula (`src/physics/hamiltonian_wire.f90:1180-1213`).
Strain and Zeeman insertion use the same band-major convention as well
(`src/physics/hamiltonianConstructor.f90:625-649`;
`src/physics/hamiltonian_wire.f90:1215-1250,1252-1291`).

The table-level tests assert the 52-entry count, valid band ranges, no
duplicate pairs, and conjugate-prefactor symmetry
(`tests/unit/test_hamiltonian_blocks.pf:9-70,95-112`). This is good evidence
that a global indexing/topology mismatch is not the current explanation for
any dense/CSR spectral agreement or disagreement.

### Descriptor divergence

Dense QW and bulk consume `resolve_kp_term` operands generically
(`src/physics/hamiltonianConstructor.f90:684-696,755-764`). The CSR helper
assigns `desc_diff` and `desc_half` by calling the same resolver, but does not
read either descriptor; it hardcodes `blk_Q - blk_T` and
`0.5*(blk_Q+blk_T)` (`src/physics/hamiltonian_wire.f90:1092-1111`). The fast
CSR update hardcodes the same two arrays (`src/physics/hamiltonian_wire.f90:1124-1131`).
The current resolver happens to specify exactly Q and T
(`src/physics/hamiltonian_blocks.f90:154-198`), so this is not evidence of a
current numerical mismatch. It is, however, a concrete implementation
divergence from the documented single-source-of-truth contract and becomes a
physics bug as soon as a derived descriptor's operands change.

## 3. k-dependent terms and finite-difference operators

### Dense QW and sparse QW

The dense QW constructs ten N x N spatial blocks using only `kx` and `ky`:

- Q and T combine `k2 = kx^2+ky^2` with FD terms 7 and 8;
- S and SC use `kminus`/`kplus` with FD term 9;
- PZ is FD term 6 multiplied by `-i`;
- A is term 5 plus `k2` times term 10;
- R/RC and PP/PM are the in-plane algebraic blocks.

The formulas and the absence of `kz` from the normal QW construction are at
`src/physics/hamiltonianConstructor.f90:77-123`. This is intentional: z is
the confined coordinate and the free wave vector is in-plane.

The CSR QW repeats the same formulas in its slow path
(`src/physics/hamiltonian_qw.f90:396-420`), factors them into
`compute_dense_kp_blocks` (`src/physics/hamiltonian_qw.f90:169-214`), and
uses matching formulas for cached values, including the transposed SC
lookup (`src/physics/hamiltonian_qw.f90:217-269`). It converts those already
computed dense term matrices to CSR; it does not construct a second FD
discretization (`src/physics/hamiltonian_qw.f90:112-167,310,422-434`).
The resulting blocks are inserted through the same 52-entry helper as the
dense table path (`src/physics/hamiltonian_qw.f90:464-485`;
`src/physics/hamiltonian_wire.f90:1138-1175`).

The QW FD terms are created once by `confinementInitialization`: order 2
builds A, Q, T, PZ, and S terms from the material coefficient profiles
(`src/physics/confinement_init.f90:168-197`), while higher order uses the
conservative staggered variable-coefficient form
(`src/physics/confinement_init.f90:199-240,676-725`). Thus, for the same
`kpterms` array, dense QW and CSR QW hold the same FD matrix entries. The
only general representation caveat is `sparse_tol=1e-300` in the CSR scan
(`src/physics/hamiltonian_qw.f90:115-145,310`): a mathematically nonzero
entry below that threshold is omitted. Normal physical-scale entries are
not expected to be near this threshold, but a pathological tiny-coefficient
case would be a representation difference rather than a new k.p formula.

The unit test constructs both paths from the same two-layer profile and
`kpterms`, and tests k=0 and nonzero `(kx,ky)`
(`tests/unit/test_hamiltonian.pf:1016-1102,1184-1207`). It asserts dense/CSR
eigenvalue agreement at both points to `1e-10`
(`tests/unit/test_hamiltonian.pf:1167-1177,1228-1233`). The multi-k
integration verifier compares a three-point FEAST/CSR run with a DENSE run
and asserts retained eigenvalues to `1e-8`
(`tests/integration/verify_qw_sparse_solver.py:86-125,168-220`).

The existing direct matrix comparison is valuable but incomplete: it
reconstructs CSR into a dense array and computes `max_elem_err` and
`nmismatch`, yet only prints them (`tests/unit/test_hamiltonian.pf:1104-1139`).
The actual assertions in that test are spectral. This is strong evidence for
the current operator, but not the smallest possible element-level proof.

### Bulk

Bulk evaluates scalar 3D expressions with all `kx`, `ky`, and `kz`: Q/T
contain the longitudinal and transverse quadratic terms, S/SC contain the
terms linear in `kz`, PZ is `P*kz`, and A is weighted by total `k2`
(`src/physics/hamiltonianConstructor.f90:442-500`). It then applies the
same band table to an 8x8 scalar matrix (`src/physics/hamiltonianConstructor.f90:496-500`).
There is no FD operator or spatial profile argument in `ZB8bandBulk`; the
material parameters and band offsets are inserted as homogeneous scalars
(`src/physics/hamiltonianConstructor.f90:415-424,503-508`).

Bulk is therefore not expected to equal a QW or wire matrix. A valid bulk
cross-check would use a uniform material and compare each bulk scalar term
with the corresponding continuum/free-direction limit of a confined
construction, not compare eigenvalue arrays of different sizes.

### Sparse wire

Wire replaces the QW's one-dimensional z FD problem with a two-dimensional
x-y FD problem and keeps z as scalar `kz`. The initializer constructs the
2D operators by Kronecker products and uses column-major flat spatial
indexing (`src/physics/confinement_init.f90:398-445`). It creates 17 CSR
term slots: diagonal material coefficients, Laplacian/gradient terms, a
cross derivative, directional gradients, and the anisotropic second
derivative (`src/physics/confinement_init.f90:302-331,451-590`).

The wire Q/T builders combine transverse terms 7/8 with the kz^2 diagonal
terms from gamma1/gamma2 (`src/physics/hamiltonian_wire.f90:603-689`). S/SC
use transverse gamma3 derivatives multiplied by kz, while R/RC use the
anisotropic and cross derivatives plus the kz^2 term
(`src/physics/hamiltonian_wire.f90:691-860`). PZ is the free-direction
`P*kz` block (`src/physics/hamiltonian_wire.f90:862-882`), and PP/PM use
transverse P gradients (`src/physics/hamiltonian_wire.f90:884-947`). This is
the expected partial-Fourier/FD form of a wire Hamiltonian, not a different
storage format for the QW equations.

The wire's order-2 boundary treatment is also intentionally different from
the QW stencil: it applies cell-centered Dirichlet closures to both first
and second derivatives (`src/physics/confinement_init.f90:405-416`). The
wire unit test checks the full nonsquare-grid CSR matrix for Hermiticity,
including boundaries (`tests/unit/test_hamiltonian_2d.pf:809-842`). At
`kz=0`, PZ vanishes but transverse PP/PM couplings remain; that behavior is
explicitly tested (`tests/unit/test_hamiltonian_2d.pf:937-985`).

## 4. Material profiles, strain, and fields

### Material profiles

The QW initializer applies the last-layer-wins rule. It writes EV,
EV-DeltaSO, EC and the gamma/A/P coefficient profiles at each z site
(`src/physics/confinement_init.f90:108-150`). `simulation_setup_init` passes
those same arrays to either QW builder; for a FEAST setup it creates the CSR
path after the profile has been initialized (`src/core/simulation_setup.f90:206-216,270-292`).
The QW dense and sparse builders therefore agree on both band edges and
material-dependent FD coefficients for a fixed setup.

Wire resolves a material ID for each x-y cell, writes the same three band
edge columns, scales gamma/A by the energy constant, leaves P unscaled, and
uses a +/-1000 eV barrier for inactive cells in a rectangular storage domain
(`src/physics/confinement_init.f90:347,451-503`). That is a geometry-specific
profile representation. It is intentional and cannot be compared with QW
layer assignment unless the two spatial material maps are deliberately made
equivalent.

### Bir-Pikus strain

QW and wire setup both compute `cfg%strain_blocks` before assembly when strain
is enabled (`src/core/simulation_setup.f90:217-234,298-314`). The canonical
Bir-Pikus scalar formulas are in `compute_bp_scalar`
(`src/physics/strain_solver.f90:323-394,417-442`). Dense insertion and CSR
insertion both consume the same 32-entry strain table, field lookup,
conjugation flags, and band-major offsets
(`src/physics/hamiltonianConstructor.f90:625-649`;
`src/physics/hamiltonian_wire.f90:1215-1250`). The QW CSR slow and fast paths
insert those same arrays (`src/physics/hamiltonian_qw.f90:367-375,475-485`).
There is no source-level dense-QW/CSR-QW strain divergence.

Bulk is a separate, intentional strain input path. The generic strain
dispatcher computes QW or wire strain for grid dimensions 1 or 2 and returns
without a bulk calculation (`src/physics/strain_solver.f90:187-237`).
`ZB8bandBulk` instead computes a uniform [001] correction from
`params(1)%strainSubstrate` and applies the same strain table at N=1
(`src/physics/hamiltonianConstructor.f90:552-610`). This is not evidence of
a dense/CSR mismatch; it is a different bulk configuration contract.

### Electric field

The QW setup modifies all three profile columns with the linear electric-field
potential before either QW builder sees them
(`src/core/simulation_setup.f90:213-216`;
`src/physics/hamiltonianConstructor.f90:29-45`). Bulk does not have a spatial
profile; it adds the configured external-field value uniformly to all eight
diagonal entries (`src/physics/hamiltonianConstructor.f90:510-522`). These
are already different physical approximations, although a uniform scalar is
the only field representation available to the 8x8 bulk matrix.

Wire has no corresponding external-field application in either setup or
normal wire assembly: its assembly sections add profile, strain, and Zeeman
terms, then finalize CSR (`src/physics/hamiltonian_wire.f90:257-315,401-442`).
This is a confirmed feature/documentation divergence, not a dense-versus-CSR
representation difference. The input reference advertises `[external_field]`
for B, Q, and W (`docs/reference/input-reference.md:236-243`), the wire
lecture says wire fields are possible in principle (`docs/lecture/08-quantum-wire.md:523-529`),
and validation does not reject the combination (`src/core/defs.f90:768-775`).
A nonzero electric field can therefore be accepted and silently have no
effect in a normal wire band-structure run.

The minimum evidence needed to classify this as a product bug rather than a
stale documentation entry is a paired wire run or unit-level assembly with
identical inputs except for a nonzero `[external_field]`. If the intended
contract is W support, the Hamiltonian must change and the test should assert
the expected profile/diagonal shift; if W is unsupported, validation should
reject it and the reference should say so.

### Magnetic field and Zeeman terms

Normal band-structure builders implement spin Zeeman splitting from the same
field magnitude, g factor, and cached Zeeman table. Dense QW inserts it at
each spatial site (`src/physics/hamiltonianConstructor.f90:164-195`), bulk
uses the same table at its eight scalar sites
(`src/physics/hamiltonianConstructor.f90:524-550`), and CSR QW/wire call the
shared COO helper (`src/physics/hamiltonian_qw.f90:367-375,481-485`;
`src/physics/hamiltonian_wire.f90:1252-1291`). `[b_field]` is copied into
`cfg%bdg%B_vec` before optional BdG overrides (`src/io/input_parser.f90:712-716`).
Thus the Zeeman contribution is aligned for QW dense versus QW CSR and is
the same diagonal rule in wire's different spatial operator.

Orbital magnetic coupling is a separate scope. The normal wire assembly
shown above inserts Zeeman but not Peierls phases; `add_peierls_coo` belongs
to the BdG path (`src/physics/magnetic_field.f90:79-103`;
`src/physics/bdg_hamiltonian.f90:263-279,408-429`). The magnetic-field source
also warns that a multi-column wire needs a position-dependent kz treatment
for the physical orbital term (`src/physics/magnetic_field.f90:79-90`). The
normal wire dense/FEAST regression therefore cannot establish orbital-B
equivalence.

## 5. Hermiticity and current verification strength

The common block table tests cover topology and conjugate prefactors, but
they do not prove every assembled matrix is Hermitian
(`tests/unit/test_hamiltonian_blocks.pf:41-70`). The builder-level evidence is:

- Bulk Hermiticity at generic k and for InAs is checked in
  `tests/unit/test_hamiltonian.pf:19-47,108-135`.
- Dense QW Hermiticity is checked for a heterostructure, strain, and Zeeman
  (`tests/unit/test_hamiltonian.pf:802-856,858-950,952-1014`).
- Wire CSR Hermiticity is checked for a nonsquare grid, strain, and Zeeman
  (`tests/unit/test_hamiltonian_2d.pf:809-842,1287-1408`).
- The dense/CSR QW test reconstructs CSR into a dense matrix and diagonalizes
  both paths at Gamma and finite in-plane k, but its element comparison is
  diagnostic-only (`tests/unit/test_hamiltonian.pf:1104-1139,1141-1238`).

The wire variable-coefficient implementation averages material coefficients
on off-diagonal connections specifically to preserve compatibility with
Hermitian eigensolvers (`src/math/sparse_matrices.f90:1017-1033`). QW uses a
different one-dimensional conservative staggered discretization
(`src/physics/confinement_init.f90:676-725`). The difference in FD stencil
and boundary closure is intentional; it is not itself evidence of broken
Hermiticity.

## 6. Workspace and cache reuse

### QW CSR workspace

`qw_workspace` stores the ten base CSR blocks, two derived blocks, COO
buffers, and a COO-to-CSR map; the structure is fixed after initialization
(`src/physics/hamiltonian_qw.f90:41-69`). The first call's fast-path structure
capture uses sentinel `(kx,ky)=(1,0)` so S, SC, R, RC, PP, and PM do not lose
their k-independent sparsity when the actual first point is Gamma
(`src/physics/hamiltonian_qw.f90:517-573`). Capacity and the cached map also
include profile, strain, and Zeeman insertions from that setup
(`src/physics/hamiltonian_qw.f90:583-643`).

Subsequent calls update k-dependent values, rebuild the derived Q/T blocks,
re-scatter profile/strain/Zeeman values, and rebuild the output CSR using the
cached COO ordering (`src/physics/hamiltonian_qw.f90:320-392`). The output CSR
is rebuilt rather than value-updated because the active FEAST caller frees it
after every k-point (`src/apps/main.f90:848-871`); the workspace's sentinel
structure remains valid across Gamma and off-Gamma points.

This cache assumes that the material profile, `kpterms` structure, strain
allocation, Zeeman allocation, and grid remain setup invariants. The source
has no general cache invalidation/reallocation protocol for adding or
removing strain/B after initialization. That is safe for the band-structure
path, which fixes those inputs before the sweep, but it is an unproven API
contract for arbitrary callers.

### Wire CSR workspace

The wire workspace similarly fixes base-block structure and COO buffers from
the first kz point (`src/physics/hamiltonian_wire.f90:46-84`).
`ZB8bandGeneralized` uses a thread-safe slow initialization followed by the
fast path (`src/physics/hamiltonian_wire.f90:150-210`). The fast path rebuilds
all kz-dependent terms, updates the derived blocks, reinserts profile/strain/
Zeeman, and uses the cached COO-to-CSR map
(`src/physics/hamiltonian_wire.f90:211-317`). The uncached slow path performs
the same term construction and insertion sequence
(`src/physics/hamiltonian_wire.f90:318-442`).

The normal wire setup initializes the workspace at kz=0, frees only the
preliminary CSR matrix, and preserves the workspace for the application
sweep (`src/core/simulation_setup.f90:330-347`). If the wire self-consistent
loop changes the profile, it explicitly frees the wire workspace and COO
cache before the final sweep (`src/core/simulation_setup.f90:348-385`), so the
post-SC sweep rebuilds a fresh structure. The normal `g='g3'` derivative path
also deliberately bypasses and does not mutate the normal workspace
(`src/physics/hamiltonian_wire.f90:170-181`).

Wire tests provide the best cache evidence in the repository: repeated slow
builds match in row count, structure, and values; a fast build at a new kz
matches a fresh slow build element-by-element; and g3 does not corrupt the
normal cache (`tests/unit/test_hamiltonian_2d.pf:1077-1217,1219-1285`).

Both setup-level workspaces are released with their associated profile,
kpterms, CSR, and cache (`src/core/simulation_setup.f90:608-641`).

## 7. Concrete divergences versus intentional differences

### Intentional representation/physics differences

1. Bulk is 8x8, homogeneous, and three-dimensional in k; QW is 1D FD in z
   with in-plane k; wire is 2D FD in x-y with free kz. Their matrix sizes,
   profiles, and derivative terms are not expected to match
   (`src/physics/hamiltonianConstructor.f90:415-500`;
   `src/physics/confinement_init.f90:398-590`;
   `src/physics/hamiltonian_wire.f90:603-979`).
2. QW layers and wire regions are different material-map inputs and have
   different inactive-cell/boundary treatment
   (`src/physics/confinement_init.f90:108-150,398-416,466-503`).
3. Bulk strain and QW/wire strain use separate configuration paths because
   bulk has no spatial strain grid (`src/physics/strain_solver.f90:187-237`;
   `src/physics/hamiltonianConstructor.f90:552-610`).
4. Dense versus CSR insertion, and cached versus uncached assembly, are
   representation choices for the same QW or wire operator when setup
   invariants hold.

### Concrete follow-up divergences

1. **Wire external electric field is silently ignored.** The input contract
   and lecture advertise W support, while normal wire assembly has no field
   application (`docs/reference/input-reference.md:236-243`;
   `docs/lecture/08-quantum-wire.md:523-529`;
   `src/physics/hamiltonian_wire.f90:257-315,401-442`). This is a confirmed
   behavior gap; intent still needs an explicit product decision.
2. **CSR derived-block code violates the descriptor contract.** Resolver
   results are assigned and discarded, then Q/T are hardcoded
   (`src/physics/hamiltonian_wire.f90:1092-1111,1124-1131`). Current values
   agree only because the resolver currently returns Q/T
   (`src/physics/hamiltonian_blocks.f90:173-189`).
3. **Element-level QW equivalence is under-asserted.** The test computes
   matrix mismatch diagnostics but asserts only spectra
   (`tests/unit/test_hamiltonian.pf:1104-1139,1167-1177,1228-1233`). This is
   a coverage gap, not a reported physics failure.
4. **CSR threshold/cache invariants are implicit.** QW drops entries below
   `1e-300` while converting dense blocks (`src/physics/hamiltonian_qw.f90:115-145,310`),
   and both workspaces assume fixed structure/field allocation across a
   sweep (`src/physics/hamiltonian_qw.f90:41-69`;
   `src/physics/hamiltonian_wire.f90:46-84`). Existing band sweeps satisfy
   that assumption; arbitrary mutation of material/strain/field inputs after
   initialization is not proven.

## 8. Smallest decisive evidence for a suspected physics bug

1. **Dense QW versus CSR QW:** use the existing two-layer test fixture and
   assemble both matrices at Gamma and at nonzero `kx`, `ky`; include a
   nonzero strain block and Zeeman field. Reconstruct CSR to dense and change
   the existing `max_elem_err` diagnostic into an assertion over every matrix
   entry, while separately checking `rowptr/colind`. This distinguishes a
   block-value bug from a solver/window issue. The existing fixture already
   contains the reconstruction and both k points
   (`tests/unit/test_hamiltonian.pf:1104-1139,1184-1235`).
2. **QW cache versus formula:** compare a cached call after the Gamma
   initialization with a fresh slow `ZB8bandQW_csr` call at the same off-Gamma
   point, first with ordinary terms and then with strain/B enabled. If only
   entries below `1e-300` differ, the cause is the documented representation
   threshold; otherwise it is a construction/cache defect.
3. **Wire fast versus slow:** use the existing element-wise comparison as the
   baseline, then repeat with a heterogeneous material map, strain, and
   Zeeman enabled. A mismatch in `colind`/values at the same kz is a concrete
   cache or CSR assembly bug; a mismatch against QW alone is not, because the
   wire FD operator is intentionally different. Existing fast/slow evidence is
   `tests/unit/test_hamiltonian_2d.pf:1145-1217`.
4. **Wire physical equivalence to bulk:** because there is no dense wire
   builder, construct a small independent dense reference from the same
   `kpterms_2d` and 52-entry table, or compare each wire Q/T/S/R/P block to
   the bulk formula after replacing transverse k powers with the documented
   FD operators. This is the minimum evidence for a wire physics bug; a
   DENSE-method versus FEAST-method eigenvalue comparison is not independent
   because both consume the same CSR matrix.
5. **Electric-field issue:** run the same wire input with the field absent and
   with a deliberately nonzero field. If spectra/profile are identical, the
   source behavior is confirmed. To call it a bug, the expected field
   convention must first be fixed: QW uses a linear profile tilt
   (`src/physics/hamiltonianConstructor.f90:29-45`), whereas bulk currently
   applies a uniform scalar shift (`src/physics/hamiltonianConstructor.f90:510-522`).
6. **Descriptor issue:** a source-level unit test or controlled mutation of
   the resolver operands should prove that dense and CSR derived blocks follow
   `operand_a`/`operand_b`. Under the current resolver, direct QW matrix
   equality will pass even though the CSR helper is not actually descriptor
   driven.

## Final assessment

For the current band-structure entry point, dense QW and sparse QW are
substantively the same discrete Hamiltonian: they share the initialized
material/FD arrays, k-dependent formulas, 52-entry band topology, profile
mapping, Bir-Pikus insertion, and Zeeman insertion. The existing tests give
strong spectral and cache evidence, but an asserted element-wise QW check
would be the smallest high-value verification improvement.

Bulk is a separate homogeneous continuum-in-k construction, and sparse wire
is a separate 2D-confined construction. Treating either as a dense/CSR QW
comparison would conflate confinement with matrix format. The two concrete
issues requiring resolution are the unused CSR descriptor operands and the
documented-but-ignored wire electric field; neither should be “fixed” by
changing the physical block topology without first deciding its intended
contract.
