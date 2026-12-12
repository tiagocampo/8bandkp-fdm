Type: research
Status: resolved
Parent: map.md

## Question

Compare the dense and CSR Hamiltonian builders used by the band-structure
entry point: bulk, dense QW, sparse QW, and sparse wire. Establish whether they
represent the same physical operator for their applicable confinements,
including band-major indexing, k-dependent terms, FD confinement terms, material
profiles, strain/fields, Hermiticity, and workspace/cache reuse. Identify
concrete divergences and the smallest evidence needed to distinguish a real
physics bug from an intentional representation difference.

## Answer

Evidence report: [Hamiltonian equivalence](../research/02-hamiltonian-equivalence.md).

The four paths are not one physical matrix. Bulk is a homogeneous dense 8x8
three-dimensional operator with no FD/profile/CSR counterpart. Dense QW is the
8N x 8N z-confined reference operator. Sparse QW is its CSR representation for
a fixed initialized setup. Sparse wire is intentionally a different
2D-confined x-y operator with scalar free `kz`, not a sparse encoding of QW
(`src/apps/main.f90:123-141,264-328,808-918`;
`CONTEXT.md:36-43,69-80`).

Dense QW and sparse QW agree on the meaningful representation axes. Both use
the 52-entry k.p block table and band-major `band*N + site` indexing, the same
`profile`/`kpterms`, FD-derived Q/T/Pz/S terms, material offsets, Bir-Pikus
strain table, and Zeeman table (`src/physics/hamiltonianConstructor.f90:625-701`;
`src/physics/hamiltonian_wire.f90:1155-1291`). Existing unit and integration
tests compare spectra at Gamma and finite in-plane k
(`tests/unit/test_hamiltonian.pf:1016-1238`;
`tests/integration/verify_qw_sparse_solver.py:86-220`). The smallest stronger
test is to turn the existing `max_elem_err`/`nmismatch` diagnostic into an
assertion with nonzero strain and B (`tests/unit/test_hamiltonian.pf:1104-1138`).

Wire deliberately has different transverse FD stencils, boundary closures,
material-cell treatment, and k-term placement; its cached and fresh CSR paths
are element-wise checked, including Hermiticity and the isolated `g3` cache
(`tests/unit/test_hamiltonian_2d.pf:809-842,1077-1285`). Thus backend agreement
for wire is evidence about the same CSR operator passed through FEAST versus
LAPACK, not evidence that wire equals QW or that a dense wire builder exists.

Two concrete divergences remain. The shared CSR implementation currently
resolves descriptor operands but hardcodes `blk_Q`/`blk_T`, dormant while the
descriptor is Q/T but contrary to the SSOT seam
(`src/physics/hamiltonian_wire.f90:1092-1131`). More materially, the
documented external electric field is applied in bulk and QW setup but not in
the normal wire builder, so a nonzero wire field can be silently ignored
(`src/core/simulation_setup.f90:213-216`;
`src/physics/hamiltonian_wire.f90:278-303`). A paired wire run with and without
the field is the smallest evidence to decide whether this is unsupported input
that should be rejected or a missing physics path. Peierls/orbital B is a BdG
scope, not part of the normal wire dense/FEAST equivalence claim.

Workspace reuse is setup-lifetime state: QW protects changing sparsity by
rebuilding derived blocks, while wire reuses structure/value buffers over the
serial k sweep (`src/physics/hamiltonian_qw.f90:327-389`;
`src/physics/hamiltonian_wire.f90:1293-1343`). The proven invariant is that
profile, FD terms, strain, Zeeman data, and material map do not change after
workspace initialization; a cache-versus-fresh test with strain and B would
be the smallest additional check.
