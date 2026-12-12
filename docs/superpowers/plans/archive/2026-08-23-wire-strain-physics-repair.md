# Wire Strain Physical Axis & Total Traction Repair Implementation Plan

**Goal:** Repair the wire Navier–Cauchy strain PDE solver in `strain_pde.f90` and `strain_solver.f90` so that its coordinate axes match the physical quantum wire convention ($x\text{--}y$ cross section, $z$ axial propagation), recover all 6 components of the symmetric strain tensor, and implement total-traction boundary conditions under eigenstrain. The selected De Caro–Tapfer periodic strip is certified separately; the finite InAs/GaAs core-shell route remains an expected rejection.

**Status:** Implementation complete; periodic De Caro–Tapfer strip physically validated; remaining routes fail closed

---

### Task 1: 6-Component Strain Tensor Container in `strain_types.f90` and `strain_solver.f90` [COMPLETE]
- **Files modified:**
  - `src/physics/strain_types.f90`
  - `src/physics/strain_solver.f90`
  - `tests/unit/test_strain_solver.pf`
- **Accomplished:**
  - Extended `type :: strain_result` to hold `eps_xx(:)`, `eps_yy(:)`, `eps_zz(:)`, `eps_xy(:)`, `eps_xz(:)`, `eps_yz(:)`.
  - Updated `strain_result_free` to deallocate all 6 components safely.
  - Updated `compute_strain` to allocate and zero all 6 components.
  - Updated `compute_bir_pikus_blocks` to read all 6 components directly from `strain_out` into `compute_bp_scalar`.
  - Added unit test `test_strain_result_six_components_allocation_and_free` verifying 6-component allocation, initialization, and cleanup.

### Task 2: Physical Axis Mapping and Navier–Cauchy Formulation in `strain_pde.f90` [COMPLETE]
- **Files modified:**
  - `src/physics/strain_pde.f90`
  - `tests/unit/test_strain_solver.pf`
- **Accomplished:**
  - Mapped degrees of freedom to physical coordinates: DOF 1 is $u_x$ (grid $x$), DOF 2 is $u_y$ (grid $y$), axial direction is $z$.
  - Assigned fixed axial strain to $\varepsilon_{zz}^{\text{fixed}} = (a_{0,\text{ref}} - a_0)/a_0$, and assigned `strain_out%eps_zz = eps_zz_fixed`.
  - Assembled stiffness matrix and RHS for $(u_x, u_y)$ system driven by $-\nabla_\perp (C_{12} \varepsilon_{zz}^{\text{fixed}})$.
  - Implemented free boundary conditions accounting for eigenstrain $\sigma \cdot \hat{n} = 0$.
  - Recovered strain components: $\varepsilon_{xx} = \partial_x u_x$, $\varepsilon_{yy} = \partial_y u_y$, $\varepsilon_{zz} = \varepsilon_{zz}^{\text{fixed}}$, $\varepsilon_{xy} = \frac{1}{2}(\partial_y u_x + \partial_x u_y)$, $\varepsilon_{xz} = 0$, $\varepsilon_{yz} = 0$.
  - Added unit test `test_compute_strain_wire_tensor_assignment`.

### Task 3: Operational heterostructure checks [COMPLETE]
- **Files modified:**
  - `tests/unit/test_strain_solver.pf`
  - `tests/unit/test_hamiltonian_2d.pf`
- **Accomplished:**
  - Added the operational test `test_wire_heterostructure_bir_pikus_shifts` in `tests/unit/test_strain_solver.pf`, checking the documented InAs/GaAs wire heterostructure tensor and Bir–Pikus block behavior.
  - Verified `test_wire_strain_hermitian` in `tests/unit/test_hamiltonian_2d.pf` preserves Hamiltonian Hermiticity and tensor compatibility.

These finite-route unit and operational checks do not constitute the separate
De Caro–Tapfer periodic-strip certificate, which is recorded in
`docs/lecture/evidence/de-caro-periodic-eigenstrain.json`.

## Closeout

Implementation is complete. The De Caro–Tapfer periodic strip is
`physically_validated` in
`docs/lecture/evidence/de-caro-periodic-eigenstrain.json`. The finite
InAs/GaAs core-shell and combined strain+SP routes remain
`expected_rejection` under the fail-closed publication policy. No gate from
this initiative remains open.
