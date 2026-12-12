# Certify the periodic strip with the approved eigenstrain seam

Type: task
Status: resolved
Parent: ../map.md
Blocked by: 07

## Question

After the compositional-eigenstrain contract is approved, can the selected
De Caro–Tapfer `[001]`, `t = 10 nm` periodic GaAs/In0.2Ga0.8As strip pass the
complete tensor, stress/traction, convergence, Hamiltonian, eigenpair,
character-tracking, provenance, and publication gates stated in the resolved
[original certification attempt](06-certify-de-caro-periodic-strip.md)?

Implement only that approved fixture-internal seam and publish a physical
evidence row only if every gate passes. The finite InAs/GaAs row remains
`expected-rejection` regardless of this fixture's result.

## Answer

Yes. Commit `0963180` adds the optional fixture-only periodic composition-
eigenstrain seam, a production driver, and an independent NumPy Fourier/
Chebyshev oracle. The published certificate is
`docs/lecture/evidence/de-caro-periodic-eigenstrain.json`.

The 226x101 production result has normalized equilibrium residual 0.001385 and
free-y traction 0.01472. Every component lies within the measured grid plus
Fourier uncertainty (largest ratio 0.4625), `eps_zz = -composition` exactly,
and the Bir-Pikus matrices have zero measured Hermiticity defect, complete
finite eigenpairs, and character-leading CB/VB subspaces. The focused CTest
gate passes all three tests: solver unit coverage, the physical certificate,
and the publication contract.

`STRAIN-WIRE-DE-CARO-PERIODIC` is therefore physically validated. The separate
finite InAs/GaAs core-shell row remains `expected-rejection` and receives no
claim from this fixture.
