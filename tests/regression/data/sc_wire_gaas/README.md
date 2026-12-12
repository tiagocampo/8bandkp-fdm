# Undoped GaAs wire control

On 2026-12-12 the recovered FD2 operator (7c374a9) gave the same three
rows at kz = −0.01, 0 and +0.01 Å⁻¹ with and without the self-consistency
section of sc_wire_gaas.toml. The undoped grid converged in one step with
max |Δφ| = 2.804 × 10⁻²⁵, below 0.001. DENSE FULL without self-consistency
reproduced the DENSE INDEX Γ row. The old two-row reference split the
zero-field Γ doublets and predated the recovered boundary treatment.

The comparison exercises the lowest twelve global indices of the 968-state
final solve. These are not band-edge energies. The fixture tests a null
potential, so it cannot validate the response to nonzero charge.
