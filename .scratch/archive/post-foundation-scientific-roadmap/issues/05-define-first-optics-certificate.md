# Define the first physical optics certificate

Type: grilling
Parent: ../map.md
Blocked by: 04
Status: resolved

## Question

Which single optical observable and reference case should be certified first so that existing current-k velocity and QW dense/FEAST parity become a physically meaningful end-to-end result? Decide the geometry, observable, reference identity, convergence variable, polarization scope, and acceptance tolerance before implementation.

## Answer

The first physical optics certificate is a symmetric, unstrained, zero-field,
non-self-consistent Al0.3Ga0.7As(200 Å) / GaAs(100 Å) / Al0.3Ga0.7As(200 Å)
quantum well using the Vurgaftman parameter set. Its primary observable is a
machine-readable directional [100] finite-kx table. At each kx in [0, 0.1 Å^-1],
select the two lowest conduction eigenstates and two highest valence eigenstates
by energy, and sum the four state-to-state channels. Kramers-pair terminology
is reserved for Γ, the time-reversal-invariant point. The transition is named
Γ-HH-leading: HH is only a Γ-point character label, not a pure finite-k state
identity.

The primary rows contain ΔE, f_TE, and f_TM. For a QW,
f_TE = (|M_x|^2 + |M_y|^2) / (hbar2O2m0 * ΔE) and f_TM uses |M_z|^2, with
the raw Mα = dH/dkα / commutator velocity convention already defined in
CONTEXT.md. The derived absorption spectra remain an end-to-end artifact, but
this is explicitly a directional line response: use ordinary 1D dkx Simpson
weights, never 2πkx and never an angular-average claim.

The independent oracle is a separate 8-band or cross-code machine-readable
calculation of the same Vurgaftman structure. The physical DENSE run is the
oracle comparison path; FEAST is a supporting backend and must agree with
DENSE spectra to 1e-6 relative. The physical gates are:

- max transition-energy error against the oracle: 5 meV;
- aggregate f_TE relative error: 5%, with a 1e-8 dimensionless denominator
  floor;
- I_TE = integral of f_TE over [0, 0.1 Å^-1] changes by at most 1% between
  51- and 101-point ordinary Simpson grids;
- at Γ, f_TM / max(f_TE, 1e-12) <= 1e-8; away from Γ, f_TM is finite and at
  least -1e-12, with no TE/TM dominance or ordering claim.

The complete-state Γ-point TRK test remains a supporting invariant at 1e-6
relative residual. It is not a finite-k hard gate for the selected four
channels, since a partial transition set cannot satisfy a complete-state
sum rule. The reproducible run excludes strain, field, self-consistency,
gain, ISBT, and exciton corrections and fixes the existing canonical optical
grid/broadening settings.

This resolves the planning contract only; it does not implement the
per-k transition artifact, change the QW integration measure, or add the
independent oracle.
