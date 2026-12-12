Type: grilling
Status: resolved
Parent: ../map.md
Blocked by: 01

## Question

What is the authoritative physical contract for deep SP validation?

Define the first self-consistent certificate around a QW baseline: doping
profile, boundary conditions, temperature, k∥ sampling, Fermi mode, and
reference quantities. Decide which checks are exact conservation laws, which
are analytical controls, which are convergence evidence, and which are only
published or benchmark context.

The contract must require a fixed point in both the electrostatic and
occupation senses. A convergence log or iteration count without charge,
potential, and Fermi-level evidence is insufficient. It must also state
whether fixed-Fermi mode is a required control or a deferred follow-up.

## Answer

The first SP certificate is a bounded QW baseline using the existing
GaAs/AlAs fixture: a 100 Angstrom GaAs well from z = -50 to 50 Angstrom,
AlAs barriers over z = -150 to 150 Angstrom, uniform ND = 5e18 cm^-3 in the
well, NA = 0, FDorder = 2, and 101 grid points. The reference run uses 300 K,
41 odd k_parallel points through k_parallel,max = 0.2 Angstrom^-1, and
zero-valued Dirichlet-Dirichlet Poisson boundaries. A matched no-SC flat-band
run is required for energy-shift comparisons. DN and other boundary modes are
outside the first certificate.

Charge-neutrality mode is the primary physical certificate. Fixed-Fermi mode
is a secondary controlled electrostatic/reproducibility row: the reported
Fermi level must match the configured value, outputs must be finite and
repeatable, and Poisson must converge, but neutrality is not required because
the imposed chemical potential may intentionally leave net charge.

Hard evidence gates are: the explicit converged flag; potential-update
convergence at the configured tolerance; finite charge, potential, Fermi-level,
and certified eigenpair outputs; the integrated charge balance

    |int(n_e - n_h) dz - int(ND - NA) dz| / |int(ND - NA) dz| < 1%

for the charged row; exact boundary values to numerical precision; and an
independently recomputed discrete Poisson residual. The zero-doping control
uses an absolute charge residual instead of the relative normalization. The
electrostatic fixed point therefore requires both the potential residual and
the charge/occupation evidence, not merely an iteration count.

The contract requires one raw electrostatic-potential artifact, `sc_phi.dat`,
for the QW path. The verifier recomputes the box-integration Poisson residual
from that artifact, the charge profile, dielectric profile, and configured
boundaries; a second solver-side residual file is unnecessary. The current QW
writer does not yet emit this raw potential, so ticket 08 owns that evidence
work.

Grid and k_parallel convergence are evidence axes, not universal percentage
rules: use 51/81/101 grid points and 21/41/81 odd k_parallel points around the
101/41 baseline. Non-monotonic Fermi level, charge, or subband observables are
reported with refinement uncertainty rather than forced to be monotone.

The reference hierarchy is: conservation law and discrete Poisson equations
for hard physical invariants; matched flat-band/no-doping controls for
analytical controls; grid, k_parallel, and rerun comparisons for numerical
certification; and parabolic Fermi/Bastard Hartree estimates only as
benchmark context. They cannot promote a result whose fixed-point or
conservation evidence is missing.
