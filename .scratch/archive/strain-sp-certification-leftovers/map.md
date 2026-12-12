# Wayfinder Map — Strain and SP certification leftovers

## Destination

Close the remaining combined strain+SP physical-publication gate while the
accepted QW SP and De Caro–Tapfer periodic-strip certificates remain
published, and unsupported finite core-shell rows continue to fail closed.

> **Closeout (complete):** QW SP and the De Caro–Tapfer periodic strip are
> published and accepted; finite core-shell and combined strain+SP remain
> explicit fail-closed `expected_rejection` routes. No gate in this map remains
> open.

## Notes

- This map includes execution: tickets may run simulations, make the minimum
  verifier/publication changes, and publish evidence needed to reach the
  destination.
- Treat the [archived certification map](../strain-validation-certification/map.md)
  and its resolved child tickets as authoritative prior decisions; do not
  reopen them here.
- The repaired wire implementation and remaining boundary are recorded in the
  [wire-strain repair plan](../../../docs/superpowers/plans/archive/2026-08-23-wire-strain-physics-repair.md)
  and [remaining-work brief](remaining-work.md).
- Use `ponytail` at full intensity. Reuse existing fixtures, verifiers, evidence
  schemas, and publication gates. Do not add parallel frameworks.
- Follow the real-simulation checklist for physical certification. Each
  certificate owns its artifact, ledger/handoff update, and focused tests.
- Preserve the fixed basis, Bir–Pikus convention, material parameters, and
  finite-difference coefficients. Any further high-risk physics change still
  requires explicit approval under the repository guide.

## Decisions so far

<!-- Resolved child tickets are indexed here, one gist and link each. -->

- [Accept the QW SP fixed-point certificate](issues/01-accept-qw-sp-certificate.md): accept the bounded charge-neutral QW SP row from its complete raw payload, retain fixed-Fermi and k-parallel rows as numerical controls, and keep combined/optical claims excluded.
- [Certify the repaired wire strain route](issues/02-certify-repaired-wire-strain.md): retain expected-rejection because the De Caro–Tapfer worked fixture is a periodic finite-width superlattice, not the repository's finite InAs/GaAs rectangular core-shell, and no matching tensor/traction payload exists.
- [Select the first combined strain+SP certificate](issues/03-select-combined-strain-sp-fixture.md): anchor the coupled certificate to the accepted 10 nm InAs/GaAs strain fixture, import the SP conservation policy, and prove the nonlinear combined route with matched U/S/P/C controls.
- [Certify the selected combined strain+SP fixture](issues/04-certify-combined-strain-sp.md): resolve the combined route with the existing verifier and publish the measured `expected_rejection` under the fixed 60-second numerical controls; do not compose the separate certificates.
- [Choose a realizable physical wire-strain reference](issues/05-choose-realizable-wire-reference.md): certify a separate De Caro–Tapfer `[001]`, 10 nm periodic strip fixture with an independent Fourier oracle while the existing InAs/GaAs row remains expected-rejection.
- [Certify the De Caro–Tapfer periodic strip fixture](issues/06-certify-de-caro-periodic-strip.md): do not certify from periodic wrapping alone; Appendix A requires a distinct compositional-eigenstrain constitutive seam before its stress and free-traction contract can be represented.
- [Design the De Caro–Tapfer compositional-eigenstrain seam](issues/07-design-de-caro-eigenstrain-seam.md): use a fail-closed optional periodic-strip seam whose compatible total strain feeds Bir–Pikus, whose reconstructed elastic strain drives conservative stress equilibrium, and whose oracle remains independent.
- [Certify the periodic strip with the approved eigenstrain seam](issues/08-certify-periodic-strip-eigenstrain.md): publish the De Caro–Tapfer periodic strip after its tensor, equilibrium/traction, convergence, Bir–Pikus, eigenpair, character, provenance, and publication gates pass; retain expected-rejection for the finite InAs/GaAs core-shell route.

## Not yet specified

<!-- No remaining fog currently identified; the combined route has a final canonical rejection. -->

## Out of scope

- Optical-property certification and claims about absorption, gain,
  spontaneous emission, ISBT, or spin-resolved accumulation.
- Additional wire geometries, wire SP, bulk SP, or a multi-geometry SP matrix.
- DIIS/Poisson redesign; repository material-database changes; general
  periodic-wire support; or a second physical wire reference fixture. The
  approved fixture-only periodic/free boundary mode is in scope solely for
  the selected De Caro–Tapfer certificate.
