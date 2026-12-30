# BdG field and orbital controls

This review covers tests 148 and 161 at `e966375`. Neither establishes a
Majorana phase. The controls below leave the acceptance criteria unchanged.

## What the field estimates measure

The [fixtures](../../tests/regression/configs/) use B along x, fixed pairing
and a single momentum at zero. Energies in this table are in meV.

| Fixture | Geometry | μ | Δ | g | Full gap at zero field |
| --- | --- | ---: | ---: | ---: | ---: |
| `topology_dense_qw_bdg.toml` | InAsW well | 57 | 0.5 | 6 | 1.3521 |
| `wire_inas_gaas_bdg_topological.toml` | strained InAs/GaAs wire | 649.2 | 0.2 | 15 | 4.761941 |
| `wire_inas_gaas_bdg_topological_2d.toml` | same wire, two slices | 649.1, 649.3 | 0.2 | 15 | outside refined scan |
| `topology_bdq_spectral_wire.toml` | GaAs wire, Lecture 13.5 | 0 | 1 | 2 | outside spectral check |

[Lutchyn et al., Eq. 1](https://arxiv.org/pdf/1002.4033) use a single
Rashba channel and an axial field. In that limit the positive excitation
at zero momentum is `|sqrt(μ_rel² + Δ²) − |V_Z||`, where μ_rel is measured
from the subband crossing and `|V_Z| = |g| μ_B |B| / 2`.
[Oreg et al., Eqs. 2–3](https://arxiv.org/pdf/1003.1145) use B in energy
units. The code uses tesla and reports twice the smallest absolute
eigenvalue in `src/physics/bdg_observables.f90`. The signed spin operator
in `compute_zeeman_block_8band` includes the half factor.

Using μ_B = 0.057883818012 meV/T, the full-gap slopes in this approximation
are 0.347303 and 0.868257 meV/T. Dividing the first two measured gaps by
these slopes gives 3.89 and 5.48 T. These scales differ by 1.59 T even
before sampling. They are estimates, since the wire field is transverse
and the well is two-dimensional. [Alicea, Sec. III](https://arxiv.org/pdf/0912.2115)
shows why the spin-orbit texture matters for an in-plane field in a well.

The [1 T rule](../adr/0008-bdg-p1-invariants.md) came from field resolution
and the [three-witness design, §3.4](../superpowers/specs/archive/2026-07-05-pr41-completion-design.md)
in `65c02b6`. It lacks a demonstrated common physical scale. Test 161 also
requires a shared interior minimum. Its 5, 5.5 and 6 T map admits only
5.5 T. FEAST and full ZHEEV instead resolve distinct sampled minima at
5.25 and 5.75 T on the finer grid. Both use the same Hamiltonian.

## Orbital check

In `src/apps/main_topology.f90`, the spectral, wire and fixed-kz sweep
paths pass B to `build_bdg_hamiltonian_1d`. At nonzero Bx it applies
`add_peierls_coo` with opposite signs in the two sectors. The dense well
uses `ZB8bandQW` with a spin Zeeman term and no such orbital phase.

**Prediction.** For a normal electron link take the phase
`−e ∫ A·dl / ℏ`, with e positive. In the declared gauge A = (0, 0, Bx y)
a y link has zero phase. A loop along +y, +z, −y, −z has phase
`−2π e Bx Δy Δz / h`. With 5.6 T, Δy = 5 Å and a hypothetical Δz = 10 Å,
the result is −0.00425394885 rad. Use e = 1.602176634e−19 C,
h = 6.62607015e−34 J s and 1 Å = 1e−10 m.
See [Nijholt and Akhmerov, Sec. II](https://arxiv.org/pdf/1509.02675).

**Measured transverse links.** On a 13 × 13 grid with 5 Å spacing,
set `coords(:,85) = (0,0)` and `coords(:,98) = (0,5)` in Å. Initialize
two complex unit entries and call the production routine in
`src/physics/magnetic_field.f90` with rows [98,85] and columns [85,98].
At Bx = 5.6 T the first phase was −0.00212697441 rad and the reverse
was its opposite. Reversing B reversed both phases. Zero field gave zero.

**Inference.** The implemented phase is proportional to
`(y_i − y_j) Δy` and telescopes around a normal loop.
`ZB8bandGeneralized` uses scalar kz and kz² without a y-dependent shift.
The transverse probe did not execute a longitudinal loop. The mismatch
does not quantify the gap error with fixed pairing.

## Discriminating checks

1. Compare the wire curve and map at identical μ = 649.2 meV using the
   [existing five-field control](../../tests/regression/wire_bdg_gap_reference.md).
   Retain both offset slices and the well as separate controls.
2. Test the normal orbital coupling at g = 0 against a scalar dispersion
   with the longitudinal momentum shifted by e Bx y / ℏ in magnitude.
   Check both signs of kz and B before modifying the Hamiltonian.
3. Test 148 samples only kz = 0 at 5.6 T. Broadening of 100 µeV merges
   the pair at ±48.646 µeV into a central peak. A single cross section
   cannot measure end localization. [Lee et al., Fig. 2](https://arxiv.org/pdf/1302.2611)
   observed a trivial Andreev crossing in a different device. Require a
   bulk gap across momenta, a full class-D invariant at both invariant
   momenta ([Lutchyn et al., Eq. 7](https://arxiv.org/pdf/1008.0629))
   and independent finite-wire end localization for a Majorana claim.
