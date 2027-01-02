# BdG field and orbital controls

This review covers tests 148 and 161 at `e966375`. Neither establishes a
Majorana phase. The controls below leave the acceptance criteria unchanged.

## What the field estimates measure (baseline 905686d)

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

## Orbital check at 905686d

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

## Corrected wire coupling

For exp(+ikz) and electron charge −e, use A_z = Bx (y − y₀) and
K = kz + 2π e Bx (y − y₀) 10⁻²⁰ / h in Å⁻¹ (tesla, Å, SI e and h).
The midpoint y₀ of the grid extent sets the zero of A for fixed, real
pairing in a symmetric section. An asymmetric contact may require a
different phase profile. Changing the origin of A alone with fixed
pairing can change the spectrum. Only Bx has orbital coupling here.

`ZB8bandGeneralized` substitutes local K² in Q, T and A and K in PZ.
S uses the anticommutator of K with the material-weighted derivative,
multiplying each entry by (Kᵢ + Kⱼ)/2. The hole block is −H₀(−kz,B)*.
There is no additional transverse link phase.

At g = 0, `test_bdg_phs.pf` reconstructs the zero-field polynomial from
three momenta and checks both sectors at ±5.6 T and zero in GaAs and
across a GaAs/InAs interface. The largest absolute error was below
5.34e−11 eV. The previous uniform GaAs implementation missed the Kane
term by 3.64 meV. Full ZHEEV at kz = 0 now gives a gap of 65.633 µeV
at 5.6 T, μ = 649.2 meV, versus 97.292 µeV previously. On the same
five-field grid, the sampled minima remain at 5.25 and 5.75 T
(58.264 and 5.735 µeV, respectively). Neither establishes a transition.

## Why tests 150 and 161 miss half suppression

The 2.8 T rule originated at `782ac03` with μ = 660.1 meV and diagonal
conduction shifts ±g μ_B |B|. Commit `d5812bf` retained it at μ = 649.2 meV.
With the orbital correction (`c3dc4f5`), the [five-field control](../../HANDOFF.md#fixed-kz-diagnostic--31-december-2026)
gives G(2.8 T) = 2439.310 µeV, **58.340 µeV above** G(0)/2.

For each field at kz = 0, diagonalize just the leading 1352 × 1352
electron block of the [reference matrix](../../tests/regression/wire_bdg_gap_reference.f90)
with ZHEEV (lower triangle). Add μ back. Exactly two levels lie within
5 meV of μ. With their mean c and separation s, the isolated doublet
predicts `G = |2 sqrt((c − μ)² + Δ²) − s|` at fixed Δ = 200 µeV.
At 2.8 T, c rises by 45.743 µeV from 646.827111 meV and s is 2231.461 µeV
versus 2431.120 µeV for bare spin. Holding c at its zero-field value and
using bare spin gives 2331.486 µeV. Updating c alone gives 2240.329 µeV.
Updating both gives 2439.988 µeV and predicts 48.768% suppression.

Even allowing for pairing outside the doublet, half suppression would
require a level with |E| ≤ G(0)/4 = 1190.485 µeV. Both electron levels
are below μ by at least 1211.415 µeV. Their holes lie equally far above,
so pairing within this subspace cannot narrow that interval. The nearest
remaining normal level is q = 704.371 meV from μ. The pairing matrix is
Δ times a signed permutation, so eliminating the remaining states by a
Schur complement shifts the projected operator by at most
`Δ² / (q − Δ − |E|)` < 0.057 µeV there. This excludes the required level.

Without fitting, the doublet estimate misses all five full gaps by at
most 0.731 µeV and the [two offset slices](../../tests/regression/data/wire_inas_gaas_bdg_topological_2d_phase.dat)
at 0 and 5 T by less than 0.743 µeV. Both calculations share the normal
Hamiltonian. As in the separate 6 T controls for tests 166 and 167,
this checks the prediction within the model. It leaves the historical
criteria and the 1e−8 eV FEAST versus dense tolerance unchanged.

### Reproduce the normal-block prediction

From the repository root with pFUnit and `BUILD_TESTING=ON` configured,
run the [manual probe](../../tests/regression/wire_bdg_doublet.f90).

```bash
cmake --build build --target wire_bdg_doublet
exe=$PWD/build/tests/wire_bdg_doublet
work=$(mktemp -d)
cp tests/regression/configs/wire_inas_gaas_bdg_topological.toml "$work/input.toml"
(cd "$work" && OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 "$exe")
```

The five rows give Bx in tesla, energies in eV and suppression relative
to the predicted zero-field gap in percent. Changing only μ to 0.6491 eV
must trigger the input guard. The probe shares the Hamiltonian builder
and uses only normal eigenvalues. It adds no CTest verdict.

For the nearest normal electron at zero field, with energy ε relative
to μ, the normalized trial vector ψ gives
`G(0)/4 ≤ ‖H_BdG ψ‖/2 = sqrt(ε² + Δ²)/2`. This supplies a conservative
cutoff of 1190.651 µeV without using a measured gap. At 2.8 T, subtract
the cutoff and the Schur correction from the nearest normal distance.
The positive margin of 20.707 µeV excludes half suppression at kz = 0.

## Tests 166 and 167 at 6 T

The [21 × 21 InAs wire](../../tests/regression/configs/topology_rashba_phase.toml)
has kz = 0, g = 2 and Δ = 200 µeV. The [verifier](../../tests/integration/verify_rashba_detuning.py)
uses the rounded zero-field center of 0.636095 eV for its original prediction.
The negative control updates only the center and retains the bare splitting.
The third prediction uses the same 6 T normal doublet for both μ values.

Run this Python 3 calculation in a shell. Inputs are in eV. The two normal
levels and both full gaps (twice the smallest absolute BdG energy) come
from the [orbital ZHEEV checks](../../HANDOFF.md#orbital-regression-review--1-january-2027)
with 3528 and 7056 states respectively.

```bash
python3 - <<'PY'
from math import hypot

lo, hi = 0.6360936357042576, 0.6365197263405948
center = (lo + hi) / 2
bare = 2 * 5.7883818012e-5 * 6
models = [("original", 0.636095, bare), ("center only", center, bare),
          ("both", center, hi - lo)]
print("mu_eV model predicted_u_eV signed_error_u_eV")
for mu, gap in [(0.636095, 0.00015390705692559854), (0.637928, 0.002840691945218487)]:
    for name, c, s in models:
        predicted = abs(2 * hypot(c - mu, 0.0002) - s)
        print(f"{mu:.6f} {name:12} {1e6*predicted:.3f} {1e6*(predicted-gap):+.3f}")
PY
```

The original errors are +140.699 and +152.460 µeV. Updating only the
center gives −41.740 and −268.082 µeV. Only the joint prediction falls
within 10 µeV for both cases (+2.442 and +0.433 µeV). Neither gap enters
the prediction. The normal and BdG spectra share a Hamiltonian builder.
This arithmetic checks the approximation at one momentum. Both CTest
failures and the aligned gap bounds of 0.05–2.0 meV remain unchanged.

## Discriminating checks

1. Compare the wire curve and map at identical μ = 649.2 meV using the
   [existing five-field control](../../tests/regression/wire_bdg_gap_reference.md).
   Retain both offset slices and the well as separate controls.
2. Test 148 samples only kz = 0 at 5.6 T. Broadening of 100 µeV merges
   the historical pair at ±48.646 µeV into a central peak. After the orbital
   fix (`c3dc4f5`), the [dense control](../../tests/regression/wire_bdg_gap_reference.md)
   gives a full gap of 65.6333 µeV at μ = 649.2 meV. For a = 32.8166 µeV,
   the pair contributes `2η / (π(a² + η²))` at zero, or 5747.26 of the
   measured 5750.51 eV⁻¹ (99.944%) summed over the cross section. For
   η = 10 µeV, the same two Lorentzians alone predict 5409.15 eV⁻¹ at
   zero versus 32553.15 eV⁻¹ at ±a. This is an analytic estimate, not a
   second solver run. The 200 µeV sampling misses ±a. A single cross section
   cannot measure end localization. [Lee et al., Fig. 2](https://arxiv.org/pdf/1302.2611)
   observed a trivial Andreev crossing in a different device. Require a
   bulk gap across momenta, a full class-D invariant at both invariant
   momenta ([Lutchyn et al., Eq. 7](https://arxiv.org/pdf/1008.0629))
   and independent finite-wire end localization for a Majorana claim.

### Reproduce the two-pole resolution control for 148

Run `python3 tests/regression/wire_bdg_pair_resolution.py` from the
repository root (Python 3.10+, standard library). The script includes
the ZHEEV gap and all 11 PARDISO section samples from `bdg_ldos.dat`
for the orbital correction above. It needs no solver or recovery files.

For equal unit weights at ±a and Lorentzian half-width η, the sum L
has `L″(0) = 4η(3a² − η²) / [π(a² + η²)³]`. The only possible nonzero
stationary points satisfy `E² = 2a sqrt(a² + η²) − (a² + η²)`. Thus
two maxima exist exactly when η < √3 a = 56.840072 µeV. At equality
the single maximum has zero curvature. At 100 µeV the pair merges.
The negative control at 10 µeV splits, yet the original 200 µeV grid
still selects zero as the highest sample in both cases.

At 100 µeV the measured trace minus the pair ranges from 3.2476 to
3.7877 eV⁻¹ across the grid. This checks a positive remainder only.
The retained dense summary omits the other eigenvalues, precluding a
full spectral sum. The threshold applies to the isolated symmetric
pair, with no implication for unequal local weights or topology.
