# Real-simulation checklist

Use this checklist when the question is whether the user-facing simulation
works, not merely whether a unit test or CTest wrapper passes. It is a small
direct-run matrix: stage a checked-in configuration in a temporary directory,
run the executable, inspect the generated files, and record one
mode-appropriate physical sanity check. The finite-kx certificate verifier is
the explicit exception: its `--artifact-dir` is persistent so its complete
dense, FEAST, oracle, and expected-rejection evidence survives the run.

## Run pattern

Run from the repository root after building:

```bash
repo=$PWD
work=$(mktemp -d /tmp/8bandkp-real.XXXXXX)
install -m 0644 "$repo/tests/regression/configs/bulk_gaas_kx.toml" "$work/input.toml"
(cd "$work" && OMP_NUM_THREADS=4 "$repo/build/src/bandStructure")
sed -n '1,5p' "$work/output/eigenvalues.dat"
```

Use the same pattern for every row below. Keep the staged `input.toml` and
`output/` outside the repository so a real run cannot become a personal
fixture or overwrite another run.

## Minimum direct-run matrix

| Physics path | Checked-in starting config | Executable | Evidence to inspect |
|---|---|---|---|
| Bulk dispersion | `bulk_gaas_kx.toml` | `bandStructure` | finite dispersion; at `k=0`, GaAs has the expected positive gap and spin degeneracies |
| Quantum-well subbands | `qw_gaas_algaas.toml` | `bandStructure` | confined subbands, `potential_profile.dat`, and stable ordering at `k=0` |
| Wire dense/sparse parity | `wire_gaas_dense_sparse_dense.toml` and `wire_gaas_dense_sparse_sparse.toml` | `bandStructure` | same requested eigenvalues at the same `k` points; record `DENSE` versus `FEAST` |
| Landau levels | `landau_bulk_GaAs.toml` or `landau_InAs.toml` | `bandStructure` | finite levels with the expected magnetic-field dependence and degeneracy pattern |
| g-factor | `gfactor_bulk_gaas_cb.toml`, `gfactor_qw_gaas_algaas_20nm_81.toml`, `wire_gaas_k0_complete.toml` | `gfactorCalculation` | `gfactor.dat` plus a certified `gfactor_certificate.dat`; identify the target by band character |
| Optical absorption/gain/exciton | `qw_gaas_algaas_optics_full.toml` | `opticalProperties` | finite TE/TM spectra, gain when enabled, and positive exciton binding energy in `exciton.dat` |
| Finite-kx optical certificate | `optical_transition_certificate.toml` | `opticalProperties` | exactly four raw-M transition rows per kx with the checked column/units header, ordinary-dkx `I_TE`, and `optical_certificate.dat`; keep the selected four-channel table separate from complete TRK evidence and retain the verifier's persistent dense/FEAST/oracle/rejection artifact directory; the canonical checked-in snapshot is `docs/lecture/evidence/qw-optical-certificate-artifacts/` with `SHA256SUMS` |
| Strain | `bulk_gaas_strained.toml`, `qw_ingaas_algaas_strained_optics.toml`, `wire_inas_gaas_strain_k0.toml` | `bandStructure` or `opticalProperties` | finite strain outputs, expected band-edge response, and `strain.dat` for wire runs |
| Self-consistent QW | `sc_gaas_alas_qw.toml` | `bandStructure` | `sc_summary.dat`: `converged = T` and `|dPhi| < tolerance`; inspect the final profile and Fermi level |
| Spectral/topological path | `topology_spectral_bulk.toml`, `topology_spectral_qw.toml`, `topology_spectral_wire.toml` | `topologicalAnalysis` | finite `spectral_function.dat`; the number of states inside an ENERGY window may vary with `k` |

The exact reference values belong in the relevant benchmark or lecture. This
checklist records what must be observed in a live run, rather than freezing
machine-dependent runtimes or a stale test count.

## Solver interpretation

`method` selects the backend (`DENSE` or `FEAST`); `mode` selects the spectrum
(`FULL`, `INDEX`, or `ENERGY`). These are independent axes. A dense-versus-
sparse comparison is meaningful only when the physical matrix, requested
states, energy window, and `k` point are the same.

For FEAST `ENERGY`, a count can vary with `k`. A consumer using `nev = 0`
accepts all states inside `[emin, emax]`. A consumer selecting named wire
bands or optical transitions may require an exact, complete selection and must
reject an incomplete or mismatched result with the window and returned count.
Increase `m0` or narrow the window when FEAST reaches its subspace limit; never
interpret zero-filled or partial output as a certified spectrum.

For the wire g-factor, the Löwdin response needs the full complement of the
selected doublet. Use `wire_gaas_k0_complete.toml` for the success case.
`wire_inas_gfactor.toml` is a near-gap FEAST benchmark. Its partial window can
exercise the certificate rejection. For the same InAs geometry, a staged
DENSE FULL run and a staged FEAST ENERGY run covering the full spectrum
certified the same doublet in Γ. [InAs comparison](../recovery/forensics/2026-12-04-wire-bond-rank/native-inas-gfactor.74vSGf0d/comparison.json)

## Self-consistency interpretation

An SC executable can return a best-available profile after the iteration cap.
That is diagnostic output, not convergence. QW runs expose the authoritative
status in `output/sc_summary.dat`; wire runs currently report it in stdout.
The checked-in `sc_wire_gaas.toml` is a useful wire smoke path but its current
20-iteration cap can be reached before convergence for the observed setup. Use
a temporary copy with a larger cap when the goal is a converged physical
profile, and report the cap and final `|dPhi|`.

The wire optics config `wire_gaas_optical_window.toml` is also an intentional
rejection fixture when its ENERGY window and requested selection disagree. A
clear certification failure is the expected result; validate the wire optics
path with a complete-spectrum configuration or a window/m0 pair that covers
the requested transitions.

## What to record

For each direct run, record:

1. executable and checked-in config;
2. confinement, backend, selection mode, grid, and `k` sweep;
3. output files actually produced;
4. the physical sanity check and its value or pass condition;
5. warnings, intentional rejections, and convergence status.

This record distinguishes a working simulation from a passing harness and makes
the next failure reproducible.
