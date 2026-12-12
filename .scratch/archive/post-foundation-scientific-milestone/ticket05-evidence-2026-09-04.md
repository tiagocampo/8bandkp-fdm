# Ticket05 reduced-scope evidence

Status: `resolved-with-limitation` (accepted scope amendment, 2026-09-04)

This record closes ticket05 without another simulation. It covers the five
valid completed children under
`/tmp/ticket05-canonical-threaded-final-20260903`:

- DENSE: `run_dense/grid_11`, `run_dense/grid_21`
- FEAST: `run_feast/grid_11`, `run_feast/grid_21`, `run_feast/grid_31`

The partial `run_dense/grid_31` directory has no `.complete` marker and is not
evidence. Because DENSE31 did not complete, no six-run/top-level certificate
promotion is asserted.

## Provenance

- Repository commit: `22e2e629d9a6b24761b152f344ea10d7c1c6fc66`
- Source fingerprint in all five bindings:
  `db926aa7ad911d441c6e0b5001039c411921eaa30f006fc238c230e2f2e366d0`
- Executable: `/data/8bandkp-fdm/build-mkl-threaded-final2/src/bandStructure`
- Executable SHA-256:
  `99ee93edf01b1fdbf656ea1a4c7ccac9c5ec7937690ab89dc0ba851c47743b49`
- Corrected oracle (artifact copy):
  `/tmp/ticket05-canonical-threaded-final-20260903/oracle/wire_sp_oracle_v1.json`
- Corrected oracle SHA-256:
  `8230bb07150b6a0f5b4b8b372f3b79ed6ca53d121b70928cb9ded72fe582028a`
- Preflight SHA-256 in all five bindings:
  `f9f2fe25a34f885f91a21f4c004bb00dc24e4933e18b541befb8390d2ad1a7f7`
- Binding schema: `wire-sp-run-binding-v1`; verifier marker:
  `wire-sp-fixed-point-certificate-v1`

## Checks

The existing outputs were read and validated by the current verifier helpers;
no executable was launched during this closeout.

| check | result |
| --- | --- |
| DENSE/FEAST potential max absolute difference, 11² | `7.321615276582516e-30 eV` |
| DENSE/FEAST potential max absolute difference, 21² | `1.023758275311036e-18 eV` |
| DENSE/FEAST lowest selected CB difference, 11² / 21² | `4.440892098500626e-15` / `2.4424906541753444e-15 eV` |
| DENSE/FEAST line-charge difference, 11² / 21² | `1.3103112905882334e-21` / `1.175792164163172e-10 cm^-1` |
| FEAST + corrected oracle potential relative error, 11² / 21² / 31² | `5.503801154131467e-09` / `1.5095110692646884e-09` / `6.701762385488045e-10` |
| FEAST + corrected oracle lowest selected CB relative error, 11² / 21² / 31² | `1.419063522214033e-08` / `1.4131146011422424e-08` / `1.4121931047177203e-08` |
| FEAST line-charge neutrality, 11² / 21² / 31² | pass (`< 1e6 cm^-1`) |

All five completed children report converged SC profiles, complete selected
states, zero edge potential, and a valid signed-`k_z` identity file. The
reduced scope therefore records DENSE/FEAST parity at 11² and 21² plus the
FEAST/oracle 11² → 21² → 31² ladder. It does not infer DENSE31 from FEAST.

## Completion-marker hashes

Each `.complete` marker is content-identical to its adjacent `run_binding.json`
for these retained children. The hashes below are both the marker and binding
SHA-256, and the binding embeds the six required output-file hashes.

| retained run path | `.complete` = `run_binding.json` SHA-256 |
| --- | --- |
| `/tmp/ticket05-canonical-threaded-final-20260903/run_dense/grid_11` | `11e78666ce4e2b32e25a5f2445fa64f4e0f601a7c7345efb5d9270138169af2b` |
| `/tmp/ticket05-canonical-threaded-final-20260903/run_dense/grid_21` | `bf03e2f15478cfe572ebd68422d3fc20291739c1b81d1db331793470f5ca6226` |
| `/tmp/ticket05-canonical-threaded-final-20260903/run_feast/grid_11` | `8a01f601b62fd7692cd4286c48913a93ac20fbf5c06030c915f5b86d40b65e8b` |
| `/tmp/ticket05-canonical-threaded-final-20260903/run_feast/grid_21` | `43c444f658caa1f3892cf4f0094d55bf101326efa6572419559990cf2e63914e` |
| `/tmp/ticket05-canonical-threaded-final-20260903/run_feast/grid_31` | `2f2eceeb864f5f2f8eb9824d72c3ea49aa5167d3fe8fb226bf7e6e732d02425b` |

The checked-in oracle source
`tests/regression/data/wire_sp_oracle_v2_evidence/wire_sp_oracle_v1.json`
has the same SHA-256 as the retained artifact copy. No final six-run summary
exists because the verifier correctly stopped short of promotion when DENSE31
was incomplete.
