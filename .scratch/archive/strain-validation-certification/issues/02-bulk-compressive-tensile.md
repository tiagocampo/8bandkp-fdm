Type: task
Status: resolved
Parent: ../map.md
Blocked by: 01

## Question

Can the homogeneous bulk strain route be certified for both mismatch signs?

Close the InAs-on-GaAs compressive and GaAs-on-InP tensile rows against the
analytical Bir–Pikus shifts and kdotpy, including HH, LH/SO-mixed, SO, and CB
responses. Verify the strain sign convention, the additive strained-minus-
unstrained relation, Kramers degeneracy, and the common energy-reference
policy. Persist both rows in the machine-readable result artifact; a test
definition containing a tensile case without a recorded result is not
accepted evidence.

Do not change material parameters or formulas. If a mismatch is due to a
reference convention, record the mapping and compare shifts rather than
patching the Hamiltonian.

## Answer

Yes. The homogeneous bulk route is certified for both required mismatch
signs. The validator now records matched unstrained/strained spectra, the
analytical [001] Bir–Pikus reference, scalar shifts, physical branch identity,
Kramers checks, and the common energy-reference offset in
`validation/strain/results/strain_bandedge.json`.

| Fixture | Mismatch | Max analytical/cross-code shift delta | Kramers delta | Common offset | State order |
|---|---:|---:|---:|---:|---|
| InAs on GaAs | -6.6859% compressive | 0.000461 meV | 0 | 0 meV | LHSO-low, LHSO-high, HH, CB |
| GaAs on InP | +3.8111% tensile | 0.002409 meV | 0 | 0 meV | LHSO-low, HH, LHSO-high, CB |

Both rows pass the 1 meV shift gate against the analytical reference and
kdotpy. The scalar `delta_ESO` response is retained in each analytical row;
the LH/SO mixed branches are compared by their analytical subspace identity,
not by an unqualified sorted-band claim. The compressive/tensile sign and HH
ordering gates pass, and the absolute spectra are retained as provenance while
matched strained-minus-unstrained shifts remain the acceptance observable.

Verification passed with:

- `validation/kdotpy_env/bin/python validation/strain/test_strain_bandedge.py`
- `python3 tests/integration/verify_strain_rung5_bulk.py build /data/8bandkp-fdm`

No material parameters, Bir–Pikus formulas, basis ordering, or strain-table
logic changed. Missing, incomplete, non-finite, or skipped Fortran spectra now
fail the cross-code validator explicitly.
