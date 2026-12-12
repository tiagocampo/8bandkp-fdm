# BdG U13 strict invariant — remaining work

Status: active

Historical body: `../archive/bdg-u13-bloch-pfaffian/`
Parent leftovers: `../../docs/plans/2026-08-23-bdg-majorana-leftovers.md`

## Why this remains open

U13 T1, T2, T3, T5, and T6 are implemented and structurally tested. T4 is not
scientifically closed: the canonical `nk_par=4` probes return `z2=0` with an
S1/S2 sign split, and S2 is still evaluated from slice 1. The live gap reducer
does minimize over every supplied k-stack slice, but the supplied interval and
endpoints are not a physically certified full Brillouin zone: the committed
`nk4` fixture samples `[0.0,0.5557]` Angstrom^-1, not `[-0.001,0.001]`, and the
minimizing k is not recorded in the evidence.

## Required closure

1. Define the wire translation period or continuum compactification and the
   particle-hole-invariant endpoint convention.
2. Build or explicitly justify the periodic/twisted Hamiltonian. A stack of
   open-wire Hamiltonians at arbitrary scalar `kz` is not sufficient evidence.
3. Evaluate S1 and S2 under the same endpoint and reduction convention; never
   turn disagreement into a synthetic topological witness.
4. Preserve the live minimum over every supplied k-stack slice, certify that
   the supplied stack covers the physical BZ with the correct endpoints, and
   record the minimizing k point. If only one reference slice is solved, rename
   the observable to `gap_at_reference_k`.
5. Add an independently known non-flat physical fixture, register the strict
   verifier in CTest, and require nonzero S1=S2 away from closure plus the
   expected sign change across closure.
6. Only then update Lecture 13 from the current three-witness/deferred language
   to a strict four-witness claim.

## Evidence gate

- Unit: endpoint/periodicity, Hermiticity, PHS, n=1 compatibility, S1/S2
  agreement and explicit disagreement rejection.
- Integration: registered strict phase verifier with native `{-1,0,+1}`
  semantics, BZ-minimum gap, provenance fields, and a non-vacuous phase change.
- Physics: analytical Kitaev limit plus one 8-band wire fixture whose transition
  is independently reproduced.
