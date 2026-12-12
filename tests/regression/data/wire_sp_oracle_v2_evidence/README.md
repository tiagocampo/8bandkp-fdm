# Canonical wire-SP oracle evidence

This compact bundle is the checked-in copy of the corrected canonical output
(`wire_sp_oracle_v1.json`, SHA-256
`8230bb07150b6a0f5b4b8b372f3b79ed6ca53d121b70928cb9ded72fe582028a`). It is
canonical `wire-sp-oracle-v2` evidence for the 11², 21², and 31² grids and is
accepted by the strict reader with `require_converged=True`.

The dense and sparse independent wire builders now use the canonical bulk
substitution `+2j*g3*cross` inside the R bracket (the final mixed term is
`-2i*sqrt(3)`). The focused regression test checks this sign against the
known centered-derivative stencil and checks dense/sparse equality; it does
not compare one implementation against the other as its oracle.

The files under `checkpoint/` are immutable evidence snapshots, not resumable
checkpoints: each has schema `wire-sp-evidence-checkpoint-snapshot-v1`,
`evidence_only=true`, and `resumable=false`. They contain no potential
history, completed-fragment manifest, or NPZ arrays, so a clean checkout
cannot accidentally feed them to the runtime resume loader.

`MANIFEST.json` records solver/mixer/backend identity, the corrected checked-in
dense preflight identity, source hashes bound to HEAD `b68f7d7b`, final
snapshot hashes, and compact ordered hashes for the final per-k runtime
fragments. The ordered fragment digest is computed by iterating filenames
lexicographically and hashing `filename + NUL + raw SHA-256 digest`; the
approximately 740 MB raw NPZ fragments remain temporary under the recorded
`/tmp` source path and are not duplicated in Git because the canonical JSON
contains the required physical fields. `SHA256SUMS` verifies every tracked
artifact in this bundle and the checked-in dense preflight record.

The corrected canonical run used eight isolated workers with one math thread
per worker for both fixed-point and final-spectrum stages. Final-stage peak
RSS was 176,091,136 bytes (11²), 386,441,216 bytes (21²), and 798,322,688
bytes (31²); wall times were 34.88 s, 103.15 s, and 249.44 s respectively.
The corrected result converged in one fixed-point iteration with potential
changes below 2.64e-18 eV.

The checked-in preflight was regenerated rather than hash-only rewritten: its
physical grid rows have the new projection hash recorded in the manifest.
Existing production candidate-preflight CSV sources remain unchanged and are
explicitly not consumed by the independent oracle.
