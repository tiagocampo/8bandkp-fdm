import tempfile
import unittest
from pathlib import Path
from tests.integration.full_wire_gap_provenance import producer_context, write_manifest, verify_and_stage, verified_resume_environment


class ProvenanceTest(unittest.TestCase):
    def test_pins_staging_and_mismatch_rejection(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            exe, config, snapshot, manifest, staged = [root / n for n in ("exe", "config", "snapshot", "manifest", "staged")]
            exe.write_bytes(b"trusted producer")
            config.write_bytes(b"fixed input")
            snapshot.write_bytes(b"exact completed snapshot")
            context = producer_context(exe, config, ["100", ".2"], {"OMP_NUM_THREADS": "2"}, "native-test-ABI")
            pin = write_manifest(manifest, context, snapshot)
            with self.assertRaises(ValueError):
                verify_and_stage(manifest, "", context, snapshot, staged)
            changed = dict(context, native_abi="different")
            with self.assertRaises(ValueError):
                verify_and_stage(manifest, pin, changed, snapshot, staged)
            self.assertFalse(staged.exists())
            resume = verified_resume_environment(manifest, pin, context, snapshot, staged)
            identity = resume["FULL_WIRE_GAP_RESUME_ID"]
            self.assertEqual(resume["FULL_WIRE_GAP_RESUME"], str(staged.resolve()))
            self.assertEqual(len(identity), 64)
            self.assertEqual(staged.stat().st_mode & 0o777, 0o600)
            self.assertEqual(staged.read_bytes(), snapshot.read_bytes())
            snapshot.write_bytes(b"tampered after verified staging")
            self.assertEqual(staged.read_bytes(), b"exact completed snapshot")
            with self.assertRaises(FileExistsError):
                verify_and_stage(manifest, pin, context, snapshot, staged)
            self.assertEqual(staged.read_bytes(), b"exact completed snapshot")
            rejected = root / "rejected"
            with self.assertRaises(ValueError):
                verify_and_stage(manifest, pin, context, snapshot, rejected)
            self.assertFalse(rejected.exists())
            manifest.write_bytes(manifest.read_bytes() + b" ")
            with self.assertRaises(ValueError):
                verify_and_stage(manifest, pin, context, snapshot, rejected)
            config.write_bytes(b"different input")
            self.assertNotEqual(context, producer_context(exe, config, ["100", ".2"], {"OMP_NUM_THREADS": "2"}, "native-test-ABI"))


    def test_cell_resume_uses_payload_identity_after_authentication(self):
        from tests.integration.full_wire_gap_provenance import context_identity, verified_cell_resume_environment
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            producer = {"native_abi": "gfortran-little-i32-real64-complex128", "fixture": True}
            identity = context_identity(producer)
            context = dict(kind="completed-bloch-cells-v1", producer_context=producer,
                           payload_identity=identity, point_manifest_sha256="a" * 64,
                           anchor_manifest_sha256=None)
            payload = root / "cells"
            # Trusted fixture tests handoff only; the full native reader owns
            # layout/record validation. A header never authenticates a file.
            payload.write_bytes(b"8BKP_GAP_CELLS_V1" + identity.encode() + b"fixture")
            manifest = root / "manifest"
            pin = write_manifest(manifest, context, payload)
            staged = root / "staged"
            env = verified_cell_resume_environment(manifest, pin, context, payload, staged)
            self.assertEqual(env["FULL_WIRE_GAP_CELLS_ID"], identity)
            self.assertNotEqual(identity, context_identity(context))
            self.assertEqual(env["FULL_WIRE_GAP_CELLS"], str(staged.resolve()))
            self.assertEqual(staged.read_bytes(), payload.read_bytes())
            with self.assertRaises(FileExistsError):
                verified_cell_resume_environment(manifest, pin, context, payload, staged)
            self.assertEqual(staged.read_bytes(), payload.read_bytes())
            for changed in (dict(context, payload_identity="0" * 64),
                            dict(context, kind="other"),
                            dict(context, point_manifest_sha256="bad")):
                target = root / "rejected"
                with self.assertRaises(ValueError):
                    verified_cell_resume_environment(manifest, pin, changed, payload, target)
                self.assertFalse(target.exists())
            with self.assertRaises(ValueError):
                verified_cell_resume_environment(manifest, "0" * 64, context, payload, root / "badpin")
            self.assertFalse((root / "badpin").exists())
            # Even an authenticated producer file must agree with its pinned
            # nested identity. A failed post-auth check removes only our copy.
            payload.write_bytes(b"8BKP_GAP_CELLS_V1" + b"b" * 64)
            badmanifest = root / "badmanifest"
            badpin = write_manifest(badmanifest, context, payload)
            with self.assertRaises(ValueError):
                verified_cell_resume_environment(badmanifest, badpin, context, payload, root / "badheader")
            self.assertFalse((root / "badheader").exists())


if __name__ == "__main__":
    unittest.main()
