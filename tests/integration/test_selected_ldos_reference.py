"""Check original model identity, independent resolvent orientation, and rejection."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
import numpy as np

from selected_ldos_reference import read_blocks, diagonal_resolvent, contact_reference, check_contact_reference, check_lattice_reference

FIXTURE = Path(__file__).resolve().parents[1] / "regression/data/selected_ldos_original_blocks.json"
DATA = json.loads(FIXTURE.read_text())


def matrices():
    arrays = (np.asarray(DATA[name]) for name in ("onsite", "hopping"))
    return tuple(x[:, :, 0] + 1j * x[:, :, 1] for x in arrays)


def text_blocks(a, t):
    lines = [f"{key} = {DATA[key]}" for key in
             ("schema", "block_dimension", "sites", "selected_field_T", "pitch_A", "eta_eV")]
    lines += [f"{label} {i+1} {j+1} {v.real:.17e} {v.imag:.17e}"
              for label, mat in (("A", a), ("T", t))
              for i, row in enumerate(mat) for j, v in enumerate(row)]
    return "\n".join(lines) + "\n"


class ReferenceTests(unittest.TestCase):
    def test_original_identity_and_rejection(self):
        self.assertEqual(hashlib.sha256(FIXTURE.read_bytes()).hexdigest(),
                         "e4c42e90c3df032d21009700651e1c4788d59f85a52437b7b5149354f92e313a")
        self.assertEqual(DATA["source_snapshot_sha256"],
                         "582de48664b12567505ab777456b7f51b8c20026e9afbc6de3645290886833a7")
        self.assertEqual(DATA["model_scope"], "immutable-original-2026-10-09")
        a, t = matrices()
        ref = contact_reference(a, t)
        ratio = ref["center_zero"] / min(ref["left_zero"], ref["right_zero"])
        lo, hi = DATA["certified_center_min_end_ratio"]
        self.assertGreaterEqual(lo, 1e-4)
        self.assertTrue(lo < .0041628296 < hi)  # historical reference stays with its own blocks
        self.assertTrue(lo < ratio < hi)
        self.assertFalse(DATA["positive_majorana_certificate"])

    def test_dense_resolvent_complex_hopping(self):
        # Complex nonsymmetric hopping distinguishes T from T† and orientation.
        rng = np.random.default_rng(10411)
        a = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
        a = (a + a.conj().T) / 2
        t = .1 * (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
        h = np.kron(np.eye(5), a)
        for j in range(4):
            h[j*3:(j+1)*3, (j+1)*3:(j+2)*3] = t
            h[(j+1)*3:(j+2)*3, j*3:(j+1)*3] = t.conj().T
        direct = np.linalg.inv((.13 + .07j) * np.eye(15) - h)
        recursive = diagonal_resolvent(a, t, 5, energy=.13, eta=.07)
        self.assertLess(np.max(abs(recursive - np.array(
            [direct[j*3:(j+1)*3, j*3:(j+1)*3] for j in range(5)]))), 1e-12)

    def test_blocks_roundtrip_and_mutations(self):
        a, t = matrices()
        text = text_blocks(a, t)
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "blocks.dat"
            p.write_text(text)
            _, aa, tt = read_blocks(p)
            np.testing.assert_array_equal(a, aa)
            np.testing.assert_array_equal(t, tt)
            lines = text.splitlines()
            mutated = ["\n".join(lines[:-1]), text + lines[-1] + "\n",
                       text.replace("sites = 400", "sites = 399"),
                       text.replace("selected_field_T = 0.631", "selected_field_T = 0.632"),
                       text.replace("eta_eV = 1e-06", "eta_eV = 1e-05"),
                       text.replace("A 1 1", "X 1 1"),
                       text.replace(lines[6], "A 1 1 nan 0"),
                       text + "sites = 400\n"]
            for bad in mutated:
                p.write_text(bad)
                with self.assertRaises(AssertionError):
                    read_blocks(p)
            with self.assertRaises(FileNotFoundError):
                read_blocks(Path(tmp) / "missing")

    def test_lattice_reference_scope_and_mutations(self):
        a, t = matrices()
        source = FIXTURE.with_name("selected_ldos_original_lattice_reference.dat")
        text = source.read_text()
        values = dict(line.split(" = ", 1) for line in text.splitlines())
        window = np.nextafter(.5 * float(values["gap_upper_eV"]), np.inf)
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "reference.dat"
            p.write_text(text)
            result = check_lattice_reference(p, a, t, window)
            self.assertEqual(result["exact_endpoint_signs"], [-1, 1])
            self.assertFalse(result["original_phs_exact"])
            self.assertFalse(result["physical_certificate"])
            mutations = [text.replace("canonical_reference", "original_class_d"),
                         text.replace("reference_physical_certificate = F", "reference_physical_certificate = T"),
                         text.replace("reference_gap_valid = T", "reference_gap_valid = F"),
                         text.replace("reference_sign_product = -1", "reference_sign_product = 1"),
                         text.replace("reference_status = 0", "reference_status = 1"),
                         text.replace("reference_phs_defect_upper_eV = " + values["reference_phs_defect_upper_eV"],
                                      "reference_phs_defect_upper_eV = 0.0"),
                         text.replace("reference_pf_zero_lower = " + values["reference_pf_zero_lower"],
                                      "reference_pf_zero_lower = 1.0")]
            for bad in mutations:
                p.write_text(bad)
                with self.assertRaises(AssertionError):
                    check_lattice_reference(p, a, t, window)
            p.write_text(text)
            with self.assertRaises(AssertionError):
                check_lattice_reference(p, a, t, window * 2)

    def test_inconsistent_same_block_reference_rejected(self):
        a, t = matrices()
        ref = contact_reference(a, t)
        ref["center_left_ratio"] = ref["center_zero"] / ref["left_zero"]
        ref["center_min_end_ratio"] = ref["center_zero"] / min(ref["left_zero"], ref["right_zero"])
        intervals = {name: (value * .999, value * 1.001) for name, value in ref.items()}
        check_contact_reference(intervals, a, t)
        intervals["center_zero"] = (1., 2.)
        with self.assertRaises(AssertionError):
            check_contact_reference(intervals, a, t)


if __name__ == "__main__":
    unittest.main()
