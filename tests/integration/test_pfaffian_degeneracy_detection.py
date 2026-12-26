"""TDD-red/green pin for P2: `lecture_13_topological.py` degeneracy detection.

Pins the four failure modes of the slim Pfaffian `bcrit_pfaffian` extraction
in `scripts/lecture_13_topological.py:section_wire_rung()`:

  1. file absent               -> bcrit_pfaffian is None  (file not found)
  2. file present, empty match -> bcrit_pfaffian is None  (file empty/unmatched)
  3. file saturated at floor   -> bcrit_pfaffian is None  (T6: max > 0 but
                                                          (max-min)/max < tol)
  4. file all-zero entries     -> bcrit_pfaffian is None  (P2: every line is 0;
                                                          pmax == 0 short-
                                                          circuit fix)

Test (4) is the P2 regression: pre-fix, when every |Pf| entry is 0, the
guard `pmax > 0 and (pmax-pmin)/pmax < tol` short-circuits to False, and
the else branch returns `min(pf_mags, key=lambda B: pf_mags[B])` — which
returns the **first** B key in dict insertion order, not a phase boundary.
Post-fix, an explicit `elif pmax == 0` branch sets `bcrit_pfaffian = None`
with the same WARN as the saturated case.

Exercise the diagnostic directly in isolation. Separate tests check that
the lecture ignores stale files and runs the required field scans.
"""
import io
import sys
import tempfile
import tomllib
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest import mock

# Make scripts/ importable
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))

import lecture_13_topological as L13  # noqa: E402
from verify_lecture_13_fields import field_range


def _make_fake_verifier(stdout):
    """Return a _run_verifier stub that yields `stdout` and rc=0."""
    def _stub(_verifier_name, _exe, _config):
        return 0, stdout
    return _stub


_FAKE_1D_STDOUT = (
    "minigap(meV): Bx=0.0:4.762 Bx=2.8:2.332 Bx=5.0:0.423 Bx=5.5:0.020 Bx=6.0:0.444\n"
    "By=0.0 Bx=0.0 mu=0.6601\n"
)


class WireReferenceTest(unittest.TestCase):
    def test_wire_curve_requires_one_complete_bracketed_scan(self):
        valid = _FAKE_1D_STDOUT.splitlines()[0]
        self.assertEqual(L13._extract_bcrit_curve(valid), 5.5)
        for log in (valid.replace("0.444", "0.010"), valid.replace("0.020", "0.423"),
                    valid.replace("4.762", "0.010"), valid.split(" Bx=5")[0],
                    valid + "\n" + valid, valid + " Bx=2.8:0.001",
                    valid.replace("0.020", "-1"), valid.replace("0.020", "nan")):
            with self.subTest(log=log):
                self.assertIsNone(L13._extract_bcrit_curve(log))


    def test_only_complete_bracketed_reference_is_usable(self):
        fields = (0, 1.25, 2.5, 3.75, 5)
        rows = [f"{b} {mu} -1 {gap}" for b, gap in zip(fields, (4, 2, 1, 2, 3))
                for mu in (0.6491, 0.6493)]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "reference.dat"
            path.write_text("\n".join(rows))
            self.assertEqual(L13._wire_reference_minimum(path), 2.5)
            # Keep all ten samples so a row-count check alone cannot pass.
            split_minima = rows.copy()
            split_minima[7] = "3.75 0.6493 -1 0.5"
            for bad in (split_minima, ["0.25 0.6491 -1 4"] + rows[1:],
                        ["0 0.6492 -1 4"] + rows[1:], ["0 0.6491 -1 0"] + rows[1:],
                        rows[:-1], rows + rows[:1], rows[:-1] + ["5 0.6493 -1 nan"],
                        rows[:-1] + ["5 0.6493 -1 0"], rows[:-1] + ["5 0.6493 -1 1"]):
                path.write_text("\n".join(bad))
                with self.assertRaises(ValueError):
                    L13._wire_reference_minimum(path)

    def test_map_and_projection_must_come_from_current_run(self):
        rows = [f"{b} {mu} -1 {gap}" for b, gap in ((5, 4), (5.5, 1), (6, 3))
                for mu in (0.6491, 0.6493)]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "output").mkdir()
            (root / "output/z2_phase_diagram.dat").write_text("\n".join(rows))
            (root / "output/wire_slim_pfaffian_witness.dat").write_text(
                "B=5 |Pf|=2\nB=5.5 |Pf|=1\nB=6 |Pf|=3\n")

            def produce_map(cmd, *, cwd, **kwargs):
                self.assertNotEqual(cwd, root)
                cfg = tomllib.loads((cwd / "input.toml").read_text())["topology"]
                self.assertEqual([cfg["gap_sweep_" + key] for key in ("B_min", "B_max", "nB")],
                                 [5, 6, 3])
                (cwd / "output/z2_phase_diagram.dat").write_text("\n".join(rows))

            with mock.patch.object(L13, "REPO", root), redirect_stdout(io.StringIO()), \
                    mock.patch.object(L13, "_run_verifier", _make_fake_verifier(_FAKE_1D_STDOUT)), \
                    mock.patch.object(L13.subprocess, "run") as runner:
                self.assertEqual(L13.section_wire_rung("unused"), (False, (5.5, None, None)))
                runner.side_effect = produce_map
                self.assertEqual(L13.section_wire_rung("unused"), (True, (5.5, 5.5, None)))


class LectureExitTest(unittest.TestCase):
    def test_exit_requires_successful_sections_and_reconciliation(self):
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            build = Path(tmp)
            (build / "src").mkdir()
            (build / "src" / "topologicalAnalysis").touch(mode=0o755)
            with mock.patch.object(sys, "argv", ["lecture", "--build-dir", tmp]), \
                 mock.patch.object(L13, "_run_verifier") as runner:
                self.assertEqual(L13.main(), 1)
                runner.assert_not_called()
            (build / "tests").mkdir()
            (build / "tests" / "test_kitaev_majorana").touch(mode=0o755)
            for qw, wire, observables_ok, verdict, expected in (
                (2.8, 2.8, True, "PASS", 0),
                (2.8, 2.8, False, "PASS", 1),
                (2.8, 2.8, True, "FAIL", 1),
                (None, 2.8, True, None, 1),
                (2.8, None, True, None, 1),
            ):
                render = mock.Mock(return_value=(0, verdict))
                with self.subTest(qw=qw, wire=wire, observables=observables_ok, verdict=verdict), \
                     mock.patch.object(sys, "argv", ["lecture", "--build-dir", tmp]), \
                     mock.patch.multiple(
                         L13,
                         section_theory=lambda: (True, None),
                         section_kitaev_harness=lambda _: (True, None),
                         section_dense_qw_rung=lambda _: (True, qw),
                         section_wire_rung=lambda _: (True, (wire, 2.8, None)),
                         section_observables=lambda _: (observables_ok, None),
                         render_reconciliation_table=render,
                     ):
                    self.assertEqual(L13.main(), expected)
                    self.assertEqual(render.call_count, int(verdict is not None))


class ReconciliationTest(unittest.TestCase):
    def test_field_log_contract(self):
        log = """  BCRIT wire_curve 2.800
  BCRIT wire_2d 3.800
  BCRIT wire_pfaffian unavailable (local projection only)
  BCRIT qw_dense 3.000"""
        self.assertEqual(field_range(log), 1)
        for bound in ("0.499", "6.001"):
            uniform = log.replace("2.800", bound).replace("3.800", bound).replace("3.000", bound)
            with self.assertRaises(ValueError):
                field_range(uniform)
        for token in ("", "NaN", "inf", "2+1", "3.801", "3.0 extra"):
            with self.subTest(token=token), self.assertRaises(ValueError):
                field_range(log.replace("3.800", token))
        for bad in (log.replace("unavailable", "2.9"), log + "\nBCRIT qw_dense 3.000",
                    log.splitlines()[0], log.replace("2.800", "0.499")):
            with self.assertRaises(ValueError):
                field_range(bad)

    def test_table_requires_fields_in_range_even_with_zero_spread(self):
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            path = Path(tmp) / "table.png"
            for field, status in ((0.499, "FAIL"), (0.5, "PASS"), (6, "PASS"), (6.001, "FAIL")):
                with self.subTest(field=field):
                    wire = (field, field, None)
                    self.assertEqual(L13.render_reconciliation_table(field, wire, path), (0, status))

    def test_projection_cannot_replace_a_required_estimate(self):
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            path = Path(tmp) / "table.png"
            for wire in ((2.8, None, 2.8), (2.8, float("nan"), 2.8)):
                self.assertEqual(L13.render_reconciliation_table(2.8, wire, path), (None, "FAIL"))
            self.assertEqual(L13.render_reconciliation_table(2.8, (2.8, 2.8, 9), path), (0, "PASS"))
            self.assertEqual(L13.render_reconciliation_table(4, (2, 2, 2), path), (2, "FAIL"))


class PfaffianDegeneracyDetection(unittest.TestCase):
    """Pin the four failure modes + one regression-vary case."""

    def _run_with_pf(self, pf_text):
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            path = Path(tmp) / "wire_slim_pfaffian_witness.dat"
            if pf_text is not None:
                path.write_text(pf_text)
            return L13._projected_minimum(path)

    # --- Case 1: file absent ---
    def test_pfaffian_absent_returns_none(self):
        bpf = self._run_with_pf(pf_text=None)
        self.assertIsNone(bpf, "Pfaffian file absent must yield bcrit_pfaffian=None")

    # --- Case 2: file present but no matched lines ---
    def test_pfaffian_empty_match_returns_none(self):
        bpf = self._run_with_pf(pf_text="# only comments, no body\n")
        self.assertIsNone(bpf, "Unmatched Pfaffian file must yield bcrit_pfaffian=None")

    # --- Case 3: file saturated at FEST precision floor (T6) ---
    def test_pfaffian_saturated_floor_returns_none(self):
        # All values equal: pmax > 0 but (pmax-pmin)/pmax = 0 < tol
        pf_text = "\n".join(
            f"B={B:.6E} |Pf|=4.000E-08" for B in [0.0, 1.0, 2.0, 3.0, 4.0, 5.0]
        ) + "\n"
        bpf = self._run_with_pf(pf_text=pf_text)
        self.assertIsNone(
            bpf,
            "Pfaffian file saturated at floor must yield bcrit_pfaffian=None "
            "(T6 detection)"
        )

    # --- Case 4: file all-zero (P2 fix) ---
    def test_pfaffian_all_zero_returns_none(self):
        # Closure regime: every entry's |Pf|=0 (s2_sign=0 across the grid).
        pf_text = "\n".join(
            f"B={B:.6E} |Pf|=0.000E+00" for B in [0.0, 1.0, 2.0, 3.0, 4.0, 5.0]
        ) + "\n"
        bpf = self._run_with_pf(pf_text=pf_text)
        # PRE-FIX: returns the first B key (0.0), not None. POST-FIX: None.
        self.assertIsNone(
            bpf,
            "Pfaffian file with all-zero entries must yield bcrit_pfaffian=None "
            "(P2 fix; pre-fix short-circuit returned the first B key)"
        )

    # --- Case 5: regression guard — varying profile must still produce a float ---
    def test_pfaffian_varying_returns_minimum(self):
        pf_text = "\n".join(
            f"B={B:.6E} |Pf|={pf:.6E}"
            for B, pf in [(0.0, 5e-6), (1.0, 4e-6), (2.0, 1e-7),
                           (3.0, 3e-6), (4.0, 2e-6), (5.0, 6e-6)]
        ) + "\n"
        bpf = self._run_with_pf(pf_text=pf_text)
        self.assertIsNotNone(bpf, "Varying Pfaffian profile must yield a numeric B_crit")
        self.assertAlmostEqual(bpf, 2.0, places=4)


if __name__ == "__main__":
    # Useful when running this test directly:
    #   python3 tests/integration/test_pfaffian_degeneracy_detection.py
    unittest.main(verbosity=2)
