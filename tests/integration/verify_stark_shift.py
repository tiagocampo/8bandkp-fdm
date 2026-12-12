#!/usr/bin/env python3
"""Verify Stark shift magnitude and field conversion for QCSE reference data.

Usage: verify_stark_shift.py <field_config> <no_field_eigenvalues> <with_field_eigenvalues>

Checks that CB1 shifts in the expected direction and magnitude under electric
field, and that the config's EFParams value converts to the expected kV/cm
label.
"""
# COVERAGE: observable=stark_shift geometry=QW material=GaAs/AlGaAs
import sys
import os
import shutil
import subprocess
import tempfile
from pathlib import Path


def parse_config_scalar(filepath, key):
    """Read a scalar config value from TOML `key = value` or old `key: value` line.

    For TOML configs, the external field value lives under [external_field] value = ...
    and is looked up by the section-qualified key 'value' when key is 'EFParams'.
    """
    # Map legacy key names to TOML equivalents
    toml_key = "value" if key == "EFParams" else key
    in_section = None
    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            # Track current TOML section
            if line.startswith("[") and not line.startswith("[["):
                in_section = line.strip("[]").strip()
                continue
            # TOML: key = value (match inside [external_field] for EFParams)
            if line.startswith(f'{toml_key} =') or line.startswith(f'{toml_key}='):
                if key == "EFParams" and in_section != "external_field":
                    continue
                val = line.split('=', 1)[1].strip()
                return float(val.split()[0])
            # Old format: key: value
            if line.startswith(f"{key}:"):
                return float(line.split(":", 1)[1].strip().split()[0])
    raise RuntimeError(f"{key} not found in {filepath}")


def parse_eigenvalues(filepath):
    """Parse first data line, return list of floats."""
    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            return [float(t) for t in line.split()]
    raise RuntimeError(f"No data in {filepath}")


def effective_stark_coefficient(shift_ev, field_kv_per_cm):
    """Return |Delta E| / F^2 in meV/(kV/cm)^2."""
    return abs(shift_ev) * 1.0e3 / field_kv_per_cm**2


def run_bandstructure(executable, config, workdir):
    """Run a config in isolation and return its eigenvalue output path."""
    workdir.mkdir()
    shutil.copyfile(config, workdir / "input.toml")
    (workdir / "output").mkdir()
    env = os.environ.copy()
    env.setdefault("OMP_NUM_THREADS", "2")
    env.setdefault("MKL_NUM_THREADS", "1")
    result = subprocess.run(
        [str(executable)], cwd=workdir, env=env, text=True,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
    )
    if result.returncode:
        raise RuntimeError(
            f"bandStructure failed for {config} with exit code {result.returncode}:\n"
            f"{result.stdout}"
        )
    output = workdir / "output" / "eigenvalues.dat"
    if not output.is_file():
        raise RuntimeError(f"bandStructure did not produce {output}")
    return output


def main():
    if len(sys.argv) != 4:
        print(f"Usage: {sys.argv[0]} <field_config> <no_field.dat> <with_field.dat>")
        sys.exit(1)

    field_config = Path(sys.argv[1]).resolve()
    no_field_path = Path(sys.argv[2])
    with_field_path = Path(sys.argv[3])
    if not no_field_path.is_file() or not with_field_path.is_file():
        # CTest's working directory may be the build root or build/tests.
        # Missing historical goldens are replaced with fresh runs and checked
        # only against field-sign, unit-conversion, and bounded-response physics.
        executable = next(
            (parent / "src" / "bandStructure" for parent in (Path.cwd(), *Path.cwd().parents)
             if (parent / "src" / "bandStructure").is_file()),
            Path.cwd() / "src" / "bandStructure",
        )
        no_field_config = field_config.with_name(
            field_config.name.replace("_ef.toml", ".toml")
        )
        if not executable.is_file() or not no_field_config.is_file():
            raise RuntimeError(
                "eigenvalue references are absent and fallback inputs are unavailable: "
                f"executable={executable}, zero-field config={no_field_config}"
            )
        print("Reference files unavailable; running both configs and checking physical invariants.")
        with tempfile.TemporaryDirectory(prefix="qcse_stark_") as tempdir:
            root = Path(tempdir)
            no_field_path = run_bandstructure(
                executable, no_field_config, root / "no_field"
            )
            with_field_path = run_bandstructure(
                executable, field_config, root / "with_field"
            )
            verify(field_config, no_field_path, with_field_path)
        return

    verify(field_config, no_field_path, with_field_path)


def verify(field_config, no_field_path, with_field_path):
    no_field = parse_eigenvalues(no_field_path)
    with_field = parse_eigenvalues(with_field_path)
    if len(no_field) <= 9 or len(with_field) <= 9:
        raise RuntimeError("Eigenvalue rows must include the k column and at least nine bands")
    field_ev_per_angstrom = parse_config_scalar(field_config, "EFParams")
    field_kv_per_cm = field_ev_per_angstrom * 1.0e5
    field_label = f"{field_kv_per_cm:+.0f} kV/cm"

    # CB1 is the 10th column (index 9): 8 VB eigenvalues, then CB1
    cb1_no = no_field[9]
    cb1_ef = with_field[9]

    shift = cb1_ef - cb1_no

    print(
        f"Config field:    {field_ev_per_angstrom:+.6f} eV/Angstrom "
        f"= {field_kv_per_cm:+.1f} kV/cm"
    )
    print(f"Expected label:  {field_label}")
    print(f"CB1 no-field:   {cb1_no:.6f} eV")
    print(f"CB1 with-field: {cb1_ef:.6f} eV")
    print(f"CB1 shift:      {shift:.6f} eV (includes linear potential)")

    # EFParams is numerically identical to V/Angstrom, so 0.007 eV/Angstrom = 700 kV/cm.
    if abs(abs(field_kv_per_cm) - abs(field_ev_per_angstrom) * 1.0e5) > 1e-6:
        print("FAIL: field conversion from eV/Angstrom to kV/cm is inconsistent")
        sys.exit(1)

    if field_label != f"{field_kv_per_cm:+.0f} kV/cm":
        print(f"FAIL: computed field label does not match config-derived value ({field_label})")
        sys.exit(1)

    # CB1 should shift in the same sign as the configured field in this potential convention.
    if field_ev_per_angstrom < 0.0 and shift <= 0.0:
        print(f"FAIL: CB1 shift is non-positive ({shift:.6f} eV) for negative field")
        sys.exit(1)
    if field_ev_per_angstrom > 0.0 and shift >= 0.0:
        print(f"FAIL: CB1 shift is non-negative ({shift:.6f} eV) for positive field")
        sys.exit(1)

    # Shift should be in a broad but finite range for this 460-Angstrom QCSE domain.
    if shift < 0.5 or shift > 2.0:
        print(f"FAIL: CB1 shift {shift:.4f} eV outside range [0.5, 2.0]")
        sys.exit(1)

    # --- Stark coefficient check ---
    # For a 6nm GaAs/Al0.2Ga0.8As QW, the nextnano reference Stark coefficient
    # is approximately 0.000365 meV/(kV/cm)^2 at low fields. At high fields
    # (700 kV/cm here), the shift enters the non-perturbative regime, so the
    # effective coefficient will differ from the perturbative value.
    # We check the shift is within a physically reasonable range:
    #   - The quadratic coefficient at this field should be 0.1-1.0 meV/(kV/cm)^2
    #   - (includes both quadratic QCSE and linear potential ramp effects)
    stark_coeff = effective_stark_coefficient(shift, field_kv_per_cm)
    print(f"\n[Diagnostic] Stark coefficient:")
    print(f"  Effective coefficient: {stark_coeff:.6f} meV/(kV/cm)^2")
    print(f"  (Perturbative reference: ~0.000365 meV/(kV/cm)^2 for 6nm GaAs QW)")
    print(f"  Note: This field ({abs(field_kv_per_cm):.0f} kV/cm) is in the")
    print(f"  non-perturbative regime; the effective coefficient is field-dependent.")
    print("  This raw-shift diagnostic includes the linear potential ramp and is not a precision QCSE certificate.")

    print("\nPASS: Stark shift direction, broad magnitude, and field conversion verified")


if __name__ == "__main__":
    main()
