"""Three cell-centered GaAs wire refinements at Gamma; no continuum certificate."""
# COVERAGE: observable=g*_cb geometry=wire material=GaAs ref=finite-field-rxv
import json
import math
import os
from pathlib import Path
import re
import sys
import tempfile

from star_helpers import run_executable_capture, TOL_NUMERICAL
from verify_gfactor_field_oracle import parse_kv


def validate_rows(rows):
    assert [r['n'] for r in rows] == [7, 9, 11], 'missing refinement'
    for row in rows:
        assert all(math.isfinite(x) for x in row['g_xyz'] + [row['field_g_z']])
        assert row['field_relative_difference'] < TOL_NUMERICAL, 'field oracle mismatch'
        assert row['cb_pair_weight'] > 0.9 and row['time_reversal_residual'] < 1e-6
    errors = [r['field_relative_difference'] for r in rows]
    assert all(e < TOL_NUMERICAL for e in errors), 'oracle discrepancy exceeded numerical tolerance'
    for axis in range(3):
        values = [r['g_xyz'][axis] for r in rows]
        assert abs(values[2]-values[1]) < abs(values[1]-values[0]), 'refinement did not contract'
        assert abs(values[2]-values[1])/max(abs(values[2]), abs(values[1]), 1e-12) < TOL_NUMERICAL


def main(build, source):
    base = (source/'tests/regression/configs/wire_gaas_k0_complete.toml').read_text()
    os.environ.update(OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    rows = []
    for n in [7, 9, 11]:
        # Cartesian coordinates are (i-.5)*h: preserve the cell extent n*h=30 A.
        # A spacing L/(n-1), used by the older wire test, changes that extent.
        text = re.sub(r'(?m)^n[xy] = 7$', lambda m: m[0].split('=')[0]+'= '+str(n), base)
        text = re.sub(r'(?m)^d[xy] = 5.0$', lambda m: m[0].split('=')[0]+'= '+repr(30.0/n), text)
        with tempfile.TemporaryDirectory(prefix='wire-g-refine-') as tmp:
            root = Path(tmp)
            config = root/'staged.toml'
            config.write_text(text)
            metadata = []
            for exe, filename in [(build/'src/gfactorCalculation', 'gfactor_certificate.dat'),
                                  (build/'tests/gfactor_field_oracle', 'gfactor_field_reference.dat')]:
                work = root/exe.name
                work.mkdir()
                result, output = run_executable_capture(str(exe), str(config), str(work), timeout=60)
                assert result.returncode == 0, result.stdout + result.stderr
                metadata.append(parse_kv(Path(output)/filename))
            cert, field = metadata
            assert cert['status'] == 'certified' and cert['target_identity'] == 'CB-leading'
            assert cert['complete_complement'] == 'true' and cert['solver_complete'] == 'true'
            assert int(cert['complement_count']) == 8*n*n-2
            assert f'matrix_dimension={8*n*n}' in cert['completeness_certificate']
            assert field['status'] == 'finite-field-reference'
            g = [float(cert[f'g_{a}']) for a in 'xyz']
            gz = float(field['g_z'])
            rows.append(dict(n=n, h_A=30.0/n, g_xyz=g, field_g_z=gz,
                             field_relative_difference=abs(abs(g[2])-abs(gz))/max(abs(g[2]), abs(gz), 1e-12),
                             cb_pair_weight=float(cert['cb_pair_weight']),
                             time_reversal_residual=float(cert['time_reversal_residual'])))
    validate_rows(rows)
    print(json.dumps(rows, indent=2, allow_nan=False))
    print('PASS: Gamma wire refinement and weak-field z oracle within 5%; continuum limit not certified')


if __name__ == '__main__':
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
