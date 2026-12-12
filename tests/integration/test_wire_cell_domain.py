"""Guard against interpreting a changing cell domain as mesh convergence."""
from pathlib import Path
import tempfile
import numpy as np
from test_wire_convergence import validate_cell_domain

for n in [16, 21, 26, 31]:
    for corrected in [False, True]:
        h = 55.0 / (n if corrected else n-1)
        profile = np.array([[(i+0.5)*h, (j+0.5)*h, 0, 0, 0]
                            for i in range(n) for j in range(n)])
        with tempfile.TemporaryDirectory() as tmp:
            np.savetxt(Path(tmp)/'potential_profile.dat', profile)
            try:
                validate_cell_domain(tmp, n, n)
            except AssertionError:
                assert not corrected, 'fixed cell domain incorrectly rejected'
            else:
                assert corrected, 'drifting cell domain incorrectly accepted'
print('PASS: four fixed cell domains accepted; four drifting domains rejected')
