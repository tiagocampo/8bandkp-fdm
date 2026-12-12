"""Additional checks for the bulk Zeeman and Landau fan regression fixtures."""
import math
from pathlib import Path
import sys
import tomllib

from compare_output import compare, parse_numeric_lines


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def check_bulk(cfg, output):
    # At Gamma the two InAs CB states decouple from all six lower states.
    # The fixture's scalar electric potential shifts both states equally.
    require(cfg["confinement"] == "bulk" and cfg["material"][0]["name"] == "InAs"
            and cfg["wave_vector"]["mode"] == "k0"
            and cfg["external_field"]["type"] == "EF", "expected the InAs bulk Gamma fixture")
    field = cfg["b_field"]
    require(field["components"] == [0, 0, 5] and field["g_factor"] == 2,
            "expected g=2 and Bz=5 T")
    center = 0.417 + cfg["external_field"]["value"]
    splitting = field["g_factor"] * 5.7883818012e-5 * field["components"][2]
    rows = parse_numeric_lines(output / "eigenvalues.dat")
    require(len(rows) == 1 and len(rows[0]) == 9 and rows[0][0] == 0,
            "expected one Gamma row with eight levels")
    energies = rows[0][1:]
    require(all(map(math.isfinite, energies)) and energies == sorted(energies),
            "expected finite, ordered energies")
    # The G14.6 output at 0.417 eV rounds each energy to the nearest micro-eV.
    for actual, expected in zip(energies[-2:], (center - splitting / 2, center + splitting / 2)):
        require(abs(actual - expected) <= 0.5e-6, f"CB energy {actual} differs from {expected} eV")
    print(f"PASS bulk InAs Gamma splitting {energies[-1] - energies[-2]:.6f} eV")


def check_fan(cfg, output):
    fan = output / "landau_fan.dat"
    if cfg["landau"].get("sweep", "ky") != "B":
        require(not fan.exists(), "unexpected fan for a ky sweep")
        return
    start, stop, step = cfg["bdg"]["B_sweep"]
    require(cfg["material"][0]["name"] == "InAs" and (start, stop, step) == (0.5, 10, 0.5),
            "expected the 0.5 to 10 T InAs fan fixture")
    rows = parse_numeric_lines(fan)
    require(len(rows) == 1 + int((stop - start) / step), "incorrect fan row count")
    vb = cfg["bands"]["num_vb"]
    for i, (field, *levels) in enumerate(rows):
        require(field == start + step * i, f"unexpected field in fan row {i+1}")
        require(len(levels) == vb + cfg["bands"]["num_cb"] and
                all(map(math.isfinite, levels)) and levels == sorted(levels),
                f"invalid energy levels at {field} T")
        # This fixture's lowest CB branch rises throughout the sampled interval.
        if i:
            require(levels[vb] > rows[i-1][1+vb], f"non-increasing CB1 at {field} T")
    # Compare the fan against the k=0 row from both independent k-sweep fixtures.
    for field, reference in ((0.5, "landau_bulk_InAs_Bsweep"), (5.0, "landau_bulk_InAs")):
        path = Path(__file__).resolve().parent / "data" / reference / "eigenvalues.dat"
        gamma = parse_numeric_lines(path)[0]
        require(gamma[0] == 0, f"missing Gamma reference at {field} T")
        actual = rows[round((field - start) / step)][1:]
        passed, _, detail = compare([gamma[1:]], [actual], 1e-8)
        require(passed, f"fan at {field} T differs from Gamma: {detail}")
    print(f"PASS InAs fan, {len(rows)} fields, Gamma anchors at 0.5 and 5 T")


if __name__ == "__main__":
    mode, directory = sys.argv[1:]
    work = Path(directory)
    try:
        with (work / "input.toml").open("rb") as stream:
            config = tomllib.load(stream)
        {"bulk": check_bulk, "fan": check_fan}[mode](config, work / "output")
    except (OSError, KeyError, ValueError) as exc:
        sys.exit(f"FAIL: {exc}")
