"""Validate the three field estimates printed by lecture_13_topological.py."""
from decimal import Decimal
from pathlib import Path
import re
import sys


def field_range(log):
    required = {"wire_curve", "wire_2d", "qw_dense"}
    fields = {}
    projected = False
    for line in log.splitlines():
        parts = line.split()
        if not parts or parts[0] != "BCRIT":
            continue
        if (parts[1:3] == ["wire_pfaffian", "unavailable"] and not projected
                and parts[3:] in ([], ["(local", "projection", "only)"])):
            projected = True
            continue
        if (len(parts) != 3 or parts[1] not in required or parts[1] in fields
                or not re.fullmatch(r"[0-9]+(?:\.[0-9]+)?", parts[2])):
            raise ValueError(f"invalid or duplicate field record: {line}")
        fields[parts[1]] = Decimal(parts[2])

    if fields.keys() != required or not projected:
        raise ValueError("expected three estimates and an unavailable projected Pfaffian")
    lo, hi = min(fields.values()), max(fields.values())
    if lo < Decimal("0.5") or hi > 6:
        raise ValueError(f"field interval [{lo}, {hi}] outside [0.5, 6.0] T")
    if hi - lo > 1:
        raise ValueError(f"field spread {hi - lo} T exceeds 1.0 T")
    return hi - lo


if __name__ == "__main__":
    try:
        print(field_range(Path(sys.argv[1]).read_text()))
    except ValueError as exc:
        sys.exit(f"FAIL: {exc}")
