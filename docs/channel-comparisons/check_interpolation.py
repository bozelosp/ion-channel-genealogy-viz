"""Recompute bounded-error outcomes from the selected local Omnimodel reports."""
from collections import Counter
from decimal import Decimal
from functools import lru_cache
from itertools import product
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1] / "public/data/omnimodel-reports"
HALF = Decimal("0.5")
ERROR = Decimal("0.04")


@lru_cache(maxsize=None)
def curve(ion, filename):
    doc = json.loads((DATA / ion / filename).read_bytes(), parse_float=Decimal)
    items = {s["key"]: s["value"] for s in doc["sections"]}
    condition = "h_5e-05_37" if ion == "ca" else "h_37"
    grid = items["RATE_VALS_V"]
    assert "h" in items["GATES"]
    return dict(zip(grid.get(condition, grid.get("h")), items["RATE_VALS_SS"][condition], strict=True))


def bounds(value, sign):
    center = max(0, min(1, value + sign * ERROR))
    return max(0, center - ERROR), min(1, center + ERROR)


def midpoint(left, right, order):
    for i in (order, 1 - order):
        if i == 0 and left[1] < HALF:
            return False
        if i == 1 and right[0] >= HALF:
            return True
    if left[1] + right[1] < 1:
        return False
    if left[0] + right[0] >= 1:
        return True
    return None


def main():
    report = json.loads((HERE / "voltage-interpolation.json").read_bytes())
    all_counts = Counter()
    for name, panel in report["panels"].items():
        ion, target = name.split("_")
        v = int(target)
        grades = Counter()
        for filename, first in panel["order_by_file"].items():
            data = curve(ion, filename)
            left, right, truth = data[v - 4], data[v + 4], data[v] >= HALF
            outcomes = {midpoint(bounds(left, a), bounds(right, b), int(first == v + 4))
                        for a, b in product((-1, 1), repeat=2)}
            if (not truth) in outcomes:
                grade = "possible_wrong"
            elif outcomes == {truth}:
                grade = "always_correct"
            elif outcomes == {None}:
                grade = "always_abstains"
            else:
                grade = "sometimes_abstains"
            grades[grade] += 1
        assert grades == panel["bounded_errors"]["midpoint"]["counts"], name
        all_counts.update(grades)
    print("Midpoint outcomes across", sum(all_counts.values()), "model–voltage combinations:", dict(all_counts))


if __name__ == "__main__":
    main()
