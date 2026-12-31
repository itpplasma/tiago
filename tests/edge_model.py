"""Analytic scrape-off layer as an edge code: exponential profiles whose widths follow from the
balance of transport across the field and loss along it. Usage: edge_model.py DIRECTORY ..."""
import csv
import math
import sys
from pathlib import Path

LENGTH, FALL, NAMES = 20.0, 0.004, ("d", "chi_e", "density")


def plasma(p, r, z, wall):
    """ne, Te, Ti, flow and potential. The flow and the potential grow towards z < 0."""
    x = r - 1.0
    te0, ti0 = 40 * p["chi_e"]**-0.3, 60.0
    speed = math.sqrt(1.602176634e-19 * (te0 + ti0) / 3.3435837768e-27)
    wn, wt = math.sqrt(p["d"] * LENGTH / speed), math.sqrt(p["chi_e"] * LENGTH / speed)
    n = p["density"] * math.exp(-x / wn) * (0.5 if wall else 1)
    te, ti = te0 * math.exp(-x / wt), ti0 * math.exp(-x / FALL / 4)
    return n, te, ti, -0.4 * speed * z, 2.5 * te + 10 * z


def rows(p, points):
    for i, (r, z, wall) in enumerate(points, 1):
        def slope(low, high, h):
            return [(b - a) / (2 * h) for a, b in zip(low, high)]
        h = 1e-6
        yield i, "value", plasma(p, r, z, wall)
        yield i, "r", slope(plasma(p, r - h, z, wall), plasma(p, r + h, z, wall), h)
        yield i, "z", slope(plasma(p, r, z - h, wall), plasma(p, r, z + h, wall), h)
        for name in NAMES:
            low, high = (dict(p, **{name: p[name] * math.exp(s * h)}) for s in (-1, 1))
            yield i, "ln_" + name, slope(plasma(low, r, z, wall), plasma(high, r, z, wall), h)


if __name__ == "__main__":
    for directory in map(Path, sys.argv[1:]):
        p = {a["parameter"]: float(a["value"]) for a in csv.DictReader(open(directory / "parameters.csv"))}
        points = [(float(a["r_m"]), float(a["z_m"]), a["surface"] != "")
                  for a in csv.DictReader(open(directory.parent / "points.csv"))]
        p = {"d": 0.5, "chi_e": 1.0, "density": 1e19, **p}
        with open(directory / "sample.csv", "w") as f:
            print("point,derivative,ne_m3,te_ev,ti_ev,flow_m_s,potential_v", file=f)
            for i, kind, v in rows(p, points):
                print(i, kind, *(f"{a:.16e}" for a in v), sep=",", file=f)
