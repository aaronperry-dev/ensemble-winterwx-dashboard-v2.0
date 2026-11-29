"""Build slr_climo.json, the climatological snow-to-liquid ratio on the pipeline grid, from slr_climo_offices.csv.

Each NWS office contributes its mean ratio with a Gaussian weight of the distance to it (SIGMA_KM); a weak pseudo-station at the national
Baxter value (BACKGROUND, weight W0) takes over far from every office, so the field fades to 13:1 outside the area the table covers
instead of extrapolating.  The result is a coarse regional guide, not a point forecast: it knows nothing about season, elevation or storm type.

    python3 build_slr_climo.py            # writes slr_climo.json next to this file
"""
import csv
import json
import math
from pathlib import Path

import numpy as np

from pipeline import config as C

HERE = Path(__file__).resolve().parent
SIGMA_KM = 200.0
BACKGROUND = 13.0         # Baxter et al. recommend 13:1 as the mean for much of the country
W0 = 0.05


def load_offices(path):
    rows = [r for r in csv.reader(l for l in open(path, encoding="utf8") if l.strip() and not l.startswith("#"))]
    head, body = rows[0], rows[1:]
    ix = {k: head.index(k) for k in ("id", "lat", "lon", "mean")}
    return [(r[ix["id"]], float(r[ix["lat"]]), float(r[ix["lon"]]), float(r[ix["mean"]])) for r in body]


def build(offices, domain):
    lat = (domain.lat_north - np.arange(domain.ny) * domain.res)[:, None] * np.ones((1, domain.nx))
    lon = (domain.lon_west + np.arange(domain.nx) * domain.res)[None, :] * np.ones((domain.ny, 1))
    num = np.full(lat.shape, W0 * BACKGROUND)
    den = np.full(lat.shape, W0)
    for _, la, lo, mean in offices:
        a, b = np.radians(lat), np.radians(la)
        h = np.sin((b - a) / 2) ** 2 + np.cos(a) * np.cos(b) * np.sin(np.radians(lo - lon) / 2) ** 2
        d = 2 * 6371.0 * np.arcsin(np.sqrt(h))
        w = np.exp(-((d / SIGMA_KM) ** 2))
        num += w * mean
        den += w
    return num / den


def main():
    dom = C.Domain()
    field = build(load_offices(HERE / "slr_climo_offices.csv"), dom)
    out = {"version": 1, "domain": dom.to_dict(), "scale": 0.1, "tenths": np.rint(field * 10).astype(int).ravel().tolist(),
           "source": "Baxter, Graves and Moore 2005, Table 2 (Northeast offices), Gaussian-weighted, fading to 13:1"}
    (HERE / "slr_climo.json").write_text(json.dumps(out, separators=(",", ":")))
    print(f"slr_climo.json: {dom.ny} x {dom.nx}, {field.min():.1f} to {field.max():.1f}")


if __name__ == "__main__":
    main()
