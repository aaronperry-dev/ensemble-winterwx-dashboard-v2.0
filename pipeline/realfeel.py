"""Daily "real feel" extremes per member: heat index and WBGT (highest, 12Z to 00Z) and wind chill (lowest, 00Z to 12Z).

Unlike the 2 m maximum / minimum temperature (tempext.py), the models publish no extremes for these, so they are computed
from the **instantaneous** 2 m temperature, 2 m relative humidity and 10 m wind at every output hour inside the window
(3-hourly to F144 for IFS and F240 for GEFS / GEPS, 6-hourly after that, window ends included) and the highest / lowest value is kept.
Sampling every 3 hours can miss the true peak by a degree or two; the 6-hourly stretch of the IFS (after F144) by a little more.
The window is the same as MaxT / MinT: 12Z to 00Z (7 am to 7 pm EST) for the heat measures, 00Z to 12Z (7 pm to 7 am EST) for wind chill.

    hi    NWS heat index (Rothfusz regression with the NWS adjustments); equals the air temperature below its 80 F range
    wc    NWS / Meteorological Service of Canada wind chill (2001 formula); equals the air temperature above 50 F or in winds of 3 mph or less
    wbgt  simplified WBGT, 0.567 T + 0.393 e + 3.94 (deg C; e = vapor pressure in hPa), which has no sun or wind term:
          it assumes moderately high radiation and light wind, so it is an estimate of heat stress in the open, not a measured WBGT

A window is complete when the run supplies output hours at both of its ends (the start may be one output step late, since the run's own hour 0 is not processed); a member that lacks an input at any hour of a window is
removed from that window's mask (a maximum over only some of the hours would be wrong).  Files use the same `tmp/` kind-3 layout as MaxT / MinT.
"""
from __future__ import annotations

import datetime as dt
import logging
from pathlib import Path

import numpy as np

from . import config as C
from . import encode
from .tempext import _fill

log = logging.getLogger("gefs.realfeel")
PRODUCTS = tuple(C.RF_WINDOWS_UTC)
MS_TO_MPH = 2.2369363


# ------------------------------------------------------------------------------ formulas (deg F in, deg F out)
def heat_index_f(t_f: np.ndarray, rh: np.ndarray) -> np.ndarray:
    """NWS heat index.  Below the range where the regression applies (the NWS's own test: the average of the simple Steadman
    value and the air temperature under 80 F) the heat index is not defined, and the air temperature is returned."""
    t = np.asarray(t_f, np.float64)
    r = np.clip(np.asarray(rh, np.float64), 0.0, 100.0)
    simple = 0.5 * (t + 61.0 + (t - 68.0) * 1.2 + r * 0.094)
    hi = (-42.379 + 2.04901523 * t + 10.14333127 * r - 0.22475541 * t * r - 0.00683783 * t * t - 0.05481717 * r * r
          + 0.00122874 * t * t * r + 0.00085282 * t * r * r - 0.00000199 * t * t * r * r)
    dry = (r < 13) & (t >= 80) & (t <= 112)
    hi = np.where(dry, hi - ((13 - r) / 4) * np.sqrt(np.clip((17 - np.abs(t - 95)) / 17, 0, None)), hi)
    humid = (r > 85) & (t >= 80) & (t <= 87)
    hi = np.where(humid, hi + ((r - 85) / 10) * ((87 - t) / 5), hi)
    return np.where((simple + t) / 2 >= 80, hi, t).astype(np.float32)


def wind_chill_f(t_f: np.ndarray, v_mph: np.ndarray) -> np.ndarray:
    """NWS wind chill (valid for 50 F and colder with wind over 3 mph); otherwise the air temperature."""
    t = np.asarray(t_f, np.float64)
    v = np.maximum(np.asarray(v_mph, np.float64), 0.0)
    p = np.power(np.maximum(v, 1e-6), 0.16)
    wc = 35.74 + 0.6215 * t - 35.75 * p + 0.4275 * t * p
    return np.where((t <= 50) & (v > 3), wc, t).astype(np.float32)


def wbgt_f(t_f: np.ndarray, rh: np.ndarray) -> np.ndarray:
    """Simplified WBGT (Australian Bureau of Meteorology / ACSM): 0.567 T + 0.393 e + 3.94 in deg C, returned in deg F."""
    t_c = (np.asarray(t_f, np.float64) - 32.0) / 1.8
    e = np.clip(np.asarray(rh, np.float64), 0.0, 100.0) / 100.0 * 6.105 * np.exp(17.27 * t_c / (237.7 + t_c))
    return ((0.567 * t_c + 0.393 * e + 3.94) * 1.8 + 32.0).astype(np.float32)


def value_f(product: str, t_k: np.ndarray, rh: np.ndarray | None, w_ms: np.ndarray | None) -> np.ndarray | None:
    """One member's field of the product (deg F) from 2 m temperature (K), 2 m RH (%) and 10 m wind speed (m/s); None if an input is missing."""
    if t_k is None:
        return None
    t_f = (np.asarray(t_k, np.float64) - 273.15) * 1.8 + 32.0
    if product == "wc":
        return None if w_ms is None else wind_chill_f(t_f, np.asarray(w_ms, np.float64) * MS_TO_MPH)
    if rh is None:
        return None
    return heat_index_f(t_f, rh) if product == "hi" else wbgt_f(t_f, rh)


# ------------------------------------------------------------------------------ 10 m wind
def attach_wind(fields: dict, arrs: dict | None = None) -> None:
    """Replace decoded U10 / V10 by the wind speed W10 (m/s) in a member's field dict.  A missing component just leaves no wind."""
    arrs = fields if arrs is None else arrs
    u, v = arrs.get("U10"), arrs.get("V10")
    fields.pop("U10", None)
    fields.pop("V10", None)
    if u is not None and v is not None:
        fields["W10"] = np.hypot(u, v).astype(np.float32)


# ------------------------------------------------------------------------------ windows
def locate(product: str, cyc: dt.datetime, fhr: int) -> str | None:
    """Date (YYYY-MM-DD) of the window that the output hour `fhr` falls in for this product, or None.  Both ends of a window count,
    so 00Z belongs to the heat windows of the day before (as hour 24) and to the wind chill window of its own day."""
    t = cyc + dt.timedelta(hours=fhr)
    lo, hi = C.RF_WINDOWS_UTC[product]
    hour, day = t.hour, t.date()
    if hour == 0 and hi == 24:
        hour, day = 24, day - dt.timedelta(days=1)
    return day.isoformat() if lo <= hour <= hi else None


def plan(cyc: dt.datetime, fhrs: list[int]) -> dict[str, dict[str, dict]]:
    """{product: {date: {"fhrs": [output hours], "full": the run covers both ends of the window}}} in date order."""
    out: dict[str, dict[str, dict]] = {p: {} for p in PRODUCTS}
    for p in PRODUCTS:
        lo, hi = C.RF_WINDOWS_UTC[p]
        for f in sorted(set(fhrs)):
            d = locate(p, cyc, f)
            if d is not None:
                out[p].setdefault(d, {"fhrs": [], "hours": []})
                out[p][d]["fhrs"].append(f)
                h = (cyc + dt.timedelta(hours=f)).hour
                out[p][d]["hours"].append(24 if (h == 0 and hi == 24) else h)
        for d, e in out[p].items():
            e["full"] = min(e["hours"]) <= lo + C.RF_START_SLACK_H and max(e["hours"]) == hi
            del e["hours"]
        out[p] = dict(sorted(out[p].items()))
    return out


class RealFeel:
    """Running per-member extreme (deg F highest heat index / WBGT, lowest wind chill, held in Kelvin-free deg F -> stored as K) per window."""

    def __init__(self, cyc: dt.datetime, fhrs: list[int], n_members: int, ny: int, nx: int):
        self.cyc, self.M, self.ny, self.nx = cyc, n_members, ny, nx
        self.items: dict[tuple[str, str], dict] = {}
        self.by_fhr: dict[int, list[tuple[str, str]]] = {}
        for prod, dates in plan(cyc, fhrs).items():
            for k, (lab, e) in enumerate(dates.items()):
                self.items[(prod, lab)] = {"product": prod, "index": k, "date": lab, "fhrs": e["fhrs"], "expected": len(e["fhrs"]),
                                           "full": e["full"], "blocks": 0, "upto": 0, "mask": encode.full_mask(n_members), "v": None}
                for f in e["fhrs"]:
                    self.by_fhr.setdefault(f, []).append((prod, lab))

    def file_name(self, key: tuple[str, str]) -> str:
        it = self.items[key]
        return f"tmp/{it['product']}{it['index']:02d}.bin.gz"

    def step(self, fhr: int, got: dict[int, tuple]) -> list[tuple[str, str]]:
        """Take one output hour.  `got` maps member index -> (T2 in K, RH2 in %, W10 in m/s or None) for the members present.
        Returns the keys whose arrays changed."""
        changed = []
        for key in self.by_fhr.get(fhr, []):
            it = self.items[key]
            is_max = it["product"] != "wc"
            if it["v"] is None:
                it["v"] = np.full((self.M, self.ny, self.nx), np.nan, np.float32)
            for i in range(self.M):
                val = None
                if i in got:
                    t, rh, w = got[i]
                    val = value_f(it["product"], t, rh, w)
                if val is None:
                    it["mask"] &= ~(1 << i)                                       # this member lacks an input at this hour
                else:
                    k = (val - 32.0) / 1.8 + 273.15
                    it["v"][i] = (np.fmax if is_max else np.fmin)(it["v"][i], k)
            it["blocks"] += 1
            it["upto"] = fhr
            changed.append(key)
        return changed

    def n_members(self, key: tuple[str, str]) -> int:
        return bin(self.items[key]["mask"]).count("1") if self.items[key]["v"] is not None else 0

    def write_day(self, run_dir: Path, key: tuple[str, str], domain: C.Domain) -> int:
        it = self.items[key]
        if it["v"] is None or not it["mask"]:
            return 0
        ok = np.array([(it["mask"] >> i) & 1 for i in range(self.M)], bool)
        return encode.write_temps(run_dir / self.file_name(key), it["index"], it["blocks"], _fill(it["v"], ok), domain, it["mask"])

    def manifest(self) -> dict:
        out: dict = {"rf_windows_utc": {p: list(w) for p, w in C.RF_WINDOWS_UTC.items()}, **{p: [] for p in PRODUCTS}}
        for key, it in self.items.items():
            if not it["blocks"]:
                continue
            n = self.n_members(key)
            out[it["product"]].append({"date": it["date"], "index": it["index"], "file": self.file_name(key) if n else None,
                                       "expected": it["expected"], "blocks": it["blocks"], "n": n, "mask": it["mask"] if n else 0,
                                       "upto": it["upto"], "full": it["full"]})
        return out

    def available(self, product: str | None = None) -> bool:
        """Is there at least one finished, full window with members (for this product, or any)?"""
        return any(it["blocks"] >= it["expected"] and it["full"] and it["v"] is not None and it["mask"]
                   for it in self.items.values() if product in (None, it["product"]))

    def products(self) -> list[str]:
        return [p for p in PRODUCTS if self.available(p)]

    def restore(self, listing: dict, run_dir: Path, last_fhr: int) -> None:
        """Reload the running state from the files an earlier run of this cycle published (extremes are idempotent, so a file that
        already holds a later hour does no harm); hours up to `last_fhr` count as done."""
        for prod in PRODUCTS:
            for ent in listing.get(prod, []):
                it = self.items.get((prod, ent["date"]))
                if it is None or not ent.get("file"):
                    continue
                x = encode.read_bin(run_dir / ent["file"])
                it["v"] = np.where(np.isfinite(x["t_c"]), x["t_c"] + 273.15, np.nan).astype(np.float32)
                it["mask"] = int(x["mask"])
        for it in self.items.values():
            done = [f for f in it["fhrs"] if f <= last_fhr]
            it["blocks"] = len(done)
            it["upto"] = done[-1] if done else 0
            if done and it["v"] is None:
                it["mask"] = 0
