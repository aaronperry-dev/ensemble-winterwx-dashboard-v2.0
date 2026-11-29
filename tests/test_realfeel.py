"""Daily heat index / WBGT (12Z-00Z) and wind chill (00Z-12Z) from instantaneous 2 m temperature, humidity and 10 m wind."""
import datetime as dt
import functools
import http.server
import threading

import numpy as np
import pytest

from pipeline import config as C
from pipeline import encode, families, realfeel
from pipeline.sources import required_fields
from tests.test_policy import NX, NY, Fake, go

UTC = dt.timezone.utc


def cyc(day, hour):
    return dt.datetime(2026, 11, day, hour, tzinfo=UTC)


def f1(fn, *a):
    return float(fn(*[np.array([x], np.float64) for x in a])[0])


# ------------------------------------------------------------------ formulas against the published charts
def test_heat_index_matches_the_nws_chart():
    assert f1(realfeel.heat_index_f, 90, 70) == pytest.approx(106, abs=1)
    assert f1(realfeel.heat_index_f, 100, 40) == pytest.approx(109, abs=1)
    assert f1(realfeel.heat_index_f, 110, 40) == pytest.approx(136, abs=1)
    assert f1(realfeel.heat_index_f, 96, 65) == pytest.approx(121, abs=1.5)
    assert f1(realfeel.heat_index_f, 90, 10) < 90                          # the dry-air adjustment: dry heat feels cooler


def test_heat_index_is_the_air_temperature_where_it_is_not_defined():
    for t, rh in ((32, 60), (60, 90), (70, 50), (75, 30)):
        assert f1(realfeel.heat_index_f, t, rh) == pytest.approx(t)


def test_wind_chill_matches_the_nws_chart():
    assert f1(realfeel.wind_chill_f, 0, 15) == pytest.approx(-19, abs=1)
    assert f1(realfeel.wind_chill_f, 20, 10) == pytest.approx(9, abs=1)
    assert f1(realfeel.wind_chill_f, -10, 20) == pytest.approx(-35, abs=1)
    assert f1(realfeel.wind_chill_f, 30, 25) == pytest.approx(16, abs=1)


def test_wind_chill_is_the_air_temperature_in_calm_or_mild_conditions():
    assert f1(realfeel.wind_chill_f, 10, 3) == 10 and f1(realfeel.wind_chill_f, 10, 0) == 10
    assert f1(realfeel.wind_chill_f, 60, 25) == 60 and f1(realfeel.wind_chill_f, 51, 25) == 51


def test_wbgt_is_the_simplified_formula():
    t_c, rh = 35.0, 40.0
    e = rh / 100 * 6.105 * np.exp(17.27 * t_c / (237.7 + t_c))
    want_c = 0.567 * t_c + 0.393 * e + 3.94
    assert f1(realfeel.wbgt_f, t_c * 1.8 + 32, rh) == pytest.approx(want_c * 1.8 + 32, abs=0.01)
    assert want_c == pytest.approx(32.6, abs=0.1)
    assert f1(realfeel.wbgt_f, 95, 80) > f1(realfeel.wbgt_f, 95, 30) > f1(realfeel.wbgt_f, 85, 30)      # humidity and heat both raise it


def test_value_f_needs_its_inputs():
    t = np.full((1, 1), 300.0, np.float32)
    assert realfeel.value_f("hi", t, None, None) is None and realfeel.value_f("wbgt", t, None, np.ones((1, 1))) is None
    assert realfeel.value_f("wc", t, np.ones((1, 1)), None) is None and realfeel.value_f("hi", None, np.ones((1, 1)), None) is None
    assert realfeel.value_f("wc", t, None, np.ones((1, 1))) is not None                  # wind chill needs wind, not humidity


# ------------------------------------------------------------------ wind
def test_wind_speed_from_components():
    f = {"U10": np.full((2, 2), 3.0, np.float32), "V10": np.full((2, 2), 4.0, np.float32), "T2": 1}
    realfeel.attach_wind(f)
    assert float(f["W10"][0, 0]) == pytest.approx(5.0) and "U10" not in f and "V10" not in f
    g = {"U10": np.ones((2, 2), np.float32)}
    realfeel.attach_wind(g)
    assert "W10" not in g and "U10" not in g                                             # one component alone gives no wind


def test_wind_is_requested_only_when_asked_and_is_optional():
    assert not any(s.key in ("U10", "V10") for s in required_fields())
    w = [s for s in required_fields(wind=True) if s.key in ("U10", "V10")]
    assert {s.key for s in w} == {"U10", "V10"} and all(s.optional and s.level == "10 m above ground" for s in w)


# ------------------------------------------------------------------ which windows a run covers
def test_00z_belongs_to_the_heat_window_of_the_day_before_and_the_wind_chill_window_of_its_own_day():
    assert realfeel.locate("hi", cyc(28, 0), 24) == "2026-11-28" and realfeel.locate("wbgt", cyc(28, 0), 24) == "2026-11-28"
    assert realfeel.locate("wc", cyc(28, 0), 24) == "2026-11-29"
    assert realfeel.locate("hi", cyc(28, 0), 12) == "2026-11-28" and realfeel.locate("wc", cyc(28, 0), 12) == "2026-11-28"
    assert realfeel.locate("hi", cyc(28, 0), 9) is None and realfeel.locate("wc", cyc(28, 0), 15) is None


def test_a_00z_gefs_run_gives_ten_full_windows_of_each_kind():
    p = realfeel.plan(cyc(28, 0), C.forecast_hours(240))
    for prod in realfeel.PRODUCTS:
        full = [d for d, e in p[prod].items() if e["full"]]
        assert len(full) == 10 and full[0] == "2026-11-28" and full[-1] == "2026-12-07", prod
    assert p["hi"]["2026-11-28"]["fhrs"] == [12, 15, 18, 21, 24]                         # 3-hourly snapshots, both ends included
    assert p["wc"]["2026-11-28"]["fhrs"] == [3, 6, 9, 12]                                # hour 0 of the run is not processed: one step late is fine
    assert p["wc"]["2026-12-08"] == {"fhrs": [240], "full": False}                       # the run ends at 00Z of the 8th


def test_a_12z_run_has_no_wind_chill_window_on_its_first_day_and_a_06z_run_only_part_of_one():
    p = realfeel.plan(cyc(28, 12), C.forecast_hours(240))
    assert "2026-11-28" not in p["wc"] and p["wc"]["2026-11-29"]["full"] is True            # 00-12Z of the 28th is already past
    assert p["hi"]["2026-11-28"]["full"] is True and p["hi"]["2026-11-28"]["fhrs"] == [3, 6, 9, 12]
    q = realfeel.plan(cyc(28, 6), C.forecast_hours(240))
    assert q["wc"]["2026-11-28"] == {"fhrs": [3, 6], "full": False} and q["hi"]["2026-11-28"]["full"] is True


def test_the_ifs_six_hourly_stretch_still_covers_both_ends_of_a_window():
    fam = families.get("ifs")
    p = realfeel.plan(cyc(28, 0), fam.forecast_hours(240))
    late = [e for d, e in p["hi"].items() if d >= "2026-12-04"]
    assert late and all(e["full"] and len(e["fhrs"]) == 3 for e in late)                 # 12Z, 18Z, 00Z
    assert p["hi"]["2026-11-28"]["fhrs"] == [12, 15, 18, 21, 24]


# ------------------------------------------------------------------ building the daily fields
def snap(t_f, rh=50.0, w_ms=5.0, M=3, ny=2, nx=2):
    return {i: (np.full((ny, nx), (t_f + i - 32) / 1.8 + 273.15, np.float32), np.full((ny, nx), rh, np.float32),
                None if w_ms is None else np.full((ny, nx), w_ms, np.float32)) for i in range(M)}


def make(cyc_=None, fhrs=None, M=3):
    return realfeel.RealFeel(cyc_ or cyc(28, 0), fhrs or C.forecast_hours(24), M, 2, 2)


def test_the_window_keeps_the_highest_heat_index_and_the_lowest_wind_chill():
    r = make()
    for f, t in ((12, 85.0), (15, 95.0), (18, 92.0), (21, 80.0), (24, 70.0)):
        r.step(f, snap(t, rh=60))
    hi = r.items[("hi", "2026-11-28")]
    assert hi["blocks"] == 5 and hi["expected"] == 5 and hi["full"]
    want = f1(realfeel.heat_index_f, 95.0, 60.0)
    assert float((hi["v"][0, 0, 0] - 273.15) * 1.8 + 32) == pytest.approx(want, abs=0.01)
    r2 = make()
    for f, t in ((3, 30.0), (6, 24.0), (9, 18.0), (12, 28.0)):
        r2.step(f, snap(t, w_ms=8.0))
    wc = r2.items[("wc", "2026-11-28")]
    assert float((wc["v"][0, 0, 0] - 273.15) * 1.8 + 32) == pytest.approx(f1(realfeel.wind_chill_f, 18.0, 8.0 * realfeel.MS_TO_MPH), abs=0.01)
    assert wc["blocks"] == 4 and wc["full"]


def test_00z_feeds_both_the_afternoon_window_and_the_next_overnight_window():
    r = make()
    assert sorted(r.step(24, snap(40.0))) == [("hi", "2026-11-28"), ("wbgt", "2026-11-28"), ("wc", "2026-11-29")]


def test_a_member_without_wind_loses_only_the_wind_chill_window():
    r = make()
    s = snap(30.0)
    s[1] = (s[1][0], s[1][1], None)                                                      # member 1 has no wind at 03Z
    r.step(0, snap(30.0)); r.step(3, s)
    assert r.items[("wc", "2026-11-28")]["mask"] == 0b101 | (((1 << 3) - 1) ^ 0b111)     # member 1 out of the 3-member mask
    assert r.items[("wc", "2026-11-28")]["mask"] & 0b111 == 0b101
    assert r.items[("hi", "2026-11-28")]["mask"] == encode.full_mask(3) or r.items[("hi", "2026-11-28")]["blocks"] == 0


def test_a_member_missing_from_an_hour_is_out_of_that_window():
    r = make()
    s = snap(90.0)
    del s[2]
    r.step(15, s)
    assert r.items[("hi", "2026-11-28")]["mask"] & 0b111 == 0b011


def test_incomplete_windows_are_not_available():
    r = make(fhrs=C.forecast_hours(18))                                                  # stops before the 00Z end of the afternoon
    for f in C.forecast_hours(18):
        r.step(f, snap(80.0))
    assert not r.available("hi") and r.available("wc")
    assert r.products() == ["wc"]


def test_file_round_trip(tmp_path):
    r = make()
    for f in (12, 15, 18, 21, 24):
        r.step(f, snap(90.0, rh=70.0))
    dom = C.Domain()
    r2 = realfeel.RealFeel(cyc(28, 0), C.forecast_hours(24), 3, dom.ny, dom.nx)
    for f in (12, 15, 18, 21, 24):
        r2.step(f, snap(90.0, rh=70.0, ny=dom.ny, nx=dom.nx))
    assert r2.write_day(tmp_path, ("hi", "2026-11-28"), dom) > 0
    x = encode.read_bin(tmp_path / "tmp/hi00.bin.gz")
    assert x["kind"] == encode.KIND_TEMP and x["fhr"] == 0 and x["blocks"] == 5
    f = x["t_c"][0, 0, 0] * 1.8 + 32
    assert f == pytest.approx(f1(realfeel.heat_index_f, 90.0 - 0.0, 70.0), abs=0.2)


# ------------------------------------------------------------------ whole runs
class Snap(Fake):
    """Instantaneous inputs: T2 = 20 C + member + 0.1 K per hour, RH2 = 60 %, 10 m wind = 4 m/s + member / 10."""

    def __init__(self, no_wind=(), **kw):
        super().__init__(**kw)
        self.no_wind = set(no_wind)

    def __call__(self, task):
        r = super().__call__(task)
        if r["status"] != "ok":
            return r
        fhr, k = task[3], C.MEMBERS.index(task[2])
        w = None if task[2] in self.no_wind else np.full((NY, NX), 4.0 + k / 10, np.float32)
        return {**r, "t2": np.full((NY, NX), 293.15 + k + fhr / 10, np.float32), "rh2": np.full((NY, NX), 60.0, np.float32), "w10": w}


def test_run_writes_a_file_per_full_window_and_lists_them(tmp_path):
    rc, man = go(tmp_path, Snap(), cycle="2026112800", max_fhr=24)
    t = man["temps"]
    assert rc == 0 and man["complete"] and {"hi", "wc", "wbgt"} <= set(man["products"])
    assert [(e["date"], e["blocks"], e["expected"], e["full"], e["n"]) for e in t["hi"]] == [("2026-11-28", 5, 5, True, 31)]
    assert [e["date"] for e in t["wc"]] == ["2026-11-28", "2026-11-29"] and t["wc"][1]["full"] is False and t["wc"][1]["blocks"] == 1
    hi = encode.read_bin(tmp_path / man["base"] / t["hi"][0]["file"])
    # the hottest member (index 30) at the last snapshot (f024)
    t_f = (293.15 + 30 + 2.4 - 273.15) * 1.8 + 32
    assert hi["t_c"][30, 3, 3] * 1.8 + 32 == pytest.approx(f1(realfeel.heat_index_f, t_f, 60.0), abs=0.2)
    assert hi["mask"] == (1 << 31) - 1


def test_a_run_without_wind_still_publishes_heat_products(tmp_path):
    rc, man = go(tmp_path, Snap(no_wind=set(C.MEMBERS)), cycle="2026112800", max_fhr=24)
    assert rc == 0 and "hi" in man["products"] and "wbgt" in man["products"] and "wc" not in man["products"]
    assert all(e["file"] is None and e["n"] == 0 for e in man["temps"]["wc"])


def test_a_member_without_wind_is_left_out_of_wind_chill_only(tmp_path):
    rc, man = go(tmp_path, Snap(no_wind={"p07"}), cycle="2026112800", max_fhr=24)
    k = C.MEMBERS.index("p07")
    wc, hi = man["temps"]["wc"][0], man["temps"]["hi"][0]
    assert wc["n"] == 30 and not (wc["mask"] >> k & 1) and hi["n"] == 31


def test_a_model_without_these_inputs_publishes_none(tmp_path):
    rc, man = go(tmp_path, Fake(), cycle="2026112800", max_fhr=24)
    assert rc == 0 and not ({"hi", "wc", "wbgt"} & set(man["products"]))


def test_resuming_matches_an_uninterrupted_run(tmp_path):
    live = tmp_path / "live"
    go(live, Snap(), cycle="2026112800", max_fhr=18)
    handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=str(live))
    handler.log_message = lambda *a, **k: None
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        rc, resumed = go(tmp_path / "resumed", Snap(), cycle="2026112800", max_fhr=24, reuse_from=f"http://127.0.0.1:{srv.server_address[1]}")
    finally:
        srv.shutdown()
    _, full = go(tmp_path / "full", Snap(), cycle="2026112800", max_fhr=24)
    assert resumed["reused_hours"] > 0
    for p in ("hi", "wc", "wbgt"):
        assert resumed["temps"][p] == full["temps"][p], p
        for e in full["temps"][p]:
            if e["file"]:
                a = encode.read_bin(tmp_path / "resumed" / resumed["base"] / e["file"])
                b = encode.read_bin(tmp_path / "full" / full["base"] / e["file"])
                assert np.allclose(a["t_c"], b["t_c"], atol=0.001, equal_nan=True), e["file"]
