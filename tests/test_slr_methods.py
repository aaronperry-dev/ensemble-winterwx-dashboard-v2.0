"""Snow-to-liquid ratio methods beyond Kuchera: KAKQ (850-700 hPa thickness) and Cobb (humidity-weighted layer ratios)."""
import numpy as np
import pytest

from pipeline import bourgouin as B
from pipeline import config as C
from pipeline import encode
from tests.test_policy import NX, NY, Fake, go

LEV = list(C.PLEVELS)


def column(t_c, rh=100.0, ps=1000.0, t2=None, n=2, tlev=None):
    """(profile p, tc, rh) of an isothermal column (or `tlev` per level) on an n-cell grid."""
    tl = np.array([t_c if tlev is None else tlev[i] for i in range(len(LEV))], float)
    t_lev = np.repeat((tl + 273.15)[:, None], n, axis=1)
    rh_lev = np.full((len(LEV), n), rh)
    return B.build_profile(LEV, t_lev, rh_lev, np.full(n, (t_c if t2 is None else t2) + 273.15), np.full(n, rh), np.full(n, ps))


def test_kakq_coefficients_are_pinned():
    assert (C.KAKQ_A, C.KAKQ_B) == (-0.1621, 257.98) and C.KAKQ_RANGE == (3.0, 40.0)


def test_kakq_follows_the_850_700_thickness():
    p, tc, rh = column(-10.0, rh=1.0)                                         # dry isothermal -10 C: thickness = Rd/g * T * ln(850/700)
    thk = B.RD / B.G * 263.15 * np.log(850 / 700)
    want = C.KAKQ_A * thk + C.KAKQ_B
    got = B.kakq_slr(p, tc, rh, LEV)
    assert thk == pytest.approx(1495, abs=2) and got[0] == pytest.approx(want, abs=0.4) and 14 < got[0] < 17
    colder, warmer = B.kakq_slr(*column(-25.0, rh=1.0), LEV)[0], B.kakq_slr(*column(-3.0, rh=1.0), LEV)[0]
    assert colder > got[0] > warmer                                           # a thinner (colder) layer gives fluffier snow


def test_kakq_is_clamped_and_undefined_without_850_hpa():
    assert B.kakq_slr(*column(10.0, rh=1.0), LEV)[0] == C.KAKQ_RANGE[0]       # warm thick layer: floor
    assert B.kakq_slr(*column(-60.0, rh=1.0), LEV)[0] == C.KAKQ_RANGE[1]      # very cold: ceiling
    assert np.isnan(B.kakq_slr(*column(-10.0, rh=1.0, ps=800.0), LEV)).all()  # surface above 850 hPa (high terrain)


def test_cobb_layer_table_is_the_2011_nws_mdl_table():
    assert len(C.COBB_T_C) == len(C.COBB_LSR) == 19
    t, r = dict(zip(C.COBB_T_C, C.COBB_LSR)), None
    assert t[-16] == 26 and t[-14] == 22.5 and t[-18] == 23 and t[0] == 3 and t[1] == 0 and t[-2] == 7 and t[-30] == 7.2
    assert list(C.COBB_T_C) == sorted(C.COBB_T_C)
    assert C.COBB_RHI_MIN == 90.0 and C.COBB_RANGE == (3.0, 30.0)


def test_cobb_saturated_dendrite_layer_gives_a_high_ratio():
    got = B.cobb_slr(*column(-15.0, rh=100.0))
    assert got[0] == pytest.approx(24.25, abs=0.2)                            # halfway between the -16 (26) and -14 (22.5) entries
    assert B.cobb_slr(*column(-5.0, rh=100.0))[0] < 10                        # needle / plate temperatures: a heavier snow


def test_cobb_dry_column_falls_back_to_the_surface_temperature_and_warm_is_floored():
    dry = B.cobb_slr(*column(-5.0, rh=20.0))
    assert dry[0] == pytest.approx(8.75, abs=0.05)                            # -5 C sits between the -6 (9) and -4 (8.5) entries
    assert B.cobb_slr(*column(3.0, rh=100.0))[0] == C.COBB_RANGE[0]


def test_cobb_weights_layers_by_depth_and_ignores_dry_air_aloft():
    # a saturated cold slab near the ground (about -15 C), warm dry air above: the cloud is what counts
    tlev = [-15.0 if l >= 800 else -4.0 for l in LEV]
    p, tc, rh = column(-15.0, tlev=tlev)
    rh[p < 790] = 10.0
    got = B.cobb_slr(p, tc, rh)[0]
    assert 22 < got < 27


def test_classify_profiles_reports_all_three_ratios():
    L, n = len(LEV), 3
    t_lev = np.full((L, 1, n), 258.15, np.float32)
    rh_lev = np.full((L, 1, n), 100.0, np.float32)
    probs, slr, diag = B.classify_profiles(np.asarray(LEV, float), t_lev, rh_lev, np.full((1, n), 258.15, np.float32),
                                           np.full((1, n), 100.0, np.float32), np.full((1, n), 100000.0, np.float32))
    assert diag["slr_kakq"].shape == (1, n) and diag["slr_cobb"].shape == (1, n) and slr.shape == (1, n)
    assert np.isfinite(diag["slr_kakq"]).all() and np.isfinite(diag["slr_cobb"]).all()


# ------------------------------------------------------------------ whole runs
class Snowy(Fake):
    """All-snow cells with a different ratio per method: Kuchera 12, KAKQ 20, Cobb 8 (KAKQ NaN in one cell = 850 hPa underground)."""

    def __call__(self, task):
        r = super().__call__(task)
        if r["status"] != "ok":
            return r
        probs = np.zeros((4, NY, NX), np.uint8)
        probs[1] = 100
        kakq = np.full((NY, NX), 20.0, np.float32)
        kakq[3, 3] = np.nan
        return {**r, "probs": probs, "slr": np.full((NY, NX), 12.0, np.float32), "slr_kakq": kakq, "slr_cobb": np.full((NY, NX), 8.0, np.float32)}


def test_each_method_accumulates_its_own_snowfall(tmp_path):
    rc, man = go(tmp_path, Snowy(), cycle="2026112800", max_fhr=12)
    assert rc == 0 and man["scales"]["snow_arrays"] == C.SNOW_METHOD_ARRAYS
    d = encode.read_bin(tmp_path / man["base"] / "cum/f012.bin.gz")
    swe_in_snow_cm = d["swe_mm"] / 10.0                                       # mm liquid -> cm of water; times the ratio = cm of snow
    kuch, kakq, cobb = d["snow_cm"][:, 5, 5], d["snow_kakq_cm"][:, 5, 5], d["snow_cobb_cm"][:, 5, 5]
    assert np.allclose(kuch, swe_in_snow_cm[:, 5, 5] * 12, rtol=0.03, atol=0.3)
    assert np.allclose(kakq, swe_in_snow_cm[:, 5, 5] * 20, rtol=0.03, atol=0.3)
    assert np.allclose(cobb, swe_in_snow_cm[:, 5, 5] * 8, rtol=0.03, atol=0.3)
    assert np.allclose(d["snow_kakq_cm"][:, 3, 3], d["snow_cm"][:, 3, 3], atol=0.15)    # NaN ratio -> the Kuchera ratio


def test_methods_default_to_the_kuchera_ratio_when_a_model_supplies_none(tmp_path):
    rc, man = go(tmp_path, Fake(), cycle="2026112800", max_fhr=6)
    d = encode.read_bin(tmp_path / man["base"] / "cum/f006.bin.gz")
    assert rc == 0 and np.array_equal(d["snow_kakq_cm"], d["snow_cm"]) and np.array_equal(d["snow_cobb_cm"], d["snow_cm"])


# ------------------------------------------------------------------ climatological ratio grid
def test_climatology_file_is_built_from_the_csv_and_ships_with_the_site():
    import json
    import build_slr_climo as K
    from pipeline import site
    offices = K.load_offices(K.HERE / "slr_climo_offices.csv")
    assert len(offices) == 11 and {o[0] for o in offices} >= {"CAR", "GYX", "BOX", "BTV", "ALY", "BUF"}
    assert dict((o[0], o[3]) for o in offices)["CAR"] == 12.3 and dict((o[0], o[3]) for o in offices)["BOX"] == 10.7
    dom = C.Domain()
    grid = K.build(offices, dom)
    assert grid.shape == (dom.ny, dom.nx) and 10.5 < grid.min() and grid.max() < 16.0
    shipped = json.loads((K.HERE / "slr_climo.json").read_text())
    assert shipped["domain"] == dom.to_dict() and np.array_equal(np.rint(grid * 10).astype(int).ravel(), np.array(shipped["tenths"]))
    assert "slr.js" in site.ASSETS and "slr_climo.json" in site.ASSETS
    far = grid[int((dom.lat_north - 58) / dom.res), int((-85 - dom.lon_west) / dom.res)]
    assert far == pytest.approx(K.BACKGROUND, abs=0.05)                                    # nothing near: fades to the 13:1 background
