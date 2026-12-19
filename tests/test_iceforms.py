"""Ice forms and today's snow at 8 m (sim/iceforms.py, sim/snow.py; PROPOSAL, iteration 6)."""

from pathlib import Path

import numpy as np
import pytest
import yaml

from sim import iceforms as IF
from sim import snow as SN

ROOT = Path(__file__).resolve().parents[1]
CFG = IF.load_cfg()


def test_noise_is_keyed_on_world_position():
    x = np.arange(0, 4000, 8.0) - 71234.0
    y = np.arange(0, 3000, 8.0) - 60111.0
    X, Y = np.meshgrid(x, y)
    a = IF.noise(X, Y, 300.0, 7, octaves=2)
    b = IF.noise(X[100:, 50:], Y[100:, 50:], 300.0, 7, octaves=2)      # a crop that starts elsewhere
    assert np.array_equal(a[100:, 50:], b)
    assert 0.5 < a.std() < 2.0


def test_cirque_wall_profile_is_concave_and_capped():
    c = CFG["cirques"]
    s = np.arange(0, 1000, 4.0)
    z = IF.wall_profile(s, c)
    g = np.diff(z) / 4.0
    assert np.all(np.diff(g) >= -1e-9)                                   # steepens upward
    assert g.max() <= np.tan(np.radians(c["wall_max_deg"])) + 1e-6
    assert g[0] == pytest.approx(np.tan(np.radians(c["wall_base_deg"])), abs=0.02)


def test_water_keeps_deep_hollows_and_fills_shallow_ones():
    n, dx = 200, 8.0
    yy, xx = np.mgrid[:n, :n] * dx
    h = 100 + 0.02 * xx                                                  # a slope draining west
    deep = np.hypot(xx - 800, yy - 800) < 60                             # 11,000 m2, 5 m deep
    shallow = np.hypot(xx - 400, yy - 400) < 60                          # 0.5 m deep
    h = h - 5.0 * deep - 0.5 * shallow
    t = dict(dx=dx, ocean=np.zeros(h.shape, bool), lake64=np.zeros(h.shape, bool), XX=xx - 71000.0, YY=yy - 60000.0, seed=1)
    rep = {}
    g, surf, lake = IF.water(t, h, CFG["water"], rep)
    assert lake[100, 100] and not lake[50, 50]
    assert g[50, 50] >= h[50, 50]                                        # the shallow hollow is filled
    assert 1 <= rep["lakes_n"] <= 3                                      # ragged shores may cut off a pond or two


def test_flow_area_sums_to_the_raster():
    rng = np.random.default_rng(1)
    h = rng.random((120, 150)) * 5 + np.linspace(0, 300, 150)[None, :]
    sea = np.zeros(h.shape, bool)
    recv, area, zf = IF.flow(h, sea, 8.0)
    assert area.max() <= h.size * 64 + 1e-6
    assert np.all(zf >= h - 1e-9)
    assert recv.shape == (h.size,)


def test_snowline_from_ohmura():
    c = {**CFG["snow"], "precip_share": 1.0}                            # the relation itself, before the calibration
    # Ohmura et al. (1992): 2,000 mm a year needs a summer mean of about 4.07 C at the equilibrium line
    h = np.array([0.0])
    t_ann = 4.073 - c["summer_warmer_c"]
    ela = SN.ela_regional(h, np.array([2.0]), np.array([t_ann]), c)
    assert ela[0] == pytest.approx(0.0, abs=5.0)
    ela_dry = SN.ela_regional(h, np.array([1.0]), np.array([t_ann]), c)
    assert ela_dry[0] > ela[0] + 100                                     # drier ground has a higher snowline
    cal = SN.ela_regional(h, np.array([5.0]), np.array([7.6 - 0.006 * 1200]), CFG["snow"])   # Alfotbreen's climate at 1,200 m
    assert abs(cal[0]) < 250                                             # its snowline lies near 1,200 m


def test_shade_index():
    c = CFG["snow"]
    n, dx = 60, 8.0
    yy, xx = np.mgrid[:n, :n] * dx
    flat = np.zeros((n, n))
    north = yy * 0.7                                                    # rises southward: the slope faces north
    south = -yy * 0.7
    lat = np.full((n, n), 60.0)
    assert SN.sun_index(flat, dx, lat, c)[30, 30] == pytest.approx(1.0, abs=1e-6)
    assert SN.sun_index(north, dx, lat, c)[30, 30] < 0.6 < 1.0 < SN.sun_index(south, dx, lat, c)[30, 30]


def test_region_hook_is_off_by_default():
    cfg = yaml.safe_load((ROOT / "config" / "planet.yaml").read_text())
    assert cfg["region"]["iceforms"]["enabled"] is False
    assert "ICE FORMS HOOK" in (ROOT / "sim" / "region.py").read_text()


@pytest.mark.skipif(not (ROOT / "out" / "planet" / "L0_64.npz").exists(), reason="needs the whole map (python3 -m sim.planet full)")
@pytest.mark.skipif(not (ROOT / "out" / "iceforms" / "cirque_library.npz").exists(), reason="needs the cirque library (python3 -m studies.iceforms.real lyngen lofoten jostedal milford; python3 -m sim.cirquestamp build)")
def test_overlapping_tiles_agree(tmp_path, monkeypatch):
    """Two 6 km tiles overlapping by 3 km: at least 98.8 % of land cells in the overlap within 1 m."""
    monkeypatch.setattr(IF, "OUT", tmp_path)
    cfg = IF.load_cfg()
    a = np.load(IF.run("a", (-76.0, -70.0, -66.0, -60.0), cfg, log=lambda *_: None))
    b = np.load(IF.run("b", (-73.0, -67.0, -66.0, -60.0), cfg, log=lambda *_: None))
    off = int(round((float(b["x0"]) - float(a["x0"])) / 8))
    ha, hb = a["h"][:, off:], b["h"][:, : a["h"].shape[1] - off]
    land = ~a["ocean"][:, off:]
    assert (np.abs(ha - hb)[land] <= 1.0).mean() >= 0.988
