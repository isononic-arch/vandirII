"""Rock fabric at 8 m (sim/fabric.py): keyed on world position, local, and leaves flats and water alone."""

import numpy as np

from sim import fabric


def _slope(nx=160, ny=120, dx=8.0):
    x = np.arange(nx) * dx
    h = np.tile(np.clip((x - 300) * 1.2, 0, None), (ny, 1)) + 5.0        # flat, then a 50 degree wall
    return h


def _run(h, x0, z0, units=None, ocean=None):
    names = ["gneiss"]
    u = np.zeros(h.shape, np.uint8) if units is None else units
    oc = np.zeros(h.shape, bool) if ocean is None else ocean
    return fabric.apply(h, np.zeros(h.shape), oc, u, names, x0, z0, 8.0, world=False, joint_az=[28, -58], log=lambda *a, **k: None)


def test_hash_is_stable():
    a = fabric.hash01(np.uint64(5), np.array([1, 2, 3]), np.array([-4, 0, 9]))
    b = fabric.hash01(np.uint64(5), np.array([1, 2, 3]), np.array([-4, 0, 9]))
    assert np.array_equal(a, b) and (a >= 0).all() and (a < 1).all()
    assert fabric.hash01(np.uint64(6), np.array([1]), np.array([-4]))[0] != a[0]


def test_overlapping_tiles_agree():
    h = _slope(200, 120)
    full, *_ = _run(h, 1000.0, 2000.0)
    part, *_ = _run(h[:, 40:], 1000.0 + 40 * 8, 2000.0)
    # away from the part's own edges (the exposure and scree look a few cells around)
    a, b = full[20:-20, 100:180], part[20:-20, 60:140]
    assert np.mean(np.abs(a - b) <= 1.0) > 0.99


def test_flats_and_water_untouched_and_wall_roughened():
    h = _slope()
    oc = np.zeros(h.shape, bool)
    oc[:, :10] = True
    h[:, :10] = -20
    new, sed, f, st = _run(h, 0.0, 0.0, ocean=oc)
    assert np.array_equal(new[oc], h[oc].astype(np.float32))
    assert np.abs(new[:, 12:30] - h[:, 12:30]).max() < 0.5            # flat ground far from the wall
    wall = slice(50, 110)
    d = (new - h)[10:-10, wall]
    assert d.std() > 2.0                                              # real relief added on the wall
    assert abs(d.mean()) < 6.0                                        # without moving the wall far


def test_ribs_keyed_on_world_position_and_fade_with_strength():
    x, y = np.meshgrid(-70000 + np.arange(120) * 8.0, -65000 + np.arange(100) * 8.0)
    a = fabric.ribs(x, y, 28.0, 1.0)
    b = fabric.ribs(x[:, 40:], y[:, 40:], 28.0, 1.0)
    assert np.allclose(a[:, 40:], b)                          # tiles agree
    assert 0.2 < a.std() < 3.0 and abs(a.mean()) < 1.0
    assert np.abs(fabric.ribs(x, y, 28.0, 0.0)).max() == 0.0  # none in weak zones


def test_canyons_dry_profile_grades_from_exit():
    """The dry inland profile: a limestone valley draining off a non-limestone trunk is lowered from the trunk's
    ground upward, never below it, and nothing outside limestone moves."""
    from sim import canyons
    c = canyons.merged(fabric.load_cfg()["canyons"], "dry_inland")
    assert c["base"] == "exit" and c["backfill"]["enabled"] is False and c["graded"]["ks"] == 40.0
    n, dx = 160, 8.0
    y, x = np.mgrid[0:n, 0:n] * dx
    h = 100.0 + 0.05 * x + 6.0 * np.abs(y - n * dx / 2) / 10.0      # a valley running to the left edge, rising east
    units = np.full((n, n), 6, np.uint8)                              # limestone
    units[:, :20] = 5                                                 # shale where the valley leaves the limestone
    d = dict(h=h.astype(np.float32), dx=np.array(8), x0=np.array(0), z0=np.array(0), units=units,
             ocean=np.zeros((n, n), bool))
    out, f, st = canyons.apply(d, c)
    assert np.all(out <= d["h"] + 1e-4)
    assert np.allclose(out[:, :10], d["h"][:, :10])
    assert out.min() >= d["h"][:, 20:].min() - 60.0
