"""The shared porous-pond rule (sim/ponds.py) matches the islands session's inline rule in sim/reef8.py (19 December)."""
import numpy as np
from scipy import ndimage as ndi

from sim import ponds

NAMES = ["granite", "basalt", "tuff", "limestone"]


def islands_inline(d, c, names):
    """A copy of the porous part of sim/reef8.py main() on claude/m3-islands (1a736ea)."""
    h, sea, units = d["h"], d["ocean"], d["units"]
    porous = np.isin(units, [names.index(n) for n in c["porous_rocks"] if n in names])
    porous = ndi.maximum_filter(porous, size=9)
    keep_l = np.zeros(h.shape, bool)
    X_, Y_ = np.meshgrid(float(d["x0"]) + (np.arange(h.shape[1]) + 0.5) * float(d["dx"]),
                         float(d["z0"]) + (np.arange(h.shape[0]) + 0.5) * float(d["dx"]))
    for kx, ky in c.get("crater_lakes", []):
        keep_l |= np.hypot(X_ - kx * 1000, Y_ - ky * 1000) < 300
    dry = porous & (d["surf"] > h + 0.1) & ~sea & ~keep_l & (h > c["porous_dry_above_m"])
    lab_k, nk = ndi.label((d["surf"] > h + 0.1) & ~sea)
    if nk:
        dry = np.concatenate([[False], ndi.maximum(dry, lab_k, np.arange(1, nk + 1)) > 0])[lab_k]
    return dry


def tile(seed):
    rng = np.random.default_rng(seed)
    n = 160
    h = ndi.gaussian_filter(rng.standard_normal((n, n)), 6) * 400 + 30
    surf = np.maximum(h, ndi.grey_closing(h, size=(9, 9)))            # fill some hollows into ponds
    units = ndi.zoom(rng.integers(0, 4, (8, 8)), n // 8, order=0)
    return dict(h=h, surf=surf, units=units, ocean=h < 0, dx=np.float32(8.0), x0=np.float32(-500.0), z0=np.float32(200.0))


def test_matches_islands_rule_cell_for_cell():
    c = dict(porous_rocks=["basalt", "tuff", "ash"], porous_dry_above_m=20, crater_lakes=[[0.0, 0.8]])
    for seed in range(5):
        d = tile(seed)
        got, rep = ponds.dry_porous_ponds(d, c, NAMES)
        want = islands_inline(d, c, NAMES)
        assert rep["before"] > 0
        assert np.array_equal(got, want)


def test_optional_keys_only_drain_more_or_keep_named():
    d = tile(1)
    base = dict(porous_rocks=["basalt", "tuff"], porous_dry_above_m=20)
    core, _ = ponds.dry_porous_ponds(d, base, NAMES)
    ext, rep = ponds.dry_porous_ponds(d, dict(base, min_pond_m2=2000, keep_lagoons=0, keep_tarns=0), NAMES)
    assert (ext >= core).all() and ext.sum() > core.sum()
    assert d["surf"] is not None and "kept" in rep


def test_crater_keep_whole_keeps_lake_that_spills_past_the_disc():
    d = tile(0)
    c = dict(porous_rocks=["granite", "basalt", "tuff", "limestone"], porous_dry_above_m=-1e9)
    dry_all, rep = ponds.dry_porous_ponds(d, c, NAMES)
    lab, n = ndi.label((d["surf"] > d["h"] + 0.1) & ~d["ocean"])
    big = 1 + int(np.argmax(ndi.sum(np.ones_like(lab), lab, np.arange(1, n + 1))))
    r, k = np.argwhere(lab == big)[0]                                # one cell of the biggest lake: a crater disc there
    xy = [[(float(d["x0"]) + (k + 0.5) * 8) / 1000, (float(d["z0"]) + (r + 0.5) * 8) / 1000]]
    off, _ = ponds.dry_porous_ponds(d, dict(c, crater_lakes=xy), NAMES)
    on, _ = ponds.dry_porous_ponds(d, dict(c, crater_lakes=xy, crater_keep_whole=True), NAMES)
    assert off[lab == big].all()                                       # cell by cell: the part past the disc drains it
    assert not on[lab == big].any()                                    # whole: the lake stays
    rr, kk = np.mgrid[:lab.shape[0], :lab.shape[1]]
    disc = np.hypot(rr - r, kk - k) * 8 < 300
    far = ~np.isin(lab, np.unique(lab[disc]))                          # lakes not touching the disc are unchanged
    assert np.array_equal(on & far, off & far)
