"""The cold north-west island (PROPOSAL, studies/layout/cold_island): switched off, nothing changes."""
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import yaml

from sim import climate as CL

ROOT = Path(__file__).resolve().parent.parent


def test_cold_sea_absent_changes_nothing():
    rng = np.random.default_rng(0)
    h = rng.uniform(-200, 1500, (40, 50))
    lat = np.linspace(63, 60, 40)[:, None] * np.ones((1, 50))
    a = CL.surface_temperature(h, 64.0, lat, [[50, 11.4], [62, 7.0]])
    b = CL.surface_temperature(h, 64.0, lat, [[50, 11.4], [62, 7.0]], cold_seas=None, origin=(-121e3, -96e3))
    c = CL.surface_temperature(h, 64.0, lat, [[50, 11.4], [62, 7.0]], cold_seas=[], origin=(-121e3, -96e3))
    assert np.array_equal(a, b) and np.array_equal(a, c)


def test_cold_sea_core_and_fade():
    tg = [dict(path_km=[[-120, -96], [-110, -90]], core_km=2, fade_km=5, cool_c=3.5)]
    dx = 500.0
    cool = CL.cold_sea_cooling((60, 60), dx, (-130e3, -100e3), tg)
    def at(x, y):
        return cool[int((y * 1000 + 100e3) // dx), int((x * 1000 + 130e3) // dx)]
    assert abs(at(-115, -93) - 3.5) < 0.05          # on the line
    assert at(-105, -80) == 0.0                     # far beyond the fade
    assert 0 < at(-115, -88.5) < 3.5                # inside the fade


def test_builder_off_is_byte_identical(tmp_path):
    """The builder with the switch off gives back the committed config exactly, and on then off returns it too."""
    cfg = (ROOT / "config" / "planet.yaml").read_text()
    work = tmp_path / "repo"
    (work / "config").mkdir(parents=True)
    (work / "config" / "planet.yaml").write_text(cfg)
    script = ROOT / "studies" / "layout" / "cold_island" / "build.py"
    env = {k: v for k, v in os.environ.items() if not k.startswith("CI_")}
    subprocess.run([sys.executable, str(script)], cwd=work, env=env, check=True, capture_output=True)
    assert (work / "config" / "planet.yaml").read_text() == cfg
    for variant in ("volcano", "fragment", "tundra"):
        subprocess.run([sys.executable, str(script)], cwd=work, env={**env, "CI_PROPOSAL": "1", "CI_VARIANT": variant},
                       check=True, capture_output=True)
        on = yaml.safe_load((work / "config" / "planet.yaml").read_text())
        assert on["lands"][-1] == "cold_isle"
        assert on["climate_proposal"]["climate"]["cold_seas"][0]["cool_c"] == 3.5
        named = [c["name"] for c in on["chains"]] + [p["name"] for p in on["provinces"]]
        assert "cold_isle" in named
        subprocess.run([sys.executable, str(script)], cwd=work, env=env, check=True, capture_output=True)
        assert (work / "config" / "planet.yaml").read_text() == cfg


def test_committed_config_has_switch_off():
    cfg = yaml.safe_load((ROOT / "config" / "planet.yaml").read_text())
    assert "cold_isle" not in cfg["lands"]
    assert "cold_seas" not in (cfg["climate_proposal"].get("climate") or {})
    assert "cold_island" in cfg["run"]["boxes"]
    box = cfg["run"]["boxes"]["cold_island"]
    assert box[0] >= -121.5 and box[2] >= -96.5


def test_land_rule_no_trees_only_on_its_land():
    from sim import veg as VG
    cfg = {"land_rules": {"cold_isle": {"no_trees": True, "tree_canopy_min": 0.4}},
           "communities": {"fell": {"canopy": 0.01}, "scrub": {"canopy": 0.3}, "birch": {"canopy": 0.5}}}
    names = ["fell", "scrub", "birch"]
    S = np.ones((3, 4), np.float32)
    S[:2, 3] = 0.0                                   # cell 3: only birch can grow there, so it keeps it
    flat = np.arange(4)
    f = {"land_id": np.array([0, 1, 1, 1]), "lands": np.array(["north", "cold_isle"])}
    VG.land_rules(S, names, flat, f, cfg, log=lambda *a: None)
    assert S[2, 0] == 1.0                            # north keeps its birch
    assert S[2, 1] == 0.0 and S[2, 2] == 0.0         # no birch on the island
    assert S[1, 1] == 1.0                            # scrub stays
    assert S[2, 3] == 1.0
    S2 = np.ones((3, 4), np.float32)
    VG.land_rules(S2, names, flat, {"land_id": f["land_id"], "lands": np.array(["north", "west"])}, cfg, log=lambda *a: None)
    assert (S2 == 1).all()                           # the island absent: nothing changes
