"""The fingerprint of the agreed whole map (studies/planet/fingerprint.py)."""
import json

import numpy as np

from studies.planet import fingerprint as fp


def _run(tmp_path, bump=0.0):
    h = np.full((8, 8), -50.0, np.float32)
    h[2:5, 2:6] = 100.0 + bump
    lid = np.where(h > 0, 0, 255).astype(np.uint8)
    p = tmp_path / f"run{bump}.npz"
    np.savez(p, h=h, units=np.zeros((8, 8), np.uint8), land_id=lid, lands=np.array(["north"]), dx=64.0)
    return p


def test_same_file_same_fingerprint_and_a_changed_height_shows(tmp_path):
    a, b = fp.fingerprint(_run(tmp_path)), fp.fingerprint(_run(tmp_path, 1.0))
    assert fp.differences(a, a) == []
    assert a["land_km2"] == round(12 * 64 * 64 / 1e6, 1) and a["lands"]["north"][1] == 100.0
    d = fp.differences(b, a)
    assert "array h" in d and any(x.startswith("north") for x in d)


def test_the_agreed_fingerprint_is_on_file_and_complete():
    want = json.loads(fp.BASE.read_text())
    assert set(want["arrays"]) >= {"h", "units", "rain", "temp"} and want["shape"] == [3584, 3600]
    assert len(want["lands"]) == 10
