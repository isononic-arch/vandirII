"""The M1 block writer: NBT, region files, chunk encoding, datapacks and the test world's seams."""
import json
from pathlib import Path

import numpy as np
import pytest

from render import anvil, chunks, nbt

ROOT = Path(__file__).resolve().parents[1]
DP = ROOT / "render" / "datapack"


def test_nbt_round_trip():
    v = {"a": nbt.Byte(-3), "b": nbt.Short(300), "c": nbt.Int(-70000), "d": nbt.Long(1 << 40), "e": nbt.Float(1.5),
         "f": nbt.Double(-2.25), "s": "minecraft:stone", "l": nbt.List(nbt.STRING, ["x", "y"]),
         "n": {"m": nbt.List(nbt.COMPOUND, [{"q": 1}])}, "ia": np.arange(5, dtype=">i4"),
         "la": np.array([-1, 2**62], dtype=">i8"), "ba": np.array([1, -2], dtype=">i1")}
    name, back = nbt.loads(nbt.dumps(v, "root"))
    assert name == "root"
    assert back["c"] == -70000 and back["d"] == 1 << 40 and back["s"] == "minecraft:stone"
    assert list(back["l"]) == ["x", "y"] and back["n"]["m"][0]["q"] == 1
    assert np.array_equal(back["la"], v["la"]) and np.array_equal(back["ba"], v["ba"])


@pytest.mark.parametrize("bits", [1, 4, 5, 7, 12])
def test_pack_round_trip(bits):
    rng = np.random.default_rng(bits)
    idx = rng.integers(0, 1 << bits, size=(3, 4096)).astype(np.uint64)
    packed = chunks.pack_indices(idx, bits, 4096)
    assert packed.shape[1] == -(-4096 // (64 // bits))
    for r in range(3):
        assert np.array_equal(chunks.unpack_indices(packed[r], bits, 4096), idx[r].astype(np.int64))


def test_lz4_block_round_trip():
    pytest.importorskip("lz4")
    pytest.importorskip("xxhash")
    raw = bytes(range(256)) * 700 + b"\0" * 100000
    assert anvil.lz4_block_decompress(anvil.lz4_block_compress(raw)) == raw


def _synthetic(tmp_path, kind):
    pal = chunks.Palette(["minecraft:air", "minecraft:bedrock", "minecraft:stone", "minecraft:water",
                          ("minecraft:grass_block", {"snowy": "true"})])
    x = np.arange(512)
    X, Z = np.meshgrid(x, x)
    top = (20 + (X // 4) % 120 + Z // 64).astype(np.int32)

    def layer(y0, n):
        Y = np.arange(y0, y0 + n)[:, None, None]
        out = np.full((n, 512, 512), 2, np.uint8)
        out = np.where(Y == top, 4, out)
        out = np.where((Y > top) & (Y <= 63), 3, out)
        out = np.where(Y > np.maximum(top, 63), 0, out)
        out = np.where(Y == -64, 1, out)
        return out.astype(np.uint8)

    biome = np.full((32, 32), "minecraft:plains", object)
    cols = chunks.RegionColumns(layer, np.maximum(top, 63), top, biome)
    payloads, _ = chunks.encode_region(-3, 2, cols, pal, kind)
    path = tmp_path / anvil.region_name(-3, 2)
    sizes = anvil.write_region(path, payloads, kind)
    return path, top, sizes


@pytest.mark.parametrize("kind", [anvil.ZLIB, anvil.NONE])
def test_region_round_trip(tmp_path, kind):
    path, top, sizes = _synthetic(tmp_path, kind)
    assert sizes["file"] % 4096 == 0 and sizes["file"] == path.stat().st_size
    raw = anvil.read_region(path)
    assert len(raw) == 1024
    rng = np.random.default_rng(0)
    for _ in range(40):
        lx, lz = (int(v) for v in rng.integers(0, 32, 2))
        x, z = (int(v) for v in rng.integers(0, 16, 2))
        c = chunks.decode_chunk(raw[(lx, lz)])
        root = c["root"]
        assert root["DataVersion"] == chunks.DATA_VERSION
        assert root["xPos"] == -3 * 32 + lx and root["zPos"] == 2 * 32 + lz and root["yPos"] == -4
        t = int(top[lz * 16 + z, lx * 16 + x])
        assert chunks.block_at(c, x, -64, z) == "minecraft:bedrock"
        assert chunks.block_at(c, x, t - 1, z) == "minecraft:stone"
        assert chunks.block_at(c, x, t, z) == "minecraft:grass_block[snowy=true]"
        above = chunks.block_at(c, x, t + 1, z)
        assert above == ("minecraft:water" if t + 1 <= 63 else "minecraft:air")
        assert chunks.block_at(c, x, 2000, z) == "minecraft:air"
        hm = chunks.unpack_indices(root["Heightmaps"]["OCEAN_FLOOR"], 12, 256)
        assert hm[z * 16 + x] == t - chunks.MIN_Y + 1


def test_mixed_palette_wraps_plain_strings(tmp_path):
    """26.x writes a palette with any {id, properties} entry as a list of compounds, wrapping plain names as {'': name}."""
    path, _, _ = _synthetic(tmp_path, anvil.ZLIB)
    root = chunks.decode_chunk(anvil.read_region(path)[(0, 0)])["root"]
    pals = [s["block_states"]["palette"] for s in root["sections"]]
    plain = [p for p in pals if p.tag_id == nbt.STRING]
    wrapped = [p for p in pals if p.tag_id == nbt.COMPOUND]
    assert plain and wrapped                       # bedrock and stone: strings; with the snowy grass: compounds
    pal = wrapped[0]
    assert any("" in e for e in pal) and any(e.get("id") == "minecraft:grass_block" for e in pal)


def test_height_datapack():
    dt = json.loads((DP / "vandir_height/data/minecraft/dimension_type/overworld.json").read_text())
    assert dt["min_y"] == -64 and dt["min_y"] + dt["height"] - 1 == 2031
    assert dt["height"] % 16 == 0 and dt["logical_height"] == dt["height"] and dt["height"] <= 4064


@pytest.mark.parametrize("pack,path", [
    ("vandir_sea_preset", "data/vandir/worldgen/world_preset/open_sea.json"),
    ("vandir_sea_dimension", "data/minecraft/dimension/overworld.json")])
def test_sea_generator_layers(pack, path):
    d = json.loads((DP / pack / path).read_text())
    gen = d["dimensions"]["minecraft:overworld"]["generator"] if "dimensions" in d else d["generator"]
    layers = gen["settings"]["layers"]
    y = -64
    floor = None
    for lay in layers:
        if lay["block"] != "minecraft:water":
            floor = y + lay["height"] - 1
        y += lay["height"]
    assert layers[0]["block"] == "minecraft:bedrock"
    assert floor == -50 and y - 1 == 62            # sand floor at y -50, water up to y 62 (Nick, 18 December 2026)
    assert gen["settings"]["structure_overrides"] == [] and gen["settings"]["features"] is False


def test_pack_formats():
    for meta in DP.glob("*/pack.mcmeta"):
        p = json.loads(meta.read_text())["pack"]
        assert p["min_format"] == p["max_format"] == 121, meta     # Minecraft 26.3 data pack format


def test_test_world_seams():
    """Neighbouring regions of the test world meet without a step (heights are keyed on world position)."""
    tw = pytest.importorskip("render.testworld")
    if not (ROOT / "out" / "planet" / "L0_64.npz").exists():
        pytest.skip("whole-map file not built (python3 -m sim.planet full)")
    m = tw.Map()
    a = tw.terrain(m, -140, 37, False)["e"]
    b = tw.terrain(m, -139, 37, False)["e"]
    c = tw.terrain(m, -140, 38, False)["e"]
    step_x = np.abs(a[:, -1] - b[:, 0]).max()
    step_z = np.abs(a[-1, :] - c[0, :]).max()
    inner = max(np.abs(np.diff(a, axis=1)).max(), np.abs(np.diff(a, axis=0)).max())
    assert step_x <= inner + 1e-6 and step_z <= inner + 1e-6


def test_ring_column_matches_generator():
    """Written tiles at the generator's floor hold exactly the generated column (no seam in floor material)."""
    from render import testworld as tw
    d = json.loads((DP / "vandir_sea_preset/data/vandir/worldgen/world_preset/open_sea.json").read_text())
    col = []
    for lay in d["dimensions"]["minecraft:overworld"]["generator"]["settings"]["layers"]:
        col += [lay["block"]] * lay["height"]
    gen = tw.generator_column()
    assert [tw.STATES[i] for i in gen[:len(col)]] == col
    assert all(tw.STATES[i] == "minecraft:air" for i in gen[len(col):])


def test_fast_floor_reader_matches_full_decode(tmp_path):
    from render import handover
    path, top, _ = _synthetic(tmp_path, anvil.ZLIB)
    assert np.array_equal(handover.floor_of_region(path), top.astype(float))


def test_handover_weight_and_distance():
    from render import handover
    d = handover.distance_to_regions(5, 0, {(4, 0)})        # the written region lies just west
    assert d[0, 0] == pytest.approx(0.5) and d[0, -1] == pytest.approx(511.5)
    w = handover.weight(d, 448.0)
    assert w[:, 0].max() < 1e-6 and np.all(w[:, -64:] == 1.0)
    assert np.all(np.diff(w[0]) >= 0)                       # rises monotonically away from the written area


def test_relief_generator_pack():
    base = DP / "vandir_sea_relief/data/vandir/worldgen"
    ns = json.loads((base / "noise_settings/open_sea_relief.json").read_text())
    assert ns["sea_level"] == 63                            # vanilla fills water to one below sea_level: y 62
    assert ns["noise"]["min_y"] == -64 and ns["noise"]["height"] == 128
    f = json.loads((base / "density_function/sea_floor_height.json").read_text())
    assert -51 <= f["left"] <= -48                          # the floor is centred near y -50
    dim = json.loads((DP / "vandir_sea_relief/data/minecraft/dimension/overworld.json").read_text())
    assert dim["generator"]["settings"] == "vandir:open_sea_relief"


def test_sparse_region_and_cleanup(tmp_path):
    """A region file may hold only some chunks; the clean-up keeps manifest chunks and inhabited ones only."""
    from render import cleanup
    pal = chunks.Palette(["minecraft:air", "minecraft:bedrock", "minecraft:stone", "minecraft:water"])
    top = np.full((512, 512), 10, np.int32)

    def layer(y0, n):
        Y = np.arange(y0, y0 + n)[:, None, None]
        return np.broadcast_to(np.where(Y <= 10, 2, np.where(Y <= 62, 3, 0)).astype(np.uint8), (n, 512, 512)).copy()

    present = np.zeros((32, 32), bool)
    present[:, :16] = True                                    # the western half only
    cols = chunks.RegionColumns(layer, np.maximum(top, 62), top, np.full((32, 32), "minecraft:ocean", object),
                                present)
    payloads, _ = chunks.encode_region(0, 0, cols, pal)
    assert len(payloads) == 512 and all(lx < 16 for lx, _ in payloads)
    dim = tmp_path / "overworld"
    (dim / "region").mkdir(parents=True)
    anvil.write_region(dim / "region/r.0.0.mca", payloads)
    # the server would add the eastern half; simulate it, with one chunk a player spent ten minutes in
    full = chunks.RegionColumns(layer, np.maximum(top, 62), top, np.full((32, 32), "minecraft:ocean", object))
    allp, _ = chunks.encode_region(0, 0, full, pal)
    lived = nbt.loads(anvil.decompress(allp[(20, 3)], anvil.ZLIB))[1]
    lived["InhabitedTime"] = nbt.Long(12000)
    allp[(20, 3)] = anvil.compress(nbt.dumps(lived))
    anvil.write_region(dim / "region/r.0.0.mca", allp)
    anvil.write_region(dim / "region/r.1.0.mca", allp)       # a region we never wrote
    manifest = {"r.0.0.mca": cleanup.mask_to_hex(present)}
    st = cleanup.clean(dim, manifest)
    kept = anvil.read_region(dim / "region/r.0.0.mca")
    assert set(kept) == {(lx, lz) for lx in range(16) for lz in range(32)} | {(20, 3)}
    assert set(anvil.read_region(dim / "region/r.1.0.mca")) == {(20, 3)}     # only the inhabited chunk survives
    assert st["chunks_kept_inhabited"] == 2 and st["chunks_removed"] == 2 * 1024 - 512 - 2
