"""Purpose-written block writer: whole regions of columns to Minecraft 26.3 chunk NBT, vectorised with numpy.

Chunk format for data version 5023 (Minecraft 26.3), read from chunks Paper 26.3 build 277 writes itself
(studies/m1/README.md) and from https://minecraft.wiki/w/Chunk_format :

- Root: DataVersion, xPos, zPos, yPos (lowest section), Status "minecraft:full", LastUpdate, InhabitedTime,
  sections, block_entities, Heightmaps, fluid_ticks, block_ticks, PostProcessing, structures, isLightOn.
- Each section: Y (byte), block_states {palette, data}, biomes {palette, data}. `data` is left out when the palette
  has one entry. Block indices are packed y*256 + z*16 + x into longs, at least 4 bits each, entries never spanning
  two longs. Biomes are 4 x 4 x 4 cells, at least 1 bit each.
- 26.x palettes: a block state at its default is the plain string "minecraft:stone"; a state with properties is the
  compound {id, properties}. A list mixing both wraps the strings as {"": "minecraft:stone"} (heterogeneous lists).
- Light is not written: isLightOn = 0, so the server lights each chunk when it first loads it.
- Sections above the highest block of a chunk are left out; the server treats missing sections as air.

The caller supplies a function giving global palette indices for any 16-block layer of the region, so this module
holds no terrain logic. See render/testworld.py for the M1 test world.
"""
from __future__ import annotations

import struct
from dataclasses import dataclass, field

import numpy as np

from . import anvil, nbt

DATA_VERSION = 5023  # Minecraft 26.3, from version.json in the 26.3 server jar ("world_version")
MIN_Y = -64
HEIGHT = 2096        # y -64 to y 2031, render/datapack/vandir_height
CHUNKS = 32          # chunks per region side


@dataclass
class Palette:
    """The global list of block states a writer may use. Entries are "minecraft:x" or ("minecraft:x", {props})."""
    states: list = field(default_factory=list)

    def __post_init__(self):
        self.index = {}
        for i, s in enumerate(self.states):
            self.index[self._key(s)] = i
        self._enc = [self._encode(s) for s in self.states]

    @staticmethod
    def _key(s):
        return s if isinstance(s, str) else (s[0], tuple(sorted(s[1].items())))

    def __getitem__(self, s) -> int:
        return self.index[self._key(s)]

    def __len__(self):
        return len(self.states)

    @staticmethod
    def _encode(s):
        """(bytes as a string payload or None, bytes as a compound payload)."""
        if isinstance(s, str):
            return _nstr(s), b"\x08" + _nstr("") + _nstr(s) + b"\x00"
        name, props = s
        body = b"\x08" + _nstr("id") + _nstr(name) + b"\x0a" + _nstr("properties")
        for k, v in props.items():
            body += b"\x08" + _nstr(k) + _nstr(str(v))
        return None, body + b"\x00" + b"\x00"

    def list_payload(self, ids) -> bytes:
        enc = [self._enc[i] for i in ids]
        if all(e[0] is not None for e in enc):
            return struct.pack(">bi", nbt.STRING, len(enc)) + b"".join(e[0] for e in enc)
        return struct.pack(">bi", nbt.COMPOUND, len(enc)) + b"".join(e[1] for e in enc)


def _nstr(s: str) -> bytes:
    b = s.encode()
    return struct.pack(">H", len(b)) + b


def _tag(tid: int, name: str) -> bytes:
    return bytes([tid]) + _nstr(name)


def pack_indices(idx: np.ndarray, bits: int, values: int) -> np.ndarray:
    """Pack rows of small ints (k, values) into longs, `bits` each, no entry spanning two longs. Returns (k, n) >i8."""
    per = 64 // bits
    n = -(-values // per)
    k = idx.shape[0]
    pad = np.zeros((k, n * per), np.uint64)
    pad[:, :values] = idx
    pad = pad.reshape(k, n, per)
    packed = pad[:, :, 0].copy()
    for j in range(1, per):
        packed |= pad[:, :, j] << np.uint64(bits * j)
    return packed.view(np.int64).astype(">i8")


def unpack_indices(longs: np.ndarray, bits: int, values: int) -> np.ndarray:
    per = 64 // bits
    u = np.asarray(longs, dtype=">i8").astype(np.int64).view(np.uint64)
    shifts = np.arange(per, dtype=np.uint64) * np.uint64(bits)
    out = (u[:, None] >> shifts) & np.uint64((1 << bits) - 1)
    return out.reshape(-1)[:values].astype(np.int64)


def _bits_for(n: int, minimum: int) -> int:
    return max(minimum, int(np.ceil(np.log2(n)))) if n > 1 else 0


def _heightmap(values: np.ndarray) -> bytes:
    """(256,) heights (y - MIN_Y + 1) as the 12-bit packed long array a 2,096-block world uses."""
    bits = int(np.ceil(np.log2(HEIGHT + 1)))
    return pack_indices(values.reshape(1, 256).astype(np.uint64), bits, 256)[0].tobytes()


@dataclass
class RegionColumns:
    """What the encoder needs for one region.

    layer(y0, n) -> uint8 (n, 512, 512) global palette indices for y0..y0+n-1, indexed [y, z, x].
    top: int (512, 512) y of the highest non-air block per column.
    floor: int (512, 512) y of the highest solid (non-fluid) block per column, for OCEAN_FLOOR.
    biome: (32, 32) array of biome names per chunk, [cz, cx].
    present: optional (32, 32) bool, [cz, cx]: chunks to write. The rest are left out of the region file, and the
        server generates them (a sparse region file).
    motion: optional int (512, 512) y of the highest block that blocks motion or holds fluid (MOTION_BLOCKING);
        defaults to `top`. Differs from `top` where a plant (grass, fern) stands on the ground.
    """
    layer: callable
    top: np.ndarray
    floor: np.ndarray
    biome: np.ndarray
    present: np.ndarray | None = None
    motion: np.ndarray | None = None


def encode_region(rx: int, rz: int, cols: RegionColumns, palette: Palette, kind: int = anvil.ZLIB,
                  level: int = 6, last_update: int = 0) -> tuple[dict, dict]:
    """Encode and compress every chunk of region (rx, rz). Returns ({(lx, lz): payload}, stats)."""
    nchunk = CHUNKS * CHUNKS
    ctop = cols.top.reshape(CHUNKS, 16, CHUNKS, 16).max(axis=(1, 3)).reshape(nchunk)   # [cz*32+cx]
    keep = np.ones(nchunk, bool) if cols.present is None else np.asarray(cols.present, bool).reshape(nchunk)
    ctop = np.where(keep, ctop, MIN_Y - 16)          # left-out chunks need no sections
    csec_top = np.floor_divide(ctop, 16)
    sec_lo = MIN_Y // 16
    sec_hi = int(csec_top.max())
    sections = [[] for _ in range(nchunk)]
    uniform_cache = {}
    stats = {"sections": 0, "uniform": 0}

    biome_names = cols.biome.reshape(nchunk)
    biome_bytes = {}
    for b in set(biome_names.tolist()):
        biome_bytes[b] = _tag(nbt.COMPOUND, "biomes") + _tag(nbt.LIST, "palette") + \
            struct.pack(">bi", nbt.STRING, 1) + _nstr(b) + b"\x00"

    for sy in range(sec_lo, sec_hi + 1):
        need = np.nonzero(csec_top >= sy)[0]
        if need.size == 0:
            continue
        lay = cols.layer(sy * 16, 16)                                    # (16, 512, 512) [y, z, x]
        blk = lay.reshape(16, CHUNKS, 16, CHUNKS, 16).transpose(1, 3, 0, 2, 4).reshape(nchunk, 4096)[need]
        mn, mx = blk.min(axis=1), blk.max(axis=1)
        uni = mn == mx
        stats["sections"] += need.size
        stats["uniform"] += int(uni.sum())
        ybyte = _tag(nbt.BYTE, "Y") + struct.pack(">b", sy)
        for j in np.nonzero(uni)[0]:
            g = int(mn[j])
            body = uniform_cache.get(g)
            if body is None:
                body = _tag(nbt.COMPOUND, "block_states") + _tag(nbt.LIST, "palette") + \
                    palette.list_payload([g]) + b"\x00"
                uniform_cache[g] = body
            c = int(need[j])
            sections[c].append(ybyte + body + biome_bytes[biome_names[c]] + b"\x00")
        mixed = np.nonzero(~uni)[0]
        if mixed.size:
            sub = blk[mixed]
            k = sub.shape[0]
            g = len(palette)
            flat = (np.arange(k, dtype=np.int64)[:, None] * g + sub).ravel()
            present = np.bincount(flat, minlength=k * g).reshape(k, g) > 0
            lut = (np.cumsum(present, axis=1) - 1).astype(np.uint8).ravel()
            local = lut[flat].reshape(k, 4096)
            counts = present.sum(axis=1)
            bits = np.maximum(4, np.ceil(np.log2(counts)).astype(int))
            for b in np.unique(bits):
                rows = np.nonzero(bits == b)[0]
                packed = pack_indices(local[rows], int(b), 4096)
                pal_cache = {}
                for r, longs in zip(rows, packed):
                    key = present[r].tobytes()
                    plb = pal_cache.get(key)
                    if plb is None:
                        plb = palette.list_payload(np.nonzero(present[r])[0].tolist())
                        pal_cache[key] = plb
                    c = int(need[mixed[r]])
                    body = _tag(nbt.COMPOUND, "block_states") + _tag(nbt.LIST, "palette") + \
                        plb + _tag(nbt.LONG_ARRAY, "data") + \
                        struct.pack(">i", longs.size) + longs.tobytes() + b"\x00"
                    sections[c].append(ybyte + body + biome_bytes[biome_names[c]] + b"\x00")

    # heightmaps: value = y - MIN_Y + 1 of the block above the highest matching block
    top_c = cols.top.reshape(CHUNKS, 16, CHUNKS, 16).transpose(0, 2, 1, 3).reshape(nchunk, 256)
    flo_c = cols.floor.reshape(CHUNKS, 16, CHUNKS, 16).transpose(0, 2, 1, 3).reshape(nchunk, 256)
    mot = cols.top if cols.motion is None else cols.motion
    mot_c = mot.reshape(CHUNKS, 16, CHUNKS, 16).transpose(0, 2, 1, 3).reshape(nchunk, 256)
    out = {}
    raw_total = 0
    empty_list = struct.pack(">bi", nbt.END, 0)
    for c in range(nchunk):
        if not keep[c]:
            continue
        cz, cx = divmod(c, CHUNKS)
        hm_top = _heightmap(top_c[c] - MIN_Y + 1)
        hm_floor = _heightmap(flo_c[c] - MIN_Y + 1)
        hm_mot = hm_top if cols.motion is None else _heightmap(mot_c[c] - MIN_Y + 1)
        n52 = struct.pack(">i", 52)
        hms = (_tag(nbt.COMPOUND, "Heightmaps")
               + _tag(nbt.LONG_ARRAY, "MOTION_BLOCKING") + n52 + hm_mot
               + _tag(nbt.LONG_ARRAY, "MOTION_BLOCKING_NO_LEAVES") + n52 + hm_mot
               + _tag(nbt.LONG_ARRAY, "WORLD_SURFACE") + n52 + hm_top
               + _tag(nbt.LONG_ARRAY, "OCEAN_FLOOR") + n52 + hm_floor + b"\x00")
        secs = sections[c]
        raw = b"".join([
            _tag(nbt.COMPOUND, ""),
            _tag(nbt.INT, "DataVersion"), struct.pack(">i", DATA_VERSION),
            _tag(nbt.INT, "xPos"), struct.pack(">i", rx * CHUNKS + cx),
            _tag(nbt.INT, "zPos"), struct.pack(">i", rz * CHUNKS + cz),
            _tag(nbt.INT, "yPos"), struct.pack(">i", sec_lo),
            _tag(nbt.STRING, "Status"), _nstr("minecraft:full"),
            _tag(nbt.LONG, "LastUpdate"), struct.pack(">q", last_update),
            _tag(nbt.LONG, "InhabitedTime"), struct.pack(">q", 0),
            _tag(nbt.LIST, "sections"), struct.pack(">bi", nbt.COMPOUND, len(secs)), *secs,
            _tag(nbt.LIST, "block_entities"), empty_list,
            hms,
            _tag(nbt.LIST, "fluid_ticks"), empty_list,
            _tag(nbt.LIST, "block_ticks"), empty_list,
            _tag(nbt.LIST, "PostProcessing"), empty_list,
            _tag(nbt.COMPOUND, "structures"), _tag(nbt.COMPOUND, "References"), b"\x00",
            _tag(nbt.COMPOUND, "starts"), b"\x00", b"\x00",
            _tag(nbt.BYTE, "isLightOn"), b"\x00",
            b"\x00"])
        raw_total += len(raw)
        out[(cx, cz)] = anvil.compress(raw, kind, level)
    stats["raw"] = raw_total
    return out, stats


def decode_chunk(raw: bytes) -> dict:
    """Parse a chunk into {"y_lo": lowest section y, "blocks": {sec_y: (palette names, (4096,) indices)}, ...}."""
    _, v = nbt.loads(raw)
    secs = {}
    for s in v.get("sections", []):
        bs = s.get("block_states")
        if bs is None:
            continue
        pal = []
        for e in bs["palette"]:
            if isinstance(e, str):
                pal.append(e)
            elif "" in e:
                pal.append(e[""])
            elif "id" in e:
                props = e.get("properties", {})
                pal.append(e["id"] + ("[" + ",".join(f"{k}={x}" for k, x in sorted(props.items())) + "]" if props else ""))
            else:  # pre-26 form {Name, Properties}
                props = e.get("Properties", {})
                pal.append(e["Name"] + ("[" + ",".join(f"{k}={x}" for k, x in sorted(props.items())) + "]" if props else ""))
        if "data" in bs and len(pal) > 1:
            bits = max(4, int(np.ceil(np.log2(len(pal)))))
            idx = unpack_indices(bs["data"], bits, 4096)
        else:
            idx = np.zeros(4096, np.int64)
        secs[int(s["Y"])] = (pal, idx)
    return {"root": v, "sections": secs}


def block_at(chunk: dict, x: int, y: int, z: int) -> str:
    """Block name at local x, z (0..15) and world y in a decoded chunk; missing sections are air."""
    sec = chunk["sections"].get(y // 16)
    if sec is None:
        return "minecraft:air"
    pal, idx = sec
    return pal[int(idx[(y % 16) * 256 + z * 16 + x])]
