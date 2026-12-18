"""Keep the world sparse: remove chunks the server generated and saved, which it would regenerate identically.

Paper 26.3 has no setting that stops generated chunks being saved (studies/m1/README.md). Every chunk a player or
Distant Horizons makes the server generate is written to disk, at one 4 KiB sector or more. This clean-up removes
them again. RUN IT ONLY WHILE THE SERVER IS STOPPED.

Rules, per chunk, in region/, entities/ and poi/:
- a chunk listed in the manifest (written by our writer) is kept;
- any other chunk is kept if players spent time in it: InhabitedTime above `keep_ticks` (default 1200 = one
  minute), so a pier or a boat someone left is not lost;
- every other chunk is removed; a region file left empty is deleted.

The manifest is written by render/testworld.py (manifest.json beside the regions): {"r.X.Z.mca": hex of 1,024 bits}.

    python3 -m render.cleanup WORLD_DIMENSION_DIR MANIFEST.json [--keep-ticks 1200] [--dry-run]
"""
from __future__ import annotations

import argparse
import json
import struct
import zlib
from pathlib import Path

from . import anvil

_INHABITED = b"\x04\x00\x0dInhabitedTime"


def mask_to_hex(present) -> str:
    """(32, 32) bool [lz, lx] to a hex string of 1,024 bits, bit i = chunk i = lx + 32 * lz."""
    bits = 0
    for i, v in enumerate(list(map(bool, present.reshape(-1)))):
        if v:
            bits |= 1 << i
    return f"{bits:0256x}"


def hex_to_set(h: str) -> set:
    bits = int(h, 16)
    return {(i % 32, i // 32) for i in range(1024) if bits >> i & 1}


def read_raw(path) -> dict:
    """{(lx, lz): (compression type, compressed bytes)}."""
    b = Path(path).read_bytes()
    out = {}
    for i in range(1024):
        off = struct.unpack_from(">I", b, 4 * i)[0]
        if off == 0:
            continue
        sec = off >> 8
        n, kind = struct.unpack_from(">IB", b, sec * anvil.SECTOR)
        out[(i % 32, i // 32)] = (kind, b[sec * anvil.SECTOR + 5: sec * anvil.SECTOR + 4 + n])
    return out


def inhabited_ticks(kind: int, data: bytes) -> int:
    raw = anvil.decompress(data, kind)
    i = raw.find(_INHABITED)
    return int.from_bytes(raw[i + len(_INHABITED):i + len(_INHABITED) + 8], "big", signed=True) if i >= 0 else 0


def clean(dim_dir, manifest: dict, keep_ticks: int = 1200, dry_run: bool = False) -> dict:
    dim_dir = Path(dim_dir)
    keep_sets = {name: hex_to_set(h) for name, h in manifest.items()}
    stats = {"files_deleted": 0, "files_rewritten": 0, "chunks_removed": 0, "chunks_kept_inhabited": 0,
             "bytes_before": 0, "bytes_after": 0}
    inhabited = {}
    region = dim_dir / "region"
    for f in sorted(region.glob("*.mca")):
        for c, (kind, data) in read_raw(f).items():
            if c not in keep_sets.get(f.name, set()) and inhabited_ticks(kind, data) > keep_ticks:
                inhabited.setdefault(f.name, set()).add(c)
    for sub in ("region", "entities", "poi"):
        d = dim_dir / sub
        if not d.exists():
            continue
        for f in sorted(d.glob("*.mca")):
            size = f.stat().st_size
            stats["bytes_before"] += size
            keep = keep_sets.get(f.name, set()) | inhabited.get(f.name, set())
            raw = read_raw(f) if size else {}
            kept = {c: v for c, v in raw.items() if c in keep}
            if sub == "region":
                stats["chunks_removed"] += len(raw) - len(kept)
                stats["chunks_kept_inhabited"] += len(inhabited.get(f.name, set()) & set(raw))
            if len(kept) == len(raw):
                stats["bytes_after"] += size
                continue
            if dry_run:
                stats["bytes_after"] += size if kept else 0
                continue
            if not kept:
                f.unlink()
                stats["files_deleted"] += 1
                continue
            _write_raw(f, kept)
            stats["files_rewritten"] += 1
            stats["bytes_after"] += f.stat().st_size
    return stats


def _write_raw(path, chunks: dict):
    """Write already-compressed chunks, each keeping its own compression type."""
    loc, tsb, body, sector = bytearray(anvil.SECTOR), bytearray(anvil.SECTOR), [], 2
    for (lx, lz), (kind, data) in sorted(chunks.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        rec = struct.pack(">IB", len(data) + 1, kind) + data
        n = -(-len(rec) // anvil.SECTOR)
        i = 4 * (lx + 32 * lz)
        loc[i:i + 4] = struct.pack(">I", (sector << 8) | n)
        body.append(rec + b"\0" * (n * anvil.SECTOR - len(rec)))
        sector += n
    tmp = Path(str(path) + ".tmp")
    tmp.write_bytes(bytes(loc) + bytes(tsb) + b"".join(body))
    tmp.replace(path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dim_dir", help="e.g. world/dimensions/minecraft/overworld")
    ap.add_argument("manifest")
    ap.add_argument("--keep-ticks", type=int, default=1200)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    print(json.dumps(clean(a.dim_dir, json.loads(Path(a.manifest).read_text()), a.keep_ticks, a.dry_run), indent=1))


if __name__ == "__main__":
    main()
