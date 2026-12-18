"""Anvil region files (.mca): read and write whole regions of 32 x 32 chunks.

Layout (https://minecraft.wiki/w/Region_file_format): an 8 KiB header (1,024 chunk locations of 3-byte sector offset
plus 1-byte sector count, then 1,024 timestamps), then each chunk in whole 4 KiB sectors: a 4-byte big-endian length,
a 1-byte compression type, and the compressed NBT. Compression types: 1 gzip, 2 zlib ("deflate" in
server.properties), 3 none, 4 LZ4 (lz4-java's LZ4BlockOutputStream framing), 127 custom.

The LZ4 framing here follows lz4-java's LZ4BlockOutputStream: the magic "LZ4Block", a token byte (method | level),
compressed length, original length and an xxHash32 checksum (seed 0x9747B28C, masked to 28 bits), then the block,
and a final empty block. Paper 26.3 reads it with `region-file-compression=lz4` (checked in studies/m1).
"""
from __future__ import annotations

import os
import struct
import time
import zlib
from pathlib import Path

SECTOR = 4096
GZIP, ZLIB, NONE, LZ4 = 1, 2, 3, 4

_LZ4_MAGIC = b"LZ4Block"
_LZ4_SEED = 0x9747B28C
_LZ4_BLOCK = 1 << 16  # lz4-java's default block size, 64 KiB


def _xxh32(data: bytes, seed: int) -> int:
    import xxhash
    return xxhash.xxh32_intdigest(data, seed)


def lz4_block_compress(raw: bytes) -> bytes:
    import lz4.block
    out = []
    for i in range(0, len(raw), _LZ4_BLOCK):
        chunk = raw[i:i + _LZ4_BLOCK]
        comp = lz4.block.compress(chunk, mode="default", store_size=False)
        method = 0x20  # COMPRESSION_METHOD_LZ4
        if len(comp) >= len(chunk):
            comp, method = chunk, 0x10  # COMPRESSION_METHOD_RAW
        level = max(0, (_LZ4_BLOCK.bit_length() - 1) - 10)  # lz4-java: log2(blockSize) - 10, so 6 for 64 KiB
        check = _xxh32(chunk, _LZ4_SEED) & 0x0FFFFFFF
        out.append(_LZ4_MAGIC + bytes([method | level]) + struct.pack("<iii", len(comp), len(chunk), check) + comp)
    out.append(_LZ4_MAGIC + bytes([0x10 | max(0, (_LZ4_BLOCK.bit_length() - 1) - 10)]) + struct.pack("<iii", 0, 0, 0))
    return b"".join(out)


def lz4_block_decompress(data: bytes) -> bytes:
    import lz4.block
    out, p = [], 0
    while p < len(data):
        if data[p:p + 8] != _LZ4_MAGIC:
            raise ValueError("bad LZ4Block magic")
        token = data[p + 8]
        clen, olen, _ = struct.unpack_from("<iii", data, p + 9)
        p += 21
        if olen == 0:
            break
        body = data[p:p + clen]
        p += clen
        out.append(body if token & 0xF0 == 0x10 else lz4.block.decompress(body, uncompressed_size=olen))
    return b"".join(out)


def compress(raw: bytes, kind: int = ZLIB, level: int = 6) -> bytes:
    if kind == ZLIB:
        return zlib.compress(raw, level)
    if kind == NONE:
        return raw
    if kind == GZIP:
        import gzip
        return gzip.compress(raw, level)
    if kind == LZ4:
        return lz4_block_compress(raw)
    raise ValueError(kind)


def decompress(data: bytes, kind: int) -> bytes:
    if kind == ZLIB:
        return zlib.decompress(data)
    if kind == NONE:
        return data
    if kind == GZIP:
        import gzip
        return gzip.decompress(data)
    if kind == LZ4:
        return lz4_block_decompress(data)
    raise ValueError(f"compression type {kind} not supported")


def region_name(rx: int, rz: int) -> str:
    return f"r.{rx}.{rz}.mca"


def write_region(path, chunks: dict, kind: int = ZLIB, timestamp: int | None = None) -> dict:
    """Write a region file from {(cx_local, cz_local): already-compressed payload bytes}.

    Returns sizes: `file` (bytes on disk, with sector padding) and `payload` (length + type + data, no padding).
    Chunks larger than 255 sectors (1 MiB) would need an external .mcc file and are refused.
    """
    ts = int(time.time()) if timestamp is None else timestamp
    loc = bytearray(SECTOR)
    tsb = bytearray(SECTOR)
    body = []
    sector = 2
    payload = 0
    for (lx, lz), data in sorted(chunks.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        rec = struct.pack(">IB", len(data) + 1, kind) + data
        n = -(-len(rec) // SECTOR)
        if n > 255:
            raise ValueError(f"chunk {lx},{lz} needs {n} sectors; external .mcc chunks are not supported")
        i = 4 * (lx + 32 * lz)
        loc[i:i + 4] = struct.pack(">I", (sector << 8) | n)
        tsb[i:i + 4] = struct.pack(">I", ts)
        body.append(rec + b"\0" * (n * SECTOR - len(rec)))
        sector += n
        payload += len(rec)
    tmp = Path(str(path) + ".tmp")
    with open(tmp, "wb") as f:
        f.write(loc)
        f.write(tsb)
        for b in body:
            f.write(b)
    os.replace(tmp, path)
    return {"file": sector * SECTOR, "payload": payload + 2 * SECTOR, "chunks": len(chunks)}


def read_region(path) -> dict:
    """{(cx_local, cz_local): raw NBT bytes} for every chunk present."""
    b = Path(path).read_bytes()
    out = {}
    for i in range(1024):
        off = struct.unpack_from(">I", b, 4 * i)[0]
        if off == 0:
            continue
        sec = off >> 8
        n, kind = struct.unpack_from(">IB", b, sec * SECTOR)
        if kind & 0x80:
            raise ValueError("external .mcc chunks are not supported")
        out[(i % 32, i // 32)] = decompress(b[sec * SECTOR + 5: sec * SECTOR + 4 + n], kind)
    return out
