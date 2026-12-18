"""Minimal Named Binary Tag (NBT) reader and writer, big-endian Java edition format.

Written for the M1 block writer (render/anvil.py). Values map to Python as:

- compound -> dict (keys keep insertion order), list -> `List(tag_id, items)`, string -> str
- byte/short/int/long/float/double -> the `Byte`, `Short`, `Int`, `Long`, `Float`, `Double` wrappers
  (plain int is written as Int, plain float as Double)
- byte/int/long arrays -> numpy arrays of dtype int8 / >i4 / >i8 (any integer numpy array is accepted on write)

Only what chunk files need; no SNBT. Format reference: https://minecraft.wiki/w/NBT_format
"""
from __future__ import annotations

import io
import struct

import numpy as np

END, BYTE, SHORT, INT, LONG, FLOAT, DOUBLE, BYTE_ARRAY, STRING, LIST, COMPOUND, INT_ARRAY, LONG_ARRAY = range(13)


class Byte(int):
    pass


class Short(int):
    pass


class Int(int):
    pass


class Long(int):
    pass


class Float(float):
    pass


class Double(float):
    pass


class ByteArray(np.ndarray):
    pass


class List(list):
    """An NBT list: all items share one tag type."""

    def __init__(self, tag_id: int = END, items=()):
        super().__init__(items)
        self.tag_id = tag_id


_SCALAR = {BYTE: (Byte, ">b"), SHORT: (Short, ">h"), INT: (Int, ">i"), LONG: (Long, ">q"),
           FLOAT: (Float, ">f"), DOUBLE: (Double, ">d")}


def tag_of(v) -> int:
    if isinstance(v, bool):
        return BYTE
    for tid, (cls, _) in _SCALAR.items():
        if isinstance(v, cls):
            return tid
    if isinstance(v, int):
        return INT
    if isinstance(v, float):
        return DOUBLE
    if isinstance(v, str):
        return STRING
    if isinstance(v, List):
        return LIST
    if isinstance(v, (list, tuple)):
        raise TypeError("use nbt.List(tag_id, items) for lists")
    if isinstance(v, dict):
        return COMPOUND
    if isinstance(v, np.ndarray):
        return {1: BYTE_ARRAY, 4: INT_ARRAY, 8: LONG_ARRAY}[v.dtype.itemsize]
    raise TypeError(f"cannot write {type(v)}")


def _str(s: str) -> bytes:
    b = s.encode("utf-8")  # chunk data uses plain ASCII keys; Java's modified UTF-8 only differs for NUL and astral
    return struct.pack(">H", len(b)) + b


def _payload(out: list, tid: int, v) -> None:
    if tid in _SCALAR:
        out.append(struct.pack(_SCALAR[tid][1], v))
    elif tid == STRING:
        out.append(_str(v))
    elif tid == COMPOUND:
        for k, x in v.items():
            t = tag_of(x)
            out.append(bytes([t]))
            out.append(_str(k))
            _payload(out, t, x)
        out.append(b"\x00")
    elif tid == LIST:
        it = v.tag_id if len(v) else (v.tag_id if v.tag_id else END)
        out.append(struct.pack(">bi", it, len(v)))
        for x in v:
            _payload(out, it, x)
    elif tid in (BYTE_ARRAY, INT_ARRAY, LONG_ARRAY):
        dt = {BYTE_ARRAY: ">i1", INT_ARRAY: ">i4", LONG_ARRAY: ">i8"}[tid]
        a = np.ascontiguousarray(v, dtype=dt)
        out.append(struct.pack(">i", a.size))
        out.append(a.tobytes())
    else:
        raise TypeError(tid)


def dumps(root: dict, name: str = "") -> bytes:
    """Serialise a root compound."""
    out = [bytes([COMPOUND]), _str(name)]
    _payload(out, COMPOUND, root)
    return b"".join(out)


class _Reader:
    def __init__(self, b: bytes):
        self.b = memoryview(b)
        self.p = 0

    def take(self, n):
        r = self.b[self.p:self.p + n]
        self.p += n
        return r

    def unpack(self, fmt):
        n = struct.calcsize(fmt)
        r = struct.unpack_from(fmt, self.b, self.p)
        self.p += n
        return r

    def string(self):
        (n,) = self.unpack(">H")
        return bytes(self.take(n)).decode("utf-8", "replace")

    def payload(self, tid):
        if tid in _SCALAR:
            cls, fmt = _SCALAR[tid]
            return cls(self.unpack(fmt)[0])
        if tid == STRING:
            return self.string()
        if tid == COMPOUND:
            d = {}
            while True:
                t = self.unpack(">b")[0]
                if t == END:
                    return d
                k = self.string()
                d[k] = self.payload(t)
        if tid == LIST:
            it, n = self.unpack(">bi")
            return List(it, [self.payload(it) for _ in range(n)])
        if tid in (BYTE_ARRAY, INT_ARRAY, LONG_ARRAY):
            (n,) = self.unpack(">i")
            dt = {BYTE_ARRAY: ">i1", INT_ARRAY: ">i4", LONG_ARRAY: ">i8"}[tid]
            size = n * np.dtype(dt).itemsize
            return np.frombuffer(bytes(self.take(size)), dtype=dt).copy()
        raise ValueError(f"bad tag {tid} at {self.p}")


def loads(b: bytes) -> tuple[str, dict]:
    """Parse a root compound; returns (name, value)."""
    r = _Reader(b)
    t = r.unpack(">b")[0]
    if t != COMPOUND:
        raise ValueError("root is not a compound")
    name = r.string()
    return name, r.payload(COMPOUND)


def pretty(v, indent=0, maxlist=4) -> str:
    """Short human-readable dump for inspection."""
    pad = "  " * indent
    s = io.StringIO()
    if isinstance(v, dict):
        for k, x in v.items():
            if isinstance(x, (dict, List)):
                s.write(f"{pad}{k}: {type(x).__name__}[{len(x)}]\n{pretty(x, indent + 1, maxlist)}")
            elif isinstance(x, np.ndarray):
                s.write(f"{pad}{k}: array {x.dtype} x{x.size}\n")
            else:
                s.write(f"{pad}{k}: {type(x).__name__} {x!r}\n")
    elif isinstance(v, List):
        for i, x in enumerate(v[:maxlist]):
            s.write(f"{pad}[{i}]\n{pretty(x, indent + 1, maxlist)}" if isinstance(x, (dict, List))
                    else f"{pad}[{i}] {x!r}\n")
        if len(v) > maxlist:
            s.write(f"{pad}... {len(v) - maxlist} more\n")
    return s.getvalue()
