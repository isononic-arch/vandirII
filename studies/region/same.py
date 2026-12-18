"""Are two run files the same, array by array? python3 -m studies.region.same A.npz B.npz

Prints the keys that differ (NaN equals NaN) and the keys only one file holds. Used to prove that the checkpoint and
the ice-age record leave the 64 m result unchanged."""
import sys

import numpy as np


def compare(pa, pb):
    a, b = np.load(pa), np.load(pb)
    differ = []
    for k in sorted(set(a.files) & set(b.files)):
        x, y = a[k], b[k]
        same = x.shape == y.shape and (np.array_equal(x, y, equal_nan=True) if x.dtype.kind == "f" else np.array_equal(x, y))
        if not same:
            differ.append(k)
    return differ, sorted(set(a.files) - set(b.files)), sorted(set(b.files) - set(a.files))


if __name__ == "__main__":
    d, oa, ob = compare(sys.argv[1], sys.argv[2])
    print(f"differ: {d}\nonly in {sys.argv[1]}: {oa}\nonly in {sys.argv[2]}: {ob}")
    sys.exit(1 if d else 0)
