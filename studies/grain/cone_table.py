"""Mean and standard error over seeds of the cone runs' measures, from the lines `python3 -m studies.grain.cone` prints.

    python3 -m studies.grain.cone_table LOG [LOG ...]
"""
import json
import statistics as st
import sys
from collections import defaultdict

KEYS = ["slope_diag_over_axis", "16-40 m", "40-80 m", "80-160 m", "160-256 m", "256-640 m"]


def table(paths):
    rows = defaultdict(dict)
    for p in paths:
        for line in open(p):
            n, _, j = line.partition(" ")
            try:
                d = json.loads(j)
            except ValueError:
                continue
            case, _, seed = n.partition("@")
            rows[case][seed or "1"] = d                     # a seed run twice counts once
    out = {}
    for c, v in rows.items():
        v = list(v.values())
        out[c] = {k: (st.mean([x[k] for x in v]), st.stdev([x[k] for x in v]) / len(v) ** 0.5 if len(v) > 1 else float("nan"))
                  for k in KEYS}
        out[c]["n"] = len(v)
    return out


if __name__ == "__main__":
    t = table(sys.argv[1:])
    print("| case | seeds | slope bias | " + " | ".join(KEYS[1:]) + " |")
    print("|---|---|---|" + "---|" * (len(KEYS) - 1))
    for c, r in t.items():
        print(f"| {c} | {r['n']} | " + " | ".join(f"{r[k][0]:.2f} ± {r[k][1]:.2f}" for k in KEYS) + " |")
