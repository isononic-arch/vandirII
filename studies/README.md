# Studies

The layout study and later design studies. Each study keeps its script, its maps and its measurements together.

| Study | Path | Status |
| --- | --- | --- |
| Layout | `studies/layout/` | Copied in. The brief's sizes, sea widths and latitudes come from its script |
| Double-ring layout (proposal) | `studies/layout/double_ring/` | Rough sketches and positions for a new south: two island rings, a big-island South and an atoll trail. Not in the model yet |
| Harbour, free-standing | `studies/harbour/` | Copied in. Includes `fit_check.py` and `harbour_fit_check.png` |
| Harbour, rebuilt inside the world shape | `studies/harbour/` | Dropped on 17 Dec 2026. The harbour will be derived from the regional result |
| Real terrain to compare against | `studies/reference/` | `fetch.py` downloads 21 real places (15 at 64 m, 6 harbours at 16 m) into `out/reference/` |
| Research | `studies/research/` | `methods.md`: how simulated terrain is made to look real. `geography.md`: Western Europe, the Caribbean and real fault traces as design rules. Both cited |
| Planet pass against reality | `studies/planet/` | `metrics.py` measures the simulated world against the real places. `compare.py` draws them side by side. `islands.py` sets the island arc and New Vincentia beside the Lesser Antilles and St Kitts and Nevis |
