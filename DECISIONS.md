# Decisions

Every locked choice, with its reason, written once. `BRIEF.md` is the source of truth; this file records what is decided under it.

## Settled by Nick, 15 December 2026

The table under "Decisions" in `BRIEF.md`. It is not repeated here, so the two cannot drift apart.

## Tool comparisons

None settled yet. The six jobs to compare are listed in `BRIEF.md` under "Tools, environments and repository". Each entry here will name the test tile, the candidates, the winner and the reason.

## Engineering conventions

| Date | Choice | Reason |
| --- | --- | --- |
| 16 Dec 2026 | Rasters are indexed `[row, col] = [z, x]`, with north at the top | Matches Minecraft's axes and the way a map is read, so no layer is ever flipped or transposed |
| 16 Dec 2026 | A pixel at scale `s` covers blocks `k*s` to `(k+1)*s`, counted from block 0. The world origin lies on region lines | One rule makes L0, L1, L2 and the region files nest exactly. `tests/test_grid.py` checks it |
| 16 Dec 2026 | Stage and tile seeds are SHA-256 hashes of the world seed, the stage name and the tile | Python's built-in hash differs between runs and machines. The cloud and the PC must produce the same tile |
| 16 Dec 2026 | Random fields that cross tile edges are keyed on world position, not on a tile seed | A tile's overlap margin must hold the same values as its neighbour's interior, or seams appear |

## Provisional, replaced when the layout study is re-run

| Value | Now | Why provisional |
| --- | --- | --- |
| World raster extent | 426 x 376 regions (218.1 km x 192.5 km), centred on block 0,0 | Rounded from the brief's "about 3,400 x 3,000 pixels" at L0. The layout study sets the real extent and where each landmass sits in it |
| World seed | 20261215 | A placeholder. Any integer works; it is fixed once the first reviewed map depends on it |
