# PROPOSAL (switched off, for Nick's 64 m batch): lobed volcano aprons, no straight-sided shelves

**What the lead saw.** A rectangular shelf east of New Vincentia's cone, with straight north and east edges
(`vincentia_vs_real.jpg`).

**Traced.** It is in the finished 64 m map already (the 8 m pass and the reef step only follow it). It is the `apron`
of the `cone` station of the `vincentia` chain in `config/planet.yaml` (`apron: [115, 50, 12, 1.0]`), drawn by
`sim/tectonics.py` (the volcano shape, around line 643). The apron is a circular sector: within 50 degrees of bearing
115 it is a low platform out to a fixed distance past the shore, then a steep front. Its sides are straight radial lines
(softened over only 25 degrees) and its front is an arc of one radius, so seen on the map it is a box. The main
station's apron (`[125, 60, 16, 1.4]`) is the same shape. Every station with `apron` in the whole map has it.

**Real ones.** Lava-delta platforms and fan aprons are lobed: Kilauea's 2018 delta, the lava deltas round Hawaii's
Puna coast and Stromboli's Sciara, each a set of overlapping tongues of different reach, with a ragged front.

**Proposed change** (not applied: the 64 m builders stay as they are). In the apron block of `sim/tectonics.py`:

```python
# reach varies round the sector in lobes, the sides wander, the front is ragged
lobe = self.noise("apron_" + v["name"], np.cos(th) * 3.0, np.sin(th) * 3.0, 1.0, 2)          # about 4 to 6 lobes
t_end = ts + reach / R * (1.0 + 0.45 * lobe)
side = np.deg2rad(half) * (1.0 + 0.3 * self.noise("apronside_" + v["name"], np.cos(th), np.sin(th), 1.0, 1))
sw = smoothstep((side - np.abs(dth)) / np.deg2rad(35))
```

Effect on the whole map: only cells inside or next to aprons change (New Vincentia's two, and any other station with
`apron`); the fingerprint of the agreed map changes, so it waits for Nick's ruling and a whole-map rebuild.
