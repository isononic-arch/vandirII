# Vandir II

1. Read `BRIEF.md` end to end before doing anything. It is the single source of truth.
2. Work only in this repository. Attach no other repository to a session.
3. Earlier Vandir work is an archive, opened only to supply a candidate for a tool comparison.
4. Vocabulary, structure and settings come from the brief and from what is built under it.
5. Locked choices and their reasons live in `DECISIONS.md`. Tunable values live in `config/`.
6. New geography, geology and lore are proposals until Nick confirms them. Label them as proposals.
7. Prove everything on one small tile before scaling up. Show maps and renders before blocks.
8. Measure performance and storage. Never assume them.
9. Run `pytest` before every commit. Large rasters, tree models and world files stay out of git.
10. Explain in plain English, with real-world places named as analogues.

## Start of a session

Read `HANDOFF.md` after the brief: where the work stands, how to rebuild the map files, open questions and traps.

## Commands

- Check before every commit: `pytest`
- Whole map at 64 m (about 25 minutes): `python3 -m sim.planet full`; quick look at 128 m: `python3 -m sim.planet medium`
- One region: `python3 -m sim.planet full northwest` (names under `run.boxes` in `config/planet.yaml`)
- Maps and per-land numbers: `python3 -m studies.planet.atlas`

## Corrections Nick has given more than once

- Realism comes first. Check a result against real places and real numbers before showing it.
- A question or a passing thought is not an instruction. Answer it, and ask before changing the build.
- Read every message, including ones sent mid-work, before acting.
- After two failed tries at the same problem, stop and bring in another agent or a fresh approach.
- Layout pieces between builder marks in `config/planet.yaml` are changed in their builder, not by hand.
- Say "whole map" or "continent", not "planet", in new text. No land copies one real place.
