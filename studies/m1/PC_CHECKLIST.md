# M1 on the PC: the height and plumbing test

For Nick, on Windows. About an hour. Nothing here touches the live server or the live world.

The test world is a strip of South-west from its summit (1,859 m, y 1922) down a south-west ridge to the coast and
out to sea about 365 m deep, 2 km wide and 17.5 km long, with a ring of plain sea around it. It is a plumbing and
performance test: the ground is a smooth enlargement of the 64 m map plus random fine detail, not final terrain.

## Before you start

1. Make a new folder for the test, for example `D:\vandir-m1\` on the NVMe (not the portable SSD, unless that is part of
   the test).
2. Get the files the cloud session made. Either pull the branch `claude/m1-test-kit` and run, in the repository:
   `python -m sim.planet full` (about 25 minutes), then `python -m render.testworld D:\vandir-m1\regions`
   (about 5 to 7 minutes on 4 cores here), or copy the `regions` folder the lead session hands over. Its sea edge
   needs the generator's floor first: `python -m studies.m1.relief_floor <scratch server folder> floor.json` with the
   ring regions, then `python -m render.testworld D:\vandir-m1\regions --handover <scratch world region folder>`.
3. Install Java 25 (Adoptium Temurin 25) if the server does not start.
4. Download Paper 26.3 from papermc.io (the cloud test used build 277) into `D:\vandir-m1\server\`.

## Make the world

5. Start the server once with `java -Xmx8G -jar paper-26.3-277.jar --nogui`, accept the EULA in `eula.txt`, then stop
   it. Delete the `world` folder it made.
6. In `server.properties` set `generate-structures=false`, `view-distance=16` and `level-seed=20261215`. The seed matters:
   the generated sea floor depends on it, and the test world's sea edge was matched to it.
7. Make `world\datapacks\` and copy in two folders from the repository's `render\datapack\`: `vandir_height` and
   `vandir_sea_relief` (the proposed sea generator, with a gently noisy floor near y -50).
8. Start the server again, wait for "Done", then `stop`.
9. Copy every `r.*.mca` file into `world\dimensions\minecraft\overworld\region\` (replace any that are there).
10. Start the server. It should report no chunk errors. Join from the Fabric client with Distant Horizons and shaders.

## What to look at

11. `/tp @s -69536 1960 17248` puts you above the summit (its top block is about y 1929 with the test's fine detail). `/tp @s -78450 120 26050` puts you just above the shore.
12. Fly from the coast to the summit and back. Look for: holes, missing chunks, wrong lighting, a hard line where one
    512-block tile meets the next.
13. Fly out over the sea to the ring and past it (the strip's sea end is near x -81700, z 29100; the ring of plain
    sea is one region, 512 blocks, wide, and generated sea begins beyond it). The written floor and the generated
    floor should meet with no change of colour or height. Dive with night vision: the floor should wander gently between about y -54 and y -45, sand with
    gravel patches, with no line where the written tiles end. The top water block is y 62, as in vanilla.
14. The cut sides of the strip are walls into the sea. That is expected in this test.
15. Look up from the summit: the sky, clouds and fog at y 1900 and above.

## Frame rate

Use the same route each time: start on the coast, fly to the summit at the same speed, turn round once at the top.
Read the frame rate from F3 (or a mod you trust) and write down the average and the lowest you see.

16. Distant Horizons render distance 128, 256, 512 and 1,024 chunks (or the most it offers), each with shaders on
    and off. Vanilla render distance 16.
17. For each, note how long Distant Horizons takes to finish drawing the strip after you arrive at the summit.
18. Note the size of the Distant Horizons data afterwards: in single player
    `saves\<world>\data\DistantHorizons.sqlite`; on a server connection `.minecraft\Distant_Horizons_server_data\`.
19. Note the world folder's size on disk, and try Windows compression on a copy of the `region` folder:
    right-click, Properties, Advanced, "Compress contents". Write down "Size" and "Size on disk" before and after.

## Table to fill in

| DH distance (chunks) | Shaders | Average fps | Lowest fps | Seconds to finish drawing | Notes |
| --- | --- | --- | --- | --- | --- |
| 128 | off | | | | |
| 128 | on | | | | |
| 256 | off | | | | |
| 256 | on | | | | |
| 512 | off | | | | |
| 512 | on | | | | |
| 1,024 | off | | | | |
| 1,024 | on | | | | |

| Storage | Value |
| --- | --- |
| Region folder, size | |
| Region folder, size on disk | |
| Region folder after Windows compression, size on disk | |
| Distant Horizons data after the flights | |
| Anything odd seen (holes, seams, lighting, the join) | |
