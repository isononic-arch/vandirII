# What makes simulated terrain look real: methods from the literature

Research note, 17 Dec 2026. Written for the L0 (64 m) and L1 (8 m) simulation in `sim/`.

How to read this:

- The ranked table comes first. Each row says which visible flaw the change fixes, how to build it, what it costs, and where it comes from.
- Ten sections follow, one per research question, with findings and sources.
- Anything I could not check in a primary source, or in a secondary source that quotes it, is marked **unverified**.
- "Paywalled" means I read only the abstract, a preprint or an author page.
- Cost figures are operation counts on the L0 grid of about 3,400 x 3,000 = 10.2 million cells. They are compared with one iteration of the current kernel (`sim/lem.c`). That iteration is dominated by the priority-flood pass, which is O(N log N). None of the timings have been measured. Per CLAUDE.md rule 8, each one must be measured on the test tile before anyone relies on it.
- New geography, such as fault layouts, belt shapes and island histories, is a **proposal** until Nick confirms it.

## Why the current map does not look real: diagnosis from the code

These are the causes I found by reading the kernel and the tectonics module against the literature. They are my inferences, not published findings about this code.

| Visible flaw | Likely cause in the code | Literature that explains it |
| --- | --- | --- |
| Straight fault valleys | `tectonics.py` draws faults as polylines 0.22 km half-width, wandering only 0.25 km at 6 km wavelength, with K x5 inside. A uniform weak band along a near-straight line is carved into a straight trench | Real faults are segmented, stepped and tapered (Q3). Damage zones widen with displacement and fade gradually away from the fault (Savage and Brodsky 2011) |
| Smooth "sausage" belts | Each belt is one polyline with a Gaussian cross-profile and one along-strike noise factor (`belt_saddles`) | Cordonnier et al. 2016: "a slowly decreasing gradient leads to a very straight erosion in the gradient direction, whereas a set of steps of constant values gives more random valleys" |
| Uniform valley spacing | One threshold slope per rock type (`Sc`) and smooth K, U and D fields | Cordonnier et al. 2016, Fig. 17: a uniform talus angle (30 degrees) gives "a layout of very regular geometric valleys"; modulating it with 3D Perlin noise between 6 and 54 degrees gives random valleys. Perron et al. 2009: spacing is set by the ratio of creep to incision, so uniform K and D give one spacing everywhere |
| Ridge-and-valley everywhere, no plains or plateaus | Steady uplift run to near equilibrium on every landmass. No flexure. Deposition only where slope < `Sdep`. No lateral erosion | Steady-state stream-power landscapes are all ridge and valley. Plains need subsidence plus sediment; plateaus need transience (Whipple et al. 2017); valley floors need lateral erosion (Langston and Tucker 2018) |
| Straight parallel lines across filled lakes and flats | Priority-flood with `eps*d` gives every filled cell a tiny gradient ordered by flood order, so channels cross flats in straight runs. This is my inference from the code | Barnes et al. 2014 (flats): drainage over flats should run away from higher ground and towards the outlet, not follow flood order |
| Coasts too smooth or comb-like | Wave attack removes whole cells where exposure > 0.3, and there is no alongshore sediment transport. Valleys reaching the coast are cut, and the ridges between them stand as teeth | Coastline shape comes from alongshore transport and beach-cliff feedback (Ashton et al. 2001; Limber and Murray 2011) |
| Islands look generated | Cones are a power-law profile plus noise and ridges, eroded like everything else. No collapse, staging, subsidence or shelf | Hawaiian-type islands are shaped by flank collapse, rain-scaled incision, subsidence and wave-cut shelves (Q6) |

## Ranked changes

The ranking is by how much each change should improve the look of the L0 and L1 maps, for its cost. Rows 1 to 8 change what a viewer notices first.

| # | Change | Visible flaw it fixes | Algorithm (enough to implement) | Cost on 10.2 M cells | Source |
| --- | --- | --- | --- | --- | --- |
| 1 | **Build uplift from segmented, stepped structures instead of smooth belts** | Sausage belts, straight range fronts, comb valleys | Replace each belt polyline with a *set* of fault segments and thrust sheets (Q3 has the numbers). (a) Segment length L from 5 to 25 km for our 30 to 60 km landmasses. (b) Along each segment, uplift rate tapers to zero at the tips, e.g. U(s) = U_max (1 - (2s/L)^2)^0.5. The ellipse is my choice; Cowie and Scholz say only that it tapers. (c) Neighbouring segments step sideways by 1 to 4 km and overlap; the relay zone between them gets intermediate uplift. (d) The cross-profile is asymmetric and *stepped*: plateaus of near-constant U per thrust sheet, with sharp fronts 1 to 3 cells wide, not Gaussians. (e) The belt front is curved into salients and recesses by a low-frequency warp, a few km in amplitude, at 15 to 40 km wavelength. (f) Folds are added as narrow ridges of extra U, at wavelength 0.5 to 20 km depending on layer thickness | One-off O(N x segments), less than 1 kernel iteration | Cordonnier et al. 2016 (stepped vs smooth uplift), Cordonnier et al. 2018 (asymmetry, fold wavelength), Schultz et al. 2008 (D = gamma L), Crone and Haller 1991 (20 to 25 km segments), Hus et al. 2005 (relay ramps), Marshak 2004 (salients) |
| 2 | **Faults as segmented damage zones, not uniform bands** | Straight fault valleys, straight rock boundaries | Each fault is a chain of segments (same rules as row 1) with 1 to 4 km stepovers. Weakness decays with distance r from the trace: K_fac(r) = 1 + (K_core - 1)(1 + r/r0)^-0.8, with r0 about 0.05 to 0.2 km. The exponent is from Savage and Brodsky's fracture density; r0 and K_core are my choice. Damage-zone width grows with fault displacement and dies out towards the segment tips. Releasing stepovers get a rhomb-shaped pull-apart basin, length:width about 3:1, with negative U. Restraining stepovers get a pop-up with positive U. Strike-slip faults get Riedel shears at 10 to 20 degrees to the trace as short weak lines. The strait fault keeps its lore role but becomes a stepped chain | One-off O(N x segments) | Savage and Brodsky 2011; Faulkner et al. 2011; Aydin and Nur 1982 (via Gürbüz 2010); Wesnousky 2006 (3 to 4 km steps); Riedel geometry (textbook, via secondary sources) |
| 3 | **Spatially varying failure slope, then stochastic landslides at L1** | Uniform valley spacing, "geometric" valleys | L0: multiply each rock's `Sc` by a 3D noise field (in x, y and z, so it changes with depth as rivers cut) with high persistence. Clamp to tan(6 degrees) to tan(54 degrees) on weak and strong rock respectively. L1: add HyLands. A cell fails with probability p = H_s/H_c per landslide return time, where H_s is its height above the lowest neighbour and H_c = (4C/(rho g)) sin(beta) cos(phi) / (1 - cos(beta - phi)) (Culmann). The failure plane dips at (beta + phi)/2. Grow the slide upslope over cells above the plane, then route debris with runout length L = dx / (1 - (S/S_c)^2). Parameters: C = 15 kPa, phi = 38 degrees, rho = 2,700 kg/m3, t_LS = 2 x 10^4 yr | L0: free (one noise field). L1: O(N) per step plus slide growth on failing cells | Cordonnier et al. 2016, Fig. 17; Campforts et al. 2020 (HyLands). The exact H_c form is the standard Culmann one; the HyLands text I read was garbled (**unverified** against the PDF) |
| 4 | **Run a transient history, not a steady state** | Ridge-and-valley everywhere; no plateaus, terraces or knickpoints | Give each landmass an uplift *schedule*. (1) A long phase of low uplift with high diffusion builds a low-relief surface. (2) An uplift pulse, or a base-level fall from the sea-level cycle, follows. (3) Stop before the incision wave has crossed the headwaters. Predict how far knickpoints travel with chi or celerity: for n = 1 a knickpoint moves upstream at dx/dt = K A^m (**unverified** form, standard for n = 1). Leave 10 to 40 % of each upland as relict surface. Vary the schedule per landmass, e.g. North old and glaciated, East young | Same cost as now; fewer steps | Whipple et al. 2017 (relict low-relief surfaces vs divide migration); Forte et al. 2016 (layered rock causes long transience) |
| 5 | **Flexural isostasy, with sediment filling the moats** | No true lowland, no coastal plain, no moat around volcanoes; eroded ranges sink too fast | Every k steps (10 to 50), compute load q = rho_c g (h - h_ref) over land and the water load offshore. Solve the thin-plate equation in Fourier space: W(k) = Q(k) / (Delta_rho g + D |k|^4), with D = E Te^3 / (12 (1 - nu^2)) and E = 70 GPa, nu = 0.25. Add -W to h, or its rate to U. Te = 10 km gives a flexural length alpha = 41 km for a sediment-filled moat, and alpha = 32 km for a water-filled one. At 5 km, alpha is 24 / 19 km. Fill moats with the existing sediment routing. Because alpha is close to the landmass size, flexure here gives broad tilts, moats and isostatic rebound of eroded mass rather than Alpine-scale foreland basins (see Q3) | One 2D FFT pair on about 4096 x 3072 every k steps. Under 1 kernel iteration at k >= 10 (**unmeasured**) | Thin-plate flexure (Turcotte and Schubert via the Lin lecture notes, courtesy Watts); Watts 1992 (narrow-deep vs wide-shallow forelands) |
| 6 | **Flat-aware routing and mixed SFD/MFD discharge** | Straight parallel channels across filled basins and flats; 45 degree bias on low slopes | (a) Replace `eps*d` filling with Priority-Flood plus Barnes et al. (2014) flat resolution. For each flat, compute distance-to-higher-edge and distance-to-lower-edge by BFS, and combine them into a tiny gradient that drains towards the outlets and away from higher ground. (b) Keep single-direction receivers for the implicit incision solve (Braun-Willett needs a tree). For discharge on hillslopes (A below about 0.1 to 1 km2, my choice), split flow to all lower neighbours with weights S_j^p / sum(S^p), p about 1 to 1.1. Rotational bias is lowest near p = 1 (Hyväluoma 2017, via a secondary summary). (c) Optionally replace the ±15 % length jitter with randomised receivers (Fairfield and Leymarie 1991 "Rho8", **unverified** detail) | (a) O(N), about the cost of one flood pass. (b) About 8N per accumulation, 2 to 3 times the D8 accumulation, still below the flood | Barnes et al. 2014a, 2014b; fastscapelib `MultiFlowRouter` docs; Pelletier 2004 (routing choice changes long-term behaviour) |
| 7 | **Lateral erosion of bedrock channels** | No flat valley floors, no strath terraces, V-valleys everywhere | At each channel node i with upstream node u and receiver d, find the neighbour on the outside of the bend. Bend radius r_c comes from the three-point angle; for straight reaches use a small random side, my choice. Lateral rate E_l = K_l A S / r_c, with K_l / K_v = R^0.5 k_w / F (R runoff, k_w width coefficient, F friction factor). Accumulate eroded volume V_l on that neighbour. When V_l >= (z_nbr - z_d) dx^2 (total-block model, slow, hard rock) or V_l >= (H_w - z_d) dx^2 (undercut-slump model, soft rock; H_w is the water surface), set z_nbr = z_d and reset V_l; flow may then reroute. Use slump mode where K is high | O(channel nodes) per step, a few % of a kernel iteration | Langston and Tucker 2018 (Landlab `LateralEroder`) |
| 8 | **Wave-angle coastline model plus beach-cliff feedback** | Smooth or comb-like coasts; no spits, barriers or bay-head beaches | (a) Trace the shoreline at sea level as a polyline. (b) Alongshore sediment flux per segment Q_s = K_s H_b^(5/2) sin(2(phi_wave - theta_shore))/2 (CERC form; the 5/2 exponent is **unverified** from CEM's own page). Use a wave climate from the wind rose: fraction from the left, fraction from high angles. (c) Move each segment by -dQ_s/ds / D_shoreface. Shorelines become unstable and grow capes and spits where waves arrive at more than about 42 degrees. (d) Cliff retreat rate is a hump-shaped function of beach width b: low with no beach (no tools), highest for a thin beach, low again when the beach covers the toe. Sediment from cliffs feeds Q_s. (e) Rivers inject sand at mouths; if R = Q_river / Q_wave >= 1 the delta protrudes | O(coast length) per coastal step, about 10^5 vertices, negligible | Ashton et al. 2001; Ashton and Murray 2006 (CEM, via CSDMS); Limber and Murray 2011; Limber et al. 2014; Nienhuis et al. 2015 |
| 9 | **Layered rock with real dips and contrast, boundaries warped** | Straight rock boundaries; no cuestas, hogbacks or benches | Keep the 3D rock model, but: (a) erodibility contrast between beds 3 to 10 times. Forte et al. found that contrast, stacking order and dip all matter; the 3 to 10 range is my choice. (b) Dips from fold geometry, with fold axes that plunge and curve. (c) Sub-layers 1 to 10 per unit with different K and failure slope (Cordonnier 2018 used 30 degrees for weak and 50 degrees for hard). (d) Contacts warped at 0.5 to 5 km wavelength so no contact is straight over more than 1 to 2 km | One-off | Forte et al. 2016; Cordonnier et al. 2018 |
| 10 | **Calibrate against real DEMs with landform statistics** | Tuning by eye; no objective "real" target | Use the existing real reference tiles (`studies/reference/`) and `studies/planet/metrics.py`. Add: (a) the geomorphon class histogram, which PTRM uses to predict perceived realism; (b) orometry: peak prominence, dominance and isolation distributions, plus saddle and ridge orientation (Argudo et al. 2019); (c) outlet spacing ratio, belt half-width / outlet spacing, target 1.91 to 2.23 (Hovius 1996); (d) the straight-segment stats already in `metrics.py`. Fail a run if a statistic leaves the real range | Per run, seconds to minutes (**unmeasured**) | Rajasekaran et al. 2022; Argudo et al. 2019; Hovius 1996; Scott and Dodgson 2022 |
| 11 | **Volcanic island life cycle** | Islands look generated | Per volcano, by age: shield cone with radial lava-flow ridges → 0 to 2 flank collapses (amphitheatre head scarp, hummocky debris offshore) → rain-scaled incision (K proportional to rainfall; windward amphitheatre-headed valleys retreating from collapse scarps) → subsidence about 2.6 mm/yr near the hotspot, slowing with distance → wave-cut insular shelf that widens with age → reefs (row 13). Rules and numbers in Q6 | One-off stamps plus the normal erosion | Moore et al. 1989; Lamb et al. 2007; Ferrier et al. 2013; Ludwig et al. 1991; Ramalho et al. 2013; USGS PP 1801 |
| 12 | **Glacial erosion as a stream-power analogue with a U-shaped swath** (another worker owns this; listed for completeness) | V-valleys in the glaciated north; no troughs, hanging valleys or fjords | Hergarten 2021. Ice production p_i = p min((H - H_e)/(H_f - H_e), 1), negative below the ELA H_e. Accumulate ice flux A_i like discharge. Erosion E = K_g A_i^m S^n with K_g about 2K, plus E = K_f (A - A_i)^m S^n for meltwater. Spread A_i across a swath of width w proportional to A_i^0.3 around each trunk path, so the floor flattens and the walls move out. Run it over the existing sea-level cycle | O(N) per step plus swath building on ice cells | Hergarten 2021; Cordonnier et al. 2023 (full model and parameters) |
| 13 | **Reef growth by light-limited production, and karst-shaped atolls** | Atolls drawn as rings | Vertical reef growth G = G_m tanh(I_0 e^(-kz) / I_k), with G_m = 10 to 15 mm/yr, I_0 = 2,000 to 2,250 µE m-2 s-1, I_k = 50 to 450, k = 0.04 to 0.16 /m. Highest on the wave-exposed rim. Run it through the sea-level cycle with island subsidence. During lowstands, dissolve exposed carbonate at a rate proportional to rainfall, faster in the interior than at the rim, to make a saucer-shaped lagoon. The interior-vs-rim split is my rule; Purdy and Winterer give the mechanism only | One-off on island tiles | Bosscher and Schlager 1992 (via Landlab docs); Toomey et al. 2013; Purdy and Winterer 2001 |
| 14 | **Multi-resolution: x2 steps of erosion, thermal and deposition, with the coarse network enforced** | Detail at 8 m and 1 m that ignores the drainage above it | For 64 → 32 → 16 → 8 m, and later 8 → 1 m: (a) upsample x2; (b) add band-limited noise scaled by local relief; (c) for coarse channels (A above a threshold), constrain the fine channel to the coarse corridor and enforce descent by constrained breaching, not filling; (d) short erosion run, then thermal (talus) pass, then deposition pass; (e) repeat. Rescale K for resolution | Each level about 4x the cells of the last for a few dozen steps | Schott et al. 2024 (README: "erosion -> thermal -> deposition", alternated with x2 upsampling); Cordonnier et al. 2016 (uniform refinement); Lindsay 2016; Hergarten 2020 |
| 15 | **Nonlinear hillslope transport at L1** | Rounded, convex ridge crests and straight planar side slopes; slopes too uniform | q_s = K S / (1 - (S/S_c)^2), with K about 5 x 10^-3 m2/yr in humid temperate hills and S_c about 1.25 (**unverified** value). At 64 m most hillslopes are sub-grid, so keep linear creep at L0. Solve implicitly, or use the Taylor-series form q_s = K S (1 + (S/S_c)^2), as in Landlab `TaylorNonLinearDiffuser`, for stability | O(N) per step, about the same as current creep | Roering et al. 1999 (paywalled; the law is quoted in Whipple's MIT notes); Landlab docs |
| 16 | **Karst on limestone** | Limestone country looks like any other hills | Inside limestone, do not fill closed depressions: send their water underground to the nearest spring or the sea. Dissolution rate ∝ runoff × (1 + fracture density), concentrated where flow converges, so dolines deepen themselves. Seed dolines at fracture intersections. Flat-floored poljes form where dissolution has reached a local water table (**unverified** rule). The isotropic version fails to match real cockpit karst | O(N) per step on limestone cells | Fleurant et al. 2008 |
| 17 | **Precipitation with continental drying** | Interior rain too uniform; dry basin not dry enough | Keep Smith and Barstad for orographic detail. Add LFPM-style vapour and cloud water advected inland, with altitude-dependent conversion, so rain falls off downwind across large lowlands. Couple it to erosion every few hundred steps, as now | O(N) per wind sweep | Hergarten and Robl 2022 (LFPM) |
| 18 | **Floodplain deposition across a width set by discharge** | Rivers are 1-cell lines with no plain beside them | When a node deposits (current `G` branch), spread the deposit over cells within half of W = k_w Q^0.5 of the channel whose elevation is below channel + bankfull depth, instead of only on the channel cell | O(depositing nodes) | Langston and Tucker 2018 (eq. 7 width law); Yuan et al. 2019 (deposition) |

### Suggested order of work

1. Do rows 6, 2 and 1 first. They remove the straight lines and sausages, and rows 1 and 2 only touch `tectonics.py` and `config/planet.yaml`.
2. Then do rows 4, 5 and 18. Together they create the lowlands, plains and plateaus.
3. Then rows 3 and 7, for valley variety and valley floors.
4. Then row 8, the coasts.
5. Row 10 should run from the start, so every change is judged against real terrain rather than by eye.

---

## Q1. Visual artefacts of stream-power models and their published fixes

### Grid alignment (D8)

- Single steepest-descent D8 can only send flow in multiples of 45 degrees. Its errors on surfaces not aligned with the grid were documented by Fairfield and Leymarie (1991). This is quoted in secondary sources; the original is **unverified**.
- Fixes in the literature:
  - **D-infinity.** Tarboton 1997 reports lower error and bias than competing methods on cones and planes.
  - **MFD.** Rieger 1998 found MFD more rotation-invariant than D8. Hyväluoma 2017 found its invariance best for an exponent near 1. A 2024 EGUsphere preprint argues MFD beats D-infinity against analytic solutions. All of these are via secondary summaries; the originals are **unverified**.
  - **Irregular meshes.** Braun and Sambridge 1997 (natural-neighbour, "Cascade") say their synthetic networks "obey the laws of network composition". Cordonnier et al. 2016 use Poisson-disk points with a Delaunay graph and say the randomized triangular graph "generates more plausible results because the edges of the graph better represent possible directions for local streams".
- **The routing method changes how the landscape behaves.** Pelletier 2004 (GRL 31, L20501, abstract): steepest-descent routing reached a steady state, but "bifurcation routing results in continually-evolving drainage basins".
- **Recommendation:** keep SFD for the incision solve, since the implicit O(N) method needs a receiver tree, and use MFD only for hillslope discharge (ranked row 6). A Poisson-disk mesh is the bigger, cleaner fix, but it means rewriting the kernel. It is worth one A/B test on the test tile against row 6.
- Sources: [Cordonnier et al. 2016](https://www.cs.purdue.edu/homes/bbenes/papers/Cordonier16CGF.pdf); [Braun and Sambridge 1997](https://researchportalplus.anu.edu.au/en/publications/modelling-landscape-evolution-on-geological-time-scales-a-new-met/) (abstract); [Pelletier 2004](https://experts.arizona.edu/en/publications/persistent-drainage-migration-in-a-numerical-landscape-evolution-/) (abstract); [fastscapelib MultiFlowRouter](https://fastscapelib.readthedocs.io/en/latest/api_python/_api_generated/fastscapelib.MultiFlowRouter.html) (flow split ∝ slope^p; Quinn 1991 / Holmgren 1994).

### Flats and filled depressions

- Plain Priority-Flood "will produce mathematically-flat surfaces", and these "confound attempts to determine flow directions" (Barnes, Lehman and Mulla 2014, *Computers & Geosciences* 62:117-127, [arXiv](https://arxiv.org/pdf/1511.04463)).
- The fix is Barnes et al. 2014, "An efficient assignment of drainage direction over flat surfaces in raster DEMs", *C&G* 62:128-135 ([arXiv](https://arxiv.org/pdf/1511.04433)). It gives flats a gradient towards lower terrain and away from higher terrain in O(N) time.
- Our `eps*d` filling is the epsilon variant. It routes across filled basins in flood order, which I believe produces straight parallel paths. This is my inference; check it on a render.

### Uniform valley spacing

- Perron, Kirchner and Dietrich 2009 (*Nature* 460:502-505, paywalled; abstract via [MIT DSpace](https://dspace.mit.edu/handle/1721.1/64681)) define a Péclet number comparing incision with soil creep. Setting Pe = 1 gives a length lambda_c that is "directly proportional to the valley spacing". My recollection of the form is lambda_c ∝ (D/K)^(1/(2m+1)) (**unverified**).
- Consequence: uniform K and D give one spacing. Real variety comes from K, D and rainfall varying in space.
- Cordonnier et al. 2016 show the same effect for the talus angle (Fig. 17): a uniform 30 degrees gives regular geometric valleys, and 3D Perlin noise between 6 and 54 degrees gives random ones.
- Hovius 1996 (*Basin Research* 8:29-44; abstract and secondary sources): in 11 linear mountain belts the ratio of belt half-width to outlet spacing lies between 1.91 and 2.23. Real belts are also regular at the outlet scale, so the target is regular *outlets* with irregular *interiors*.

### Floodplains and valley floors

- Langston and Tucker 2018 (*ESurf* 6:1-27, [open access](https://esurf.copernicus.org/articles/6/1/2018/)). Most LEMs "do not seek to implement the lateral migration of bedrock channel walls". Their theory:
  - Vertical: E_v = K_v A^(1/2) S (eq. 8b).
  - Lateral: E_l = K_l A S / r_c (eq. 13b), with K_l / K_v = R^(1/2) k_w / F (eq. 14).
  - Width: W = k_w Q^0.5 (eq. 7).
- Two node rules: "total block" (erode the whole column above the downstream node) and "undercutting-slump" (erode only up to water height; the rest slumps and leaves as wash load).
- Result: "valleys that are many times wider than the grid discretization scale". It is available as Landlab `LateralEroder`.
- Yuan et al. 2019 (*JGR-ES*, DOI 10.1029/2018JF004867; abstract only) give the O(N), implicit, unconditionally stable deposition solver behind our G term.

### Hillslopes

- Roering, Kirchner and Dietrich 1999 (*WRR* 35:853-870; paywalled): q_s = K S / (1 - (S/S_c)^2). The form is quoted in [Whipple's MIT 12.163 notes](https://ocw.mit.edu/courses/12-163-surface-processes-and-landscape-evolution-fall-2004/02cdc0e225e5d9015ff07c2bf4a2cc65_8_hillslope_evolution.pdf).
- The same notes give K ≈ 5 x 10^-3 m2/yr for humid N. California and Oregon, and 10^-3 to 10^-2 m2/yr on semi-arid scarps. S_c ≈ 1.25 is **unverified**.
- Landlab `TaylorNonLinearDiffuser` uses the series K S (1 + (S/S_c)^2 + ...), with default S_c = 1.0 and 2 terms following Ganti et al. 2012 ([docs](https://landlab.readthedocs.io/en/latest/generated/api/landlab.components.taylor_nonlinear_hillslope_flux.taylor_nonlinear_hillslope_flux.html)).

### Landslides

- HyLands (Campforts et al. 2020, *GMD* 13:3863-3886, [open access](https://gmd.copernicus.org/articles/13/3863/2020/)):
  - Failure plane dip (beta + phi)/2 (Culmann).
  - Probability H_s/H_c.
  - Stochastic initiation scaled by return time t_LS.
  - Stack-based upslope growth to a maximum area.
  - Runout L = dx / (1 - (S/S_c)^2), with S_c = phi and deposition Q_s / (w L).
  - Hillslope sediment routed by MFD.
  - Namche Barwa test: C = 15 kPa, phi = 38 degrees, t_LS = 2 x 10^4 yr, dx = 20 m, dt = 5 yr.
- It ships as Landlab `BedrockLandslider` and in TTLEM.

### Dynamic divides and knickpoints

- Goren et al. 2014 (*ESPL* 39:522-545, paywalled) and Whipple et al. 2017 (*Geology* 45:91-94, [author PDF](https://wpg.forestry.oregonstate.edu/sites/default/files/seminars/whipple_etal_2017_preservation_piracy.pdf)) show two things:
  - Divide migration and capture can make low-relief uplands.
  - Incision into an uplifted old surface leaves relict plateaus above knickpoints.
- Visually, transience gives the mix of plateau, gorge and ridge that steady state lacks (ranked row 4).
- Campforts et al. 2017 (TTLEM, *ESurf* 5:47-66, [open](https://esurf.copernicus.org/articles/5/47/2017/)): first-order schemes smear knickpoints and cliffs by numerical diffusion. Their TVD finite-volume scheme keeps them sharp. This matters if we want crisp waterfalls and cliffs.

### Variable rock strength and layers

- Forte, Yanites and Whipple 2016 (*ESPL* 41:1736-1757; abstract) found two things:
  - Stacking order, contact orientation and dip all change how the landscape evolves.
  - Steady state is unlikely in flat to moderately tilted layers with strong contrasts.
- Perne et al. 2017 (via secondary sources): horizontal layers give the largest departures from steady state.
- These produce cuestas, hogbacks and benches (ranked row 9).

### Precipitation feedback

- Ferrier, Huppert and Perron 2013 (*Nature* 496:206-209; abstract): across Kauai, incision efficiency rises with upstream mean annual rainfall, which ranges from 0.5 to 9.5 m/yr there. The data are consistent with linear dependence on stream power. A 2026 EGU abstract disputes this, citing boulder-choked channels and possible thresholds.
- Hergarten and Robl 2022, LFPM (*GMD* 15:2063-2084, [open](https://gmd.copernicus.org/articles/15/2063/2022/)): two moisture components (vapour and cloud water) with a linear, altitude-dependent interaction. It predicts both orographic rain and large-scale continental drying. The code is linked to OpenLEM.

## Q2. Graphics literature: how they made uplift and results look natural

### Cordonnier et al. 2016, "Large Scale Terrain Generation from Tectonic Uplift and Fluvial Erosion"

Source: *CGF* 35(2):165-175, [PDF](https://www.cs.purdue.edu/homes/bbenes/papers/Cordonier16CGF.pdf). I read the full text.

- **Mesh.** Poisson-disk points with a constrained Delaunay graph and Voronoi cell areas.
- **Solver.** Implicit stream-power solve on stream trees, eq. 2: h_i(t+dt) = [h_i + dt(u_i + k A_i^m / |p_i - p_j| h_j(t+dt))] / (1 + k A_i^m dt / |p_i - p_j|). n = 1, m = 0.5.
- **Parameters.**
  - U_max = 5 x 10^-4 m/yr.
  - k = 5.61 x 10^-7 /yr, chosen to give about 2,000 m peaks.
  - dt = 2.5 x 10^5 yr; larger steps risk "high unnatural cliffs".
  - Peak height in km = 2.244 u/k at equilibrium.
  - Terrain 50 x 50 km.
  - 10k samples take 6.4 s to converge; 160k take 252 s. About 200 steps.
- **Lakes.** Lake overflow is solved with a lake graph that connects each lake through its lowest pass. Without it, local minima leave "discontinuities in the hydrology network".
- **Uplift shape.** "The main impact is in the gradient of the uplift values... a slowly decreasing gradient leads to a very straight erosion in the gradient direction, whereas a set of steps of constant values gives more random valleys with sudden jumps." This is the key finding for our sausages.
- **Thermal erosion.** A uniform 30 degree talus gives "very regular geometric valleys". Modulating the talus angle with 3D Perlin noise (6 to 54 degrees) randomises them. A height-dependent talus angle (low below a height, high above) gives cliffed crests.
- **Final DEM.** The graph is converted by blending procedural landform primitives (Génevaux et al. 2013 style).

### Cordonnier et al. 2018 (online 2017), "Sculpting Mountains: Interactive Terrain Modeling Based on Subsurface Geology"

Source: *IEEE TVCG* 24(5):1756-1769, [PDF](https://www.cs.purdue.edu/homes/bbenes/papers/Cordonnier18TVCG.pdf). I read the full text.

- Uplift comes from crustal thickening of a viscous sheet under plate motion. This "captures the asymmetric nature of the earth crust compression".
- The main thrust is a discontinuity: u = 0 on the stable side.
- Multi-scale folds are generated along lines orthogonal to the compression. They are spaced at a fold wavelength that scales with layer thickness and competence contrast (their eq. 3, after Biot).
- Parameters:
  - Fold wavelength 0.5 to 20 km.
  - 2 to 10 layers, 0.1 to 5 km thick, each split into 1 to 10 sub-layers of different strength.
  - Talus 30 degrees for weak rock and 50 degrees for hard rock.
  - Average uplift 5 x 10^-4 m/yr; k = 2.5 to 8 x 10^-7.
- Folded strata show on eroded cliffs.

### Schott et al. 2023, "Large-scale Terrain Authoring Through Interactive Erosion Simulation"

Source: *ACM TOG* 42; [code](https://github.com/H-Schott/StreamPowerErosion). The HAL preprint was blocked by a bot wall, so I have the abstract and README only.

- Authoring is done in the *uplift* domain, with an interactive stream-power solve.
- Editing tools include copy-paste, "warping for folds and faults" and point and curve elevation constraints.
- The lesson for us: warp the uplift field to bend structures, rather than drawing straight lines.

### Schott et al. 2024, "Terrain Amplification using Multi-Scale Erosion"

Source: *ACM TOG* 43(4):145; [code](https://github.com/H-Schott/MultiScaleErosion). Abstract and README only.

- Thermal, stream-power and hillslope approximations run on the GPU at several scales.
- The README says: "Best results are obtained by the following sequence: erosion -> thermal -> deposition", alternated with x2 upsampling.

### Tzathas et al. 2024, "Physically-based Analytical Erosion for fast Terrain Generation"

Source: *CGF* 43(2); abstract only, as the PDF download was reset.

- Uses analytical stream-power solutions in 2D, accelerated with multigrid, so that "time" becomes a slider.
- Landslides and hillslope processes are added.

### Cordonnier et al. 2023, "Forming Terrains by Glacial Erosion"

Covered in Q4.

### Cortial et al. 2019, "Procedural Tectonic Planets"

Source: *CGF* 38(2):1-11; abstract only.

- Plates are moved procedurally, without simulation. Subduction and collision produce ridges and ranges.
- Amplification uses real or procedural detail.
- It is planet scale and too coarse for our 64 m grid. The lesson is the procedural *rules* for where ranges go relative to the boundary type.

### Galin et al. 2019, "A Review of Digital Terrain Modeling"

Source: *CGF* 38(2); venue from memory, **unverified**. A [DEM repository](https://perso.liris.cnrs.fr/eguerin/demrepo/) of method outputs is maintained by the authors and is useful for side-by-side comparisons.

### Génevaux et al. 2013, "Terrain generation using procedural models based on hydrology"

Source: *SIGGRAPH*; [PDF](https://www.cs.purdue.edu/homes/bbenes/papers/Genevaux13ToG.pdf), abstract read. The method builds the river network first as a hierarchical graph, then watersheds, then terrain primitives.

### Common thread

Every graphics paper that looks real does at least one of these:

- Breaks up the uplift into steps or warps it, rather than using smooth gradients.
- Varies rock resistance with noise in 3D.
- Uses an irregular or randomised graph for drainage.
- Combines fluvial erosion with a second, slope-limited process (thermal, talus or landslide) whose threshold varies in space.

## Q3. Procedural tectonic uplift fields and fault networks: numbers and scaling laws

Everything here is for design; every layout is a **proposal**.

### Normal faults

- **Displacement-length.**
  - Faults follow D_max = gamma L.
  - gamma ranges from 10^-3 to 10^-1 across the full dataset, with narrower ranges within one lithology and setting.
  - Source: Schultz et al. 2008, *JSG* 30:1405-1411, [PDF](https://folk.uib.no/nglhe/Papers/JSG%202008%20Schultz%20et%20al%20scaling.pdf), Fig. 1 text. Use gamma ≈ 0.01 to 0.03 (my choice, mid-range).
  - A 15 km segment then has about 150 to 450 m of total throw.
- **Profile.**
  - Displacement tapers gradually to the tips rather than stopping abruptly (Cowie and Scholz 1992, via secondary sources).
  - The exact shape (elliptical or bell) is **unverified**; use an ellipse or a cosine taper.
- **Segment length.**
  - Range-front faults in east-central Idaho and SW Montana split into segments "typically 20-25 km long".
  - Segment boundaries are zones up to about 13 km long and 5 to 6 km wide (Janecke 1993).
  - Source: Crone and Haller 1991, *JSG*; via the USGS abstract.
  - For our small landmasses, use 5 to 25 km.
- **Relay ramps.**
  - In sandbox models, faults interacted and linked only when their total length exceeded 8 times their spacing.
  - Relay ramps clustered at length:width ≈ 3.
  - Source: Hus et al. 2005, via secondary sources.
  - Soliva and Benedicto 2004: linkage happens at a roughly constant ratio of relay displacement to separation across scales.
- **Footwall vs hanging wall.**
  - In the Basin and Range, coseismic change is mostly hanging-wall subsidence, and footwall flexure is confined to under 10 km (Parsons and Thompson 2016, USGS abstract).
  - So build ranges as tilted blocks: a narrow uplifted footwall edge and a broad down-dropped hanging-wall basin, which fills with sediment. That is a plain.
- **Population.**
  - Cumulative fault-length distributions follow a power law, but the exponent is debated: about 2 in Zou and Fialko 2024, questioned by Scholz.
  - Odling et al. 1999 note that a single data set can look log-normal.
  - Use 1.5 to 2 for the cumulative distribution (**unverified** as a consensus).

### Strike-slip faults

- **Riedel shears.** R shears sit at about phi/2 (10 to 20 degrees) to the main fault, synthetic. R' shears sit at about 75 degrees, antithetic. P shears are roughly symmetric to R. Source: textbook geometry, confirmed in course notes via search; not a primary paper.
- **Stepovers.**
  - Releasing steps make pull-apart basins with plan aspect ratio about 3:1 (Aydin and Nur 1982, via Gürbüz 2010). This is an idealisation and varies widely.
  - Basin width is set by the separation of the master faults (a modelling result).
  - Restraining steps make push-up ranges (Aydin and Nur 1984).
- **Step size.**
  - In 22 historical strike-slip ruptures, steps wider than 3 to 4 km were never crossed; steps smaller than that stopped ruptures about 40 % of the time.
  - Source: Wesnousky 2006, *Nature* 444:358-360, abstract.
  - Use 0.5 to 4 km steps between segments, so the fault reads as one structure that is not straight.
- **Lore.** The fault-controlled strait between North and West should be a chain of segments with at least one pull-apart (a deep basin in the strait) or one push-up (an island). This is a **proposal**.

### Fold-and-thrust belts

- **Plan view.**
  - Curves in thrust belts are salients, recesses and arcs.
  - Most are "basin controlled", meaning they follow the shape of the sedimentary basin that was deformed.
  - Other causes are indenters, obstacles and later strike-slip faults.
  - Source: Marshak 2004, AAPG Memoir 82:131-156, abstract.
  - Practical rule: put the belt's curvature where the rock model has thick sediment, so salients bulge into thick sedimentary basins. Salient amplitude and wavelength numbers are **unverified**; I suggest 2 to 6 km amplitude at 15 to 40 km wavelength for our scale.
- **Thrust spacing.**
  - In sandbox models, the ratio of spacing to thickness of foreland-vergent thrusts grows with layer thickness, and spacing grows with basal friction.
  - Imbricate spacing grows linearly with bed thickness in some cases.
  - A second décollement gives "significantly wider" spacing (Ahmad et al. 2014).
  - High erosion or sedimentation gives tightly spaced, out-of-sequence thrusts.
  - All via abstracts. A single numeric spacing/thickness ratio is **unverified**; use 2 to 5 times the décollement depth as a starting guess and tune by eye.
- **Fold wavelength.** It is proportional to layer thickness and weakly to competence contrast (Biot; used by Cordonnier et al. 2018 with 0.5 to 20 km). Biot's classic form lambda = 2 pi t (mu_layer / (6 mu_matrix))^(1/3) is **unverified** here.
- **Asymmetry.** A steep, high front sits towards the foreland, with gentle back slopes (Cordonnier et al. 2018).

### Flexure and foreland basins

- **Equations.** Thin elastic plate: D d^4w/dx^4 + (rho_m - rho_infill) g w = q, with D = E Te^3 / (12 (1 - nu^2)). For the continuous-plate line load, w = w_0 e^(-x/alpha)(cos(x/alpha) + sin(x/alpha)) and alpha = (4D / ((rho_m - rho_infill) g))^(1/4). Source: [Lin lecture notes, courtesy A. B. Watts](https://basin.earth.ncu.edu.tw/download/courses/basin_analysis/4_flexure.pdf), after Turcotte and Schubert.
- **Values for our world.** Computed with E = 70 GPa, nu = 0.25, rho_m = 3,300 kg/m3:
  - Te = 5 km: alpha = 24 km (sediment fill) or 19 km (water fill).
  - Te = 10 km: alpha = 41 km or 32 km.
  - Te = 20 km: alpha = 69 km or 55 km.
  - The moat's first zero is at x = 3 pi alpha / 4 and the forebulge peak at pi alpha. For Te = 10 km that is about 97 and 129 km.
- **Real forelands.** On low-Te lithosphere (10 to 20 km) they are narrow and deep, like the Apennines. On high-Te lithosphere (80 to 90 km) they are wide and shallow, like the Ganges (Watts 1992, abstract).
- **Consequence (surprising).** Our landmasses are 30 to 60 km across, smaller than any real flexural wavelength. A faithful flexure model gives broad tilts, isostatic rebound of eroded rock and moats around volcanoes, not a classic foreland basin inside a landmass. Lowlands at the foot of our ranges should come from:
  - hanging-wall basins of normal faults;
  - sediment-filled pull-aparts;
  - a flexural moat computed with a deliberately small Te (2 to 5 km), labelled as a design choice.

### Damage zones

- **Decay.** For small isolated faults, fracture density falls as r^-0.8 from the fault. Mature zones are superpositions of such decays from secondary strands. A change is seen above about 150 m displacement. Source: Savage and Brodsky 2011, *JGR*, abstract.
- **Width.** Damage-zone width grows with displacement, with an apparent zero intercept (Faulkner et al. 2011, Atacama, abstract). Later summaries describe it as roughly linear in displacement until it saturates.
- **Rule for the rock model.** Damage width W_d = c D, with c set so a 300 m throw fault has about a 100 to 300 m wide zone (**unverified** constant). Weakness decays as (1 + r/r0)^-0.8, and the zone tapers to nothing at the segment tips.

## Q4. Glacial landscapes at 64 m then 8 m

### Models

- **Braun, Zwartz and Tomkin 1999.** *Ann. Glaciol.* 28:282-290, abstract. A shallow-ice approximation (SIA) coupled to fluvial and hillslope erosion over several glacial cycles. Glacial erosion can cut through drainage divides when ice is moderately thick, and erosion bursts at the end of glacial periods.
- **Egholm et al. 2011, iSOSIA.** *JGR* 116:F02012, via citing papers. A second-order SIA that adds stresses from horizontal velocity gradients. This is described as needed to reproduce the cross-sectional shape of glacial valleys.
- **Pedersen and Egholm.** Hypsometry peaks just below the ELA, the "glacial buzzsaw".
- **Deal and Prasicek 2021, "Sliding Ice Incision Model" (SIIM).** *GRL* (online Dec 2020), abstract. An analytical long-profile model for glaciers. Its glacial concavity is about 0.31 (quoted by Hergarten 2021), lower than fluvial.
- **Hergarten 2021, OpenLEM glacial.** *ESurf* 9:937-952, [open](https://esurf.copernicus.org/articles/9/937/2021/). I read the full text.
  - Erosion E ∝ (q_i/w)^((psi-1)/psi * l) S^l, with glacier width w ∝ q_i^alpha and alpha = eta xi ≈ 0.30. This gives a glacial stream-power law E = K_g A_i^m S^n with concavity ≈ 0.47 for psi = 3, which Hergarten treats as equal to fluvial.
  - Ice production p_i = p min((H - H_e)/(H_f - H_e), 1) (eq. 23). Ice flux A_i accumulates like discharge.
  - Subglacial meltwater: E = K_f (A - A_i)^m S^n (eq. 24).
  - U-shape: the ice flux is spread over a "swath" around each cardinal flow path, with width w_i from eq. 13. The extended ice flux makes "the valley floor... fairly flat", and the flanks are "pushed outwards by a new, fairly flat valley floor".
  - It reproduces overdeepenings, hanging valleys and steps at confluences, at least qualitatively.
  - Runs over several million years on lattices of several million nodes on standard PCs.
  - Example: K_g = 2K.
  - Limitation: it assumes ice-surface slope equals bed slope. True overdeepenings need finite ice thickness, which Hergarten discusses as an extension.
- **Cordonnier et al. 2023, "Forming Terrains by Glacial Erosion".** *ACM TOG* 42(4):61, [PDF](https://www.cs.purdue.edu/homes/bbenes/papers/Cordonnier23ToG.pdf). I read the full text.
  - **Ice flow.** Higher-order (Blatter) flow, predicted by an unsupervised CNN at 93 % of reference flow and 97 % of thickness. "The SIA loses about 49% of the glacier volume", and its velocities "concentrate in the center of the valleys and cannot model glacial erosion correctly".
  - **Mass balance.** M = min(p_max, beta (s - E)), with beta = 0.01 /yr, p_max = 2 m/yr, E = 500 to 2,000 m.
  - **Abrasion.** dz/dt = -k_e |u_s|^l, with k_e = 1.3 x 10^-7 to 1.1 x 10^-6. l reads as 2.02 in the extracted table (**check the PDF**).
  - **Quarrying.** dz/dt = -k_q |u_s| Q, with Q = ½(erf(-u_s · ∇z / (0.4 |u_s|)) + 1) and k_q = 3.2 x 10^-5 to 2.6 x 10^-4. Quarrying "flattens high altitudes and produces small lakes just below the ridges".
  - **Debris flow.** dz/dt = -k_df (1 + k_da A^q) max(0, |∇z| - s_c)^q', with k_df = 1 to 2.5 x 10^-4, k_da = 10, q = 0.8, q' = 2, s_c = 37 degrees.
  - **Hillslope.** Diffusion with k_h = 0.01 to 0.05 m2/yr.
  - **Fluvial.** m = 0.4, n = 1. Fluvial and hillslope processes are switched off under more than 3 m of ice.
  - **Order.** Glacial, then hillslope, then fluvial and debris flow.
  - **Scenario.** 64 x 64 km at 64 m. 3 Myr of fluvial erosion at dt = 25 kyr. Then the ELA is lowered from 3,000 to 1,200 m over 100 kyr at dt = 100 yr, then raised to 1,700 m over 20 kyr.
  - **Landforms produced.** U-shaped valleys, hanging valleys, passes, overdeepened lakes, perched lakes, cirques, arêtes and horns.
  - **Code.** gitlab.inria.fr/landscapes/glacial-erosion (PyTorch).

### What makes each landform, and cheap approximations

| Landform | Mechanism (source) | Cheap approximation on our grid |
| --- | --- | --- |
| U-shaped trough | Viscous drag: fast centre and slow walls give a parabolic section (Cordonnier 2023, citing Svensson 1959). SIA cannot do it (Cordonnier 2023; Egholm 2011) | Hergarten swath: spread A_i over width w ∝ A_i^0.3 and erode every swath cell with the trunk's flux and its own slope |
| Hanging valley | The ice surface stays continuous at a confluence but the bed does not, so the small glacier cuts less deep (Cordonnier 2023; Hergarten 2021) | Falls out of E = K_g A_i^m S^n, because the tributary's A_i is small |
| Overdeepening / glacial lake | Erosion depends on ice-surface slope, not bed slope (Hergarten 2021). Quarrying-resistance variation gives many small lakes (Cordonnier 2023) | Compute S from a smoothed ice surface (bed + h, with h from a steady SIA thickness estimate, or h ∝ A_i^0.3) and let the bed go below its outlet. Do not fill these basins during the glacial phase |
| Fjord with sill | Overdeepened trough drowned by sea-level rise; sill at the mouth where the ice spread and thinned. The sill mechanism is **unverified** in the sources I read | Overdeepening as above, plus less erosion where the swath widens past the coast. Our sea-level cycle then drowns it |
| Cirque, arête, horn | Ice attacks the base of the headwall until it is too steep for ice; debris flow and slope failure then retreat it, and back-to-back cirques leave arêtes and horns (Cordonnier 2023) | Quarrying term above the ELA, plus a lowered failure slope on cliffs exposed by ice retreat |
| Glacial buzzsaw (summits near the ELA) | Hypsometry peaks just below the ELA (Pedersen and Egholm, via search summary) | Falls out of the model; use it as a check |

## Q5. Coasts at 64 m

- **High-angle wave instability.**
  - Ashton, Murray and Arnault 2001, *Nature* 414:296-300 (abstract plus citing papers): when waves approach at a large enough angle, about 42 degrees in deep water, small bumps on a straight shore grow into capes, cuspate forelands and spits.
  - Ashton and Murray's later work puts the maximum-transport angle between 35 and 50 degrees for common transport formulae.
- **CEM, the Coastline Evolution Model** ([CSDMS](https://csdms.colorado.edu/wiki/Model:CEM)).
  - Shoreline change is the divergence of alongshore flux spread over the shoreface depth, using the CERC formula.
  - Wave climate is set by the proportion of waves from the left and the proportion from high angles; example 0.60 and 0.55, H = 1.7 m.
  - Cells are typically 100 m; time step 0.1 to 1 day.
  - Overwash lets barriers migrate.
  - Lithology is a maximum weathering rate plus the coarse fraction it yields.
- **Headland-bay evolution.**
  - Limber and Murray 2011, *Geology* 39:1147-1150 (abstract): cliff retreat depends nonlinearly on beach width. Beach sediment is an abrasive tool when thin and a protective cover when thick.
  - This produces stable headland-bay coasts without alongshore lithology change, with an analytically predictable headland/pocket-beach ratio.
  - Limber et al. 2014, *JGR-ES* 119 (abstracts): headland amplitude is proportional to embayment length and the rock-strength difference, and inversely proportional to sediment supply and wave convergence.
  - The exact function of beach width is **unverified**; use a hump such as E(b) = E_0 (b/b_0) e^(1 - b/b_0), which is my choice.
- **Deltas.**
  - Nienhuis, Ashton and Giosan 2015, *Geology* 43:511 (summaries): wave dominance is the ratio of river sand supply Q_river to the waves' ability to remove sand, Q_wave.
  - Where Q_river / Q_wave ≥ 1, deltas protrude with several channels.
  - Our rivers are small (BRIEF), so most mouths will be wave-dominated, giving cuspate or smooth bulges with spits rather than bird's-foot deltas. This is my inference.
- **Rias and drowned valleys.** The existing -110 m / 0 m sea-level cycle is the right mechanism. To get irregular rias rather than combs, the coast needs alongshore sediment and cliff feedback so that interfluves do not all end as identical teeth.
- **Tidal flats.** No cheap published rule found.
  - Proposal: in cells with fetch below a few km, wave exposure below a threshold and elevation within the tidal range of sea level, deposit fine sediment to a flat surface with a dendritic creek network from MFD routing.
  - This is **unverified**; brief item 9 already plans it.
- **Cheap recipe** (ranked row 8). Vectorise the shoreline, run a one-line model with CERC flux and cliff-beach feedback along it, and rasterise the result back. Cost scales with coastline length, not area.

## Q6. Volcanic islands and reefs

### Stages and timing

- USGS Professional Paper 1801 ("Growth and degradation of Hawaiian volcanoes") and related USGS pages:
  - Preshield, shield, postshield and rejuvenated stages, with arbitrary boundaries.
  - The shield emplaces about 95 % of the volume.
  - Rejuvenated volcanism follows a gap of erosion and quiescence of up to 0.5 to 2 Myr.
- Ko'olau, as an example: subaerial shield about 3.3 to 1.8 Ma, then about 1 Myr of weathering and erosion (Clague and Sherrod 2014, via the UH field guide).

### Subsidence

- About 2.6 mm/yr over the last 475 kyr, from six drowned reefs off NW Hawaii (Ludwig et al. 1991, *Geology*).
- 2.7 mm/yr since the -360 m reef drowned (Szabo and Moore 1986).
- Hilo sinks 2.3 mm/yr relative to Honolulu (tide gauges).
- Subsidence slows away from the hotspot (**unverified** rate law).

### Flank collapse

- Moore et al. 1989, *JGR* 94:17465-17484 ([USGS](https://pubs.usgs.gov/publication/70200480)):
  - Slump and debris-avalanche deposits cover about 100,000 km2 around the Hawaiian Ridge, more than 5 times the islands' land area.
  - Some avalanches are over 200 km long and about 5,000 km3.
  - Avalanches are 0.05 to 2 km thick, with an "amphitheater-shaped scarp at the head and hummocky terrain at the toe".
- The Nuuanu slide off Ko'olau covers about 23,000 km2 (ODP report).

### Amphitheatre-headed valleys

- Lamb et al. 2007, *GSA Bull.* ([PDF](https://lamb.caltech.edu/documents/19593/Lamb_et_al_GSA_2007.pdf); abstract):
  - At Kohala there is no evidence of spring sapping.
  - Valley heads retreat by waterfall plunge-pool erosion after the Pololū slump left a sea cliff about 400 m high.
  - Headwall retreat is up to about 60 mm/yr.
- **Rule:** amphitheatre valleys start at collapse scarps or sea cliffs and grow headward. They do not start on smooth flanks.

### Rain-scaled erosion

- Ferrier et al. 2013 (see Q1): windward flanks are cut by deep valleys and lee flanks by shallow gulches.
- Our climate loop already provides rainfall; K should scale with it, or erosion should use discharge.

### Shelves

- Insular shelf width grows with island age where erosion beats volcanic growth.
- Shelves form by wave erosion at changing sea levels and are reduced by lava-delta progradation.
- Source: Menard 1986, via citing papers; Ramalho et al. 2013, *Earth-Sci. Rev.* 127:140-170, abstract.

### Codable rules (proposal)

1. **Cone.** Shield profile with radial lava-flow ridges. Subaerial flank angles are **unverified**: I found no source for the often-quoted 4 to 8 degrees.
2. **Collapse.** For each volcano older than a threshold, pick 0 to 2 sectors (each 60 to 120 degrees of arc, **unverified**). Cut an amphitheatre-headed scarp hundreds of metres high, and drop hummocky debris offshore.
3. **Erosion.** Erode with K proportional to rainfall. Windward catchments will deepen into amphitheatre valleys that grow back from the scarp.
4. **Sea level and shelf.** Apply subsidence and the sea-level cycle. Wave-plane a shelf at each lowstand, with shelf width growing with age.
5. **Rejuvenation.** For old islands, add small cones and lava flows at random on the eroded surface after a 0.5 to 2 Myr gap.

### Reefs and atolls

- **Toomey, Ashton and Perron 2013**, *Geology* 41:731-734 (abstract and press summary):
  - A model with depth-dependent coral growth, subsidence and sea-level oscillation over hundreds of kyr.
  - Hawaiian reefs do not follow the simple subsidence sequence from fringing reef to barrier reef to atoll.
  - Sea-level oscillation frequency and amplitude control the reef profile.
  - Toomey's thesis adds that large "ice-house" sea-level swings make long lagoon hiatuses and give barrier-reef morphology.
- **Growth law.**
  - G = G_m tanh(I_0 e^(-kz) / I_k), with G_m = 10 to 15 mm/yr, I_0 = 2,000 to 2,250 µE m-2 s-1, I_k = 50 to 450 µE m-2 s-1, k = 0.04 to 0.16 /m.
  - Source: Bosscher and Schlager 1992, via the Landlab `CarbonateProducer` docs.
  - Observed Holocene accretion is 6 to 7 mm/yr for framework reefs and up to 20 mm/yr for branching acroporids (2018 PLOS ONE, via search).
- **Karst-shaped atolls.**
  - Purdy and Winterer 2001, *GSA Bull.* 113:837-854 (abstract):
    - In 301 atolls, lagoon depth relates to rainfall and catchment area.
    - Reefs add only about 10 m to the rim, leaving more than 20 m of relief to explain.
    - "Atoll morphology is solution determined rather than growth predicated."
  - The saucer shape comes from dissolution during lowstands.
- **Cays and carbonate banks.** No primary source found for numeric rules; **unverified**. Proposal: sand cays on the rim where wave convergence and sediment supply are high, typically leeward of the main swell.

## Q7. Karst and limestone terrain

- **Fleurant, Tucker and Viles 2008.** "Modelling cockpit karst landforms", *Geol. Soc. Spec. Publ.* 296:47-62 (abstract).
  - Uses the CHILD LEM with carbonate dissolution, compared morphometrically with Jamaica's Cockpit Country.
  - Isotropic dissolution, uniform in space and time, gives landscapes that "differ markedly" from real ones.
  - Anisotropic dissolution, varying in space and time, needs surface runoff coupled with infiltration into fractured carbonate.
- **Ahnert and Williams 1997.** "Karst landform development in a three-dimensional theoretical model", *Z. Geomorph. Suppl.* 108:63-80. Bibliographic record only; content **unverified**.
- **Graphics.** I found no published procedural or process model for poljes or mogotes. BRIEF already expects real-data stamps to win for limestone country, and nothing I found contradicts that.
- **Proposal for a cheap rule** (ranked row 16):
  1. Keep closed depressions in limestone unfilled and route their water underground.
  2. Make dissolution proportional to runoff × (1 + fracture density) at depression floors, so the most-fed hollows deepen fastest.
  3. Seed hollows at fracture intersections from the rock model.
  4. Let tower karst (mogotes) emerge where dissolution has reached a local base level, such as an alluvial plain or the water table. That last step is **unverified** as a model rule.

## Q8. Example-based and learned methods, and realism metrics

### Methods

- **Zhou et al. 2007.** "Terrain Synthesis from Digital Elevation Models", *IEEE TVCG* 13(4):834-848. Patches from a real DEM are chosen to match a user sketch of ridges and valleys, then stitched with graph cuts and Poisson editing.
- **Gain, Merry and Marais 2015.** "Parallel, Realistic and Controllable Terrain Synthesis", *CGF* 34(2):105-116. Pixel-based synthesis from a database of real heightfields. Realism was rated indistinguishable from source terrain; 165 ms for 1024².
- **Guérin et al. 2017.** "Interactive Example-Based Terrain Authoring with Conditional GANs", *ACM TOG* 36(6):228. Sketch-to-terrain cGANs trained on real DEMs, plus an "erosion synthesizer".
- **Argudo et al. 2019.** "Orometry-based Terrain Analysis and Synthesis", *ACM TOG* 38(6):199 ([PDF](https://people.cs.uct.ac.za/~jgain/wp-content/papercite-data/pdf/argudo2019.pdf), read).
  - The descriptor is distributions of peak prominence, dominance, isolation and relevance, ridges and saddles, and their relative orientation, built from a divide tree.
  - It separates mountain ranges reliably.
  - Synthesis makes a peak-saddle graph that matches a target range, then rivers, then a heightfield.
- **Terrain Diffusion (Goslin, arXiv 2512.08309, Dec 2025).** Hierarchical diffusion models: a coarse planetary model plus a higher-resolution one, real-time and infinite. Whether it is trained on real DEMs is **unverified** from the abstract.

### Realism metrics

- **PTRM.** Rajasekaran et al. 2022, *ACM TAP* 19(2):6 ([PDF](https://www.cs.purdue.edu/cgvlab/www/resources/papers/Rajasekaran-2022-TAP-Perceived_Terrain_Realism_Metric.pdf), read).
  - Perceived realism relates to the geomorphon class distribution.
  - "Synthetic terrains do not often include geomorphological features such as depressions, peaks, flats, valleys, ridges, hollows, and spurs."
  - Transferring those features with CycleGAN raised a synthetic terrain from PTRM 0.51 to 0.69, and lowered a real one from about 0.77 to 0.33.
- **Geomorphons.** Jasiewicz and Stepinski 2013, *Geomorphology* 182:147-156. 498 ternary patterns mapped to 10 classes: flat, peak, ridge, shoulder, spur, slope, hollow, footslope, valley, pit.
- **Who spots fakes.** Scott and Dodgson 2022, *ACM TAP*, DOI 10.1145/3531526:
  - All four example-based methods could produce terrain indistinguishable from real terrain, and all could produce poor terrain.
  - Experts in geology, cartography and image analysis spotted synthetic terrain better than the public.
  - Comparisons must use the same feature types.

### Use for this project

- **Real DEMs as statistical targets: yes, now.** The repo already has 64 m real reference tiles and `metrics.py` with geomorphons, spectrum, straight segments and coast metrics. Add:
  - orometry histograms;
  - the Hovius outlet spacing ratio;
  - the geomorphon histogram compared by a distance such as Jensen-Shannon;
  - hypsometry per landmass, to check plains and plateaus exist.

  Use the real ranges as pass/fail bands per landmass analogue. This turns "doesn't feel real" into numbers.
- **Real DEMs as style: later, at L2 only.** GAN and diffusion outputs have no drainage guarantee. Use them only for sub-grid detail inside a fixed drainage network, then re-route (BRIEF's stamp workflow step 5). Gain-style patch synthesis is the most controllable option.

## Q9. Multi-resolution: 64 m → 8 m → 1 m with consistent drainage

Published practice I found:

1. **Small steps.**
   - Schott et al. 2024 alternate erosion, thermal and deposition passes with x2 upsampling (README).
   - Cordonnier et al. 2016 warn that refinement "needs to be uniform, in order to preserve the possible emergence of local stream and the details in the shape of rivers".
2. **Rivers are linear elements.**
   - Hergarten 2020, *ESurf* 8:367 (abstract plus his discussion reply): stream-power landscapes have a scaling problem when rivers are narrower than a pixel.
   - Parameters calibrated at one cell size do not carry over unchanged.
   - Rescale K, and the failure slope, with dx, and check on the test tile that river profiles match across levels.
3. **Carve, don't fill, at fine scale.**
   - Lindsay 2016, *Hydrol. Process.* 30:846-857: hybrid breaching and filling. Complete breaching took 87 % of the time of filling. Selective and constrained modes fall back to filling when a breach would be too deep or long.
   - Use constrained breaching to force fine-grid channels down the coarse network.
   - Fill only real lakes, the ones the coarse level marked.
4. **Graph-first methods.**
   - Génevaux et al. 2013 and Argudo et al. 2019 build the river and ridge graph first and rasterise after, so drainage is consistent by construction.
   - Our equivalent is to carry the L0 receiver tree into L1 as a constraint.

**Recommended pipeline per level** (ranked row 14; proposal):

1. Upsample x2 bicubic.
2. Add noise whose amplitude ∝ local relief and whose wavelength ≈ 2 to 4 new cells, keyed on world position (DECISIONS: random fields keyed on world position).
3. Burn coarse channels: inside each coarse channel cell's corridor, lower the minimum-cost path by breaching.
4. Run 10 to 50 steps of the same kernel with dx-rescaled parameters.
5. Run a talus pass with the noise-modulated failure slope.
6. Run a deposition pass.
7. Compare A and S statistics against the coarse level.

64 → 8 m is three doublings; 8 → 1 m is three more. Tiles need margins at least as wide as the longest burned corridor segment (**unmeasured**).

## Q10. Open-source LEMs: what each has that our kernel lacks

| Tool | Has, that we lack | Notes |
| --- | --- | --- |
| **Landlab** | Components: `LateralEroder`, `BedrockLandslider` (HyLands), `TaylorNonLinearDiffuser`, `DepthDependentTaylorDiffuser`, `Space` / `SpaceLargeScaleEroder` (bedrock + sediment), `FlowDirectorMFD`, `PriorityFloodFlowRouter`, `LakeMapperBarnes`, `Flexure` / `gFlex`, `CarbonateProducer` (Bosscher-Schlager), `SimpleSubmarineDiffuser`, `NormalFault`, `ListricKinematicExtender`, `StreamPowerSmoothThresholdEroder`, `GravelRiverTransporter`. No glacial and no orographic-rain component ([list](https://landlab.readthedocs.io/en/latest/user_guide/component_list.html)) | Python, slower; best as a reference implementation for each component on the test tile |
| **fastscapelib / fastscape** | `MultiFlowRouter` with slope exponent; sink resolvers (Priority-Flood, minimum spanning tree); O(N) implicit SPL; Yuan et al. 2019 deposition | C++ with Python bindings; closest to our kernel and the obvious speed benchmark ([docs](https://fastscapelib.readthedocs.io/en/latest/guide_flow.html)) |
| **OpenLEM** | Glacial stream-power with U-shaped swath (Hergarten 2021); flexural isostasy; lake sediment deposition; layered rock with weathering; LFPM rain | Benchmarked against iSOSIA with similar ice flow and erosion (via a 2023 GMD paper). Best source for our glacial and rain upgrades |
| **TTLEM (TopoToolbox)** | TVD finite-volume incision without numerical diffusion; lateral tectonic advection; HyLands built in | MATLAB ([Campforts et al. 2017](https://esurf.copernicus.org/articles/5/47/2017/)) |
| **CHILD** | Irregular TIN mesh; stochastic storms; meandering; used for layered-rock (Forte 2016) and cockpit-karst (Fleurant 2008) studies | Older C++; the mesh and storm ideas are its value. Feature list is from those papers, not CHILD docs (**unverified** in detail) |
| **pyBadlands** | Marine sediment reworking by longshore currents; coral reef growth; stratigraphy | Regional to continental scale; "does not track individual river channels" (Salles et al. 2018, *PLOS ONE*) |
| **goSPL** | Unstructured spherical mesh with variable resolution; MFD incision; dual-lithology marine deposition by diffusion at river mouths; hillslope processes on land and sea floor | Global scale, about 10 km resolution in published runs ([CSDMS](https://csdms.colorado.edu/wiki/Model:Gospl)); too coarse for us except as a design reference |

The comparison the brief calls for (purpose-written code vs landlab or fastscape) is best run with fastscapelib for speed and Landlab for features, on the same tile, with the realism metrics of ranked row 10 as the judge.

## Surprises

- **The world is smaller than geology's natural lengths.** Flexural lengths (20 to 70 km) and real foreland basins (100+ km) exceed our landmasses (30 to 60 km). Lowlands therefore need faulted basins, pull-aparts and sediment fill, not a textbook foreland basin.
- **Smoothness of uplift matters more than its shape.** Cordonnier et al. 2016 found a smooth uplift gradient gives straight, parallel valleys, and stepped uplift gives natural ones.
- **One parameter can make a landscape look procedural.** A uniform failure slope alone makes valleys regular and geometric (Cordonnier et al. 2016).
- **Real belts are regular at one scale.** Outlet spacing is about half-width / 2.1 in almost every linear range (Hovius 1996). The target is regular outlets with irregular interiors, not randomness everywhere.
- **The shallow-ice approximation cannot make U-shaped valleys.** Cordonnier et al. 2023 show it loses about 49 % of ice volume and puts the fast ice in the valley centre. A cheap U-shape therefore has to be imposed, as in Hergarten's swath, or computed with higher-order flow.
- **Atolls are as much dissolution as growth** (Purdy and Winterer 2001). Fringing → barrier → atoll by subsidence alone does not fit Hawaii (Toomey et al. 2013).

## Not verified

Each of these is marked in the text where it appears.

- Exact Culmann H_c form as printed in HyLands.
- S_c ≈ 1.25 in Roering 1999.
- Perron's lambda_c formula.
- Biot fold-wavelength exponents.
- Thrust spacing / décollement ratio.
- Salient amplitudes.
- Normal-fault displacement profile shape.
- Fault-length exponent as a consensus.
- Damage-zone width constant.
- Rho8 details.
- The CERC 5/2 exponent as used in CEM.
- The Limber cliff-beach function.
- Fjord sill mechanism.
- Hawaiian flank slopes.
- Collapse sector widths.
- Subsidence decay law.
- Cay rules.
- Karst base-level rule.
- Ahnert and Williams content.
- Whether Terrain Diffusion trains on real DEMs.
- Galin 2019 venue details.
- CHILD feature details.
- The l = 2.02 abrasion exponent reading in Cordonnier 2023.

## Sources

### Full text read

- Cordonnier et al. 2016, *CGF* 35(2), https://www.cs.purdue.edu/homes/bbenes/papers/Cordonier16CGF.pdf
- Cordonnier et al. 2018, *IEEE TVCG* 24(5), https://www.cs.purdue.edu/homes/bbenes/papers/Cordonnier18TVCG.pdf
- Cordonnier et al. 2023, *ACM TOG* 42(4), https://www.cs.purdue.edu/homes/bbenes/papers/Cordonnier23ToG.pdf
- Hergarten 2021, *ESurf* 9:937, https://esurf.copernicus.org/articles/9/937/2021/
- Langston and Tucker 2018, *ESurf* 6:1, https://esurf.copernicus.org/articles/6/1/2018/
- Campforts et al. 2020, HyLands, *GMD* 13:3863, https://gmd.copernicus.org/articles/13/3863/2020/
- Schultz et al. 2008, *JSG* 30, https://folk.uib.no/nglhe/Papers/JSG%202008%20Schultz%20et%20al%20scaling.pdf
- Rajasekaran et al. 2022, PTRM, https://www.cs.purdue.edu/cgvlab/www/resources/papers/Rajasekaran-2022-TAP-Perceived_Terrain_Realism_Metric.pdf
- Argudo et al. 2019, https://people.cs.uct.ac.za/~jgain/wp-content/papercite-data/pdf/argudo2019.pdf
- Lin, flexure lecture notes (courtesy A. B. Watts), https://basin.earth.ncu.edu.tw/download/courses/basin_analysis/4_flexure.pdf
- Whipple, MIT 12.163 hillslope notes, https://ocw.mit.edu/courses/12-163-surface-processes-and-landscape-evolution-fall-2004/02cdc0e225e5d9015ff07c2bf4a2cc65_8_hillslope_evolution.pdf

### Abstract, docs or secondary sources only

- Schott et al. 2023: https://github.com/H-Schott/StreamPowerErosion
- Schott et al. 2024: https://github.com/H-Schott/MultiScaleErosion
- Tzathas et al. 2024: https://diglib.eg.org/handle/10.1111/cgf15033
- Cortial et al. 2019: https://diglib.eg.org/handle/10.1111/cgf13614
- Galin et al. 2019 DEM repository: https://perso.liris.cnrs.fr/eguerin/demrepo/
- Génevaux et al. 2013: https://www.cs.purdue.edu/homes/bbenes/papers/Genevaux13ToG.pdf
- Braun and Sambridge 1997: https://researchportalplus.anu.edu.au/en/publications/modelling-landscape-evolution-on-geological-time-scales-a-new-met/
- Pelletier 2004: https://experts.arizona.edu/en/publications/persistent-drainage-migration-in-a-numerical-landscape-evolution-/
- Barnes et al. 2014a: https://arxiv.org/pdf/1511.04463
- Barnes et al. 2014b: https://arxiv.org/pdf/1511.04433
- Lindsay 2016: https://jblindsay.github.io/ghrg/pubs/2016_Lindsay_HP.pdf
- Perron et al. 2009: https://dspace.mit.edu/handle/1721.1/64681
- Hovius 1996: https://scilit.com/publications/610d74ad091f2730f71a993377a6af90
- Forte et al. 2016: https://repository.lsu.edu/geo_pubs/1266
- Whipple et al. 2017: https://wpg.forestry.oregonstate.edu/sites/default/files/seminars/whipple_etal_2017_preservation_piracy.pdf
- Campforts et al. 2017 (TTLEM): https://esurf.copernicus.org/articles/5/47/2017/
- Yuan et al. 2019: https://ui.adsabs.harvard.edu/abs/2019JGRF..124.1346Y
- Ferrier et al. 2013: https://www.nature.com/articles/nature11982
- Hergarten and Robl 2022 (LFPM): https://gmd.copernicus.org/articles/15/2063/2022/
- Hergarten 2020: https://esurf.copernicus.org/articles/8/367/2020/
- Deal and Prasicek (SIIM): https://pmc.ncbi.nlm.nih.gov/articles/PMC8121427
- Braun et al. 1999: https://www.cambridge.org/core/journals/annals-of-glaciology/article/new-surfaceprocesses-model-combining-glacial-and-fluvial-erosion/6DAF490FA53C13DC9A703E95E8EC2205
- Savage and Brodsky 2011, via https://typeset.io/pdf/collateral-damage-evolution-with-displacement-of-fracture-59ic5wgew1.pdf
- Faulkner et al. 2011: https://repositorio-az.uc.cl/dspace/items/e9c38b94-b528-4303-b34b-032a4751a42c
- Wesnousky 2006: https://www.nature.com/articles/nature05275
- Gürbüz 2010, on Aydin and Nur 1982: https://people.uncw.edu/lamaskint/GLY%20445-545%20FALL%202013/Gurbuz%202010%20GEOSPHERE%20Pull%20Apart%20Basins.pdf
- Soliva and Benedicto 2004: https://hebergement.universite-paris-saclay.fr/antonio.benedicto/?p=64
- Crone and Haller 1991, via https://www.usgs.gov/publications/segmentation-and-coseismic-behavior-basin-and-range-normal-faults-examples-east
- Parsons and Thompson 2016: https://pubs.usgs.gov/publication/70169351
- Marshak 2004: https://archives.datapages.com/data/specpubs/memoir82/CHAPTER8/CHAPTER8.HTM
- Watts 1992: https://www.earthdoc.org/content/journals/bre/4/3-4
- Ashton et al. 2001: https://csdms.colorado.edu/wiki/Reference:Reference-000053
- CEM: https://csdms.colorado.edu/wiki/Model:CEM
- Limber and Murray 2011: https://dukespace.lib.duke.edu/items/3a73fd86-526d-40bb-a2a1-fbae109681b5
- Limber et al. 2014: https://scholars.duke.edu/publication/1033824
- Nienhuis et al. 2015: https://marinespecies.org/traits/wiki/Wave-dominated_river_deltas
- Toomey et al. 2013: https://dspace.mit.edu/handle/1721.1/87508
- Purdy and Winterer 2001: https://scilit.com/publications/e84823cd6db60b13c61190613d178178
- Bosscher and Schlager 1992, via Landlab: https://landlab.readthedocs.io/en/latest/reference/components/carbonate.html
- Moore et al. 1989: https://pubs.usgs.gov/publication/70200480
- Lamb et al. 2007: https://lamb.caltech.edu/documents/19593/Lamb_et_al_GSA_2007.pdf
- Ludwig et al. 1991 / USGS Volcano Watch: https://www.usgs.gov/news/volcano-watch-have-you-ever-experienced-sinking-feeling
- USGS PP 1801: https://pubs.usgs.gov/publication/pp18013
- Ramalho et al. 2013: https://core.ac.uk/download/74151003.pdf
- Fleurant et al. 2008: https://hal.archives-ouvertes.fr/hal-00735524
- Zhou et al. 2007: https://faculty.cc.gatech.edu/~turk/my_papers/terrain_synth_tvcg.pdf
- Gain et al. 2015: https://diglib.eg.org/handle/10.1111/cgf12545
- Guérin et al. 2017: https://www.cs.purdue.edu/homes/bbenes/papers/Guerin17ToG.pdf
- Scott and Dodgson 2022: https://openaccess.wgtn.ac.nz/articles/journal_contribution/Evaluating_Realism_in_Example-Based_Terrain_Synthesis/20129309
- Jasiewicz and Stepinski 2013, via https://doc.esri.com/en/arcgis-pro/latest/tool-reference/spatial-analyst/how-geomorphon-landforms-works.html
- Terrain Diffusion 2025: https://arxiv.org/abs/2512.08309
- Landlab components: https://landlab.readthedocs.io/en/latest/user_guide/component_list.html
- fastscapelib: https://fastscapelib.readthedocs.io/en/latest/guide_flow.html
- goSPL: https://csdms.colorado.edu/wiki/Model:Gospl
- pyBadlands: https://pmc.ncbi.nlm.nih.gov/articles/PMC5896951
