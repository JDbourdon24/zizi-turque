# Report 2 – Part 2b: Nearshore wave modelling by ray tracing

Site: Douarnenez Bay and the Crozon peninsula (western Brittany), the same coastal area as Part 2a. The offshore conditions are the Part I.B design storms at the Copernicus point 48.00°N, 5.40°W (h ≈ 110 m). They are propagated to the coast with the course ray-tracing code (Halsne et al., 2023) on GMRT bathymetry.

**Handoff to Part 2c (point H, eastern Douarnenez Bay, 48.132°N 4.378°W, h = 23 m):**

| Return period | h (m) | Hs (m) | Hmax (m) | Tp (s) | θ local (° from N) |
|---|---|---|---|---|---|
| 1 yr | 23.0 | **6.2** | 11.5 | 13.6 | 274 |
| 50 yr | 23.0 | **6.7** | 12.4 | 15.8 | 279 |

Machine-readable version: `data/handoff_2b.csv`.

---

## 1. Offshore inputs

| Case | Hs (m) | Tp (s) | θ from | L0 (m) | h/L0 at Part I point (110 m) | h/L0 at west boundary (mean 68 m) | Hs/L0 |
|---|---|---|---|---|---|---|---|
| 1-yr | 8.81 | 13.6 | 274° | 288 | 0.38 | 0.23 | 0.031 |
| 50-yr | 12.65 | 15.8 | 274° | 387 | 0.28 | 0.17 | 0.033 |

Source: Part I.B extreme value analysis of the 30-year Copernicus global wave hindcast (`cmems_mod_glo_wav_my_0.2deg`, 1996–2025) at 48.00°N 5.40°W. Hs is the design value (POT + GPD for 1 yr, block maxima + GEV for 50 yr). Tp comes from the Tm02–Hs relation of the storm peaks (Tp = 1.285 Tm02, JONSWAP γ = 3.3). θ is the mean direction of the storm peaks, 274° ± 19°.

**Are they physical?** Yes. The steepness Hs/L0 ≈ 0.03 is well below the breaking limit (≈ 0.14) and typical of winter Atlantic storm swell. Hs = 12.7 m is a severe but plausible 50-yr value for the exposed Iroise approaches.

**Are they going toward the coast?** Yes. "From 274°" means the waves travel towards 94° (ESE), straight into the mouth of Douarnenez Bay. In the code's convention (counter-clockwise from east, direction of travel) this is θ0 = 270° − 274° = −4°. The waves enter through the left (west) side: `incoming_wave_side = 'left'`.

**Water depth at the boundary.** The west edge of the domain (5.05°W) is in 31–90 m of water (mean 68 m). That is intermediate water for these periods (h/L0 = 0.17–0.23, tanh kh = 0.86–0.92), not fully deep water. The Iroise Sea does not get deeper than this within 40 km of the coast. To account for the shoaling between the Part I point (110 m) and the boundary, the reference group velocity c_g,0 in the shoaling coefficient is taken at h = 110 m, so Ks includes this first stretch.

## 2. Bathymetry and domain

![Domain](figures/fig1_domain.png)

*Figure 1: GMRT v4 bathymetry of the domain, 5.05–4.20°W × 48.00–48.38°N (63 × 42 km). The waves enter along the red west edge. Tile A and Tile B are the Part 2a satellite tiles. F, S and H are the points analysed in Section 4.*

- Source: GMRT GridServer, layer `topo`, ArcASCII, "max" resolution (0.00055°). It was block-averaged 4 × 4 to 0.0022° (163 m E–W × 245 m N–S), the same cell size as the course demo grid. The file is `data/GMRT_douarnenez_iroise.asc` and loads directly in `demo_2026.py`.
- Sanity check: the course demo (Long Island test case) reproduces the expected ray plot before the new file is used.
- Before tracing, the water depth is smoothed with a 2-cell Gaussian (≈ 330 × 490 m). Ray theory assumes the depth changes slowly over one wavelength (L ≈ 250–330 m here). Without smoothing, sub-wavelength bumps in the GMRT grid made the rays chaotic and nt-dependent (see Section 3). Figures show the unsmoothed depth.
- One bug was fixed in the course copy of `ocean_wave_tracing.py`: the y-gradient of σ used `dx` instead of `dy` (line 429). On the demo grid and on ours, dy ≈ 1.5 dx, so the original code over-estimated the N–S refraction by about 50 %.

## 3. Ray propagation, domain check and numerical setup

![1-yr rays](figures/fig2_rays_1yr.png)

*Figure 2a: 1-yr storm (Tp = 13.6 s). Top left: rays over the whole domain. Top right: relative energy flux density, i.e. the ray density in 0.5 × 0.5 km boxes divided by its offshore value. Bottom: zoom on Douarnenez Bay.*

![50-yr rays](figures/fig2_rays_50yr.png)

*Figure 2b: same plots for the 50-yr storm (Tp = 15.8 s).*

**Do the rays cover the area of interest?** Yes. The 1000 rays are launched every 42 m along the whole west edge. They cross the Iroise Sea, enter Douarnenez Bay between Cap de la Chèvre and Cap Sizun, and reach every part of the bay except the lee of Cap de la Chèvre. The refraction is strong. Rays bend around the tip of Cap de la Chèvre by up to 80°, and the rays that reach the Morgat bight arrive from the SSW (≈ 195–210°) rather than from the west. The Chaussée de Sein reef (bottom left) and the shoals off Camaret (top) also bend the rays strongly. The longer 50-yr period feels the bottom earlier (h/L0 is smaller) and refracts more: more of its rays are turned towards the cape, and fewer go straight into the eastern bay.

**Parameters changed from the demo:**

| Parameter | Demo | Part 2b |
|---|---|---|
| Bathymetry file | `GMRTv4_1_1_20231126topo.asc` (Long Island) | `GMRT_douarnenez_iroise.asc` (smoothed, σ = 2 cells) |
| incoming_wave_side | bottom | left |
| theta0 | 100° | −4° (from 274°) |
| wave_period | 20 s | 13.59 s (1-yr), 15.75 s (50-yr) |
| Duration T | 1.5 h | 2.5 h (rays reach the coast after ≈ 40 min; none is still in the water at the end) |
| nb_wave_rays | 300 | 1000 (high density), 21 (low density) |
| nt | 1200 (dt = 4.5 s) | 4000 (dt = 2.25 s, Courant number 0.18–0.21) |

**nt sensitivity.** The 50-yr case was run with 25 rays and nt = 1000, 2000, 4000 and 8000, with T fixed at 2.5 h. The ray positions were compared with the nt = 8000 run over the first hour (all rays reach the coast within that time). H at the handoff point was recomputed for each nt.

| nt | dt (s) | Median ray deviation (m) | Max ray deviation (m) | H at handoff, 50-yr (m) | θ at handoff |
|---|---|---|---|---|---|
| 1000 | 9.0 | 70 | 713 | 4.59 | 278° |
| 2000 | 4.5 | 59 | 256 | 4.53 | 278° |
| **4000** | **2.25** | **15** | **92** | **4.59** | **279°** |
| 8000 | 1.1 | reference | | 4.59 | 279° |

![nt sensitivity](figures/fig3_nt_sensitivity.png)

*Figure 3: 25 rays for four values of nt. At nt = 4000 the paths are indistinguishable from the nt = 8000 reference.*

With nt = 4000, the paths change by less than one grid cell (median 15 m, maximum 92 m), and H at the handoff point changes by less than 2 %. The largest deviations occur for rays that graze the Sein reef or a cape. There, small differences in path are amplified.

Before the bathymetry was smoothed, the same test gave deviations of several kilometres even between nt = 4000 and 8000. Rays crossing the rough Iroise bottom then behave chaotically, which is a sign that ray theory is being used beyond its validity rather than a time-step problem.

## 4. Wave height: shoaling and refraction

### 4.1 Focusing and shadow zones (high-density plots)

From the energy flux maps (Fig. 2, right):

- **Focusing zone F**, off the tip of Cap de la Chèvre (48.158°N 4.558°W, h = 17 m). Rays converge onto the submerged spur off the cape and then wrap around its east flank. The ray density reaches 1.8 × (1-yr) and 1.4 × (50-yr) the offshore value at F, and more than 3 × along the cape's east flank. Rays cross each other here (a caustic).
- **Shadow zone S**, the Morgat bight in the lee of the cape, which is also Part 2a Tile B (48.209°N 4.478°W, h = 16 m). Almost no rays reach it. No 1-yr ray passes within 800 m of the point (relative energy 0), and only a few 50-yr rays reach it (relative energy 0.06).
- Further into the bay, the rays fan out. The bay is wider than its entrance and its floor deepens gently towards the centre, so the eastern bay receives 0.3–0.7 × the offshore energy flux.

### 4.2 Low-density hand calculation

For each point, a fan of 21 rays was launched from the west edge over the band of starting positions whose high-density rays pass close to the point. This gives b0 = 130–270 m. The two neighbouring rays on either side of the point were then found, and their spacing b was measured along the line through the point perpendicular to the local wave direction (Fig. 4). Then

  H = H0 · √(c_g,0 / c_g(h)) · √(b0 / b) = H0 · Ks · Kr,

with c_g,0 at the Part I point (110 m). As a cross-check, Kr was also estimated from the high-density energy map, Kr ≈ √E. That estimate counts every ray that crosses the box, including rays that have already crossed other rays.

![Low-density fans](figures/fig4_lowdensity.png)

*Figure 4: 21-ray fans aimed at F, S and H. The red rays bracket the point, and the white segment is the spacing b that was measured.*

| Point | Case | h (m) | b0 (m) | b (m) | Ks | Kr = √(b0/b) | **H, hand calc (m)** | √E | H from ray density (m) | θ local | H/h |
|---|---|---|---|---|---|---|---|---|---|---|---|
| F (focusing) | 1-yr | 17.2 | 178 | 132 | 1.02 | 1.16 | **10.5** | 1.35 | 12.2 | 256° | 0.61 |
| F (focusing) | 50-yr | 17.2 | 165 | 586 | 1.11 | 0.53 | **7.4** | 1.17 | 16.3 | 252° | 0.43 |
| S (shadow, Tile B) | 1-yr | 16.0 | – | no ray pair | – | ≈ 0 | **≈ 0** (geometric shadow) | 0 | 0 | – | – |
| S (shadow, Tile B) | 50-yr | 16.0 | 129 | 6782 | 1.12 | 0.14 | **2.0** | 0.24 | 3.3 | 195° | 0.12 |
| H (handoff) | 1-yr | 23.0 | 224 | 776 | 0.98 | 0.54 | **4.6** | 0.71 | 6.2 | 274° | 0.20 |
| H (handoff) | 50-yr | 23.0 | 271 | 2282 | 1.05 | 0.34 | **4.6** | 0.50 | 6.7 | 279° | 0.20 |
| Tile A (entrance) | 1-yr | 46.6 | 895 | 1569 | 0.94 | 0.76 | 6.3 | 0.94 | 7.8 | 270° | 0.13 |
| Tile A (entrance) | 50-yr | 46.6 | 1201 | 2600 | 0.98 | 0.68 | 8.4 | 0.88 | 10.9 | 270° | 0.18 |

**Focusing versus shadow.** For the 1-yr storm, H is about 10.5 m at F and close to zero at S, which is only 7 km away. Refraction, not shoaling, controls the nearshore wave height here. Ks stays between 0.94 and 1.12 everywhere, while Kr ranges from 0 to 1.2 (and above 1.7 along the cape's flank).

**Is linear theory valid at these depths?**

- At H (h = 23 m), H/h ≈ 0.2–0.3 and the Ursell number Ur = H L²/h³ ≈ 13–18. The waves are intermediate-depth and only weakly non-linear (Ur < 26), and far from depth-limited breaking (γ = H/h ≈ 0.78). Linear theory is acceptable there, with some underestimation of crest heights.
- At F (h = 17 m), H/h ≈ 0.6–0.7 (and close to 1 if the ray-density value is used) and Ur ≈ 55. The 1-yr wave is near the breaking limit (Hs/h ≈ 0.55–0.6 for irregular waves), and the 50-yr wave would break. Linear theory is not valid there. The real height is limited by depth-induced breaking to roughly 0.55–0.6 h ≈ 10 m.
- At S, the waves are small, but ray theory itself fails because the point lies in a geometric shadow (see Section 5).

**Why the two estimates differ.** The two-ray calculation follows a single family of rays. The ray-density map adds up all the rays passing through a box, including rays that have crossed each other further upstream (behind the Sein reef and around the cape, almost every fan folds over). Where several families of rays overlap, their energies add, so the density estimate is higher: 1.3–2 × the two-ray value at F and H. At F for the 50-yr storm, the bracketing rays sit right on the caustic, so b is meaningless there (b → 0 on one side, a large gap on the other). For the handoff, the larger (density-based) value is kept as the design Hs, as a conservative choice.

## 5. Comparison with Copernicus and limitations

**Against the coarse models.** The global product used in Part I (0.2°, about 15 × 22 km) has no grid point inside Douarnenez Bay. Its nearest coastal cells average over the Iroise Sea, so it cannot see the bay at all. The regional IBI model (0.027°, about 3 km), used in Part 2a, resolves the bay but not the cape. To test this, the 8 April 2026 swell from Part 2a (Hs 3.1 m, Tp 13.3 s, from 285° at the Part I point) was traced as well:

| 8 Apr 2026, 11:28 UTC | h (m) | Hs, ray hand calc (m) | Hs, ray density (m) | Hs IBI (m) | θ rays | θ IBI | θ Sentinel-2 FFT (2a) |
|---|---|---|---|---|---|---|---|
| Tile A (bay entrance) | 47 | 1.98 | 1.83 | 2.67 | 277° | 283° | 293° |
| Tile B (off Morgat) | 16 | 1.45 | 1.67 | 0.24 | **197°** | 246° | **190°** |

![8 April check](figures/fig5_apr8_validation.png)

*Figure 5: 8 April 2026 swell. The yellow arrows (ray tracing) and the green arrows (Sentinel-2 FFT, Part 2a) agree at both tiles. IBI (red) misses the refraction into the Morgat bight.*

- **Direction.** This is the clearest result. The rays reach Tile B from 197°, within 7° of the Sentinel-2 FFT direction (190°). IBI gives 246°. The roughly 90° of refraction around Cap de la Chèvre that the satellite image shows is reproduced by the rays and missed by the 3 km model, whose grid cell straddles the cape. At Tile A, all three agree within the FFT direction resolution (277°, 283° and 293°).
- **Height.** At Tile B, IBI gives 0.24 m. Ray tracing gives 1.5–1.7 m, because a band of rays wraps around the cape into the bight. The coherent, well-defined crests visible in the Sentinel-2 image (Part 2a, Tile B) support a real swell of order 1 m rather than an almost flat sea. Ray tracing is also lower than IBI at Tile A (2.0 m against 2.7 m), because it puts Tile A in a weakly divergent patch (Kr ≈ 0.75) that IBI smooths out.

**Sub-grid effects revealed by ray tracing:**
1. Focusing on the Cap de la Chèvre spur and along the cape's east flank, with energy up to 2–3 × the offshore value over a band only about 1 km wide.
2. The sharp shadow and very oblique (SSW) arrival direction in the Morgat bight.
3. Bands of convergence and divergence behind the Chaussée de Sein and the shoals off Camaret, which streak the whole Iroise Sea (Fig. 2, top right).

None of these can be represented on a 3–20 km grid.

**Where the ray method breaks down:**
- **Caustics.** At the tip and east flank of Cap de la Chèvre, and behind the Sein reef, rays cross and b → 0, so the formula predicts an infinite H. The hand calculation then depends on which two rays are picked: at F for the 50-yr storm it drops to 7.4 m, while the density estimate gives 16 m.
- **Shadow zones.** At S for the 1-yr storm, no rays arrive at all, so geometric optics predicts H = 0.
- **Nearshore and multiple crossings.** In shallow water close to the shore, and wherever rays have crossed more than once, the two-ray estimate misses part of the energy.
- **Smoothing.** The bathymetry had to be smoothed for the rays to converge, so features smaller than about 400 m are not represented.

**Missing physics (from the lectures):**
- **Diffraction.** This is the most important omission here. It spreads energy along the crests, out of caustics and into shadows. In reality the Morgat bight receives diffracted energy from around the cape, and the focus at F is spread over a wider area. The two-ray H is therefore too high at F and too low at S.
- **Depth-limited breaking (Q_db).** This caps Hs at about 0.55–0.6 h. It would limit F (h = 17 m) to about 10 m and cuts in close to shore everywhere. At the handoff point (23 m) it is not active: Hs/h ≈ 0.3.
- **Bottom friction (Q_bot).** Over 20–40 km of 20–70 m deep shelf, friction removes a few to about 15 % of the energy of 14–16 s swell (an order-of-magnitude estimate, not computed here). That would lower all the nearshore heights somewhat.
- **Other effects not included.** The code is run here without currents. The Iroise tidal currents (1–2 m/s in the Raz de Sein and the Fromveur) can refract waves too, and the tide (4–7 m range) changes h. A single-period, single-direction wave also ignores the directional spreading of the storm (±19°), which smooths out caustics in practice. Wind growth inside the bay is not included either.

**Bonus (another point).** At the Part 2a Tile A cell (h = 47 m), the 1-yr storm gives 6.3–7.8 m and the 50-yr storm 8.4–10.9 m. That is a reduction of 10–30 % from offshore, consistent with the 14 % reduction IBI showed on 8 April between the Part I point and Tile A (3.1 m → 2.67 m). No buoy record was accessed for this part, so the only independent checks are the IBI model and the Sentinel-2 image of 8 April (above). A comparison with the Pierres Noires buoy (CANDHIS), which lies in the north of this domain off Pointe Saint-Mathieu, would be the natural next step.

## 6. Handoff table (for Part 2c)

Point H is in the open eastern part of Douarnenez Bay, 48.132°N 4.378°W, at h = 23 m (GMRT, MSL), about 5 km west of Sainte-Anne-la-Palud. It was chosen because:
- rays reach it directly for both storms;
- it is clear of the caustic at Cap de la Chèvre and of the Morgat shadow, where the method fails;
- it is deep enough that the waves do not break and linear theory still holds.

| Return period | Location | h (m) | Hs offshore (m) | Hs, two-ray hand calc (m) | Hs, ray density (m) | **Hs design (m)** | Hmax = min(1.86 Hs, 0.78 h) (m) | Tp (s) | θ local (° from N) |
|---|---|---|---|---|---|---|---|---|---|
| 1 yr | 48.132°N 4.378°W | 23.0 | 8.81 | 4.65 | 6.18 | **6.18** | 11.5 | 13.6 | 274 |
| 50 yr | 48.132°N 4.378°W | 23.0 | 12.65 | 4.59 | 6.67 | **6.67** | 12.4 | 15.8 | 279 |

The 50-yr storm loses more height than the 1-yr storm between offshore and H (Kr 0.50 against 0.71). Its longer period refracts more strongly towards Cap de la Chèvre, so fewer rays reach the eastern bay. The two nearshore design heights therefore end up close: 6.2 m and 6.7 m. Tp is unchanged by refraction. The local direction stays close to the offshore direction (274–279°) because H lies on the axis of the bay.

For a structure placed elsewhere in the bay, these numbers are not transferable. At the tip of Cap de la Chèvre the waves are depth-limited (Hs ≈ 10 m at h = 17 m), and off Morgat they are 0–3 m.

## 7. Files and reproducibility

- `data/handoff_2b.csv`: handoff table for Part 2c.
- `data/point_estimates_2b.csv`: hand calculation at every point.
- `data/results_2b.json`: all numbers (offshore inputs, numerics, nt test, points, 8 April check).
- `data/tables_2b.md` and `Part_2b_tables.tex`: tables in Markdown and LaTeX.
- `data/GMRT_douarnenez_iroise.asc`: the bathymetry (ArcASCII, readable by the course demo).
- `scripts/run_2b.py`: runs everything and draws Figures 1–5 (about 10 minutes). `scripts/make_tables.py` writes the tables. `scripts/common.py` holds the set-up, smoothing, coordinate and dispersion helpers.
- `scripts/ocean_wave_tracing.py`, `util_*.py`: course solver, with the dy fix at line 429.

GMRT access: the GMRT web service was used with the same parameters as the Map Tool ("create grid file", ArcASCII): `https://www.gmrt.org/services/GridServer?north=48.38&west=-5.05&east=-4.20&south=48.00&layer=topo&format=esriascii&resolution=max`. The max-resolution grid (1549 × 692) was block-averaged 4 × 4 to the file above.
