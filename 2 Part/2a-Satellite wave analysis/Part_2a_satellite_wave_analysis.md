# Report 2 – Part 2a: Satellite wave analysis and model validation

Site: western Brittany. The Part I CMEMS point (48.0°N, 5.4°W) sits in about 110 m of water, which is deeper than the depth ranges the handout asks for. Both tiles were therefore placed on the same swell field closer to the coast, between the Iroise Sea and Douarnenez Bay (see `figures/fig_location_map.png`).

## 1. Site metadata

| Item | Value |
|---|---|
| Satellite / product | Sentinel-2C, Level-2A, MGRS tile 30UUU (`S2C_30UUU_20260408_0_L2A`) |
| Acquisition time | **2026-04-08, 11:27:52 UTC** (cloud cover 0 % over the tiles) |
| Tile A (offshore) centre | **48.164°N, 4.748°W** (UTM 30N: 370 020 E, 5 336 010 N), entrance of Douarnenez Bay / Iroise Sea |
| Tile B (nearshore) centre | **48.209°N, 4.478°W** (UTM 30N: 390 200 E, 5 340 590 N), off Morgat, south coast of the Crozon peninsula |
| Tile size | 2 km × 2 km (200 × 200 px at 10 m) |
| Water depth h_A | **≈ 47 m** (2-km box mean; range 38–51 m) |
| Water depth h_B | **≈ 13 m** (2-km box mean; range 0–20 m, shoaling towards the beach) |
| Depth source | GMRT v4 synthesis grid (≈120 m resolution), relative to mean sea level |
| Wave model | CMEMS `IBI_ANALYSISFORECAST_WAV_005_005` (MFWAM-IBI, 0.027° ≈ 3 km, hourly) |

## 2. Tiles and 2D spectra

![Tiles, transects and spectra](figures/fig_tiles_spectra.png)

*Figure: (a1, b1) Sentinel-2 B08 tiles with contrast stretched (the equivalent of the browser's "Gain" setting). The orange line is the measurement transect and the red circles are the crests counted on it. (a2, b2) Brightness profile along the transect. (a3, b3) 2D wavenumber spectrum E(kx, ky) from the course FFT routine. The red star is the retained peak and the orange dot is its 180° twin. Dotted circles mark λ = 100, 200 and 300 m.*

Method notes:
- **Band:** the FFT runs on B08 (NIR, 16-bit). The 8-bit true-colour export (TCI, in `tiles/`) is so dark over water that crests span only about 4 grey levels, while B08 keeps the full dynamic range. The TCI crops are kept as the "browser-style" exports.
- **FFT:** this is the course routine (`session5_wave_fft.py`) with three changes:
  1. The image is flipped so that +y points north. The original script plots with `origin='lower'` without flipping, which mirrors the direction north–south.
  2. A 1 km high-pass removes slow brightness gradients (glint and slicks). Without it, Tile B's peak locks onto a 485 m brightness pattern.
  3. The peak search is limited to the swell band, 50–400 m.
- **Direction ambiguity:** of the two 180° candidates, the one coming from the open sea was kept. For Tile B the other candidate (≈10°) would mean waves arriving from the land.
- **Manual wavelength:** crests were counted along a transect perpendicular to the crests, through the tile centre (average of 5 parallel lines ±40 m apart, lightly smoothed). The result is λ = (distance between first and last crest) / (N − 1). This reproduces the browser's "Measure distance across 5–10 crests" on the same image.

## 3. Comparative diagnostics table

Model values are interpolated linearly between 11:00 and 12:00 UTC to the 11:28 overpass, at the IBI grid cell nearest each tile. λ_theory comes from ω² = g k tanh(k h) with T = T_p(model) and the local depth h.

| Location | Depth h [m] | T_p [s] | H_s [m] | θ_model [° from] | λ_theory [m] | Manual λ [m] | 2D FFT λ [m] | θ_FFT [° from] |
|---|---|---|---|---|---|---|---|---|
| Tile A (Offshore) | 47 | 13.2 | 2.67 | 283 | 233 | 266 (7 crests) | 263 (±17*) | 293 |
| Tile B (Nearshore) | 13 | 12.6 | 0.24 | 246 | 135 | 193 (9 crests) | 179 (±8*) | 190 |

\*Half a wavenumber bin: on a 2 km tile Δk = 2π/2000 m⁻¹, which limits the FFT wavelength resolution to about ±λ²Δk/(4π).

For reference, the Part I point (48.0°N, 5.4°W, h ≈ 110 m) at the same hour gives H_s = 3.1 m, T_p = 13.3 s, θ = 284°, and a deep-water λ of 274 m. The model wave field is a single westerly swell system: the swell partition carries more than 99 % of the energy, and the wind sea has H_s < 0.4 m.

## 4. Discussion

**Wavelength shortening.** The swell visibly shortens as it enters Douarnenez Bay. The FFT wavelength drops from 263 m at Tile A (h ≈ 47 m) to 179 m at Tile B (h ≈ 13 m), a 32 % reduction, and the crest counts agree (266 → 193 m). This is the signature of shoaling under linear dispersion: at fixed period, k must increase as h decreases. The size of the drop is smaller than linear theory predicts from the GMRT depths and the model T_p (233 → 135 m, −42 %). Both satellite wavelengths are also longer than λ_theory. At Tile A the observed 263 m lies between the h = 47 m value (233 m) and the deep-water value (274 m). Inverting the dispersion relation, the observed wavelengths need either T ≈ 14.4 s at Tile A or an effective depth of about 26 m at Tile B.

Three effects explain most of this:
1. **Tide.** The depths are referred to mean sea level, while Brest has a 4–7 m tidal range, so at the time of the overpass h may have been several metres higher than MSL.
2. **Tile B is not uniform.** Its depth ranges from about 20 m on the outer side to the beach. The clearest crests, and so the spectral peak, come from the deeper outer half, and the 120 m GMRT grid smooths out that slope.
3. **The image picks the longest waves.** Sentinel-2 sees sun-glint modulation, which favours the longest and steepest waves. The model T_p is the peak of a frequency spectrum that is also smoothed. A slightly longer dominant period (≈ 14 s against 13.2 s) is enough to close the gap at Tile A.

The 2 km tile also limits the FFT to about ±17 m at Tile A, so the 263 m and 266 m estimates agree within the method's resolution.

**Directions.** Offshore, the satellite and the model agree well. The FFT gives 293° (coming from WNW) against 283° in IBI, a 10° difference. That is about one FFT direction bin (≈ 8° at this k) and within typical swell directional spreading. Nearshore the two disagree strongly: the image shows crests almost parallel to the Crozon shore, with waves arriving from ≈ 190° (SSW), while the nearest IBI cell still gives 246°. This is wave refraction into the bay. Crests rotate to face the depth contours, and the waves reaching Morgat have turned by about 100° from their offshore heading. A 3 km model grid that sits partly over land cannot resolve this. The same coarse grid explains the very small model H_s at Tile B (0.24 m, compared with 0.51 m one cell further south). The model sees Tile B as sheltered behind the Crozon peninsula, while the image still shows coherent swell crests. Other limits on the satellite side are the 10 m pixel (about 18–26 pixels per wavelength here, enough for swell but not for wind sea), sensitivity of the wave signal to the glint geometry and to slicks (visible in Tile B), and the 180° direction ambiguity of a single image, which has to be resolved using the coastline and the model.

## 5. Files and reproducibility

- `figures/fig_tiles_spectra.png`: the side-by-side figure (deliverable 2).
- `figures/fig_location_map.png`: tile locations and the nearest IBI cells.
- `tiles/`: the 2 km × 2 km crops (TCI true colour PNG, B08 PNG and raw B08 `.npy`).
- `data/cmems_ibi_2026-04-08.csv`: raw IBI model values at 11:00 and 12:00 UTC.
- `data/results.json`: all numbers in the table.
- `scripts/scan.py` lists the cloud-free 30UUU scenes. `scripts/final_tiles.py` exports the tiles. `scripts/analysis.py` runs the FFT, the transect count and the dispersion check, and draws the figure. `scripts/cmems_ibi_point_extract.js` records how the model values were extracted, with the equivalent `copernicusmarine subset` command.

Imagery was read from the public Sentinel-2 L2A COG archive (the same L2A product that Copernicus Browser displays).
