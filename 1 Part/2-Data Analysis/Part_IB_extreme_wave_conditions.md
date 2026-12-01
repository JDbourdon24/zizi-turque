# Part I.B: Estimating the extreme wave conditions

Site: 47.969 °N, 5.494 °W (SW Brittany, h = 68.5 m). Data: CMEMS global wave reanalysis (MFWAM, 0.2°), nearest grid point 48.0 °N, 5.4 °W, 3-hourly, 1 Jan 1996 to 31 Dec 2025 (30 years, 87 664 sea states). Same data and grid point as Part I.A.

Code: [`1-Code/eva_part1B.py`](1-Code/eva_part1B.py) (run `python eva_part1B.py`, about 40 s).
Figures: `2-Data/figures/B-Estimate the extreme wave condition/` (PDF for the report, PNG for preview).
Tables (CSV): `2-Data/results_part1B/`. LaTeX tables ready to paste: [`Part_IB_tables.tex`](Part_IB_tables.tex).

## Design conditions for Report 2 (ray tracing S6, wave loads S7)

| Return period | Hs (m) | Tp (s), median [10–90 %] | Mean direction (from) | Directional spread (circ. s.d.) | Hmax ≈ 1.86 Hs (m) |
|---|---|---|---|---|---|
| 1 year  | **8.8**  | **13.6** [12.8–14.5] | **274° (W)** | 19° | 16.4 |
| 50 years | **12.7** | **15.8** [14.8–16.8] | **274° (W)** | 19° | 23.5 |

How these were chosen:
* **Hs 1 yr** is the POT value (8.81 m). The annual-maxima method is weakly constrained at T = 1 yr (half of all annual maxima are below it by construction), and the three estimates agree within 0.3 m anyway.
* **Hs 50 yr** is the higher of the two methods (GEV, 12.65 m) rather than POT (11.94 m). For survival design (DLC 6.x) the conservative value is the sensible choice given the 30-year record. Using 11.9 m would be defensible too; say which you use.
* **Tp** is the period expected for that Hs: median Tm02 from a power-law fit Tm02 = 4.37 Hs^0.41 on the 131 storm peaks, converted to Tp with the JONSWAP (γ = 3.3) ratio Tp = 1.285 Tm02. Both values lie inside the DNV-RP-C205 range for extreme sea states, √(13 Hs) ≤ Tp ≤ √(30 Hs) (10.7–16.3 s for 1 yr, 12.8–19.5 s for 50 yr).
* **Direction** is the circular mean of the storm peaks. Storms come from the west (274°), about 10° south of the all-sea-state mean (284°).
* **Hmax** is the most probable maximum individual wave in a 3-hour storm (Rayleigh, about 1000 waves), useful for the Morison load calculation in S7.

## 1. Block maxima + GEV

One maximum per calendar year gives 30 annual maxima (7.4 m to 12.2 m; largest on 9 Dec 2007). A GEV is fitted by maximum likelihood; return levels use F = exp(−1/T) (Poisson relation), which stays defined at T = 1 yr. Confidence intervals are 95 % parametric bootstrap (1000 resamples).

GEV parameters: ξ = +0.135, μ = 8.54 m, σ = 0.80 m. A Gumbel fit (ξ = 0) is not rejected by a likelihood-ratio test (D = 1.0, p = 0.32), so it is shown as a sensitivity case.

Figures: `BM_annual_maxima.pdf`, `BM_GEV_diagnostics.pdf` (return-level plot, Q-Q, density, P-P).

The Q-Q plot is good up to about 10 m; the five largest annual maxima (Dec 2007, Mar 2008, Feb 2014, Feb 2020, Jan 1998) sit above the line and pull ξ positive (heavy tail). That is what makes the GEV 50-year value higher, and its upper confidence bound very wide.

Note: pyextremes' default GEV fit (the course example) converged to a poor local optimum on these data (ξ = −0.46, log-likelihood −53 instead of −43), giving a 50-yr value of about 11.9 m with an unrealistic shape. That is why the fit is done directly with scipy.

## 2. Peaks over threshold + GPD

Independent storms are extracted with a threshold u = 7.0 m (99.0 % quantile of Hs) and a 48-hour declustering window, giving 131 storm peaks (4.4 storms per year). A GPD is fitted to the excesses (ξ = −0.17, σ = 1.39 m).

The threshold was chosen from `POT_threshold_selection.pdf`: the mean residual life is roughly linear and the shape parameter is stable (ξ ≈ −0.16) from 5 to 7 m; above 7 m too few storms remain and the estimates get noisy. Results barely move with the threshold:

| u (m) | storms | storms/yr | ξ | Hs 1 yr (m) | Hs 50 yr (m) |
|---|---|---|---|---|---|
| 6.0 | 245 | 8.2 | −0.16 | 8.71 | 11.90 |
| 6.5 | 178 | 5.9 | −0.16 | 8.77 | 11.92 |
| **7.0** | **131** | **4.4** | **−0.17** | **8.81** | **11.94** |
| 7.5 | 99 | 3.3 | −0.06 | 8.73 | 12.17 |
| 8.0 | 66 | 2.2 | −0.03 | 8.75 | 12.19 |

Figure: `POT_GPD_diagnostics.pdf`.

## Comparison of the methods (handout table)

| Method | Hs 1 yr (m) [95 % CI] | Hs 50 yr (m) [95 % CI] |
|---|---|---|
| Block maxima + GEV | 8.54 [8.25–8.90] | 12.65 [10.50–17.00] |
| Block maxima + Gumbel | 8.59 [8.29–8.95] | 11.90 [10.85–12.94] |
| POT + GPD (u = 7 m, r = 48 h) | 8.81 [8.46–9.14] | 11.94 [10.80–12.95] |

Figure: `return_levels_BM_vs_POT.pdf`. Full table for T = 1 to 100 yr in `results_part1B/return_levels.csv`.

**How similar are the results?** The 1-year values agree within 0.3 m (3 %). At 50 years, POT and Gumbel give the same value (11.9 m) and GEV is 0.7 m (6 %) higher. All confidence intervals overlap, so the difference is not significant. The two methods disagree on the tail shape (GEV ξ > 0, heavy; GPD ξ < 0, bounded). With only 30 annual maxima the GEV shape is driven by the 3–4 biggest storms, while POT uses 131 storms and gives a much narrower interval (±1 m instead of −2/+4 m). POT is therefore the more reliable estimate here, and the GEV value is a conservative upper estimate.

Limitations: 30 years is short for a 50-year value (extrapolation by a factor 1.7); the 0.2° model is known to underestimate storm peaks somewhat; and the method assumes a stationary climate (supported by the absence of trend in Part I.A).

## 3. Period and direction of the extreme events

The data set has Tm02 but no peak period, so Tp is estimated as Tp = 1.285 Tm02 (ratio computed for a JONSWAP spectrum with γ = 3.3, the DNV default for storm seas). If you download VTPK from CMEMS later, the quantiles can be recomputed directly.

| Events | n | Tm02 10 / 50 / 90 % (s) | Tp 10 / 50 / 90 % (s) | Mean direction (from) | Circ. s.d. |
|---|---|---|---|---|---|
| Annual maxima (BM) | 30 | 10.0 / 10.8 / 11.5 | 12.9 / 13.8 / 14.8 | 272.5° | 20.1° |
| Storm peaks (POT) | 131 | 9.4 / 10.2 / 11.2 | 12.1 / 13.1 / 14.3 | 273.8° | 19.5° |
| All sea states | 87 664 | 4.4 / 6.3 / 8.8 | 5.7 / 8.1 / 11.3 | 283.8° | 38.3° |

Figure: `extremes_period_direction.pdf`.

**Is the mean wave direction representative?** For the storms, yes: extreme events are concentrated in a narrow westerly sector (spread about 20°; 86 % of storm peaks between 240° and 300°, all between 222° and 313°). For the full time series it is only partly representative: the mean of 284° hides a spread of 38° and a secondary population of NW and SW seas seen in the wave rose of Part I.A. Storms come about 10° more from the south than average sea states, consistent with Atlantic depressions tracking north of the site. For design, use 274° for the extreme cases and keep a ±20° sensitivity (roughly 255° to 295°) for the ray tracing.

## 4. (Optional) Modified I-FORM with MHKiT

The 50-year environmental contour was computed with MHKiT (`wave.contours.environmental_contours`, PCA method = modified I-FORM, 3-hour sea states) on Hs and Tm02. Figure: `IFORM_contours.pdf`; contour points in `results_part1B/IFORM_50yr_contour_Hs_Tm02.csv`.

The contour peaks at Hs = 16.0 m (Tm02 = 12.2 s, Tp ≈ 15.7 s), well above the univariate 50-year values (11.9–12.7 m), which plot inside the contour. The associated periods are similar. The contour is higher because the PCA fit is driven by the bulk of 87 000 strongly correlated 3-hourly sea states rather than by independent storms, and its tail extrapolation is not tuned to the extremes. The univariate EVA values are the better estimate of the 50-year Hs here; the contour mainly confirms the Hs–Tp combination to test.
