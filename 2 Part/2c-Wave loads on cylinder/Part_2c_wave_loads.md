# Part 2c: Wave loads on a vertical cylinder

Handout: `MEC_5OE04_TA_2026_P7.pdf` (S7). Lab data: Huseby & Grue (2000), JFM 414, 75–103.

Code: [`scripts/wave_loads_2c.py`](scripts/wave_loads_2c.py) (run `python wave_loads_2c.py`, under 2 s; needs numpy, scipy, matplotlib).
To redo Q8 with the Part 2b nearshore wave: `python wave_loads_2c.py --site H T h`.
Results: `results/results_2c.json`, `results/Q1_Q2_lab_conditions.csv`. Figure: `figures/maccamy_fuchs_cm.pdf`.
LaTeX tables ready to paste: [`Part_2c_tables.tex`](Part_2c_tables.tex).

Assumptions used throughout: linear (Airy) wave theory, g = 9.81 m/s², fresh water in the tank (ρ = 1000 kg/m³), sea water at full scale (ρ = 1025 kg/m³).

## Part A: Froude scaling of the laboratory data

### Q1–Q2. Lab test conditions (h = 0.6 m)

L is solved from ω² = gk tanh(kh) (Newton iteration).

| R (cm) | f (Hz) | T (s) | L (m) | h/L | Regime | kR | D/L |
|---|---|---|---|---|---|---|---|
| 3 | 1.171 | 0.854 | 1.136 | 0.53 | deep | 0.166 | 0.053 |
| 3 | 1.300 | 0.769 | 0.923 | 0.65 | deep | 0.204 | 0.065 |
| 3 | 1.425 | 0.702 | 0.769 | 0.78 | deep | 0.245 | 0.078 |
| 3 | 1.615 | 0.619 | 0.599 | 1.00 | deep | 0.315 | 0.100 |
| 4 | 1.009 | 0.991 | 1.513 | 0.40 | intermediate | 0.166 | 0.053 |
| 4 | 1.123 | 0.890 | 1.233 | 0.49 | intermediate (≈ deep) | 0.204 | 0.065 |
| 4 | 1.399 | 0.715 | 0.798 | 0.75 | deep | 0.315 | 0.100 |
| 4 | 1.532 | 0.653 | 0.665 | 0.90 | deep | 0.378 | 0.120 |

Six of the eight cases are deep water (h/L > 0.5, tanh kh > 0.996). The two lowest frequencies on the large cylinder are just inside intermediate depth (h/L = 0.40 and 0.49), where tanh kh is still 0.99 and 0.995, so the waves behave almost as deep-water waves.

The frequencies were chosen so that both cylinders share three values of kR (0.166, 0.204, 0.315): the experiment tests the same diffraction parameter at two sizes. All cases have D/L ≤ 0.12, so diffraction is weak and the Morison inertia formulation applies (D/L < 0.2).

### Q3. Can we use the lab results for R = 2 m in h = 40 m? Which cylinder?

Froude similarity requires the same Froude number and the same geometry, so every length (R, h, L, A) must scale by the same ratio E<sub>x</sub>. Reynolds similarity is not kept (Re is about E<sub>x</sub><sup>1.5</sup> ≈ 540 times larger at full scale), which is acceptable here because KC is small (Q7a) and the force is inertia-dominated, so viscous effects are secondary.

* R = 3 cm: E<sub>x</sub> = 2 / 0.03 = **66.7** and 40 / 0.6 = **66.7**. Both radius and depth are similar.
* R = 4 cm: 2 / 0.04 = 50 but 40 / 0.6 = 66.7. The model would represent a 30 m deep site, not 40 m (or a 2.67 m cylinder at 40 m).

So yes, the data can be used, with the **R = 3 cm cylinder and E<sub>x</sub> = 66.7** (1:66.7). Scale factors: lengths E<sub>x</sub>, time and period √E<sub>x</sub> = 8.165, velocity √E<sub>x</sub>, force ρ<sub>p</sub>/ρ<sub>m</sub> · E<sub>x</sub><sup>3</sup> = 1.025 × 296 296.

### Q4. Full-scale period and wavelength (Fig. 2 case, f = 1.425 Hz)

T<sub>m</sub> = 1 / 1.425 = 0.702 s → **T<sub>p</sub> = 0.702 × 8.165 = 5.73 s**.
L<sub>m</sub> = 0.769 m → **L<sub>p</sub> = 0.769 × 66.7 = 51.3 m**. Solving the dispersion relation directly at h = 40 m with T = 5.73 s gives the same 51.3 m (kh = 4.9 is the same at both scales, as it must be). Deep water: h/L = 0.78.

### Q5. Full-scale amplitude and height

Ak = 0.10 with k<sub>m</sub> = 8.17 m⁻¹ gives A<sub>m</sub> = 1.22 cm, which matches the elevation curve in Fig. 2 (about ±1.2 cm).
**A<sub>p</sub> = 1.22 cm × 66.7 = 0.82 m, H<sub>p</sub> = 1.63 m** (steepness H/L = 0.032, Ak = 0.10 unchanged).

### Q6. Full-scale peak horizontal force

The force curve (smaller amplitude) in the measurement window 35.1–42.1 s oscillates between about +0.75 N and −0.73 N. I read the peak force as **F<sub>m</sub> ≈ 0.75 N** (reading uncertainty 0.65–0.80 N, the trace is noisy). The figure was digitised from the handout image (axis frame calibrated in pixels).

F<sub>p</sub> = F<sub>m</sub> · E<sub>x</sub><sup>3</sup> = 0.75 × 296 296 = 222 kN in fresh water, or **F<sub>p</sub> ≈ 228 kN in sea water** (× 1.025). Range from the reading uncertainty: 197–243 kN.

## Part B: Morison equation and site application

### Q7. Full-scale wave with Morison (R = 2 m, h = 40 m, T = 5.73 s, A = 0.82 m)

k = 0.1226 m⁻¹, L = 51.3 m, kh = 4.90 (deep), D/L = 0.078, kR = 0.245.

**(a)** U<sub>max</sub>(z = 0) = ωA / tanh(kh) = 1.097 × 0.816 / 1.000 = **0.89 m/s**.
**KC = U<sub>max</sub> T / D = 0.89 × 5.73 / 4 = 1.28.** KC < 5, so the flow does not separate much and the load is **inertia-dominated**; drag is negligible. For a check, the integrated drag amplitude with C<sub>D</sub> = 1 is only 6.7 kN, 3 % of the inertia force.

**(b)** F<sub>I,max</sub> = ρ C<sub>M</sub> (πD²/4) g A tanh(kh) = 1025 × 2.0 × 12.57 × 9.81 × 0.816 × 1.000 = **206 kN**.

| Estimate | Peak force (kN) | Ratio to lab |
|---|---|---|
| Froude-scaled lab measurement (Q6) | 228 (197–243) | 1.00 |
| Morison inertia, C<sub>M</sub> = 2.0 | 206 | 0.90 |
| MacCamy–Fuchs, D/L = 0.078 (C<sub>M,eff</sub> = 2.06) | 212 | 0.93 |

The three agree within 10 %, inside the uncertainty of reading Fig. 2. At D/L = 0.078 the MacCamy–Fuchs curve (figure below) sits just above 2 (it peaks at about 2.07 near D/L ≈ 0.1 and only falls below 2 above D/L ≈ 0.16), so diffraction does not reduce the load yet and the long-wave value C<sub>M</sub> = 2 is a good approximation. The measured force corresponds to an effective C<sub>M</sub> of about 2.2. The remaining few percent are likely from nonlinear effects that linear theory leaves out: the force on the free-surface zone between trough and crest, and the higher harmonics that are the subject of the Huseby & Grue study (visible as the slightly peaked force trace), plus a small drag contribution.

![MacCamy–Fuchs effective CM vs D/L](figures/maccamy_fuchs_cm.png)

### Q8. Application to the project site (R = 2 m)

**Status: computed with the Copernicus design states (Part I.B) at the site depth h = 68.5 m.** These will be replaced by the nearshore (H, T, h) from the Part 2b ray tracing when available (one command, see top).

Design wave: a regular wave with the most probable maximum height in a 3-hour storm, H<sub>max</sub> = 1.86 H<sub>s</sub>, and T = T<sub>p</sub>. The H = H<sub>s</sub> case is shown for comparison. C<sub>M</sub> = 2.0, C<sub>D</sub> = 1.0, ρ = 1025 kg/m³, kinematics integrated from the seabed to z = 0.

| Case | H (m) | T (s) | h (m) | L (m) | h/L | D/L | H/L | KC | F<sub>I,max</sub> (MN) | F<sub>D,max</sub> (MN) | F<sub>max</sub> (MN) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **50-yr, H<sub>max</sub>** | **23.6** | **15.8** | 68.5 | 335 | 0.20 | 0.012 | 0.071 | **21.6** | **2.56** | **1.96** | **2.80** |
| 50-yr, H<sub>s</sub> | 12.7 | 15.8 | 68.5 | 335 | 0.20 | 0.012 | 0.038 | 11.6 | 1.38 | 0.57 | 1.38 |
| 1-yr, H<sub>max</sub> | 16.4 | 13.6 | 68.5 | 267 | 0.26 | 0.015 | 0.061 | 13.9 | 1.91 | 0.85 | 1.91 |
| 1-yr, H<sub>s</sub> | 8.8 | 13.6 | 68.5 | 267 | 0.26 | 0.015 | 0.033 | 7.5 | 1.03 | 0.25 | 1.03 |

Formulas: U<sub>max</sub>(0) = ωA / tanh(kh), KC = U<sub>max</sub>T/D;
F<sub>D,max</sub> = ½ ρ C<sub>D</sub> D (ωA / sinh kh)² [sinh(2kh)/(4k) + h/2];
F<sub>I</sub> and F<sub>D</sub> are 90° out of phase, so F<sub>max</sub> = F<sub>I</sub> if F<sub>I</sub> ≥ 2F<sub>D</sub>, else F<sub>D</sub> + F<sub>I</sub>²/(4F<sub>D</sub>).

**Is Morison valid?** Yes. D/L = 0.012 ≪ 0.2, so the cylinder is hydrodynamically slender and diffraction is negligible (MacCamy–Fuchs gives C<sub>M,eff</sub> = 2.00). The wave is not breaking: H/L = 0.071 is half the Miche limit (0.142) and H/h = 0.34 is well below 0.78.

**Inertia or drag?** Unlike the lab case, KC = 21.6 for the 50-year H<sub>max</sub> wave, in the range 15 < KC < 45 where both terms matter and the flow separates. Drag is 76 % of inertia, and the combined peak (2.8 MN) is 9 % above the inertia peak, occurring between the crest and the zero-crossing. For the 50-year H<sub>s</sub> and both 1-year cases, KC is between 7 and 14 and inertia still controls the peak (F<sub>I</sub> > 2F<sub>D</sub>). Note that C<sub>M</sub> = 2 and C<sub>D</sub> = 1 are rough values at KC ≈ 20; DNV-RP-C205 would give C<sub>M</sub> closer to 1.6–1.8 and C<sub>D</sub> 0.65–1.05 depending on roughness, which reduces F<sub>I</sub> and changes F<sub>D</sub> in opposite directions.

**Limitations.** (1) Integrating to z = 0 leaves out the crest: for a 23.6 m wave the crest is 12–14 m above mean level, so Wheeler-stretched or nonlinear (stream function) kinematics would raise the load, especially the drag. (2) At H/L = 0.071 the wave is clearly nonlinear (Stokes 5th or stream function would be the design choice). (3) The design period for H<sub>max</sub> is taken as T<sub>p</sub>; DNV suggests checking a range around it.

**Comparison with the lab case:** the site loads are an order of magnitude larger (2.8 MN vs 0.21 MN) because H is 14 times larger, and the governing physics changes from pure inertia (KC ≈ 1) to mixed inertia–drag (KC ≈ 22).
