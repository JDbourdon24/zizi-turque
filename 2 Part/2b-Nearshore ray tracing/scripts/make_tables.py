"""Build the Markdown and LaTeX tables of Part 2b from data/results_2b.json."""
import json, os
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = json.load(open(os.path.join(ROOT, 'data', 'results_2b.json')))
P = R['points_lonlat']
SHORT = {'Tile A (2a, bay entrance)': 'Tile A (bay entrance)', 'F: focusing, off Cap de la Chèvre': 'F (focusing, Cap de la Chèvre)',
         'S: shadow, off Morgat (= Tile B)': 'S (shadow, Morgat = Tile B)',
         'H: handoff, eastern Douarnenez Bay': 'H (handoff, eastern bay)'}
f = lambda v, n=2: '–' if v is None else f'{v:.{n}f}'
md, tex = [], []

# Table 1: offshore inputs
md.append('| Case | Hs (m) | Tp (s) | θ from (°N) | θ code (° CCW from E) | L0 (m) | h/L0 at Part I point (110 m) | h/L0 at west boundary | Hs/L0 |')
md.append('|---|---|---|---|---|---|---|---|---|')
for c, o in R['offshore'].items():
    md.append(f"| {c} | {o['Hs']:.2f} | {o['Tp']:.2f} | {o['dir_from']:.0f} | {o['theta_math_deg']:.0f} (= −4) | {o['L0']:.0f} | "
              f"{o['h_over_L0_partI']:.2f} | {o['h_over_L0']:.2f} ({o['h_boundary']:.0f} m) | {o['Hs_over_L0']:.3f} |")
md.append('')

# Table 2: hand calculation
md.append('| Point | Case | h (m) | b0 (m) | b (m) | Ks | Kr = √(b0/b) | H hand calc (m) | Kr from ray density √E | H from ray density (m) | θ local (° from) | H/h | Ursell |')
md.append('|---|---|---|---|---|---|---|---|---|---|---|---|---|')
tex.append(r'\begin{table}[h]\centering\small')
tex.append(r"\caption{Part 2b: shoaling and refraction at the selected points. $H = H_0\sqrt{c_{g,0}/c_g(h)}\sqrt{b_0/b}$ from two bracketing rays of a 21-ray fan; ``density'' uses the 1000-ray energy flux map ($K_r=\sqrt{E}$).}")
tex.append(r'\begin{tabular}{llrrrrrrrrr}\hline')
tex.append(r'Point & Case & $h$ (m) & $b_0$ (m) & $b$ (m) & $K_s$ & $K_r$ & $H$ (m) & $K_r^{\rm dens}$ & $H^{\rm dens}$ (m) & $\theta$ (°) \\\hline')
for r in R['points']:
    l = r['ld']; n = SHORT.get(r['point'], r['point'])
    if l is None:
        md.append(f"| {n} | {r['case']} | – | – | no bracketing pair (geometric shadow) | – | ≈ 0 | – | {np.sqrt(r['E_rel_hd']):.2f} | {r['H_from_E']:.2f} | – | – | – |")
        tex.append(f"{n} & {r['case']} & – & – & – & – & $\\approx 0$ & – & {np.sqrt(r['E_rel_hd']):.2f} & {r['H_from_E']:.2f} & – \\\\")
        continue
    md.append(f"| {n} | {r['case']} | {l['h']:.1f} | {l['b0']:.0f} | {l['b']:.0f} | {l['Ks']:.2f} | {l['Kr']:.2f} | **{l['H']:.2f}** | "
              f"{np.sqrt(r['E_rel_hd']):.2f} | {r['H_from_E']:.2f} | {l['theta_from']:.0f} | {l['H_over_h']:.2f} | {l['Ursell']:.0f} |")
    tex.append(f"{n} & {r['case']} & {l['h']:.1f} & {l['b0']:.0f} & {l['b']:.0f} & {l['Ks']:.2f} & {l['Kr']:.2f} & {l['H']:.2f} & "
               f"{np.sqrt(r['E_rel_hd']):.2f} & {r['H_from_E']:.2f} & {l['theta_from']:.0f} \\\\")
tex.append(r'\hline\end{tabular}\end{table}')
md.append('')

# Table 3: nt sensitivity
md.append('| nt | dt (s) | median ray deviation vs nt = 8000 (m) | max deviation (m) | H at handoff, 50-yr (m) | θ at handoff (°) |')
md.append('|---|---|---|---|---|---|')
for k, v in R['nt_sensitivity'].items():
    md.append(f"| {k} | {v['dt_s']:.2f} | {f(v.get('median_dev_m'), 0)} | {f(v.get('max_dev_m'), 0)} | "
              f"{f(v.get('H_handoff_50yr'))} | {f(v.get('theta_handoff_50yr'), 0)} |")
md.append('')

# Table 4: 8 April check
a = R['apr8']
md.append('| 8 Apr 2026, 11:28 UTC | h (m) | Hs ray tracing, hand calc (m) | Hs ray density (m) | Hs IBI (m) | θ ray tracing (° from) | θ IBI | θ Sentinel-2 FFT |')
md.append('|---|---|---|---|---|---|---|---|')
for name, key in (('Tile A (2a, bay entrance)', 'A'), ('Tile B (2a, off Morgat)', 'B')):
    p = a['points'][name]; l = p['ld']
    md.append(f"| Tile {key} | {f(l['h'] if l else None, 0)} | {f(l['H'] if l else None)} | {p['H_from_E']:.2f} | {a['ibi'][key]['Hs']:.2f} | "
              f"{f(l['theta_from'] if l else None, 0)} | {a['ibi'][key]['dir']} | {a['sentinel'][key]['dir']} |")
md.append('')

# Table 5: handoff
import csv
rows = list(csv.DictReader(open(os.path.join(ROOT, 'data', 'handoff_2b.csv'))))
md.append('| Return period | Location | h (m) | Hs offshore (m) | Hs hand calc (m) | Hs ray density (m) | **Hs design (m)** | Hmax (m) | Tp (s) | θ local (° from) |')
md.append('|---|---|---|---|---|---|---|---|---|---|')
tex.append(r'\begin{table}[h]\centering\small')
tex.append(r'\caption{Part 2b handoff to Part 2c: nearshore design waves at point H, eastern Douarnenez Bay (%s°N, %s°E).}' % (rows[0]['lat_N'], rows[0]['lon_E']))
tex.append(r'\begin{tabular}{lrrrrrrr}\hline')
tex.append(r'Return period & $h$ (m) & $H_s$ offshore (m) & $H_s$ nearshore (m) & $H_{max}$ (m) & $T_p$ (s) & $\theta$ (° from N) & $H_s/h$ \\\hline')
for r in rows:
    md.append(f"| {r['return_period_yr']} yr | {r['lat_N']}°N {r['lon_E']}°E | {r['h_m']} | {r['Hs_offshore_m']} | {r['Hs_handcalc_m']} | "
              f"{r['Hs_energyflux_m']} | **{r['Hs_design_m']}** | {r['Hmax_design_m']} | {r['Tp_s']} | {r['theta_from_deg_nautical']} |")
    tex.append(f"{r['return_period_yr']} yr & {r['h_m']} & {r['Hs_offshore_m']} & {r['Hs_design_m']} & {r['Hmax_design_m']} & "
               f"{r['Tp_s']} & {r['theta_from_deg_nautical']} & {r['Hs_design_over_h']} \\\\")
tex.append(r'\hline\end{tabular}\end{table}')

open(os.path.join(ROOT, 'data', 'tables_2b.md'), 'w').write('\n'.join(md) + '\n')
open(os.path.join(ROOT, 'Part_2b_tables.tex'), 'w').write('\n'.join(tex) + '\n')
print('\n'.join(md))
