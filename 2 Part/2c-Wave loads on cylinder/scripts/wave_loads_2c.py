"""Part 2c: wave loads on a vertical cylinder (Froude scaling + Morison + MacCamy-Fuchs).

Run:  python wave_loads_2c.py            (Q8: Part 2b nearshore states at h = 23 m, plus offshore Copernicus states)
      python wave_loads_2c.py --site H T h   (override Q8 with nearshore values from Part 2b)
Outputs (next to this folder): results/*.csv, results/results_2c.json, figures/*.pdf|png
"""
import argparse, json, os
import numpy as np
from scipy.special import jvp, yvp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

g = 9.81
RHO_LAB, RHO_SEA = 1000.0, 1025.0          # fresh water in the tank, sea water at full scale
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results"); FIG = os.path.join(HERE, "..", "figures")
os.makedirs(OUT, exist_ok=True); os.makedirs(FIG, exist_ok=True)


def wavenumber(T, h):
    """Linear dispersion w^2 = g k tanh(kh), Newton iteration."""
    w = 2 * np.pi / T
    k = w**2 / g / np.sqrt(np.tanh(w**2 * h / g))      # Guo/Eckart-type first guess
    for _ in range(50):
        f = g * k * np.tanh(k * h) - w**2
        df = g * np.tanh(k * h) + g * k * h / np.cosh(k * h) ** 2
        k -= f / df
    return k


def regime(kh):
    h_over_L = kh / (2 * np.pi)
    return "deep" if h_over_L > 0.5 else ("shallow" if h_over_L < 0.05 else "intermediate")


def maccamy_fuchs_cm(kR):
    """Effective inertia coefficient from MacCamy-Fuchs: F = rho*CM*pi R^2 g A tanh(kh).
    Exact: F = 4 rho g A tanh(kh) / (k^2 |H1'(kR)|)  ->  CM = 4 / (pi (kR)^2 |H1'(kR)|)."""
    Hp = np.hypot(jvp(1, kR), yvp(1, kR))
    return 4.0 / (np.pi * kR**2 * Hp)


def morison(H, T, h, R, CM=2.0, CD=1.0, rho=RHO_SEA):
    """Linear-wave Morison loads integrated from the seabed to z = 0."""
    D, A = 2 * R, H / 2
    k = wavenumber(T, h); w = 2 * np.pi / T; L = 2 * np.pi / k
    u0 = w * A / np.tanh(k * h)                          # u_max at z = 0
    KC = u0 * T / D
    FI = rho * CM * np.pi * D**2 / 4 * g * A * np.tanh(k * h)
    # int_{-h}^0 u_max^2 dz = (wA/sinh kh)^2 * (sinh(2kh)/(4k) + h/2)
    FD = 0.5 * rho * CD * D * (w * A / np.sinh(k * h)) ** 2 * (np.sinh(2 * k * h) / (4 * k) + h / 2)
    # F(t) = FI sin + FD cos|cos|  ->  max over the cycle
    Fmax = FI if FI >= 2 * FD else FD + FI**2 / (4 * FD)
    cm_mf = maccamy_fuchs_cm(k * R)
    return dict(H=H, T=T, h=h, R=R, D=D, A=A, k=k, L=L, kh=k * h, regime=regime(k * h),
                h_over_L=h / L, D_over_L=D / L, kR=k * R, H_over_L=H / L, H_over_h=H / h,
                u0=u0, KC=KC, FI=FI, FD=FD, FD_over_FI=FD / FI, Fmax=Fmax,
                CM_MF=cm_mf, FI_MF=FI * cm_mf / CM)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--site", nargs=3, type=float, metavar=("H", "T", "h"),
                    help="extra regular wave H (m), T (s), depth h (m) to add to Q8")
    ap.add_argument("--site-label", default="Custom")
    args = ap.parse_args()
    res = {}

    # ---------------- Part A: lab conditions (Q1-Q2) ----------------
    h_lab = 0.6
    cases = [(0.03, f) for f in (1.171, 1.300, 1.425, 1.615)] + \
            [(0.04, f) for f in (1.009, 1.123, 1.399, 1.532)]
    rows = []
    for R, f in cases:
        T = 1 / f; k = wavenumber(T, h_lab); L = 2 * np.pi / k
        rows.append(dict(R_cm=R * 100, f_Hz=f, T_s=T, L_m=L, kh=k * h_lab, h_over_L=h_lab / L,
                         regime=regime(k * h_lab), kR=k * R, D_over_L=2 * R / L,
                         CM_MF=maccamy_fuchs_cm(k * R)))
    res["lab"] = rows
    with open(os.path.join(OUT, "Q1_Q2_lab_conditions.csv"), "w") as fh:
        keys = list(rows[0].keys()); fh.write(",".join(keys) + "\n")
        for r in rows:
            fh.write(",".join(f"{r[k]:.4f}" if isinstance(r[k], float) else str(r[k]) for k in keys) + "\n")

    # ---------------- Q3: scale ratio ----------------
    R_full, h_full = 2.0, 40.0
    scale = {}
    for R in (0.03, 0.04):
        scale[R] = dict(Ex_from_R=R_full / R, Ex_from_h=h_full / h_lab)
    Ex = R_full / 0.03                     # = 66.67, also = 40/0.6 -> both R and h are similar
    res["Q3"] = dict(options={f"R={R*100:.0f}cm": v for R, v in scale.items()}, chosen_R_cm=3, Ex=Ex)

    # ---------------- Q4-Q6: Fig. 2 case scaled up ----------------
    f_m, Ak = 1.425, 0.10
    T_m = 1 / f_m; k_m = wavenumber(T_m, h_lab); L_m = 2 * np.pi / k_m
    A_m = Ak / k_m                                       # 1.22 cm (read on Fig. 2: about 1.2 cm)
    F_m = 0.75                                           # N, force amplitude read on Fig. 2 (+0.75/-0.73 N)
    F_m_range = (0.65, 0.80)                             # reading uncertainty on the figure
    T_f, L_f, A_f = T_m * np.sqrt(Ex), L_m * Ex, A_m * Ex
    F_scale = Ex**3                                      # same fluid
    F_scale_sea = Ex**3 * RHO_SEA / RHO_LAB
    k_f = wavenumber(T_f, h_full)
    res["Q4_Q6"] = dict(f_model=f_m, T_model=T_m, L_model=L_m, k_model=k_m, A_model=A_m,
                        F_model=F_m, F_model_range=F_m_range, T_full=T_f, L_full=L_f,
                        L_full_check_dispersion=2 * np.pi / k_f, A_full=A_f, H_full=2 * A_f,
                        F_full=F_m * F_scale, F_full_sea=F_m * F_scale_sea,
                        F_full_range=[F_m_range[0] * F_scale_sea, F_m_range[1] * F_scale_sea],
                        force_scale=F_scale, time_scale=np.sqrt(Ex))

    # ---------------- Q7: Morison at full scale ----------------
    q7 = morison(2 * A_f, T_f, h_full, R_full)
    q7["F_lab_scaled"] = res["Q4_Q6"]["F_full_sea"]
    q7["FI_over_lab"] = q7["FI"] / q7["F_lab_scaled"]
    q7["MF_over_lab"] = q7["FI_MF"] / q7["F_lab_scaled"]
    res["Q7"] = q7

    # ---------------- Q8: site application ----------------
    site = []
    if args.site:
        H, T, h = args.site
        site.append((args.site_label, H, T, h))
    # Part 2b nearshore design states (handoff_2b.csv): point H, eastern Douarnenez Bay, h = 23 m,
    # Hmax = min(1.86 Hs, 0.78 h)
    h_near = 23.0
    site += [("2b 50-yr, H = Hmax", 12.40, 15.75, h_near),
             ("2b 50-yr, H = Hs", 6.67, 15.75, h_near),
             ("2b 1-yr, H = Hmax", 11.49, 13.59, h_near),
             ("2b 1-yr, H = Hs", 6.18, 13.59, h_near)]
    # Copernicus offshore states (Part I.B) at h = 68.5 m, kept for comparison
    h_site = 68.5
    site += [("Offshore 50-yr, H = Hmax = 1.86 Hs", 1.86 * 12.7, 15.8, h_site),
             ("Offshore 50-yr, H = Hs", 12.7, 15.8, h_site),
             ("Offshore 1-yr, H = Hmax = 1.86 Hs", 1.86 * 8.8, 13.6, h_site),
             ("Offshore 1-yr, H = Hs", 8.8, 13.6, h_site)]
    q8 = []
    for lab, H, T, h in site:
        r = morison(H, T, h, R_full); r["case"] = lab
        r["miche_ratio"] = r["H"] / (0.142 * r["L"] * np.tanh(r["kh"]))   # H / Miche limit
        r["morison_valid"] = bool(r["D_over_L"] < 0.2)
        q8.append(r)
    res["Q8"] = q8

    with open(os.path.join(OUT, "results_2c.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=float)

    # ---------------- figure: MacCamy-Fuchs vs Morison CM ----------------
    DL = np.linspace(0.005, 0.6, 400); kR = np.pi * DL
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    ax.plot(DL, maccamy_fuchs_cm(kR), color="#1f4e79", lw=2, label="MacCamy–Fuchs (exact)")
    ax.axhline(2.0, color="0.4", ls="--", lw=1.2, label="Morison, $C_M = 2$")
    ax.axvline(0.2, color="0.7", ls=":", lw=1)
    ax.text(0.205, 0.1, "D/L = 0.2", color="0.4", fontsize=8)
    for r in rows:
        ax.plot(r["D_over_L"], r["CM_MF"], "o", ms=5 if r["R_cm"] == 3 else 9, mfc="none",
                mec="#c0504d" if r["R_cm"] == 3 else "#e69f00")
    ax.plot([], [], "o", ms=5, mfc="none", mec="#c0504d", label="Lab, R = 3 cm")
    ax.plot([], [], "o", ms=9, mfc="none", mec="#e69f00", label="Lab, R = 4 cm")
    ax.plot(q7["D_over_L"], q7["F_lab_scaled"] / (q7["FI"] / 2.0), "s", color="#c0504d", ms=7,
            label="Fig. 2 measured (effective $C_M$)")
    for r in q8[: (2 if args.site else 1)] + [q for q in q8 if q["case"].startswith("Offshore 50-yr, H = Hmax")]:
        ax.plot(r["D_over_L"], r["CM_MF"], "D", color="#2e7d32", ms=6)
    ax.plot([], [], "D", color="#2e7d32", label="Site (Q8)")
    ax.set_xlabel("D / L"); ax.set_ylabel("effective inertia coefficient $C_M$")
    ax.set_xlim(0, 0.6); ax.set_ylim(0, 2.4); ax.grid(alpha=0.3); ax.legend(fontsize=8, loc="upper right")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG, f"maccamy_fuchs_cm.{ext}"), dpi=200)

    # ---------------- console summary ----------------
    print("Q1-Q2 lab conditions (h = 0.6 m)")
    for r in rows:
        print(f"  R={r['R_cm']:.0f}cm f={r['f_Hz']:.3f}Hz T={r['T_s']:.3f}s L={r['L_m']:.3f}m "
              f"h/L={r['h_over_L']:.2f} {r['regime']:12s} kR={r['kR']:.3f} D/L={r['D_over_L']:.3f} CM_MF={r['CM_MF']:.2f}")
    print(f"Q3 Ex = {Ex:.2f} (R=3cm: R and h both give {Ex:.2f}; R=4cm: {scale[0.04]})")
    q = res["Q4_Q6"]
    print(f"Q4 T={q['T_full']:.2f}s L={q['L_full']:.1f}m (dispersion at 40 m: {q['L_full_check_dispersion']:.1f} m)")
    print(f"Q5 A={q['A_full']:.3f}m H={q['H_full']:.2f}m (A_model={q['A_model']*100:.2f}cm)")
    print(f"Q6 F={q['F_full']/1e3:.0f} kN (fresh) / {q['F_full_sea']/1e3:.0f} kN (sea water), range {q['F_full_range'][0]/1e3:.0f}-{q['F_full_range'][1]/1e3:.0f} kN")
    print(f"Q7 KC={q7['KC']:.2f} u0={q7['u0']:.3f} D/L={q7['D_over_L']:.3f} FI={q7['FI']/1e3:.0f} kN "
          f"FI_MF={q7['FI_MF']/1e3:.0f} kN (CM_MF={q7['CM_MF']:.2f}) FD={q7['FD']/1e3:.1f} kN; FI/lab={q7['FI_over_lab']:.2f}")
    print("Q8")
    for r in q8:
        print(f"  {r['case']:36s} H={r['H']:.1f} T={r['T']:.1f} h={r['h']:.1f} L={r['L']:.0f} {r['regime']} "
              f"D/L={r['D_over_L']:.4f} H/L={r['H_over_L']:.3f} KC={r['KC']:.1f} u0={r['u0']:.2f} "
              f"FI={r['FI']/1e6:.2f}MN FD={r['FD']/1e6:.2f}MN Fmax={r['Fmax']/1e6:.2f}MN CM_MF={r['CM_MF']:.2f} H/h={r['H_over_h']:.2f} Miche={r['miche_ratio']:.2f} h/L={r['h_over_L']:.3f}")


if __name__ == "__main__":
    main()
