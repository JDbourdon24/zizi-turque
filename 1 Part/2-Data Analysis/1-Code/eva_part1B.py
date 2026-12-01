"""
Part I.B - Estimating the extreme wave conditions (handout P3, session 3).

Site: 47.969 N, 5.494 W (SW Brittany), nearest CMEMS MFWAM grid point 48.0 N, 5.4 W.
Data: CMEMS GLOBAL_MULTIYEAR_WAV_001_032, 3-hourly, 1996-2025 (30 years), VHM0 / VTM02 / VMDR.

What this script does (one section per handout question):
  1. Block maxima (annual) + GEV fit           -> 1 and 50-year Hs
  2. Peaks over threshold (declustered) + GPD  -> 1 and 50-year Hs, comparison with BM
  3. 10/50/90 % quantiles of the period of the extreme events, mean direction + spreading
  4. (optional) 50-year environmental contour with the modified I-FORM (MHKiT, PCA method)

Run from anywhere:  python eva_part1B.py
Outputs go to ../2-Data/figures/B-Estimate the extreme wave condition/ and ../2-Data/results_part1B/

Notes on method choices (also in the write-up):
  * Fits are done with scipy (MLE). pyextremes' default GEV fit on these 30 annual maxima
    converged to a poor local optimum (log-likelihood -53 vs -43 here), so we fit directly.
  * Return period T for annual maxima uses the Poisson (Langbein) relation F = exp(-1/T).
    The naive F = 1 - 1/T is undefined at T = 1 year, which is exactly the value we need.
  * Confidence intervals: 95 % parametric bootstrap (1000 resamples).
  * The data set has no peak period. Tp is estimated from Tm02 with the JONSWAP (gamma = 3.3)
    ratio Tp / Tm02, computed numerically below.
"""
import os
import warnings

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats, integrate

warnings.filterwarnings("ignore")

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "2-Data", "cmems_mod_glo_wav_my_0.2deg_PT3H-i_1792168357110.nc")
FIGDIR = os.path.join(HERE, "..", "2-Data", "figures", "B-Estimate the extreme wave condition")
OUTDIR = os.path.join(HERE, "..", "2-Data", "results_part1B")
os.makedirs(FIGDIR, exist_ok=True)
os.makedirs(OUTDIR, exist_ok=True)

SITE = (-5.49359, 47.96920)          # lon, lat (same as Part I.A notebook)
RETURN_PERIODS = np.array([1, 2, 5, 10, 25, 50, 100])
POT_THRESHOLD = 7.0                   # m, ~99.2 % quantile, chosen from Fig. POT_threshold_selection
DECLUSTER = "48h"                     # storms closer than 48 h are merged (one event per storm)
N_BOOT = 1000
RNG = np.random.default_rng(42)

# colours (categorical order, fixed)
C_BM, C_POT, C_GUM, C_GREY = "#257de0", "#f47230", "#00b894", "#666666"
plt.rcParams.update({
    "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.25, "lines.linewidth": 2, "savefig.bbox": "tight",
})


def save(fig, name):
    fig.savefig(os.path.join(FIGDIR, name + ".pdf"))
    fig.savefig(os.path.join(FIGDIR, name + ".png"), dpi=200)
    plt.close(fig)


# --------------------------------------------------------------------------------------
# Load data
# --------------------------------------------------------------------------------------
ds = xr.open_dataset(DATA).sel(longitude=SITE[0], latitude=SITE[1], method="nearest")
df = ds[["VHM0", "VTM02", "VMDR"]].to_dataframe()[["VHM0", "VTM02", "VMDR"]].dropna()
df = df.astype(float)
hs = df["VHM0"]
years = hs.index.year.unique()
n_years = (hs.index[-1] - hs.index[0]).total_seconds() / (365.2425 * 86400)
print(f"Grid point {float(ds.latitude):.2f} N, {float(ds.longitude):.2f} E, "
      f"{len(df)} records, {hs.index[0]:%Y-%m-%d} to {hs.index[-1]:%Y-%m-%d} ({n_years:.2f} yr)")


# --------------------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------------------
def circ_stats(deg, weights=None):
    """Circular mean (deg, 'coming from') and circular standard deviation sqrt(-2 ln R) (deg)."""
    r = np.deg2rad(np.asarray(deg))
    w = np.ones_like(r) if weights is None else np.asarray(weights, float)
    S, C = np.sum(w * np.sin(r)) / w.sum(), np.sum(w * np.cos(r)) / w.sum()
    R = np.hypot(S, C)
    return np.rad2deg(np.arctan2(S, C)) % 360, np.rad2deg(np.sqrt(-2 * np.log(R))), R


def jonswap_tp_over_tm02(gamma=3.3):
    """Tp/Tm02 for a JONSWAP spectrum (shape only, so Hs and Tp = 1 are enough)."""
    def S(f):
        sig = np.where(f <= 1.0, 0.07, 0.09)
        return f ** -5 * np.exp(-1.25 * f ** -4) * gamma ** np.exp(-((f - 1) ** 2) / (2 * sig ** 2))
    m0 = integrate.quad(S, 0.05, 20, limit=400, points=[1.0])[0]
    m2 = integrate.quad(lambda f: f ** 2 * S(f), 0.05, 20, limit=400, points=[1.0])[0]
    # with Tp = 1, Tm02 = sqrt(m0/m2), so Tp/Tm02 = sqrt(m2/m0)
    return np.sqrt(m2 / m0)


TP_RATIO = jonswap_tp_over_tm02(3.3)
print(f"JONSWAP gamma=3.3: Tp/Tm02 = {TP_RATIO:.3f}")


# --------------------------------------------------------------------------------------
# 1. Block maxima + GEV
# --------------------------------------------------------------------------------------
idx_am = hs.groupby(hs.index.year).idxmax()
am = hs.loc[idx_am.values]
am_vals = am.values

gev = stats.genextreme.fit(am_vals)            # (c, loc, scale); scipy c = -xi
gum = stats.gumbel_r.fit(am_vals)
ll_gev = stats.genextreme.logpdf(am_vals, *gev).sum()
ll_gum = stats.gumbel_r.logpdf(am_vals, *gum).sum()
lr = 2 * (ll_gev - ll_gum)
p_lr = 1 - stats.chi2.cdf(lr, 1)


def bm_return(params, T, dist=stats.genextreme):
    return dist.ppf(np.exp(-1.0 / np.asarray(T, float)), *params)


def boot_ci(fit_fn, sample_fn, rl_fn, T, n=N_BOOT):
    out = []
    for _ in range(n):
        try:
            p = fit_fn(sample_fn())
            out.append(rl_fn(p, T))
        except Exception:
            pass
    out = np.array(out)
    return np.nanpercentile(out, 2.5, axis=0), np.nanpercentile(out, 97.5, axis=0)


Tfine = np.logspace(np.log10(1.0), np.log10(200), 200)
bm_rl = bm_return(gev, RETURN_PERIODS)
bm_lo, bm_hi = boot_ci(stats.genextreme.fit,
                       lambda: stats.genextreme.rvs(*gev, size=len(am_vals), random_state=RNG),
                       bm_return, np.r_[RETURN_PERIODS, Tfine])
gum_rl = bm_return(gum, RETURN_PERIODS, stats.gumbel_r)
gum_lo, gum_hi = boot_ci(stats.gumbel_r.fit,
                         lambda: stats.gumbel_r.rvs(*gum, size=len(am_vals), random_state=RNG),
                         lambda p, T: bm_return(p, T, stats.gumbel_r), np.r_[RETURN_PERIODS, Tfine])
nT = len(RETURN_PERIODS)

# empirical return periods (Gringorten plotting position), annual maxima
am_sorted = np.sort(am_vals)
F_emp = (np.arange(1, len(am_sorted) + 1) - 0.44) / (len(am_sorted) + 0.12)
T_emp_bm = -1.0 / np.log(F_emp)

print(f"\nGEV: xi = {-gev[0]:+.3f}, mu = {gev[1]:.3f} m, sigma = {gev[2]:.3f} m, logL = {ll_gev:.2f}")
print(f"Gumbel: mu = {gum[0]:.3f} m, sigma = {gum[1]:.3f} m, logL = {ll_gum:.2f}; "
      f"LR test GEV vs Gumbel: D = {lr:.2f}, p = {p_lr:.2f}")

# Figure: annual maxima on the time series
fig, ax = plt.subplots(figsize=(10, 3.2))
ax.plot(hs.index, hs.values, color="#b6d5f8", lw=0.4, label="Hs (3-hourly)")
ax.plot(am.index, am.values, "o", color=C_BM, ms=6, mec="white", mew=1, label="Annual maximum")
ax.set_ylabel("Hs (m)")
ax.set_title(f"Annual maxima of Hs, 1996-2025 (n = {len(am)})", loc="left")
ax.legend(loc="upper left", frameon=False, ncol=2)
save(fig, "BM_annual_maxima")

# Figure: GEV diagnostics (return level, QQ, PDF, PP)
fig, axs = plt.subplots(2, 2, figsize=(10, 7.5))
ax = axs[0, 0]
ax.fill_between(Tfine, bm_lo[nT:], bm_hi[nT:], color=C_BM, alpha=0.15, lw=0, label="95 % CI (bootstrap)")
ax.plot(Tfine, bm_return(gev, Tfine), color=C_BM, label="GEV fit")
ax.plot(T_emp_bm, am_sorted, "o", color="k", ms=4, label="Annual maxima")
for T in (1, 50):
    v = bm_return(gev, T)
    ax.plot(T, v, "D", color=C_BM, ms=8, mec="white")
    ax.annotate(f"{T} yr: {v:.2f} m", (T, v), xytext=(6, -12), textcoords="offset points", fontsize=9)
ax.set_xscale("log"); ax.set_xlabel("Return period (years)"); ax.set_ylabel("Hs (m)")
ax.set_title("Return levels", loc="left"); ax.legend(frameon=False, fontsize=8, loc="upper left")
ax = axs[0, 1]
th = stats.genextreme.ppf(F_emp, *gev)
ax.plot(th, am_sorted, "o", color=C_BM, ms=5); lim = [am_sorted.min() - .3, am_sorted.max() + .5]
ax.plot(lim, lim, color=C_GREY, lw=1); ax.set_xlabel("Model quantile (m)"); ax.set_ylabel("Observed (m)")
ax.set_title("Q-Q plot", loc="left")
ax = axs[1, 0]
x = np.linspace(am_vals.min() - 1, am_vals.max() + 1, 300)
ax.hist(am_vals, bins=10, density=True, color="#cce3fd", edgecolor="white")
ax.plot(x, stats.genextreme.pdf(x, *gev), color=C_BM, label="GEV")
ax.plot(x, stats.gumbel_r.pdf(x, *gum), color=C_GUM, ls="--", label="Gumbel")
ax.set_xlabel("Annual maximum Hs (m)"); ax.set_ylabel("Density"); ax.legend(frameon=False)
ax.set_title("Probability density", loc="left")
ax = axs[1, 1]
ax.plot(F_emp, stats.genextreme.cdf(am_sorted, *gev), "o", color=C_BM, ms=5)
ax.plot([0, 1], [0, 1], color=C_GREY, lw=1); ax.set_xlabel("Empirical probability")
ax.set_ylabel("Model probability"); ax.set_title("P-P plot", loc="left")
fig.suptitle(f"Block maxima + GEV:  xi = {-gev[0]:+.2f},  mu = {gev[1]:.2f} m,  sigma = {gev[2]:.2f} m",
             x=0.01, ha="left", fontsize=11)
fig.tight_layout()
save(fig, "BM_GEV_diagnostics")


# --------------------------------------------------------------------------------------
# 2. Peaks over threshold + GPD
# --------------------------------------------------------------------------------------
def decluster(series, u, r=DECLUSTER):
    """Storm peaks above u; exceedances separated by less than r belong to the same storm."""
    exc = series[series > u]
    gap = exc.index.to_series().diff() > pd.Timedelta(r)
    storm_id = gap.cumsum()
    return exc.groupby(storm_id).idxmax().map(lambda t: t)


def pot_fit(peaks, u):
    return stats.genpareto.fit(peaks - u, floc=0)  # (c=xi, loc=0, scale)


def pot_return(params, T, u, lam):
    """lam = mean number of storm peaks per year; T-year level exceeded on average once in T years."""
    T = np.asarray(T, float)
    return u + stats.genpareto.ppf(1 - 1.0 / (lam * T), *params)


# threshold selection: mean residual life + parameter stability
thr = np.arange(4.0, 9.01, 0.25)
mrl, mrl_ci, xi_u, xi_ci, sig_star, n_u = [], [], [], [], [], []
for u in thr:
    pk = hs.loc[decluster(hs, u).values].values
    e = pk - u
    n_u.append(len(pk))
    mrl.append(e.mean()); mrl_ci.append(1.96 * e.std(ddof=1) / np.sqrt(len(e)))
    c, _, s = pot_fit(pk, u)
    xi_u.append(c); sig_star.append(s - c * u)
    # approximate SE of xi (asymptotic): (1+xi)/sqrt(n)
    xi_ci.append(1.96 * (1 + c) / np.sqrt(len(pk)))
mrl, mrl_ci, xi_u, xi_ci = map(np.array, (mrl, mrl_ci, xi_u, xi_ci))

fig, axs = plt.subplots(1, 3, figsize=(12, 3.6))
ax = axs[0]
ax.fill_between(thr, mrl - mrl_ci, mrl + mrl_ci, color=C_POT, alpha=0.15, lw=0)
ax.plot(thr, mrl, color=C_POT); ax.set_xlabel("Threshold u (m)"); ax.set_ylabel("Mean excess (m)")
ax.set_title("Mean residual life", loc="left")
ax = axs[1]
ax.fill_between(thr, xi_u - xi_ci, xi_u + xi_ci, color=C_POT, alpha=0.15, lw=0)
ax.plot(thr, xi_u, color=C_POT); ax.set_xlabel("Threshold u (m)"); ax.set_ylabel("GPD shape xi")
ax.set_title("Shape parameter stability", loc="left")
ax = axs[2]
ax.plot(thr, np.array(n_u) / n_years, color=C_POT); ax.set_yscale("log")
ax.set_xlabel("Threshold u (m)"); ax.set_ylabel("Storms per year"); ax.set_title("Exceedance rate", loc="left")
for a in axs:
    a.axvline(POT_THRESHOLD, color=C_GREY, lw=1, ls="--")
fig.tight_layout()
save(fig, "POT_threshold_selection")

pk_idx = decluster(hs, POT_THRESHOLD).values
peaks = df.loc[pk_idx]
lam = len(peaks) / n_years
gpd = pot_fit(peaks["VHM0"].values, POT_THRESHOLD)
pot_rl = pot_return(gpd, RETURN_PERIODS, POT_THRESHOLD, lam)


def pot_boot_sample():
    n = RNG.poisson(len(peaks))
    return POT_THRESHOLD + stats.genpareto.rvs(*gpd, size=n, random_state=RNG)


def pot_boot(n=N_BOOT, T=np.r_[RETURN_PERIODS, Tfine]):
    out = []
    for _ in range(n):
        smp = pot_boot_sample()
        p = pot_fit(smp, POT_THRESHOLD)
        out.append(pot_return(p, T, POT_THRESHOLD, len(smp) / n_years))
    out = np.array(out)
    return np.nanpercentile(out, 2.5, axis=0), np.nanpercentile(out, 97.5, axis=0)


pot_lo, pot_hi = pot_boot()
print(f"\nPOT: u = {POT_THRESHOLD} m ({(hs < POT_THRESHOLD).mean() * 100:.1f} % quantile), "
      f"r = {DECLUSTER}, {len(peaks)} storms, lambda = {lam:.2f} /yr")
print(f"GPD: xi = {gpd[0]:+.3f}, sigma = {gpd[2]:.3f} m")

# sensitivity to the threshold
sens = []
for u in (6.0, 6.5, 7.0, 7.5, 8.0):
    pk = hs.loc[decluster(hs, u).values].values
    p = pot_fit(pk, u)
    sens.append([u, len(pk), len(pk) / n_years, p[0], *pot_return(p, [1, 50], u, len(pk) / n_years)])
sens = pd.DataFrame(sens, columns=["u (m)", "n storms", "storms/yr", "xi", "Hs 1yr (m)", "Hs 50yr (m)"])
print(sens.round(2).to_string(index=False))

# empirical return periods of storm peaks (Weibull plotting positions)
pk_sorted = np.sort(peaks["VHM0"].values)[::-1]
T_emp_pot = (n_years + 1) / np.arange(1, len(pk_sorted) + 1) * (len(pk_sorted) / (lam * n_years))

fig, axs = plt.subplots(2, 2, figsize=(10, 7.5))
ax = axs[0, 0]
ax.fill_between(Tfine, pot_lo[nT:], pot_hi[nT:], color=C_POT, alpha=0.15, lw=0, label="95 % CI (bootstrap)")
ax.plot(Tfine, pot_return(gpd, Tfine, POT_THRESHOLD, lam), color=C_POT, label="GPD fit")
ax.plot(T_emp_pot, pk_sorted, "o", color="k", ms=3, label="Storm peaks")
for T in (1, 50):
    v = pot_return(gpd, T, POT_THRESHOLD, lam)
    ax.plot(T, v, "D", color=C_POT, ms=8, mec="white")
    ax.annotate(f"{T} yr: {v:.2f} m", (T, v), xytext=(6, -12), textcoords="offset points", fontsize=9)
ax.set_xscale("log"); ax.set_xlim(0.2, 200); ax.set_xlabel("Return period (years)"); ax.set_ylabel("Hs (m)")
ax.set_title("Return levels", loc="left"); ax.legend(frameon=False, fontsize=8, loc="upper left")
ax = axs[0, 1]
ex = np.sort(peaks["VHM0"].values - POT_THRESHOLD)
Fp = np.arange(1, len(ex) + 1) / (len(ex) + 1)
ax.plot(stats.genpareto.ppf(Fp, *gpd) + POT_THRESHOLD, ex + POT_THRESHOLD, "o", color=C_POT, ms=4)
lim = [POT_THRESHOLD, ex.max() + POT_THRESHOLD + .3]
ax.plot(lim, lim, color=C_GREY, lw=1); ax.set_xlabel("Model quantile (m)"); ax.set_ylabel("Observed (m)")
ax.set_title("Q-Q plot", loc="left")
ax = axs[1, 0]
ax.plot(hs.index, hs.values, color="#e0e0e0", lw=0.3)
ax.plot(peaks.index, peaks["VHM0"], "o", color=C_POT, ms=3)
ax.axhline(POT_THRESHOLD, color=C_GREY, ls="--", lw=1)
ax.set_ylabel("Hs (m)"); ax.set_title(f"{len(peaks)} storm peaks above {POT_THRESHOLD} m", loc="left")
ax = axs[1, 1]
x = np.linspace(0, ex.max() + 0.5, 300)
ax.hist(ex + POT_THRESHOLD, bins=15, density=True, color="#fde0cf", edgecolor="white")
ax.plot(x + POT_THRESHOLD, stats.genpareto.pdf(x, *gpd), color=C_POT)
ax.set_xlabel("Storm peak Hs (m)"); ax.set_ylabel("Density"); ax.set_title("Probability density", loc="left")
fig.suptitle(f"Peaks over threshold + GPD:  u = {POT_THRESHOLD} m,  r = {DECLUSTER},  "
             f"lambda = {lam:.2f} storms/yr,  xi = {gpd[0]:+.2f},  sigma = {gpd[2]:.2f} m",
             x=0.01, ha="left", fontsize=11)
fig.tight_layout()
save(fig, "POT_GPD_diagnostics")

# Comparison figure
fig, ax = plt.subplots(figsize=(7.5, 4.8))
for rl_fn, lo, hi, col, lab, ls in [
    (lambda T: bm_return(gev, T), bm_lo, bm_hi, C_BM, "BM + GEV", "-"),
    (lambda T: bm_return(gum, T, stats.gumbel_r), gum_lo, gum_hi, C_GUM, "BM + Gumbel", "--"),
    (lambda T: pot_return(gpd, T, POT_THRESHOLD, lam), pot_lo, pot_hi, C_POT, "POT + GPD", "-")]:
    ax.fill_between(Tfine, lo[nT:], hi[nT:], color=col, alpha=0.10, lw=0)
    ax.plot(Tfine, rl_fn(Tfine), color=col, ls=ls, label=lab)
ax.plot(T_emp_bm, am_sorted, "o", color="k", ms=4, label="Annual maxima")
for T in (1, 50):
    ax.axvline(T, color=C_GREY, lw=0.8, ls=":")
ax.set_xscale("log"); ax.set_xlim(1, 200); ax.set_ylim(7, 18)
ax.set_xlabel("Return period (years)"); ax.set_ylabel("Hs (m)")
ax.set_title("Return levels of Hs: block maxima vs peaks over threshold (shaded: 95 % CI)", loc="left", fontsize=10)
ax.legend(frameon=False, loc="upper left")
save(fig, "return_levels_BM_vs_POT")


# --------------------------------------------------------------------------------------
# 3. Period and direction of the extreme events
# --------------------------------------------------------------------------------------
def period_quantiles(sub):
    q = sub["VTM02"].quantile([0.1, 0.5, 0.9]).values
    return q, q * TP_RATIO


bm_events = df.loc[am.index]
q_bm, qtp_bm = period_quantiles(bm_events)
q_pot, qtp_pot = period_quantiles(peaks)
dir_all = circ_stats(df["VMDR"])
dir_bm = circ_stats(bm_events["VMDR"])
dir_pot = circ_stats(peaks["VMDR"])

# Tm02 - Hs relation of the storm peaks (to extrapolate the period to the design Hs)
b, a = np.polyfit(np.log(peaks["VHM0"]), np.log(peaks["VTM02"]), 1)
resid = np.log(peaks["VTM02"]) - (a + b * np.log(peaks["VHM0"]))
s_res = resid.std(ddof=2)


def tm02_given_hs(h, q=0.5):
    return np.exp(a + b * np.log(h) + stats.norm.ppf(q) * s_res)


print(f"\nTp/Tm02 = {TP_RATIO:.3f}")
print(f"BM events : Tm02 10/50/90 % = {np.round(q_bm, 2)}  -> Tp = {np.round(qtp_bm, 1)}")
print(f"POT events: Tm02 10/50/90 % = {np.round(q_pot, 2)} -> Tp = {np.round(qtp_pot, 1)}")
print(f"Tm02 | Hs on storm peaks: Tm02 = {np.exp(a):.3f} Hs^{b:.3f}, residual sd (log) = {s_res:.3f}")
print(f"Direction (all) mean {dir_all[0]:.1f}, circ sd {dir_all[1]:.1f}")
print(f"Direction (BM)  mean {dir_bm[0]:.1f}, circ sd {dir_bm[1]:.1f}")
print(f"Direction (POT) mean {dir_pot[0]:.1f}, circ sd {dir_pot[1]:.1f}")

fig = plt.figure(figsize=(11, 4.2))
ax = fig.add_subplot(1, 2, 1)
ax.plot(df["VTM02"], df["VHM0"], ".", color="#e0e0e0", ms=1, rasterized=True, label="All sea states")
ax.plot(peaks["VTM02"], peaks["VHM0"], "o", color=C_POT, ms=4, label="POT storm peaks")
ax.plot(bm_events["VTM02"], bm_events["VHM0"], "o", color=C_BM, ms=6, mfc="none", mew=1.5, label="Annual maxima")
for q, ls in zip(q_pot, (":", "--", ":")):
    ax.axvline(q, color=C_POT, lw=1, ls=ls)
hh = np.linspace(POT_THRESHOLD, 14, 50)
ax.plot(tm02_given_hs(hh), hh, color="k", lw=1.2, label="Median Tm02 | Hs (fit)")
ax.set_xlabel("Tm02 (s)"); ax.set_ylabel("Hs (m)"); ax.set_xlim(3, 14)
ax.set_title("Period of the extreme events (POT 10/50/90 %)", loc="left", fontsize=10)
ax.legend(frameon=False, fontsize=8, loc="upper left")

ax = fig.add_subplot(1, 2, 2, projection="polar")
ax.set_theta_zero_location("N"); ax.set_theta_direction(-1)
bins = np.deg2rad(np.arange(0, 361, 15))
h_all, _ = np.histogram(np.deg2rad(df["VMDR"]), bins=bins)
h_pot, _ = np.histogram(np.deg2rad(peaks["VMDR"]), bins=bins)
w = bins[1] - bins[0]
ax.bar(bins[:-1] + w / 2, h_all / h_all.sum() * 100, width=w * 0.95, color="#cccccc", label="All sea states")
ax.bar(bins[:-1] + w / 2, h_pot / h_pot.sum() * 100, width=w * 0.55, color=C_POT, label="POT storm peaks")
for d, col in ((dir_all[0], C_GREY), (dir_pot[0], C_POT)):
    ax.plot([np.deg2rad(d)] * 2, [0, ax.get_rmax()], color=col, lw=1.5)
ax.set_title("Mean direction (coming from), % per 15° sector", fontsize=10)
ax.legend(frameon=False, fontsize=8, loc="lower left", bbox_to_anchor=(-0.25, -0.12))
fig.tight_layout()
save(fig, "extremes_period_direction")


# --------------------------------------------------------------------------------------
# 4. (optional) modified I-FORM environmental contour with MHKiT
# --------------------------------------------------------------------------------------
contour = None
try:
    from mhkit.wave import contours as mhc
    res = mhc.environmental_contours(df["VHM0"].values, df["VTM02"].values, 3 * 3600, 50, "PCA")
    contour = pd.DataFrame({"Hs": res["PCA_x1"], "Tm02": res["PCA_x2"]})
    contour.to_csv(os.path.join(OUTDIR, "IFORM_50yr_contour_Hs_Tm02.csv"), index=False)
    imax = contour["Hs"].idxmax()
    print(f"\nI-FORM 50-yr contour: max Hs = {contour.Hs[imax]:.2f} m at Tm02 = {contour.Tm02[imax]:.2f} s")

    res1 = mhc.environmental_contours(df["VHM0"].values, df["VTM02"].values, 3 * 3600, 1, "PCA")
    c1 = pd.DataFrame({"Hs": res1["PCA_x1"], "Tm02": res1["PCA_x2"]})

    fig, ax = plt.subplots(figsize=(9.5, 5))
    ax.plot(df["VTM02"], df["VHM0"], ".", color="#e0e0e0", ms=1, rasterized=True, label="All sea states")
    ax.plot(c1["Tm02"], c1["Hs"], color=C_GREY, lw=1.5, ls="--", label="1-yr I-FORM contour")
    ax.plot(contour["Tm02"], contour["Hs"], color="k", lw=2, label="50-yr I-FORM contour")
    for T, mk in ((1, "s"), (50, "D")):
        tm = tm02_given_hs(bm_return(gev, T))
        ax.plot(tm, bm_return(gev, T), mk, color=C_BM, ms=8, mec="white", label=f"{T}-yr BM+GEV (median Tm02|Hs)")
        tm = tm02_given_hs(pot_return(gpd, T, POT_THRESHOLD, lam))
        ax.plot(tm, pot_return(gpd, T, POT_THRESHOLD, lam), mk, color=C_POT, ms=8, mec="white",
                label=f"{T}-yr POT+GPD (median Tm02|Hs)")
    ax.set_xlabel("Tm02 (s)"); ax.set_ylabel("Hs (m)"); ax.set_xlim(2, 18); ax.set_ylim(0, 18)
    ax.set_title("Modified I-FORM contours (MHKiT, PCA) vs univariate return levels", loc="left", fontsize=10)
    ax.legend(frameon=False, fontsize=8, loc="center left", bbox_to_anchor=(1.01, 0.5))
    save(fig, "IFORM_contours")
except Exception as e:  # MHKiT is optional
    print("I-FORM skipped:", e)


# --------------------------------------------------------------------------------------
# Tables
# --------------------------------------------------------------------------------------
rl = pd.DataFrame({
    "T (yr)": RETURN_PERIODS,
    "BM+GEV Hs (m)": bm_rl, "GEV 95% low": bm_lo[:nT], "GEV 95% high": bm_hi[:nT],
    "BM+Gumbel Hs (m)": gum_rl, "Gumbel 95% low": gum_lo[:nT], "Gumbel 95% high": gum_hi[:nT],
    "POT+GPD Hs (m)": pot_rl, "GPD 95% low": pot_lo[:nT], "GPD 95% high": pot_hi[:nT],
})
rl.round(2).to_csv(os.path.join(OUTDIR, "return_levels.csv"), index=False)
sens.round(3).to_csv(os.path.join(OUTDIR, "POT_threshold_sensitivity.csv"), index=False)
print("\n", rl.round(2).to_string(index=False))

per = pd.DataFrame({
    "events": ["Annual maxima (BM)", "Storm peaks (POT)"],
    "n": [len(bm_events), len(peaks)],
    "Tm02 10%": [q_bm[0], q_pot[0]], "Tm02 50%": [q_bm[1], q_pot[1]], "Tm02 90%": [q_bm[2], q_pot[2]],
    "Tp 10%": [qtp_bm[0], qtp_pot[0]], "Tp 50%": [qtp_bm[1], qtp_pot[1]], "Tp 90%": [qtp_bm[2], qtp_pot[2]],
    "mean dir (deg from)": [dir_bm[0], dir_pot[0]], "circ sd (deg)": [dir_bm[1], dir_pot[1]],
})
per.loc[len(per)] = ["All sea states", len(df), *df["VTM02"].quantile([.1, .5, .9]).values,
                     *(df["VTM02"].quantile([.1, .5, .9]).values * TP_RATIO), dir_all[0], dir_all[1]]
per.round(2).to_csv(os.path.join(OUTDIR, "period_direction_of_extremes.csv"), index=False)
print("\n", per.round(2).to_string(index=False))

# design conditions: 1 yr from POT (BM is poorly constrained at T = 1 yr), 50 yr = max(BM, POT)
design = []
for T in (1, 50):
    h_bm, h_pot = bm_return(gev, T), pot_return(gpd, T, POT_THRESHOLD, lam)
    h = h_pot if T == 1 else max(h_bm, h_pot)
    t50, t10, t90 = tm02_given_hs(h, .5), tm02_given_hs(h, .1), tm02_given_hs(h, .9)
    design.append({
        "T (yr)": T, "Hs BM+GEV (m)": h_bm, "Hs POT+GPD (m)": h_pot, "Hs design (m)": h,
        "Tp design (s)": t50 * TP_RATIO, "Tp range 10-90% (s)": f"{t10 * TP_RATIO:.1f}-{t90 * TP_RATIO:.1f}",
        "DNV Tp range sqrt(13Hs)-sqrt(30Hs) (s)": f"{np.sqrt(13 * h):.1f}-{np.sqrt(30 * h):.1f}",
        "Mean dir (deg from)": dir_pot[0], "Dir circ sd (deg)": dir_pot[1],
        "Hmax ~1.86 Hs (m)": 1.86 * h,
    })
design = pd.DataFrame(design)
design.round(2).to_csv(os.path.join(OUTDIR, "design_conditions.csv"), index=False)
print("\n", design.round(2).T.to_string())
