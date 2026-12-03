"""Part 2b: nearshore ray tracing in Douarnenez Bay for the Part I.B design storms.

Produces every number, figure and table of the Part 2b write-up:
  figures/fig1_domain.png            bathymetry, offshore boundary, points
  figures/fig2_rays_<case>.png       high-density rays + relative energy flux density
  figures/fig3_nt_sensitivity.png    ray paths for 4 values of nt
  figures/fig4_lowdensity.png        21-ray fans aimed at F, S, H with the bracketing rays
  figures/fig5_apr8_validation.png   8 Apr 2026 swell vs IBI + Sentinel-2 (Part 2a)
  data/results_2b.json, data/handoff_2b.csv, data/point_estimates_2b.csv

Run from this folder:  python run_2b.py      (about 10 minutes)
"""
import json, os, sys, time
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (load_bathy, run, CASES, FIG, DAT, xy2lonlat, lonlat2xy, cg, wavenumber,
                    math_to_nautical_from, nautical_from_to_math, ray_density, g)

B = load_bathy()                       # smoothed (sigma = 2 cells) depth used by the rays
X = np.arange(B['ncols']) * B['dx']; Y = np.arange(B['nrows']) * B['dy']
DEPTH = np.where(B['bathy'] > 0, B['bathy'], np.nan)
DEPTH_RAW = np.where(B['raw'] > 0, B['raw'], np.nan)
LX, LY = X[-1], Y[-1]

SIMTIME = 2.5 * 3600      # s  (all rays reach the coast or leave the domain in < 1.5 h)
NT = 4000                 # dt = 2.25 s (Courant ~0.2); see nt sensitivity
NR_HD = 1000              # high-density run, 42 m launch spacing
NR_LD = 21                # low-density fans (handout: 15-25 rays)

PTS = {
    'Tile A (2a, bay entrance)': (-4.748, 48.164),
    'Tile B (2a, off Morgat)':   (-4.478, 48.209),
}
HANDOFF = 'H: handoff, eastern Douarnenez Bay'
FOCUS = 'F: focusing, off Cap de la Chèvre'
SHADOW = 'S: shadow, off Morgat (= Tile B)'


def ij(x, y):
    return (int(np.clip(round(y / B['dy']), 0, B['nrows'] - 1)),
            int(np.clip(round(x / B['dx']), 0, B['ncols'] - 1)))


def depth_mean(x, y, r=1, raw=False):
    j, i = ij(x, y); D = DEPTH_RAW if raw else DEPTH
    return float(np.nanmean(D[max(j - r, 0):j + r + 1, max(i - r, 0):i + r + 1]))


def clean(wt):
    """Ray arrays with points outside the domain or after landfall set to NaN."""
    x = np.array(wt.ray_x, float); y = np.array(wt.ray_y, float); th = np.array(wt.ray_theta, float)
    bad = ~np.isfinite(x) | ~np.isfinite(y) | (x < 0) | (x > LX) | (y < 0) | (y > LY)
    bad = np.maximum.accumulate(bad, axis=1)          # once out, stays out
    x[bad] = np.nan; y[bad] = np.nan; th[bad] = np.nan
    return x, y, th


def closest(xr, yr, px, py):
    d = np.hypot(xr - px, yr - py)
    if np.all(np.isnan(d)):
        return None
    n = int(np.nanargmin(d))
    return n, d[n]


def side(xr, yr, n, px, py):
    """+1 if P lies to the left of the ray at its closest point, -1 if to the right."""
    n0, n1 = max(n - 2, 0), min(n + 2, len(xr) - 1)
    while n1 > n and not np.isfinite(xr[n1]):
        n1 -= 1
    tx, ty = xr[n1] - xr[n0], yr[n1] - yr[n0]
    return np.sign(tx * (py - yr[n]) - ty * (px - xr[n]))


def dist_to_poly(px, py, xr, yr):
    ok = np.isfinite(xr) & np.isfinite(yr)
    xr, yr = xr[ok], yr[ok]
    ax, ay, bx, by = xr[:-1], yr[:-1], xr[1:], yr[1:]
    vx, vy = bx - ax, by - ay
    t = np.clip(((px - ax) * vx + (py - ay) * vy) / np.maximum(vx * vx + vy * vy, 1e-9), 0, 1)
    return float(np.min(np.hypot(ax + t * vx - px, ay + t * vy - py)))


H0_DEPTH = 110.0  # depth of the Part I Copernicus grid point (48.00N 5.40W), where H0 is defined
HB_DEPTH = None   # filled below: mean depth along the west boundary


def crossings(x, y, px, py, tx, ty, smax=8000.):
    """Signed position s (m) where each ray first crosses the transect through P that
    is perpendicular to the local wave direction t = (tx, ty). NaN if it never does."""
    nx_, ny_ = -ty, tx                       # transect direction (left of t)
    s = np.full(x.shape[0], np.nan); n_at = np.full(x.shape[0], -1)
    for i in range(x.shape[0]):
        f = (x[i] - px) * tx + (y[i] - py) * ty          # along-wave coordinate
        ok = np.isfinite(f[:-1]) & np.isfinite(f[1:]) & (f[:-1] < 0) & (f[1:] >= 0)
        for n in np.where(ok)[0]:
            w = -f[n] / (f[n + 1] - f[n])
            xs = x[i][n] + w * (x[i][n + 1] - x[i][n]); ys = y[i][n] + w * (y[i][n + 1] - y[i][n])
            sv = (xs - px) * nx_ + (ys - py) * ny_
            if abs(sv) < smax:
                s[i] = sv; n_at[i] = n
                break
    return s, n_at


def hand_calc(x, y, th, px, py, T, H0, b0, theta_loc=None):
    """Measure the spacing b between the two neighbouring rays that bracket P, along
    the line through P perpendicular to the local wave direction, then
       H = H0 * sqrt(cg0/cg(h)) * sqrt(b0/b)."""
    if theta_loc is None:                     # local direction from the nearest ray point
        d = np.hypot(x - px, y - py); i, n = np.unravel_index(np.nanargmin(d), d.shape)
        theta_loc = th[i, n]
    tx, ty = np.cos(theta_loc), np.sin(theta_loc)
    s, n_at = crossings(x, y, px, py, tx, ty)
    best = None
    for i in range(len(s) - 1):
        if np.isfinite(s[i]) and np.isfinite(s[i + 1]) and s[i] * s[i + 1] <= 0:
            score = abs(s[i]) + abs(s[i + 1])
            if best is None or score < best[0]:
                best = (score, i)
    if best is None:
        return None
    i = best[1]
    b = abs(s[i + 1] - s[i])
    # rays crossing (caustic) shows up as a non-monotonic order of s along the fan
    fin = s[np.isfinite(s)]
    caustic = bool(len(fin) > 2 and not (np.all(np.diff(fin) > 0) or np.all(np.diff(fin) < 0)))
    h = depth_mean(px, py)
    cg0, _ = cg(T, H0_DEPTH); cgh, k = cg(T, h)
    Ks = np.sqrt(cg0 / cgh); Kr = np.sqrt(b0 / b); H = H0 * Ks * Kr
    ang = np.angle(np.exp(1j * th[i][n_at[i]]) + np.exp(1j * th[i + 1][n_at[i + 1]]))
    L = 2 * np.pi / k
    P1 = (px - s[i] * ty, py + s[i] * tx); P2 = (px - s[i + 1] * ty, py + s[i + 1] * tx)
    return dict(rays=[i, i + 1], b0=b0, b=b, h=h, h_raw=depth_mean(px, py, raw=True), h0=H0_DEPTH,
                cg0=cg0, cg=cgh, Ks=Ks, Kr=Kr, H=H, theta_from=float(math_to_nautical_from(ang)), L=L, kh=k * h,
                H_over_h=H / h, Ursell=H * L ** 2 / h ** 3, steep=H / L, miche=0.142 * np.tanh(k * h),
                P1=(float(P1[0]), float(P1[1])), P2=(float(P2[0]), float(P2[1])),
                s=(float(s[i]), float(s[i + 1])), caustic_in_fan=caustic, n_cross=int(np.isfinite(s).sum()))


def aimed_fan(T, dir_from, hdx, hdy, px, py, nr=NR_LD, margin=600.):
    """Low-density run: nr rays launched from the west boundary over the band of
    launch positions whose high-density rays pass within 800 m of P (+/- margin)."""
    y0 = np.linspace(0, LY, hdx.shape[0])
    hit = []
    for rad in (800., 1500., 3000.):
        hit = [y0[i] for i in range(hdx.shape[0]) if np.nanmin(np.hypot(hdx[i] - px, hdy[i] - py)) < rad]
        if len(hit) >= 2:
            break
    lo, hi = min(hit), max(hit)
    w = max(margin, 0.25 * (hi - lo))
    lo, hi = max(lo - w, 0.), min(hi + w, LY)
    ys = np.linspace(lo, hi, nr)
    wt = run(B, T, dir_from, nr, SIMTIME, NT, ipx=np.zeros(nr), ipy=ys.copy())
    x, y, th = clean(wt)
    b0 = (ys[1] - ys[0]) * abs(np.cos(np.radians(nautical_from_to_math(dir_from))))
    return dict(x=x, y=y, th=th, ys=ys, b0=b0, band=(lo, hi), margin=margin)


def fan_and_calc(T, dir_from, H0, hdx, hdy, px, py):
    """Aim a 21-ray fan at P, starting narrow; widen it only if no ray pair brackets P.
    Returns (fan, result, attempts)."""
    tried, keep = [], None
    for margin in (600., 1500., 3000.):
        fan = aimed_fan(T, dir_from, hdx, hdy, px, py, margin=margin)
        r = hand_calc(fan['x'], fan['y'], fan['th'], px, py, T, H0, fan['b0'])
        tried.append((margin, None if r is None else (round(r['H'], 2), r['caustic_in_fan'])))
        if r is not None:          # keep the narrowest fan (smallest b0) that brackets P
            return fan, r, tried
    return (keep[0], keep[1], tried) if keep else (fan, None, tried)


def base_axes(ax, zoom=None):
    d = np.ma.masked_invalid(DEPTH_RAW)
    pc = ax.pcolormesh(X / 1e3, Y / 1e3, -d, cmap='Blues_r', shading='auto', vmin=-90, vmax=0)
    ax.contour(X / 1e3, Y / 1e3, np.nan_to_num(DEPTH_RAW, nan=0), [0.5], colors='k', linewidths=0.8)
    cs = ax.contour(X / 1e3, Y / 1e3, np.ma.masked_invalid(DEPTH), [10, 20, 30, 50], colors='0.4', linewidths=0.5)
    ax.clabel(cs, fontsize=6, fmt='%d m')
    ax.set_facecolor('#d9cdb4'); ax.set_aspect('equal')
    ax.set_xlabel('x (km, east of 5.05°W)'); ax.set_ylabel('y (km, north of 48.00°N)')
    if zoom:
        ax.set_xlim(zoom[0], zoom[1]); ax.set_ylim(zoom[2], zoom[3])
    else:
        ax.set_xlim(0, LX / 1e3); ax.set_ylim(0, LY / 1e3)
    return pc


def plot_rays(ax, x, y, **kw):
    for i in range(x.shape[0]):
        ax.plot(x[i] / 1e3, y[i] / 1e3, **kw)


# ======================= offshore inputs and domain check ==========================
R = dict(domain=dict(lon_w=B['lonll'], lat_s=B['latll'],
                     lon_e=B['lonll'] + B['dd'] * B['ncols'], lat_n=B['latll'] + B['dd'] * B['nrows'],
                     ncols=B['ncols'], nrows=B['nrows'], dx=B['dx'], dy=B['dy'],
                     Lx_km=LX / 1e3, Ly_km=LY / 1e3, smoothing_sigma_cells=B['sigma']),
         numerics=dict(simtime_s=SIMTIME, nt=NT, dt_s=SIMTIME / NT, nr_hd=NR_HD, nr_ld=NR_LD))
wb = DEPTH[:, 0]
HB_DEPTH = float(np.nanmean(wb))
R['domain']['west_boundary_depth'] = dict(min=float(np.nanmin(wb)), mean=HB_DEPTH, max=float(np.nanmax(wb)),
                                          frac_water=float(np.mean(np.isfinite(wb))))
offs = {}
for c, p in CASES.items():
    L0 = g * p['Tp'] ** 2 / (2 * np.pi)
    k = wavenumber(p['Tp'], HB_DEPTH); k1 = wavenumber(p['Tp'], H0_DEPTH)
    offs[c] = dict(**p, theta_math_deg=float(nautical_from_to_math(p['dir_from'])), L0=L0,
                   h_partI=H0_DEPTH, L_partI=2 * np.pi / k1, kh_partI=k1 * H0_DEPTH, h_over_L0_partI=H0_DEPTH / L0,
                   h_boundary=HB_DEPTH, L_boundary=2 * np.pi / k, kh=k * HB_DEPTH, h_over_L0=HB_DEPTH / L0,
                   tanh_kh=np.tanh(k * HB_DEPTH), Hs_over_L0=p['Hs'] / L0,
                   steep_partI=p['Hs'] / (2 * np.pi / k1),
                   Ks_boundary_vs_partI=np.sqrt(cg(p['Tp'], H0_DEPTH)[0] / cg(p['Tp'], HB_DEPTH)[0]),
                   Ks_partI_vs_deep=np.sqrt(cg(p['Tp'], 1e4)[0] / cg(p['Tp'], H0_DEPTH)[0]))
R['offshore'] = offs

# ============================ high-density runs ====================================
HD = {}
_cache = os.environ.get('HD_CACHE')          # dev only: reuse high-density runs
if _cache and os.path.exists(_cache):
    import pickle
    HD, R['hd'] = pickle.load(open(_cache, 'rb'))
for c, p in CASES.items():
    if c in HD:
        continue
    t0 = time.time()
    wt = run(B, p['Tp'], p['dir_from'], NR_HD, SIMTIME, NT)
    x, y, th = clean(wt)
    xc, yc, hm = ray_density(wt, 3, 2)
    col0 = hm[:, 0]; e0 = np.median(col0[col0 > 0])
    HD[c] = dict(x=x, y=y, th=th, xc=xc, yc=yc, E=hm / e0)
    R.setdefault('hd', {})[c] = dict(runtime_s=time.time() - t0, courant=float(wt.C),
                                     steps_alive_median=float(np.median(np.isfinite(x).sum(1))),
                                     t_alive_median_min=float(np.median(np.isfinite(x).sum(1)) * SIMTIME / NT / 60),
                                     rays_in_water_at_end=int(np.sum(np.isfinite(x[:, -1]))),
                                     e0_rays_per_box=float(e0))
    print(c, 'HD', R['hd'][c], flush=True)
if _cache and not os.path.exists(_cache):
    import pickle
    pickle.dump((HD, R['hd']), open(_cache, 'wb'))


def E_at(c, px, py):
    i = np.argmin(abs(HD[c]['xc'] - px)); j = np.argmin(abs(HD[c]['yc'] - py))
    return float(np.mean(HD[c]['E'][max(j - 1, 0):j + 2, max(i - 1, 0):i + 2]))


def pick(c, xw, yw, hw, sign):
    xc, yc, E = HD[c]['xc'], HD[c]['yc'], HD[c]['E']
    best = None
    for j, yy in enumerate(yc):
        for i, xx in enumerate(xc):
            if not (xw[0] <= xx / 1e3 <= xw[1] and yw[0] <= yy / 1e3 <= yw[1]) or E[j, i] <= 0:
                continue
            if not (hw[0] <= depth_mean(xx, yy) <= hw[1]):
                continue
            e = E_at(c, xx, yy)
            if best is None or sign * e > sign * best[0]:
                best = (e, xx, yy)
    lon, lat = xy2lonlat(B, best[1], best[2])
    return round(float(lon), 3), round(float(lat), 3)


# F: energy ridge off the tip of Cap de la Chevre (max of the 1-yr map, h 15-30 m)
# S: Morgat bight, in the lee of Cap de la Chevre = Tile B of Part 2a (geometric shadow)
# H: handoff point in the open eastern part of the bay (h ~ 23 m), reached directly by
#    the rays for both storms, away from the cape's caustic and the Morgat shadow
PTS[FOCUS] = pick('1yr', (34, 40), (15, 20), (15, 30), +1)
PTS[SHADOW] = PTS['Tile B (2a, off Morgat)']
PTS[HANDOFF] = (-4.378, 48.132)
print('points', PTS, flush=True)

# ================== aimed low-density fans + hand calculation =======================
rows, FANS = [], {}
for name, (lon, lat) in PTS.items():
    if name.startswith('Tile B'):
        continue
    px, py = lonlat2xy(B, lon, lat)
    for c, p in CASES.items():
        fan, r, tried = fan_and_calc(p['Tp'], p['dir_from'], p['Hs'], HD[c]['x'], HD[c]['y'], px, py)
        FANS[(name, c)] = fan
        if r is None:
            print('NO BRACKET', name, c, tried)
        else:
            r['attempts'] = tried
        E = E_at(c, px, py)
        cg0, _ = cg(p['Tp'], H0_DEPTH); cgh, _ = cg(p['Tp'], depth_mean(px, py))
        H_E = p['Hs'] * np.sqrt(cg0 / cgh) * np.sqrt(E)
        rows.append(dict(point=name, lon=lon, lat=lat, x_km=px / 1e3, y_km=py / 1e3, case=c, H0=p['Hs'], T=p['Tp'],
                         band_km=[fan['band'][0] / 1e3, fan['band'][1] / 1e3], E_rel_hd=E, H_from_E=H_E, ld=r))
        if r is not None:
            print(f"{name:38s} {c:5s} h={r['h']:5.1f} b0={r['b0']:4.0f} b={r['b']:5.0f} Ks={r['Ks']:.2f} "
                  f"Kr={r['Kr']:.2f} H={r['H']:5.2f} th={r['theta_from']:4.0f} caustic={r['caustic_in_fan']} | "
                  f"E={E:.2f} H_E={H_E:.2f}", flush=True)
R['points'] = rows

# =============================== nt sensitivity ======================================
sens = {}
ys_s = np.linspace(2e3, LY - 2e3, 25)
for ntv in (1000, 2000, 4000, 8000):
    wt = run(B, CASES['50yr']['Tp'], CASES['50yr']['dir_from'], 25, SIMTIME, ntv, ipx=np.zeros(25), ipy=ys_s.copy())
    sens[ntv] = clean(wt)
sres = {}
tref = np.linspace(0, SIMTIME, 8000)
for ntv in (1000, 2000, 4000):
    x, y, _ = sens[ntv]; tt = np.linspace(0, SIMTIME, ntv); dev = []
    for i in range(25):
        xr = np.interp(tt, tref, sens[8000][0][i]); yr = np.interp(tt, tref, sens[8000][1][i])
        d = np.hypot(x[i] - xr, y[i] - yr)[tt <= 3600]
        dev.append(np.nanmax(d) if np.any(np.isfinite(d)) else np.nan)
    sres[ntv] = dict(dt_s=SIMTIME / ntv, max_dev_m=float(np.nanmax(dev)), median_dev_m=float(np.nanmedian(dev)))
pxh, pyh = lonlat2xy(B, *PTS[HANDOFF])
fanH = FANS[(HANDOFF, '50yr')]
for ntv in (1000, 2000, 4000, 8000):
    wt = run(B, CASES['50yr']['Tp'], CASES['50yr']['dir_from'], NR_LD, SIMTIME, ntv,
             ipx=np.zeros(NR_LD), ipy=fanH['ys'].copy())
    x, y, th = clean(wt)
    r_ = hand_calc(x, y, th, pxh, pyh, CASES['50yr']['Tp'], CASES['50yr']['Hs'], fanH['b0'])
    sres.setdefault(ntv, dict(dt_s=SIMTIME / ntv))
    sres[ntv].update(H_handoff_50yr=r_['H'] if r_ else None, theta_handoff_50yr=r_['theta_from'] if r_ else None,
                     b_handoff_50yr=r_['b'] if r_ else None)
R['nt_sensitivity'] = {str(k): v for k, v in sres.items()}
print('nt', R['nt_sensitivity'], flush=True)

# =================== 8 April 2026: IBI and Sentinel-2 (Part 2a) ======================
APR = dict(Hs=3.10, Tp=13.28, dir_from=284.8)      # IBI at the Part I point, 11:28 UTC
wt = run(B, APR['Tp'], APR['dir_from'], NR_HD, SIMTIME, NT)
xa, ya, tha = clean(wt)
xca, yca, hma = ray_density(wt, 3, 2); e0a = np.median(hma[:, 0][hma[:, 0] > 0])
apr = {}
for name in ('Tile A (2a, bay entrance)', 'Tile B (2a, off Morgat)'):
    px, py = lonlat2xy(B, *PTS[name])
    fan, r_, _ = fan_and_calc(APR['Tp'], APR['dir_from'], APR['Hs'], xa, ya, px, py)
    i = np.argmin(abs(xca - px)); j = np.argmin(abs(yca - py))
    E = float(np.mean(hma[max(j - 1, 0):j + 2, max(i - 1, 0):i + 2]) / e0a)
    cg0, _ = cg(APR['Tp'], H0_DEPTH); cgh, k = cg(APR['Tp'], depth_mean(px, py))
    apr[name] = dict(ld=r_, E=E, H_from_E=APR['Hs'] * np.sqrt(cg0 / cgh * E))
R['apr8'] = dict(input=APR, points=apr,
                 ibi=dict(A=dict(Hs=2.67, dir=283), B=dict(Hs=0.24, dir=246), B_south=dict(Hs=0.51, dir=252)),
                 sentinel=dict(A=dict(lam=263, dir=293), B=dict(lam=179, dir=190)))
print('apr8', {k: (v['ld']['H'] if v['ld'] else None, v['ld']['theta_from'] if v['ld'] else None, v['H_from_E'])
               for k, v in apr.items()}, flush=True)

# ==================================== FIGURES =========================================
mk = {'Tile A (2a, bay entrance)': ('o', 'orange'), 'Tile B (2a, off Morgat)': ('o', 'red'),
      FOCUS: ('^', 'magenta'), SHADOW: ('v', 'cyan'), HANDOFF: ('*', 'yellow')}
short = {'Tile A (2a, bay entrance)': 'Tile A', 'Tile B (2a, off Morgat)': 'Tile B', FOCUS: 'F', SHADOW: 'S (Tile B)',
         HANDOFF: 'H'}


def put_points(ax, which=None, labels=True):
    for n, (lon, lat) in PTS.items():
        if (which and n not in which) or (not which and n.startswith('Tile B')):
            continue
        px, py = lonlat2xy(B, lon, lat); m, col = mk[n]
        ax.plot(px / 1e3, py / 1e3, m, color=col, mec='k', ms=13 if m == '*' else 8, zorder=10)
        if labels:
            ax.annotate(short[n], (px / 1e3, py / 1e3), xytext=(5, 5), textcoords='offset points', fontsize=8,
                        zorder=11, bbox=dict(boxstyle='round,pad=0.15', fc='w', alpha=0.75, lw=0))


# Fig 1: domain
fig, ax = plt.subplots(figsize=(11, 7.5))
pc = base_axes(ax)
plt.colorbar(pc, ax=ax, label='bed elevation (m, MSL)', shrink=0.8)
ax.annotate('', xy=(7, 33.2), xytext=(0.4, 33.65), arrowprops=dict(arrowstyle='-|>', lw=2.5, color='crimson'))
ax.text(0.8, 34.4, 'design swell\nfrom 274°', color='crimson', fontsize=9)
ax.plot([0, 0], [0, LY / 1e3], color='crimson', lw=5, alpha=0.6)
put_points(ax)
for t, (lo, la) in {'Crozon peninsula': (-4.50, 48.255), 'Cap Sizun': (-4.60, 48.035),
                    'Douarnenez Bay': (-4.36, 48.108), 'Rade de Brest': (-4.42, 48.33),
                    'Île de Sein': (-4.87, 48.025)}.items():
    px, py = lonlat2xy(B, lo, la); ax.text(px / 1e3, py / 1e3, t, fontsize=8, style='italic', ha='center')
ax.set_title('Part 2b domain: GMRT v4 bathymetry, 5.05–4.20°W × 48.00–48.38°N (63 × 42 km)')
sec = ax.secondary_xaxis('top', functions=(lambda v: B['lonll'] + B['dd'] * (v * 1e3 / B['dx'] + 0.5),
                                            lambda v: ((v - B['lonll']) / B['dd'] - 0.5) * B['dx'] / 1e3))
sec.set_xlabel('longitude (°E)')
plt.tight_layout(); plt.savefig(os.path.join(FIG, 'fig1_domain.png'), dpi=150); plt.close()

# Fig 2: high-density rays + energy for each case
ZOOM = (28, 60, 6, 30)
for c in CASES:
    fig, axs = plt.subplots(2, 2, figsize=(15, 11))
    base_axes(axs[0, 0]); plot_rays(axs[0, 0], HD[c]['x'][::4], HD[c]['y'][::4], color='k', lw=0.35)
    axs[0, 0].set_title(f'{c}: wave rays ({NR_HD // 4} of {NR_HD} shown), Tp = {CASES[c]["Tp"]} s, from 274°')
    E = np.ma.masked_equal(HD[c]['E'], 0)
    for ax, zz in ((axs[0, 1], None), (axs[1, 1], ZOOM)):
        base_axes(ax, zz)
        pm = ax.pcolormesh(HD[c]['xc'] / 1e3, HD[c]['yc'] / 1e3, E, cmap='jet', vmin=0, vmax=3, shading='auto')
        put_points(ax, labels=zz is not None)
    plt.colorbar(pm, ax=axs[:, 1], label='relative energy flux density (ray density / offshore) ≈ Kr²', shrink=0.6)
    axs[0, 1].set_title('relative energy flux density (boxes 0.5 × 0.5 km)')
    base_axes(axs[1, 0], ZOOM); plot_rays(axs[1, 0], HD[c]['x'][::2], HD[c]['y'][::2], color='k', lw=0.35)
    put_points(axs[1, 0]); axs[1, 0].set_title('zoom: Douarnenez Bay (every 2nd ray)')
    axs[1, 1].set_title('zoom: energy flux density')
    plt.savefig(os.path.join(FIG, f'fig2_rays_{c}.png'), dpi=120, bbox_inches='tight'); plt.close()

# Fig 3: nt sensitivity
fig, ax = plt.subplots(figsize=(11, 7.5)); base_axes(ax)
for ntv, (col, lw, ls) in {1000: ('tab:red', 2.4, '-'), 2000: ('orange', 1.6, '-'),
                           4000: ('k', 1.0, '-'), 8000: ('yellow', 0.7, '--')}.items():
    x, y, _ = sens[ntv]
    for i in range(25):
        ax.plot(x[i] / 1e3, y[i] / 1e3, color=col, lw=lw, ls=ls,
                label=f'nt = {ntv} (dt = {SIMTIME / ntv:.2f} s)' if i == 0 else None)
ax.legend(loc='lower right', fontsize=8)
ax.set_title('nt sensitivity, 50-yr case, 25 rays, T = 2.5 h')
plt.tight_layout(); plt.savefig(os.path.join(FIG, 'fig3_nt_sensitivity.png'), dpi=140); plt.close()

# Fig 4: aimed low-density fans with the bracketing rays
fig, axs = plt.subplots(2, 3, figsize=(18, 10))
for r_i, c in enumerate(CASES):
    for c_i, name in enumerate((FOCUS, SHADOW, HANDOFF)):
        ax = axs[r_i, c_i]; fan = FANS[(name, c)]
        row = [r for r in rows if r['point'] == name and r['case'] == c]
        px, py = lonlat2xy(B, *PTS[name])
        if not row or row[0]['ld'] is None:
            base_axes(ax, (px / 1e3 - 9, px / 1e3 + 5, py / 1e3 - 6, py / 1e3 + 5))
            plot_rays(ax, fan['x'], fan['y'], color='k', lw=0.9); put_points(ax, which=[name])
            ax.set_title(f'{c}, {short[name]}: no ray pair brackets the point\n(geometric shadow, H ≈ 0 in ray theory)', fontsize=9)
            continue
        l = row[0]['ld']
        px, py = lonlat2xy(B, *PTS[name])
        base_axes(ax, (px / 1e3 - 9, px / 1e3 + 5, py / 1e3 - 6, py / 1e3 + 5))
        plot_rays(ax, fan['x'], fan['y'], color='k', lw=0.9)
        for k_ in l['rays']:
            ax.plot(fan['x'][k_] / 1e3, fan['y'][k_] / 1e3, color='crimson', lw=2.2)
        (x1, y1), (x2, y2) = l['P1'], l['P2']
        ax.plot([x1 / 1e3, x2 / 1e3], [y1 / 1e3, y2 / 1e3], color='w', lw=3)
        put_points(ax, which=[name])
        ax.set_title(f"{c}, {short[name]}: b0 = {l['b0']:.0f} m, b = {l['b']:.0f} m, h = {l['h']:.1f} m\n"
                     f"Ks = {l['Ks']:.2f}, Kr = {l['Kr']:.2f}  →  H = {l['H']:.2f} m from {l['theta_from']:.0f}°",
                     fontsize=9)
plt.tight_layout(); plt.savefig(os.path.join(FIG, 'fig4_lowdensity.png'), dpi=120); plt.close()

# Fig 5: 8 April validation
fig, ax = plt.subplots(figsize=(11, 7.5)); base_axes(ax, (10, 60, 6, 32))
plot_rays(ax, xa[::3], ya[::3], color='k', lw=0.35)
put_points(ax, which=['Tile A (2a, bay entrance)', 'Tile B (2a, off Morgat)'])


def arrow(ax, px, py, dfrom, col, L=3.0):
    a = np.radians(nautical_from_to_math(dfrom))
    ax.annotate('', xy=(px / 1e3, py / 1e3), xytext=(px / 1e3 - L * np.cos(a), py / 1e3 - L * np.sin(a)),
                arrowprops=dict(arrowstyle='-|>', color=col, lw=2.5), zorder=12)


for name, sdir, idir in (('Tile A (2a, bay entrance)', 293, 283), ('Tile B (2a, off Morgat)', 190, 246)):
    px, py = lonlat2xy(B, *PTS[name])
    arrow(ax, px, py, sdir, 'lime'); arrow(ax, px, py, idir, 'red')
    if apr[name]['ld']:
        arrow(ax, px, py, apr[name]['ld']['theta_from'], 'yellow')
for col, lab in (('lime', 'Sentinel-2 FFT direction (Part 2a)'), ('red', 'IBI model direction'),
                 ('yellow', 'ray-tracing direction')):
    ax.plot([], [], color=col, lw=2.5, label=lab)
ax.legend(loc='lower right')
ax.set_title('8 Apr 2026 11:28 UTC swell (Hs 3.1 m, Tp 13.3 s, from 285°)')
plt.tight_layout(); plt.savefig(os.path.join(FIG, 'fig5_apr8_validation.png'), dpi=140); plt.close()


# ==================================== TABLES ==========================================
def conv(o):
    if isinstance(o, dict):
        return {k: conv(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [conv(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    return o


with open(os.path.join(DAT, 'results_2b.json'), 'w') as f:
    json.dump(conv(dict(R, points_lonlat=PTS)), f, indent=1, ensure_ascii=False)

with open(os.path.join(DAT, 'point_estimates_2b.csv'), 'w') as f:
    f.write('point,case,lon,lat,h_m,H0_m,T_s,b0_m,b_m,Ks,Kr,H_m,theta_from_deg,H_over_h,Ursell,E_rel_hd,H_from_E_m\n')
    for r in rows:
        l = r['ld']
        if l is None:
            continue
        f.write(f"\"{r['point']}\",{r['case']},{r['lon']:.3f},{r['lat']:.3f},{l['h']:.1f},{r['H0']:.2f},{r['T']:.2f},"
                f"{l['b0']:.0f},{l['b']:.0f},{l['Ks']:.3f},{l['Kr']:.3f},{l['H']:.2f},{l['theta_from']:.0f},"
                f"{l['H_over_h']:.2f},{l['Ursell']:.1f},{r['E_rel_hd']:.2f},{r['H_from_E']:.2f}\n")

with open(os.path.join(DAT, 'handoff_2b.csv'), 'w') as f:
    f.write('return_period_yr,location,lat_N,lon_E,h_m,Hs_offshore_m,Hs_handcalc_m,Hs_energyflux_m,'
            'Hs_design_m,Hmax_design_m,Tp_s,theta_from_deg_nautical,Ks,Kr_handcalc,Kr_energyflux,Hs_design_over_h\n')
    for r in rows:
        if r['point'] != HANDOFF:
            continue
        l = r['ld']; rp = 1 if r['case'] == '1yr' else 50
        hs = max(l['H'], r['H_from_E'])                    # conservative of the two estimates
        hmax = min(1.86 * hs, 0.78 * l['h'])
        f.write(f"{rp},\"Eastern Douarnenez Bay (open water, 5 km W of Sainte-Anne-la-Palud)\",{r['lat']:.3f},{r['lon']:.3f},"
                f"{l['h']:.1f},{r['H0']:.2f},{l['H']:.2f},{r['H_from_E']:.2f},{hs:.2f},{hmax:.2f},{r['T']:.2f},"
                f"{l['theta_from']:.0f},{l['Ks']:.2f},{l['Kr']:.2f},{np.sqrt(r['E_rel_hd']):.2f},{hs / l['h']:.2f}\n")
print('done')
