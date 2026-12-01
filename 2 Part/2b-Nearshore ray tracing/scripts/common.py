"""Shared set-up for Part 2b ray tracing (Douarnenez Bay / Iroise Sea).

Bathymetry : GMRT v4 synthesis, downloaded 2026-12-01 from the GMRT GridServer
             (ArcASCII, 'max' resolution 0.000549 deg) and block-averaged 4x4 to
             0.0022 deg (~163 m E-W x 244 m N-S), the same cell size as the course
             demo grid. Land cells are stored as +1.0 m. Before tracing, the water
             depth is smoothed with a 2-cell Gaussian (see smooth_depth).
Solver     : course copy of ocean_wave_tracing.py (Halsne et al., 2023) with one fix:
             the y-gradient of sigma now uses dy instead of dx (line 429).
"""
import os
import numpy as np
from ocean_wave_tracing import Wave_tracing

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
FNAME = os.path.join(ROOT, 'data', 'GMRT_douarnenez_iroise.asc')
FIG = os.path.join(ROOT, 'figures')
DAT = os.path.join(ROOT, 'data')
g = 9.81

# Design conditions from Part I.B (design_conditions.csv)
CASES = {
    '1yr':  dict(Hs=8.81, Tp=13.59, dir_from=273.83),
    '50yr': dict(Hs=12.65, Tp=15.75, dir_from=273.83),
}


def smooth_depth(h, sigma):
    """Normalised Gaussian smoothing of the water depth (land cells untouched).
    Ray theory assumes the depth varies slowly over one wavelength (L ~ 250-300 m
    here); sigma = 2 cells (~330 m E-W, ~490 m N-S) removes sub-wavelength
    bumps that otherwise make the rays chaotic and nt-dependent."""
    import scipy.ndimage as nd
    w = np.isfinite(h) & (h > 0)
    num = nd.gaussian_filter(np.where(w, h, 0.0), sigma)
    den = nd.gaussian_filter(w.astype(float), sigma)
    return np.where(w, num / np.maximum(den, 1e-6), h)


def load_bathy(fname=FNAME, smooth_sigma=2.0):
    with open(fname) as fid:
        ncols = int(fid.readline().split()[1])
        nrows = int(fid.readline().split()[1])
        lonll = float(fid.readline().split()[1])
        latll = float(fid.readline().split()[1])
        dd = float(fid.readline().split()[1])
    dx = dd * 6378.e3 * np.pi / 180 * np.cos(np.pi / 180 * latll)
    dy = dd * 6378.e3 * np.pi / 180
    raw = -np.flipud(np.loadtxt(fname, skiprows=6))     # +depth in water, row 0 = south
    bathy = smooth_depth(raw, smooth_sigma) if smooth_sigma else raw
    return dict(ncols=ncols, nrows=nrows, lonll=lonll, latll=latll, dd=dd,
                dx=dx, dy=dy, bathy=bathy, raw=raw, sigma=smooth_sigma)


def xy2lonlat(B, x, y):
    return B['lonll'] + B['dd'] * (np.asarray(x) / B['dx'] + 0.5), \
           B['latll'] + B['dd'] * (np.asarray(y) / B['dy'] + 0.5)


def lonlat2xy(B, lon, lat):
    return ((lon - B['lonll']) / B['dd'] - 0.5) * B['dx'], \
           ((lat - B['latll']) / B['dd'] - 0.5) * B['dy']


def nautical_from_to_math(dir_from_deg):
    """Nautical 'coming from' (clockwise from N) -> code convention
    (propagation direction, counter-clockwise from E), degrees."""
    return np.mod(270.0 - dir_from_deg, 360.0)


def math_to_nautical_from(theta_rad):
    return np.mod(270.0 - np.degrees(theta_rad), 360.0)


def run(B, period, dir_from, nr, simtime, nt, side='left', ipx=None, ipy=None):
    ang = nautical_from_to_math(dir_from)
    wt = Wave_tracing(U=np.zeros((B['nrows'], B['ncols'])), V=np.zeros((B['nrows'], B['ncols'])),
                      nx=B['ncols'], ny=B['nrows'], nt=nt, T=simtime,
                      dx=B['dx'], dy=B['dy'], nb_wave_rays=nr,
                      domain_X0=0, domain_XN=B['dx'] * (B['ncols'] - 1),
                      domain_Y0=0, domain_YN=B['dy'] * (B['nrows'] - 1),
                      d=B['bathy'].copy())
    theta0 = float(np.pi / 180 * ang)
    if ipx is None:
        wt.set_initial_condition(wave_period=period, theta0=theta0, incoming_wave_side=side)
    else:
        wt.set_initial_condition(wave_period=period, theta0=theta0, ipx=ipx, ipy=ipy)
    wt.solve()
    return wt


def wavenumber(T, h):
    """Linear dispersion omega^2 = g k tanh(kh) (Newton)."""
    w = 2 * np.pi / T
    k = w ** 2 / g / np.sqrt(np.tanh(w ** 2 / g * h))
    for _ in range(50):
        f = g * k * np.tanh(k * h) - w ** 2
        df = g * np.tanh(k * h) + g * k * h / np.cosh(k * h) ** 2
        k = k - f / df
    return k


def cg(T, h):
    k = wavenumber(T, h)
    c = 2 * np.pi / T / k
    return c * 0.5 * (1 + 2 * k * h / np.sinh(2 * k * h)), k


def ray_density(wt, nbx, nby):
    """Vectorised equivalent of Wave_tracing.ray_density: number of distinct rays
    that visit each box (box = nbx x nby grid cells)."""
    ex = wt.x[::nbx]; ey = wt.y[::nby]
    hm = np.zeros((len(ey) - 1, len(ex) - 1))
    for i in range(wt.nb_wave_rays):
        xr, yr = wt.ray_x[i], wt.ray_y[i]
        ok = np.isfinite(xr) & np.isfinite(yr)
        ix = np.searchsorted(ex, xr[ok]) - 1; iy = np.searchsorted(ey, yr[ok]) - 1
        m = (ix >= 0) & (ix < hm.shape[1]) & (iy >= 0) & (iy < hm.shape[0])
        cells = np.unique(iy[m] * hm.shape[1] + ix[m])
        hm.flat[cells] += 1
    xc = 0.5 * (ex[1:] + ex[:-1]); yc = 0.5 * (ey[1:] + ey[:-1])
    return xc, yc, hm
