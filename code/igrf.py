"""Sintese do campo geomagnetico a partir dos coeficientes oficiais do IGRF-14."""
from functools import lru_cache

import numpy as np

import config as c

COEFF_FILE = c.BASE / "08_IGRF14" / "igrf14coeffs.txt"
A_REF = 6371.2  # km, raio de referencia do IGRF
WGS_A, WGS_B = 6378.137, 6356.7523142
NMAX = 13


@lru_cache(maxsize=1)
def _load():
    epochs, rows = None, []
    for line in COEFF_FILE.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        p = line.split()
        if p[0] == "g/h":
            epochs = [float(x) for x in p[3:-1]]
        elif p[0] in ("g", "h"):
            rows.append((p[0], int(p[1]), int(p[2]), [float(x) for x in p[3:]]))
    return np.array(epochs), rows


def coefficients(year):
    """g[n, m] e h[n, m] (nT) interpolados linearmente; apos 2025 usa a variacao secular."""
    epochs, rows = _load()
    g = np.zeros((NMAX + 1, NMAX + 1))
    h = np.zeros((NMAX + 1, NMAX + 1))
    if not (epochs[0] <= year <= epochs[-1] + 5):
        raise ValueError(f"ano {year} fora do IGRF-14")
    for kind, n, m, vals in rows:
        main, sv = np.array(vals[:-1]), vals[-1]
        if year >= epochs[-1]:
            v = main[-1] + sv * (year - epochs[-1])
        else:
            v = np.interp(year, epochs, main)
        (g if kind == "g" else h)[n, m] = v
    return g, h


def field(lat, lon, year, alt_km=0.0, nmax=NMAX):
    """Componentes norte (X), leste (Y), vertical para baixo (Z) e intensidade F, em nT.

    lat e lon sao vetores 1-D (graus, latitude geodesica); a saida tem formato (len(lat), len(lon)).
    """
    g, h = coefficients(year)
    lat = np.atleast_1d(np.asarray(lat, dtype=np.float64))
    lon = np.atleast_1d(np.asarray(lon, dtype=np.float64))
    colat = np.deg2rad(90.0 - lat)
    ct, st = np.cos(colat), np.sin(colat)

    # geodesica -> geocentrica (mesmo procedimento do igrf14syn oficial)
    a2, b2 = WGS_A ** 2, WGS_B ** 2
    one, two = a2 * st * st, b2 * ct * ct
    three = one + two
    rho = np.sqrt(three)
    r = np.sqrt(alt_km * (alt_km + 2 * rho) + (a2 * one + b2 * two) / three)
    cd = (alt_km + rho) / r
    sd = (a2 - b2) / rho * ct * st / r
    ct, st = ct * cd - st * sd, st * cd + ct * sd

    P = np.zeros((nmax + 1, nmax + 1, lat.size))
    dP = np.zeros_like(P)
    P[0, 0] = 1.0
    for m in range(nmax + 1):
        if m == 1:
            P[1, 1] = st
        elif m > 1:
            P[m, m] = np.sqrt((2 * m - 1) / (2 * m)) * st * P[m - 1, m - 1]
        for n in range(m + 1, nmax + 1):
            prev2 = P[n - 2, m] if n - 2 >= m else 0.0
            P[n, m] = ((2 * n - 1) * ct * P[n - 1, m] - np.sqrt((n - 1) ** 2 - m * m) * prev2) / np.sqrt(n * n - m * m)
    for n in range(1, nmax + 1):
        for m in range(n + 1):
            prev = P[n - 1, m] if n - 1 >= m else 0.0
            dP[n, m] = (n * ct * P[n, m] - np.sqrt(n * n - m * m) * prev) / st

    lam = np.deg2rad(lon)
    br = np.zeros((lat.size, lon.size))
    bt = np.zeros_like(br)
    bp = np.zeros_like(br)
    ratio = A_REF / r
    for n in range(1, nmax + 1):
        rn = ratio ** (n + 2)
        for m in range(n + 1):
            cm, sm = np.cos(m * lam), np.sin(m * lam)
            gc = g[n, m] * cm + h[n, m] * sm
            br += np.outer((n + 1) * rn * P[n, m], gc)
            bt -= np.outer(rn * dP[n, m], gc)
            if m:
                bp += np.outer(rn * m * P[n, m] / st, g[n, m] * sm - h[n, m] * cm)
    x_c, y, z_c = -bt, bp, -br
    x = x_c * cd[:, None] + z_c * sd[:, None]
    z = z_c * cd[:, None] - x_c * sd[:, None]
    return x, y, z, np.sqrt(x * x + y * y + z * z)


def dipole_pole(year):
    """Latitude e longitude geocentricas do polo norte geomagnetico (dipolo centrado) e B0 (nT)."""
    g, h = coefficients(year)
    g10, g11, h11 = g[1, 0], g[1, 1], h[1, 1]
    b0 = np.sqrt(g10 ** 2 + g11 ** 2 + h11 ** 2)
    return np.rad2deg(np.arcsin(-g10 / b0)), np.rad2deg(np.arctan2(-h11, -g11)), b0


def geomagnetic_latitude(lat, lon, year):
    """Latitude no sistema do dipolo centrado (graus); lat/lon 1-D -> matriz."""
    plat, plon, _ = dipole_pole(year)
    lat_c = np.arctan((WGS_B / WGS_A) ** 2 * np.tan(np.deg2rad(np.asarray(lat, dtype=np.float64))))
    la = lat_c[:, None]
    lo = np.deg2rad(np.asarray(lon, dtype=np.float64))[None, :]
    p_la, p_lo = np.deg2rad(plat), np.deg2rad(plon)
    s = np.sin(la) * np.sin(p_la) + np.cos(la) * np.cos(p_la) * np.cos(lo - p_lo)
    return np.rad2deg(np.arcsin(s))
