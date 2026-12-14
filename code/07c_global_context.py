"""Dose efetiva ao nivel do mar no mundo inteiro (campo de 2025) e perfis ao longo de 15 e 25 graus sul.

Usa a grade global de 3 graus de rigidez de corte (04c_cutoff_global.py), profundidade de
1033,2 g/cm2, fracao de agua de 0,20 e a modulacao solar media. Compara o setor de longitudes
do Brasil com o restante de cada paralelo.

Saidas: results/global_sea_level_dose_3deg.csv e results/summary_global_profiles.json.
"""
import json

import numpy as np
import pandas as pd
from scipy.interpolate import RectBivariateSpline

import config as c
import parma
import solar

SEA_LEVEL_DEPTH = 1033.2   # g/cm2
SOIL_WATER = 0.20
BRAZIL_LON = (-74.0, -34.8)
PARALLELS = (-15, -25)


def sea_level_dose():
    """Grade global: lat, lon, Rc, dose efetiva total e de neutrons (nSv/h)."""
    df = pd.read_csv(c.RC_DIR / "rc_otso_2025_global_3deg.csv")
    g = df.pivot(index="lat", columns="lon", values="rc").sort_index().sort_index(axis=1)
    lat, lon, rcg = g.index.values, g.columns.values, np.clip(g.values, 0, 20)
    eff = parma.dose("ICRP116", solar.scenarios()["avg"], rcg, np.full_like(rcg, SEA_LEVEL_DEPTH), SOIL_WATER)
    return lat, lon, rcg, sum(eff.values()), eff["neutron"]


def profiles(lat, lon, rcg, tot, neu):
    spl_t = RectBivariateSpline(lat, lon, tot, kx=1, ky=1)
    spl_n = RectBivariateSpline(lat, lon, neu, kx=1, ky=1)
    spl_r = RectBivariateSpline(lat, lon, rcg, kx=1, ky=1)
    xs = np.arange(-180, 180.1, 1.0)
    out = {}
    for la in PARALLELS:
        prof = spl_t(la, xs).ravel()
        inside = (xs >= BRAZIL_LON[0]) & (xs <= BRAZIL_LON[1])
        out[str(la)] = {"brazil_sector_mean": float(prof[inside].mean()), "rest_of_parallel_mean": float(prof[~inside].mean()),
                        "parallel_min": float(prof.min()), "parallel_max": float(prof.max()),
                        "lon_of_max": float(xs[prof.argmax()]),
                        "neutron_brazil_sector": float(spl_n(la, xs).ravel()[inside].mean()),
                        "neutron_rest": float(spl_n(la, xs).ravel()[~inside].mean()),
                        "rc_brazil_sector": float(spl_r(la, xs).ravel()[inside].mean()),
                        "rc_rest": float(spl_r(la, xs).ravel()[~inside].mean())}
    return out


def main():
    lat, lon, rcg, tot, neu = sea_level_dose()
    la, lo = np.meshgrid(lat, lon, indexing="ij")
    pd.DataFrame({"lat": la.ravel(), "lon": lo.ravel(), "cutoff_GV": rcg.ravel(),
                  "effective_nSvh": tot.ravel(), "neutron_nSvh": neu.ravel()}).to_csv(
        c.TABLES / "global_sea_level_dose_3deg.csv", index=False, float_format="%.4f")
    out = profiles(lat, lon, rcg, tot, neu)
    (c.TABLES / "summary_global_profiles.json").write_text(json.dumps(out, indent=1))
    print(out)


if __name__ == "__main__":
    main()
