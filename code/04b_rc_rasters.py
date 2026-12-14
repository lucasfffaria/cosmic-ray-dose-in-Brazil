"""Leva as grades de rigidez de corte (OTSO e PARMA/MAGNETOCOSMICS) para a grade de 30"."""
import numpy as np
import pandas as pd
from scipy.interpolate import RectBivariateSpline, RegularGridInterpolator

import config as c

RC_DIR = c.RC_DIR


def otso_grid(year, degree, step):
    df = pd.read_csv(RC_DIR / f"rc_otso_{year}_n{degree:02d}_{step:g}deg.csv")
    g = df.pivot(index="lat", columns="lon", values="rc").sort_index().sort_index(axis=1)
    if g.isna().any().any():
        raise ValueError(f"grade incompleta: {year} n{degree}")
    return g.index.values, g.columns.values, g.values


def otso_to_30s(year, degree, step):
    """Interpolacao por spline bicubica da grade do OTSO."""
    la, lo, v = otso_grid(year, degree, step)
    spl = RectBivariateSpline(la, lo, v, kx=3, ky=3, s=0)
    return spl(c.lat_centers()[::-1], c.lon_centers())[::-1].astype(np.float32)


def parma_cordata():
    """Mapa mundial de 1 grau do PARMA (MAGNETOCOSMICS): lat (decrescente), lon, Rc."""
    raw = np.loadtxt(c.PARMA_DIR / "input" / "CORdata.inp", skiprows=2)
    lon = raw[:361, 0][::-1]
    lat = raw[::361, 1]
    rc = raw[:, 2].reshape(181, 361)[:, ::-1]
    assert lon[0] == -180 and lat[0] == 90
    return lat, lon, rc


def parma_to_30s():
    """Interpolacao bilinear, como faz o proprio PARMA (getr)."""
    lat, lon, rc = parma_cordata()
    f = RegularGridInterpolator((lat[::-1], lon), rc[::-1])
    out = np.empty((c.NY, c.NX), dtype=np.float32)
    lo = c.lon_centers()
    for i, la in enumerate(c.lat_centers()):
        out[i] = f(np.column_stack([np.full(c.NX, la), lo]))
    return out


def main():
    uf = c.read_tif(c.raster("uf_code.tif")) > 0
    products = {
        "cutoff_rigidity_GV_igrf14_2025": otso_to_30s(2025, 13, 0.5),
        "cutoff_rigidity_GV_centred_dipole_2025": otso_to_30s(2025, 1, 0.5),
        "cutoff_rigidity_GV_dipole_quadrupole_2025": otso_to_30s(2025, 2, 0.5),
        "cutoff_rigidity_GV_parma_magnetocosmics": parma_to_30s(),
    }
    for name, arr in products.items():
        c.write_tif(c.raster(f"{name}.tif"), arr)
        v = arr[uf]
        print(f"{name}: Brasil {v.min():.2f} a {v.max():.2f} GV, media {v.mean():.2f}")

    epochs = {}
    for year in (1955, 1965, 1975, 1985, 1995, 2005, 2015, 2030):
        epochs[str(year)] = otso_to_30s(year, 13, 1)[::10, ::10]
    epochs["2025"] = products["cutoff_rigidity_GV_igrf14_2025"][::10, ::10]
    np.savez_compressed(c.WORK / "rc_epochs_5arcmin.npz", **epochs)

    ref = products["cutoff_rigidity_GV_igrf14_2025"]
    for year in ("1955", "1985", "2005", "2015", "2030"):
        d = (ref[::10, ::10] - epochs[year])[uf[::10, ::10]]
        print(f"Rc 2025 menos {year}: media {d.mean():+.2f} GV (min {d.min():+.2f}, max {d.max():+.2f})")
    d = (ref - products["cutoff_rigidity_GV_parma_magnetocosmics"])[uf]
    print(f"OTSO 2025 menos PARMA: media {d.mean():+.2f} GV (min {d.min():+.2f}, max {d.max():+.2f})")
    # Em qual epoca do IGRF o mapa do PARMA se encaixa melhor?
    pm = products["cutoff_rigidity_GV_parma_magnetocosmics"][::10, ::10][uf[::10, ::10]]
    for year in ("1995", "2005", "2015", "2025"):
        e = epochs[year][uf[::10, ::10]] - pm
        print(f"  OTSO {year} menos PARMA: media {e.mean():+.3f}, rms {np.sqrt((e ** 2).mean()):.3f} GV")


if __name__ == "__main__":
    main()
