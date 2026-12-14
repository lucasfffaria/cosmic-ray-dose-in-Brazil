"""Campo geomagnetico (IGRF-14) na superficie: intensidade total, inclinacao e latitude geomagnetica.

Tambem registra a posicao e a intensidade do minimo da Anomalia Magnetica do
Atlantico Sul (AMAS) entre 1900 e 2030 e um recorte regional para os mapas de contexto.
"""
import numpy as np
import pandas as pd

import config as c
import igrf


def main():
    lat, lon = c.lat_centers(), c.lon_centers()
    x, y, z, f = igrf.field(lat, lon, c.EPOCH)
    c.write_tif(c.raster("geomag_total_intensity_nT_2025.tif"), f.astype(np.float32))
    incl = np.rad2deg(np.arctan2(z, np.hypot(x, y)))
    c.write_tif(c.raster("geomag_inclination_deg_2025.tif"), incl.astype(np.float32))
    mlat = igrf.geomagnetic_latitude(lat, lon, c.EPOCH)
    c.write_tif(c.raster("geomag_dipole_latitude_deg_2025.tif"), mlat.astype(np.float32))

    # Recorte regional (Atlantico Sul) para contextualizar a AMAS.
    rlat = np.arange(20.0, -60.01, -0.25)
    rlon = np.arange(-110.0, 30.01, 0.25)
    ctx = {}
    rows = []
    for year in list(range(1900, 2026, 5)) + [2030]:
        fr = igrf.field(rlat, rlon, float(year))[3]
        i, j = np.unravel_index(np.argmin(fr), fr.shape)
        rows.append(dict(year=year, lat_min=rlat[i], lon_min=rlon[j], F_min_nT=fr[i, j],
                         area_below_32000nT_Mkm2=float(((fr < 32000) * np.cos(np.deg2rad(rlat))[:, None]).sum()
                                                       * (0.25 * 111.195) ** 2 / 1e6)))
        if year in (1965, 2025):
            ctx[f"F_{year}"] = fr.astype(np.float32)
    np.savez_compressed(c.WORK / "igrf_context.npz", lat=rlat, lon=rlon, **ctx)
    saa = pd.DataFrame(rows)
    saa.to_csv(c.TABLES / "saa_minimum_1900_2030.csv", index=False, float_format="%.2f")
    print(saa.iloc[[0, 13, 21, 25, 26]].to_string(index=False))

    uf = c.read_tif(c.raster("uf_code.tif")) > 0
    print(f"F no Brasil em {c.EPOCH:.0f}: {f[uf].min():.0f} a {f[uf].max():.0f} nT; "
          f"latitude geomagnetica {mlat[uf].min():.1f} a {mlat[uf].max():.1f} graus")


if __name__ == "__main__":
    main()
