"""Profundidade atmosferica e fracao de agua no solo a partir do ERA5-Land (normal 1991-2020).

A pressao de superficie do ERA5-Land (0,1 grau) e reduzida ao nivel do mar com a
orografia do proprio modelo, suavizada, interpolada para a grade de 30" e
recolocada na elevacao do GLO-30. A profundidade segue a convencao do PARMA:
d = p / g0.

Tambem calcula a profundidade pela Atmosfera Padrao dos EUA de 1976 (tabela do
PARMA), usada como cenario de comparacao.
"""
import zipfile

import netCDF4
import numpy as np
from scipy import ndimage
from scipy.interpolate import RegularGridInterpolator

import config as c
from atmos import pressure_ratio, ussa76_depth

ERA = c.WORK / "era5"
NC = ERA / "data_stream-moda.nc"
GEO = ERA / "geo_1279l4_0.1x0.1.grib2_v4_unpack.nc"
GEO_URL = ("https://confluence.ecmwf.int/download/attachments/140385202/"
           "geo_1279l4_0.1x0.1.grib2_v4_unpack.nc")
Y0, Y1 = 1991, 2020
SOIL_BULK_DENSITY = 1.4  # g/cm3 (seco)
P0_SIGMA_CELLS = 10      # suavizacao gaussiana da pressao ao nivel do mar (1 grau)


def fill_nearest(a):
    bad = ~np.isfinite(a)
    if not bad.any():
        return a
    idx = ndimage.distance_transform_edt(bad, return_distances=False, return_indices=True)
    return a[tuple(idx)]


def to_grid(field, lat, lon):
    """Interpolacao bilinear de um campo do ERA5-Land (lat decrescente) para a grade de 30"."""
    f = RegularGridInterpolator((lat[::-1], lon), field[::-1], bounds_error=False, fill_value=None)
    la, lo = np.meshgrid(c.lat_centers(), c.lon_centers(), indexing="ij")
    out = np.empty((c.NY, c.NX), dtype=np.float32)
    for r0 in range(0, c.NY, 400):
        s = slice(r0, r0 + 400)
        out[s] = f(np.column_stack([la[s].ravel(), lo[s].ravel()])).reshape(la[s].shape)
    return out


def water_fraction(theta):
    """Teor volumetrico de agua (m3/m3) -> fracao em massa de agua no solo umido."""
    theta = np.clip(theta, 0.0, None)
    return theta / (SOIL_BULK_DENSITY + theta)


def main():
    if not NC.exists():
        ERA.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(c.BASE / "Climate Data Store.zip") as z:
            z.extract("data_stream-moda.nc", ERA)
    if not GEO.exists():
        import urllib.request
        print("baixando a orografia do ERA5-Land...")
        urllib.request.urlretrieve(GEO_URL, GEO)

    ds = netCDF4.Dataset(NC)
    lat = np.asarray(ds["latitude"][:], dtype=np.float64)
    lon = np.asarray(ds["longitude"][:], dtype=np.float64)
    t = netCDF4.num2date(ds["valid_time"][:], ds["valid_time"].units)
    years = np.array([d.year for d in t])
    months = np.array([d.month for d in t])
    sel = np.where((years >= Y0) & (years <= Y1))[0]
    assert len(sel) == 12 * (Y1 - Y0 + 1), len(sel)
    sp = np.ma.filled(ds["sp"][sel], np.nan).astype(np.float64)
    sw = np.ma.filled(ds["swvl1"][sel], np.nan).astype(np.float64)
    sp_mean, sw_mean = sp.mean(axis=0), sw.mean(axis=0)
    sp_month = np.stack([sp[months[sel] == m].mean(axis=0) for m in range(1, 13)])
    sw_month = np.stack([sw[months[sel] == m].mean(axis=0) for m in range(1, 13)])
    sp_interannual = sp.reshape(-1, 12, *sp.shape[1:]).mean(axis=1).std(axis=0)

    g = netCDF4.Dataset(GEO)
    glat = np.asarray(g["latitude"][:], dtype=np.float64)
    glon = np.asarray(g["longitude"][:], dtype=np.float64)
    ilat = np.array([int(np.argmin(np.abs(glat - v))) for v in lat])
    ilon = np.array([int(np.argmin(np.abs(glon - (v % 360.0)))) for v in lon])
    assert np.abs(glat[ilat] - lat).max() < 1e-3 and np.abs(glon[ilon] - lon % 360.0).max() < 1e-3
    z_era = np.ma.filled(g["z"][0], np.nan)[np.ix_(ilat, ilon)].astype(np.float64) / c.G0

    land = np.isfinite(sp_mean)
    lat2d = np.repeat(lat[:, None], len(lon), axis=1)

    # Verificacao: escala de altura implicita no proprio ERA5-Land (regressao de ln p contra z).
    m = land & (z_era > 50)
    slope = np.polyfit(z_era[m], np.log(sp_mean[m]), 1)[0]
    print(f"ERA5-Land: d(ln p)/dz = {slope * 1e3:.4f} /km (escala de altura {-1 / slope:.0f} m)")

    elev = c.read_tif(c.raster("elevation_mean_m.tif")).astype(np.float64)
    valid = np.isfinite(elev)
    elev_f = np.where(valid, elev, 0.0)
    lat30 = np.repeat(c.lat_centers()[:, None], c.NX, axis=1)
    weight = ndimage.gaussian_filter(land.astype(np.float64), P0_SIGMA_CELLS)

    def sea_level(p_era):
        # A pressao reduzida ao nivel do mar e um campo de grande escala; a suavizacao remove o
        # ruido de relevo (a orografia efetiva de sp no ERA5-Land e mais lisa que a do arquivo).
        p0 = np.where(land, p_era * pressure_ratio(0.0, z_era, lat2d), 0.0)
        p0 = ndimage.gaussian_filter(p0, P0_SIGMA_CELLS) / np.where(weight > 1e-3, weight, np.nan)
        return to_grid(fill_nearest(p0), lat, lon)

    def save(name, arr):
        arr = arr.astype(np.float32)
        arr[~valid] = np.nan
        c.write_tif(c.raster(name), arr)
        return arr

    p0_30 = sea_level(sp_mean)
    ratio = pressure_ratio(elev_f, 0.0, lat30)
    save("atmospheric_depth_sea_level_gcm2_era5land_1991_2020.tif", p0_30 / c.G0 / 10.0)
    depth = save("atmospheric_depth_gcm2_era5land_1991_2020.tif", p0_30 * ratio / c.G0 / 10.0)
    depth_std = save("atmospheric_depth_gcm2_ussa1976.tif", ussa76_depth(elev_f))

    month_depth = np.stack([sea_level(sp_month[k]) * ratio / c.G0 / 10.0 for k in range(12)])
    season = save("atmospheric_depth_seasonal_range_gcm2.tif", month_depth.max(axis=0) - month_depth.min(axis=0))

    gw = save("soil_water_mass_fraction_era5land_1991_2020.tif",
              to_grid(fill_nearest(np.where(land, water_fraction(sw_mean), np.nan)), lat, lon))
    gw_m = np.stack([to_grid(fill_nearest(np.where(land, water_fraction(sw_month[k]), np.nan)), lat, lon)
                     for k in range(12)])
    np.savez_compressed(c.WORK / "era5_monthly_30s.npz", depth=month_depth.astype(np.float32),
                        g=gw_m.astype(np.float32))

    uf = c.read_tif(c.raster("uf_code.tif")) > 0
    dd = depth[uf] - depth_std[uf]
    print(f"profundidade ERA5-Land no Brasil: {np.nanmin(depth[uf]):.1f} a {np.nanmax(depth[uf]):.1f} g/cm2")
    print(f"ERA5-Land menos USSA76: media {np.nanmean(dd):+.2f}, p1 {np.nanpercentile(dd, 1):+.2f}, "
          f"p99 {np.nanpercentile(dd, 99):+.2f} g/cm2")
    print(f"amplitude sazonal da profundidade: mediana {np.nanmedian(season[uf]):.2f}, "
          f"p99 {np.nanpercentile(season[uf], 99):.2f} g/cm2")
    sig = to_grid(fill_nearest(np.where(land, sp_interannual, np.nan)), lat, lon)[uf] / c.G0 / 10.0
    print(f"desvio interanual da profundidade media anual: mediana {np.median(sig):.2f} g/cm2")
    print(f"fracao de agua no solo: p1 {np.nanpercentile(gw[uf], 1):.3f}, mediana {np.nanmedian(gw[uf]):.3f}, "
          f"p99 {np.nanpercentile(gw[uf], 99):.3f}")


if __name__ == "__main__":
    main()
