"""Estatisticas citadas no texto do artigo que nao constam das demais tabelas de resultados.

Sao calculadas dos rasters e das tabelas ja produzidos pelo pipeline: faixas e percentis dos
insumos e das componentes, extremos dos mapas de diferenca, dose ao nivel do mar nos pontos de
menor campo e de menor rigidez de corte, e a comparacao com Rochedo et al. (2013) no mesmo
recorte de municipios (mais de 100 mil habitantes).

Saida: results/summary_text_statistics.json.
"""
import json

import numpy as np

import config as c
import legacy

ANNUAL = c.HOURS_PER_YEAR * 1e-6  # nSv/h -> mSv/ano


def main():
    uf_mask = c.read_tif(c.raster("uf_code")) > 0

    def inside(name):
        a = c.read_tif(c.raster(name))
        return a[uf_mask & np.isfinite(a)].astype(np.float64)

    def span(v):
        return {"min": float(v.min()), "max": float(v.max())}

    out = {}
    out["field_intensity_uT"] = span(inside("geomag_total_intensity_nT_2025") / 1000.0)
    depth = inside("atmospheric_depth_gcm2_era5land_1991_2020")
    ddiff = depth - inside("atmospheric_depth_gcm2_ussa1976")
    out["atmospheric_depth_gcm2"] = span(depth)
    out["depth_era5land_minus_ussa1976_gcm2"] = {"p01": float(np.percentile(ddiff, 1)), "p99": float(np.percentile(ddiff, 99))}
    soil = inside("soil_water_mass_fraction_era5land_1991_2020")
    out["soil_water_mass_fraction"] = {"p01": float(np.percentile(soil, 1)), "p50": float(np.median(soil)),
                                       "p99": float(np.percentile(soil, 99))}
    gt, glo = c.read_tif(c.raster("elevation_gtopo30_m")), c.read_tif(c.raster("elevation_mean_m"))
    ok = uf_mask & np.isfinite(gt) & np.isfinite(glo)
    gdiff = (gt[ok] - glo[ok]).astype(np.float64)
    out["gtopo30_minus_glo30_m"] = {"mean": float(gdiff.mean()), "sd": float(gdiff.std())}

    # ---------- componentes ----------
    neu, mu, tot = (inside(f"effective_dose_rate_{k}nSvh") for k in ("neutron_", "muon_", ""))
    nshare, mshare = inside("effective_dose_neutron_fraction_pct"), 100 * mu / tot
    out["neutron_nSvh"], out["muon_nSvh"] = span(neu), span(mu)
    out["neutron_share_pct"] = {**span(nshare), "p01": float(np.percentile(nshare, 1)), "p99": float(np.percentile(nshare, 99))}
    out["muon_share_pct"] = span(mshare)

    # ---------- dose absorvida no ar: parcela do territorio abaixo de 31 e acima de 36 nGy/h ----------
    air_full = c.read_tif(c.raster("absorbed_dose_rate_air_nGyh"))
    ok_air = uf_mask & np.isfinite(air_full)
    w_area = (c.cell_area_km2()[:, None] * np.ones((1, c.NX)))[ok_air]
    air_v = air_full[ok_air]
    out["air_dose_area_share_pct"] = {"below_31_nGyh": float(100 * w_area[air_v < 31].sum() / w_area.sum()),
                                      "above_36_nGyh": float(100 * w_area[air_v > 36].sum() / w_area.sum())}

    # ---------- pais inteiro ao nivel do mar ----------
    out["sea_level_everywhere_nSvh"] = span(inside("effective_dose_rate_nSvh_geomagnetism_only"))
    minima = json.loads((c.TABLES / "summary_validation.json").read_text())["minima_in_brazil"]
    sea_level_map = c.read_tif(c.raster("effective_dose_rate_nSvh_geomagnetism_only"))

    def at(point):
        return float(sea_level_map[int((c.LAT_MAX - point["lat"]) / c.RES), int((point["lon"] - c.LON_MIN) / c.RES)])

    out["sea_level_dose_at_minima_nSvh"] = {"at_field_intensity_minimum": at(minima["field_intensity"]),
                                            "at_cutoff_minimum": at(minima["cutoff"])}

    # ---------- variacao no tempo e mapas de diferenca ----------
    out["solar_cycle_range_pct"] = {"effective": span(inside("solar_cycle_range_pct_effective")),
                                    "neutron": span(inside("solar_cycle_range_pct_neutron"))}
    out["seasonal_range_pct_median"] = {"effective": float(np.median(inside("seasonal_range_pct_effective"))),
                                        "neutron": float(np.median(inside("seasonal_range_pct_neutron")))}
    out["secular_2025_vs_1955"] = {"effective_pct_max": float(inside("delta_pct_effective_2025_vs_1955").max()),
                                   "cutoff_GV_min": float(inside("delta_GV_cutoff_2025_vs_1955").min())}
    out["reference_vs_unscear2000_pct"] = span(inside("delta_pct_effective_reference_vs_unscear2000"))
    out["reference_vs_boltneva_pct"] = span(inside("delta_pct_air_reference_vs_boltneva"))

    # ---------- mesmo recorte de Rochedo et al. (2013): municipios com mais de 100 mil habitantes ----------
    eff_full = c.read_tif(c.raster("effective_dose_rate_nSvh"))
    ok_e = uf_mask & np.isfinite(eff_full)
    mun_c = c.read_tif(c.raster("municipality_code"))[ok_e]
    pop_c = c.read_tif(c.raster("population_census2022"))[ok_e].astype(np.float64)
    elev_c = glo[ok_e].astype(np.float64)
    lat_c = c.lat_centers()[np.nonzero(ok_e)[0]]
    codes, inv = np.unique(mun_c, return_inverse=True)
    big_mun = (np.bincount(inv, pop_c) > 100000) & (codes > 0)
    big = big_mun[inv]
    ion, neu_u = legacy.unscear2000(lat_c, elev_c)
    # mesma relacao com o coeficiente da primeira exponencial como impresso em Rochedo et al. (2013)
    band = np.clip(np.digitize(np.abs(lat_c), legacy._LAT_EDGES) - 1, 0, len(legacy._IONIZING) - 1)
    z_km = np.clip(elev_c, 0.0, None) / 1000.0
    ion_printed = legacy._IONIZING[band] * (0.21 * np.exp(-0.1649 * z_km) + 0.79 * np.exp(0.4528 * z_km))

    def big_mean(x):
        return float((x[big] * pop_c[big]).sum() / pop_c[big].sum() * ANNUAL)

    out["municipalities_above_100k"] = {
        "count": int(big_mun.sum()), "population_share_pct": float(100 * pop_c[big].sum() / pop_c.sum()),
        "annual_outdoor_mSv_this_work": big_mean(eff_full[ok_e].astype(np.float64)),
        "annual_outdoor_mSv_unscear2000": big_mean(ion + neu_u),
        "annual_outdoor_mSv_unscear2000_printed_coefficient": big_mean(ion_printed + neu_u),
    }
    (c.TABLES / "summary_text_statistics.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
