"""Dose recebida pela populacao: medias ponderadas pelo Censo 2022 por pais, UF e municipio."""
import json

import numpy as np
import pandas as pd

import config as c
import legacy
from atmos import ussa76_depth
from dosecalc import Inputs, evaluate

ANNUAL = c.HOURS_PER_YEAR * 1e-6
CAPITALS = {
    1100205: "Porto Velho", 1200401: "Rio Branco", 1302603: "Manaus", 1400100: "Boa Vista",
    1501402: "Belém", 1600303: "Macapá", 1721000: "Palmas", 2111300: "São Luís", 2211001: "Teresina",
    2304400: "Fortaleza", 2408102: "Natal", 2507507: "João Pessoa", 2611606: "Recife", 2704302: "Maceió",
    2800308: "Aracaju", 2927408: "Salvador", 3106200: "Belo Horizonte", 3205309: "Vitória",
    3304557: "Rio de Janeiro", 3550308: "São Paulo", 4106902: "Curitiba", 4205407: "Florianópolis",
    4314902: "Porto Alegre", 5002704: "Campo Grande", 5103403: "Cuiabá", 5208707: "Goiânia",
    5300108: "Brasília",
}


def wquantile(v, w, q):
    order = np.argsort(v)
    cw = np.cumsum(w[order])
    return np.interp(np.asarray(q) * cw[-1], cw, v[order])


def grouped(keys, cols, area, pop):
    """Medias ponderadas por area e por populacao para cada chave (UF ou municipio)."""
    uniq, inv = np.unique(keys, return_inverse=True)
    out = {"key": uniq, "area_km2": np.bincount(inv, area), "population": np.bincount(inv, pop)}
    for name, v in cols.items():
        out[f"{name}_area_mean"] = np.bincount(inv, v * area) / out["area_km2"]
        with np.errstate(invalid="ignore", divide="ignore"):
            out[f"{name}_pop_mean"] = np.bincount(inv, v * pop) / out["population"]
    df = pd.DataFrame(out)
    for name in ("effective_nSvh",):
        v = cols[name]
        df[f"{name}_min"] = pd.Series(v).groupby(inv).min().values
        df[f"{name}_max"] = pd.Series(v).groupby(inv).max().values
    return df


def main():
    inp = Inputs()
    W, rc, pop, area = inp.W, inp.rc("igrf2025"), inp.pop, inp.area
    eff = evaluate("ICRP116", W["avg"], rc, inp.depth, inp.g)
    air = evaluate("Air-pGy", W["avg"], rc, inp.depth, inp.g)
    h10 = evaluate("h10ICRP", W["avg"], rc, inp.depth, inp.g)
    cols = {
        "elevation_m": inp.elev, "cutoff_GV": rc, "depth_gcm2": inp.depth,
        "effective_nSvh": eff["total"], "neutron_nSvh": eff["neutron"], "muon_nSvh": eff["muon"],
        "air_nGyh": air["total"], "h10_nSvh": h10["total"],
    }

    def finish(df):
        df["annual_outdoor_mSv_pop"] = df["effective_nSvh_pop_mean"] * ANNUAL
        df["annual_unscear_occupancy_mSv_pop"] = df["annual_outdoor_mSv_pop"] * legacy.UNSCEAR_OCCUPANCY_FACTOR
        df["neutron_share_pct_pop"] = 100 * df["neutron_nSvh_pop_mean"] / df["effective_nSvh_pop_mean"]
        df["collective_dose_manSv_outdoor"] = df["annual_outdoor_mSv_pop"].fillna(0) * df["population"] / 1000.0
        return df

    # ---------------- UF ----------------
    names = pd.read_csv(c.DATA / "state_names.csv")
    uf = finish(grouped(inp.uf, cols, area, pop)).rename(columns={"key": "CD_UF"})
    uf = names[["CD_UF", "SIGLA_UF", "NM_UF", "NM_REGIAO"]].merge(uf, on="CD_UF").sort_values("effective_nSvh_pop_mean", ascending=False)
    uf.to_csv(c.TABLES / "dose_by_state.csv", index=False, float_format="%.4f", encoding="utf-8-sig")

    # ---------------- municipios ----------------
    mnames = pd.read_csv(c.DATA / "municipality_names.csv")
    mun = finish(grouped(inp.mun, cols, area, pop)).rename(columns={"key": "CD_MUN"})
    mun = mnames[["CD_MUN", "NM_MUN", "SIGLA_UF"]].merge(mun, on="CD_MUN", how="right")
    mun = mun[mun.CD_MUN > 0].sort_values("effective_nSvh_pop_mean", ascending=False)
    mun.to_csv(c.TABLES / "dose_by_municipality.csv", index=False, float_format="%.4f", encoding="utf-8-sig")
    cap = mun[mun.CD_MUN.isin(list(CAPITALS))].copy()
    cap.to_csv(c.TABLES / "dose_state_capitals.csv", index=False, float_format="%.4f", encoding="utf-8-sig")

    # ---------------- Brasil ----------------
    e = eff["total"]
    q = [0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99]
    nat = {
        "population": float(pop.sum()),
        "area_weighted": {"effective_nSvh": inp.wmean(e), "annual_outdoor_mSv": inp.wmean(e) * ANNUAL,
                          "air_nGyh": inp.wmean(air["total"]), "h10_nSvh": inp.wmean(h10["total"]),
                          "elevation_m": inp.wmean(inp.elev), "cutoff_GV": inp.wmean(rc),
                          "quantiles_effective_nSvh": dict(zip(map(str, q), wquantile(e, area, q).tolist()))},
        "population_weighted": {"effective_nSvh": inp.wmean(e, pop), "annual_outdoor_mSv": inp.wmean(e, pop) * ANNUAL,
                                "annual_unscear_occupancy_mSv": inp.wmean(e, pop) * ANNUAL * legacy.UNSCEAR_OCCUPANCY_FACTOR,
                                "air_nGyh": inp.wmean(air["total"], pop), "h10_nSvh": inp.wmean(h10["total"], pop),
                                "elevation_m": inp.wmean(inp.elev, pop), "cutoff_GV": inp.wmean(rc, pop),
                                "components_effective_nSvh": {k: inp.wmean(v, pop) for k, v in eff.items()},
                                "quantiles_effective_nSvh": dict(zip(map(str, q), wquantile(e, pop, q).tolist()))},
        "collective_dose_manSv_per_year_outdoor": float((e * pop).sum() * ANNUAL / 1000.0),
        "population_share_above": {f"{t}_nSvh": float(pop[e > t].sum() / pop.sum()) for t in (35, 40, 45, 50, 60)},
    }

    # ---------------- cenarios alternativos, ponderados pela populacao ----------------
    alt = {}

    def add(name, total):
        alt[name] = {"pop_weighted_nSvh": inp.wmean(total, pop), "pop_weighted_annual_outdoor_mSv": inp.wmean(total, pop) * ANNUAL,
                     "area_weighted_nSvh": inp.wmean(total)}

    add("reference", e)
    add("solar_minimum", evaluate("ICRP116", W["min"], rc, inp.depth, inp.g)["total"])
    add("solar_maximum", evaluate("ICRP116", W["max"], rc, inp.depth, inp.g)["total"])
    add("centred_dipole", evaluate("ICRP116", W["avg"], inp.rc("dipole"), inp.depth, inp.g)["total"])
    add("rc_parma_map", evaluate("ICRP116", W["avg"], inp.rc("parma"), inp.depth, inp.g)["total"])
    add("ussa1976_atmosphere", evaluate("ICRP116", W["avg"], rc, inp.depth_ussa, inp.g)["total"])
    add("soil_water_0p15", evaluate("ICRP116", W["avg"], rc, inp.depth, c.G_DEFAULT)["total"])
    add("sea_level_everywhere", evaluate("ICRP116", W["avg"], rc, inp.depth_sea_level, inp.g)["total"])
    add("uniform_cutoff", evaluate("ICRP116", W["avg"], np.full(inp.n, inp.wmean(rc)), inp.depth, inp.g)["total"])
    # Configuracao de Sato (2016): GTOPO30, atmosfera padrao, mapa de Rc do PARMA, W = 50, agua = 0,20.
    gt = c.read_tif(c.raster("elevation_gtopo30_m.tif"))[inp.mask].astype(np.float64)
    gt = np.where(np.isfinite(gt), gt, 0.0)
    sato = evaluate("ICRP116", 50.0, inp.rc("parma"), ussa76_depth(gt), 0.20)["total"]
    add("sato2016_configuration", sato)
    sato_glo = evaluate("ICRP116", 50.0, inp.rc("parma"), inp.depth_ussa, 0.20)["total"]
    add("sato2016_configuration_with_glo30", sato_glo)
    ion, neu = legacy.unscear2000(inp.lat, inp.elev)
    add("unscear2000_analytical", ion + neu)
    nat["alternative_scenarios"] = alt
    nat["unscear2000_pop_weighted_with_occupancy_mSv"] = alt["unscear2000_analytical"]["pop_weighted_annual_outdoor_mSv"] * legacy.UNSCEAR_OCCUPANCY_FACTOR
    bolt = legacy.boltneva(inp.lat, inp.elev)
    nat["boltneva_usgs_air_nGyh"] = {"area_weighted": inp.wmean(bolt), "pop_weighted": inp.wmean(bolt, pop),
                                     "min": float(bolt.min()), "max": float(bolt.max())}
    inp.save("legacy_unscear2000_effective_dose_rate_nSvh", ion + neu)
    inp.save("legacy_boltneva_usgs_air_dose_rate_nGyh", bolt)
    inp.save("delta_pct_effective_reference_vs_unscear2000", 100 * (e / (ion + neu) - 1))
    inp.save("delta_pct_air_reference_vs_boltneva", 100 * (air["total"] / bolt - 1))
    (c.TABLES / "summary_population.json").write_text(json.dumps(nat, indent=1))

    pw, aw = nat["population_weighted"], nat["area_weighted"]
    print(f"Brasil, media por area:      {aw['effective_nSvh']:.2f} nSv/h = {aw['annual_outdoor_mSv']:.3f} mSv/ano")
    print(f"Brasil, media por populacao: {pw['effective_nSvh']:.2f} nSv/h = {pw['annual_outdoor_mSv']:.3f} mSv/ano "
          f"(com ocupacao UNSCEAR: {pw['annual_unscear_occupancy_mSv']:.3f})")
    print(f"dose coletiva ao ar livre: {nat['collective_dose_manSv_per_year_outdoor']:,.0f} homem-Sv/ano")
    print("quantis populacionais (nSv/h):", {k: round(v, 1) for k, v in pw["quantiles_effective_nSvh"].items()})
    print("parcela da populacao acima de:", {k: f"{100 * v:.1f}%" for k, v in nat["population_share_above"].items()})
    for k, v in alt.items():
        print(f"  {k:36s} pop {v['pop_weighted_nSvh']:.2f} nSv/h ({v['pop_weighted_annual_outdoor_mSv']:.3f} mSv/ano) | area {v['area_weighted_nSvh']:.2f}")
    print("Boltneva/USGS (nGy/h):", {k: round(v, 1) for k, v in nat["boltneva_usgs_air_nGyh"].items()})
    show = ["SIGLA_UF", "population", "elevation_m_pop_mean", "cutoff_GV_pop_mean", "effective_nSvh_area_mean",
            "effective_nSvh_pop_mean", "annual_outdoor_mSv_pop", "effective_nSvh_max"]
    print(uf[show].round(3).to_string(index=False))
    print(cap[["NM_MUN", "population", "elevation_m_pop_mean", "effective_nSvh_pop_mean", "annual_outdoor_mSv_pop"]]
          .round(3).to_string(index=False))
    print("municipios com maior dose ponderada pela populacao:")
    print(mun[["NM_MUN", "SIGLA_UF", "population", "elevation_m_pop_mean", "effective_nSvh_pop_mean"]].head(8).round(2).to_string(index=False))


if __name__ == "__main__":
    main()
