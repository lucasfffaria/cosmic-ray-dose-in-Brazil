"""Verificacoes e comparacoes com resultados independentes.

1. Fluxo de neutrons medido no Brasil em 2009 (Federico et al., 2010, Tabelas 1 e 2).
2. Dose efetiva ponderada pela populacao do Brasil em Sato (2016), Arquivo Suplementar S1.
3. Rigidez de corte: OTSO (este trabalho) x mapa MAGNETOCOSMICS embutido no PARMA.
"""
import json
import subprocess

import numpy as np
import pandas as pd

import config as c
import solar
from atmos import pressure_ratio, ussa76_depth
from dosecalc import Inputs, evaluate

SCRATCH = c.WORK / "parma_check"
EXE = c.PARMA_BUILD / "parma_main.exe"
ANNUAL = c.HOURS_PER_YEAR * 1e-6

# local, lat, lon, altitude (m), fluxo medido e incerteza (1e-2 n/cm2/s), EXPACS 2.15 com agua 0,10/0,15/0,20, Rc usado (GV)
FEDERICO = [
    ("Ilhabela (SP)", -23.85, -45.42, 20, 2.95, 0.11, (1.06, 0.96, 0.89), 9.7),
    ("Sao Jose dos Campos (SP)", -23.15, -45.51, 680, 3.53, 0.08, (1.83, 1.65, 1.54), 9.9),
    ("Pico dos Dias, Itajuba (MG)", -22.50, -45.50, 1840, 4.52, 0.24, (4.38, 3.95, 3.68), 10.0),
    ("Itatiaia (RJ)", -22.20, -44.40, 2400, 6.39, 0.15, (6.42, 5.79, 5.39), 10.0),
]
# Sato (2016), Arquivo Suplementar S1, Brasil, antes da blindagem por edificacoes (mSv/ano)
SATO_BRAZIL = {"neutron": 0.057775, "proton": 0.013162, "muon": 0.20514, "electron": 0.028044,
               "photon": 0.025516, "total": 0.32964, "min": 0.2665, "max": 0.8048}


def prepare_scratch():
    """Copia de trabalho do PARMA, para nao sobrescrever as saidas de exemplo distribuidas."""
    import shutil
    for d in ("Condition", "dcc", "input"):
        if not (SCRATCH / d).exists():
            shutil.copytree(c.PARMA_DIR / d, SCRATCH / d)
    for d in ("DoseOut", "SpecOut", "AngOut"):
        (SCRATCH / d).mkdir(parents=True, exist_ok=True)


def neutron_flux(conditions):
    """Fluxo integrado de neutrons (n/cm2/s) do PARMA original para cada (W, Rc, d, g)."""
    prepare_scratch()
    (SCRATCH / "Condition" / "Ang-EnergyDep.inp").write_text(
        "1 0\n" + "\n".join(" ".join(f"{v:.6f}" for v in cond) for cond in conditions) + "\n")
    subprocess.run([str(EXE)], cwd=SCRATCH, check=True, stdout=subprocess.DEVNULL)
    dcc = np.loadtxt(c.PARMA_DIR / "dcc" / "ICRP116.inp", skiprows=2)
    ewid = dcc[:140, 1]
    out, block = [], []
    for line in (SCRATCH / "SpecOut" / "Ang-EnergyDep.out").read_text().splitlines():
        if "New condition" in line:
            block = []
        p = line.split()
        if len(p) == 35:
            try:
                block.append(float(p[1]))
            except ValueError:
                continue
            if len(block) == 140:
                out.append(float(np.sum(np.array(block) * ewid)))
    assert len(out) == len(conditions), (len(out), len(conditions))
    return out


def main():
    inp = Inputs()
    res = {}

    # ---------- 1. Federico et al. (2010) ----------
    w2009 = float(solar.scenarios()["annual"].loc[2009])
    ep = np.load(c.WORK / "rc_epochs_5arcmin.npz")
    d_sl = c.read_tif(c.raster("atmospheric_depth_sea_level_gcm2_era5land_1991_2020.tif"))
    gw = c.read_tif(c.raster("soil_water_mass_fraction_era5land_1991_2020.tif"))
    rows, conds = [], []
    for name, lat, lon, alt, meas, unc, expacs, rc_paper in FEDERICO:
        r, k = int((c.LAT_MAX - lat) / c.RES), int((lon - c.LON_MIN) / c.RES)
        rc09 = 0.6 * ep["2005"][r // 10, k // 10] + 0.4 * ep["2015"][r // 10, k // 10]
        depth = float(d_sl[r, k] * pressure_ratio(alt, 0.0, lat))
        rows.append(dict(site=name, lat=lat, lon=lon, altitude_m=alt, rc_paper_GV=rc_paper, rc_otso_2009_GV=float(rc09),
                         depth_gcm2=depth, depth_ussa76_gcm2=float(ussa76_depth(alt)), soil_water_era5=float(gw[r, k]),
                         measured_flux=meas * 1e-2, measured_unc=unc * 1e-2, expacs215_g015=expacs[1] * 1e-2))
        for g in (0.10, 0.15, 0.20, float(gw[r, k])):
            conds.append((w2009, float(rc09), depth, g))
    flux = np.array(neutron_flux(conds)).reshape(len(FEDERICO), 4)
    for i, row in enumerate(rows):
        row.update(parma419_g010=flux[i, 0], parma419_g015=flux[i, 1], parma419_g020=flux[i, 2], parma419_g_era5=flux[i, 3])
        row["parma419_over_measured"] = flux[i, 1] / row["measured_flux"]
        row["parma419_over_expacs215"] = flux[i, 1] / row["expacs215_g015"]
    fed = pd.DataFrame(rows)
    fed.to_csv(c.TABLES / "validation_federico2010_neutron_flux.csv", index=False, float_format="%.5g")
    print(f"Federico et al. (2010): W medio de 2009 = {w2009:.1f}")
    print(fed[["site", "altitude_m", "rc_paper_GV", "rc_otso_2009_GV", "depth_gcm2", "measured_flux", "expacs215_g015",
               "parma419_g015", "parma419_over_measured", "parma419_over_expacs215"]].round(4).to_string(index=False))
    # razao entre altitudes (independente da calibracao absoluta)
    res["federico_altitude_ratio_2400_over_680"] = {
        "measured": 6.39 / 3.53, "parma419": float(flux[3, 1] / flux[1, 1]), "long_counter": 0.1580 / 0.0501}
    print("razao 2400 m / 680 m:", {k: round(v, 2) for k, v in res["federico_altitude_ratio_2400_over_680"].items()})

    # ---------- 2. Sato (2016), Brasil ----------
    pop = inp.pop
    gt = c.read_tif(c.raster("elevation_gtopo30_m.tif"))[inp.mask].astype(np.float64)
    gt = np.where(np.isfinite(gt), gt, 0.0)
    configs = {
        "Sato (2016) configuration, this work": evaluate("ICRP116", 50.0, inp.rc("parma"), ussa76_depth(gt), 0.20),
        "Reference, this work": evaluate("ICRP116", inp.W["avg"], inp.rc("igrf2025"), inp.depth, inp.g),
    }
    table = {"Sato (2016), Supplementary File S1": SATO_BRAZIL}
    for name, e in configs.items():
        t = {k: inp.wmean(e[k], pop) * ANNUAL for k in ("neutron", "muon", "photon")}
        t["proton"] = inp.wmean(e["proton"] + e["ions"], pop) * ANNUAL
        t["electron"] = inp.wmean(e["electron"], pop) * ANNUAL
        t["total"] = inp.wmean(e["total"], pop) * ANNUAL
        populated = e["total"][pop > 0]
        t["min"], t["max"] = float(populated.min()) * ANNUAL, float(populated.max()) * ANNUAL
        table[name] = t
    sato = pd.DataFrame(table).T[["neutron", "proton", "muon", "electron", "photon", "total", "min", "max"]]
    sato.to_csv(c.TABLES / "validation_sato2016_brazil.csv", float_format="%.4f")
    print("\nDose efetiva anual ponderada pela populacao, Brasil (mSv/ano, sem blindagem):")
    print(sato.round(4).to_string())
    res["sato2016_total_ratio"] = float(sato.iloc[1]["total"] / sato.iloc[0]["total"])

    # ---------- 3. Rigidez de corte ----------
    uf = inp.mask[::10, ::10]
    pm = c.read_tif(c.raster("cutoff_rigidity_GV_parma_magnetocosmics.tif"))[::10, ::10][uf]
    res["cutoff_otso_minus_parma_GV"] = {
        y: {"mean": float((ep[y][uf] - pm).mean()), "rms": float(np.sqrt(((ep[y][uf] - pm) ** 2).mean()))}
        for y in ("1995", "2005", "2015", "2025")}
    print("\nOTSO menos mapa do PARMA (GV):", {k: (round(v["mean"], 3), round(v["rms"], 3)) for k, v in res["cutoff_otso_minus_parma_GV"].items()})

    # ---------- 4. padrao espacial do efeito nao dipolar x intensidade do campo ----------
    f_tot = c.read_tif(c.raster("geomag_total_intensity_nT_2025.tif"))[inp.mask].astype(np.float64)
    d_dip = c.read_tif(c.raster("delta_pct_effective_reference_vs_centred_dipole.tif"))[inp.mask].astype(np.float64)
    rc = inp.rc("igrf2025")
    res["correlations"] = {
        "nondipole_enhancement_vs_field_intensity": float(np.corrcoef(d_dip, f_tot)[0, 1]),
        "nondipole_enhancement_vs_latitude": float(np.corrcoef(d_dip, inp.lat)[0, 1]),
        "cutoff_vs_field_intensity": float(np.corrcoef(rc, f_tot)[0, 1]),
        "cutoff_vs_elevation": float(np.corrcoef(rc, inp.elev)[0, 1]),
        "cutoff_vs_elevation_population_weighted": float(np.cov(rc, inp.elev, aweights=pop)[0, 1]
                                                         / np.sqrt(np.cov(rc, aweights=pop) * np.cov(inp.elev, aweights=pop))),
    }
    i_f, i_rc = int(np.argmin(f_tot)), int(np.argmin(rc))
    res["minima_in_brazil"] = {
        "field_intensity": {"nT": float(f_tot[i_f]), "lat": float(inp.lat[i_f]), "lon": float(inp.lon[i_f]),
                            "rc_there_GV": float(rc[i_f])},
        "cutoff": {"GV": float(rc[i_rc]), "lat": float(inp.lat[i_rc]), "lon": float(inp.lon[i_rc]),
                   "field_there_nT": float(f_tot[i_rc])}}
    print("correlacoes:", {k: round(v, 3) for k, v in res["correlations"].items()})
    print("minimos no Brasil:", res["minima_in_brazil"])
    (c.TABLES / "summary_validation.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
