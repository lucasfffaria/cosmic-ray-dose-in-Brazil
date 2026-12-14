"""Dose media nacional em funcao da modulacao solar (W) e serie mensal 1951-2026.

O campo geomagnetico (2025), a atmosfera e o solo ficam fixos; so W varia.
"""
import numpy as np
import pandas as pd

import config as c
import solar
from dosecalc import Inputs, evaluate


def main():
    inp = Inputs()
    rc = inp.rc("igrf2025")
    rows = []
    for w in np.arange(0.0, 150.1, 15.0):
        e = evaluate("ICRP116", w, rc, inp.depth, inp.g)
        rows.append(dict(
            W=w,
            effective_area=inp.wmean(e["total"]), effective_pop=inp.wmean(e["total"], inp.pop),
            neutron_area=inp.wmean(e["neutron"]), neutron_pop=inp.wmean(e["neutron"], inp.pop),
            muon_area=inp.wmean(e["muon"]), muon_pop=inp.wmean(e["muon"], inp.pop),
        ))
    curve = pd.DataFrame(rows)
    curve.to_csv(c.TABLES / "national_mean_dose_vs_W.csv", index=False, float_format="%.5f")

    w = solar.daily_w()
    monthly = w.resample("MS").mean().dropna()
    out = pd.DataFrame({"W": monthly})
    for col in curve.columns[1:]:
        out[col] = np.interp(monthly.clip(0, 150).values, curve.W.values, curve[col].values)
    out.index.name = "month"
    out.to_csv(c.TABLES / "national_mean_dose_monthly_1951_2026.csv", float_format="%.4f")
    annual = out.groupby(out.index.year).mean()
    annual.index.name = "year"
    annual.to_csv(c.TABLES / "national_mean_dose_annual_1951_2026.csv", float_format="%.4f")
    print(curve.round(3).to_string(index=False))

    # Ciclo sazonal (normais mensais 1991-2020 de pressao e de agua no solo; W e Rc fixos).
    monthly_normals = c.WORK / "era5_monthly_30s.npz"
    if not monthly_normals.exists():
        print(f"{monthly_normals.name} nao encontrado (gerado por 06_era5.py): ciclo sazonal nao calculado.")
        return
    mon = np.load(monthly_normals)
    tot = np.empty((12, inp.n), dtype=np.float32)
    neu = np.empty((12, inp.n), dtype=np.float32)
    for k in range(12):
        e = evaluate("ICRP116", inp.W["avg"], rc, mon["depth"][k][inp.mask].astype(np.float64),
                     mon["g"][k][inp.mask].astype(np.float64))
        tot[k], neu[k] = e["total"], e["neutron"]
    rng_t = 100 * (tot.max(axis=0) - tot.min(axis=0)) / tot.mean(axis=0)
    rng_n = 100 * (neu.max(axis=0) - neu.min(axis=0)) / neu.mean(axis=0)
    inp.save("seasonal_range_pct_effective", rng_t)
    inp.save("seasonal_range_pct_neutron", rng_n)
    seasonal = pd.DataFrame({
        "month": np.arange(1, 13),
        "effective_area": [inp.wmean(tot[k].astype(np.float64)) for k in range(12)],
        "effective_pop": [inp.wmean(tot[k].astype(np.float64), inp.pop) for k in range(12)],
        "neutron_pop": [inp.wmean(neu[k].astype(np.float64), inp.pop) for k in range(12)],
    })
    seasonal.to_csv(c.TABLES / "national_mean_dose_seasonal_cycle.csv", index=False, float_format="%.4f")
    print(seasonal.round(3).to_string(index=False))
    print(f"amplitude sazonal por celula: total mediana {np.median(rng_t):.2f}% (max {rng_t.max():.2f}%), "
          f"neutrons mediana {np.median(rng_n):.2f}% (max {rng_n.max():.2f}%)")
    print("anos extremos (media populacional, nSv/h):", annual.effective_pop.idxmax(), round(annual.effective_pop.max(), 2),
          "|", annual.effective_pop.idxmin(), round(annual.effective_pop.min(), 2))
    print("dias com W > 150 no registro:", int((w > 150).sum()), "| W < 0:", int((w < 0).sum()))


if __name__ == "__main__":
    main()
