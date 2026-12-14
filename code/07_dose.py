"""Mapas de dose de raios cosmicos ao nivel do solo no Brasil (PARMA 4.19).

Cenario de referencia: Rc do IGRF-14 em 2025 (OTSO), profundidade atmosferica e
agua no solo climatologicas (ERA5-Land 1991-2020) e modulacao solar media dos
ciclos 22-24. Os demais cenarios mudam um insumo de cada vez.
"""
import json

import numpy as np

import config as c
from dosecalc import Inputs, evaluate

ANNUAL = c.HOURS_PER_YEAR * 1e-6  # nSv/h -> mSv/ano


def main():
    inp = Inputs()
    W = inp.W
    rc = inp.rc("igrf2025")
    d, g = inp.depth, inp.g
    summary = {"W": {k: W[k] for k in ("avg", "min", "max", "year_min", "year_max")}, "cells": inp.n}

    def stats(v):
        return dict(mean=inp.wmean(v), min=float(v.min()), max=float(v.max()),
                    p01=float(np.percentile(v, 1)), p50=float(np.median(v)), p99=float(np.percentile(v, 99)))

    # ---------------- cenario de referencia ----------------
    eff = evaluate("ICRP116", W["avg"], rc, d, g)
    air = evaluate("Air-pGy", W["avg"], rc, d, g)
    h10 = evaluate("h10ICRP", W["avg"], rc, d, g)
    inp.save("effective_dose_rate_nSvh", eff["total"])
    inp.save("annual_effective_dose_mSv", eff["total"] * ANNUAL)
    inp.save("absorbed_dose_rate_air_nGyh", air["total"])
    inp.save("ambient_dose_equivalent_rate_nSvh", h10["total"])
    for comp in ("neutron", "muon", "electron", "photon"):
        inp.save(f"effective_dose_rate_{comp}_nSvh", eff[comp])
    inp.save("effective_dose_rate_proton_ions_nSvh", eff["proton"] + eff["ions"])
    inp.save("effective_dose_neutron_fraction_pct", 100 * eff["neutron"] / eff["total"])
    summary["reference"] = {
        "effective_nSvh": stats(eff["total"]), "air_nGyh": stats(air["total"]), "h10_nSvh": stats(h10["total"]),
        "components_effective_mean_nSvh": {k: inp.wmean(v) for k, v in eff.items()},
        "components_air_mean_nGyh": {k: inp.wmean(v) for k, v in air.items()},
        "components_h10_mean_nSvh": {k: inp.wmean(v) for k, v in h10.items()},
    }
    print("referencia: dose efetiva", {k: round(v, 2) for k, v in summary["reference"]["effective_nSvh"].items()})
    print("referencia: dose no ar  ", {k: round(v, 2) for k, v in summary["reference"]["air_nGyh"].items()})

    def pct(new, ref):
        return 100.0 * (new / ref - 1.0)

    def scenario(name, w=W["avg"], rc_=rc, d_=d, g_=g, save_total=False, save_delta=True):
        e = evaluate("ICRP116", w, rc_, d_, g_)
        if save_total:
            inp.save(f"effective_dose_rate_nSvh_{name}", e["total"])
        if save_delta:
            inp.save(f"delta_pct_effective_reference_vs_{name}", pct(eff["total"], e["total"]))
        dt, dn = pct(eff["total"], e["total"]), pct(eff["neutron"], e["neutron"])
        summary.setdefault("scenarios", {})[name] = {
            "effective_mean_nSvh": inp.wmean(e["total"]), "neutron_mean_nSvh": inp.wmean(e["neutron"]),
            "reference_vs_scenario_total_pct": stats(dt), "reference_vs_scenario_neutron_pct": stats(dn),
        }
        print(f"{name:28s} total: ref/cenario {dt.mean():+6.2f}% [{dt.min():+6.2f}, {dt.max():+6.2f}] | "
              f"neutrons {dn.mean():+6.2f}% [{dn.min():+6.2f}, {dn.max():+6.2f}]")
        return e

    # ---------------- ciclo solar ----------------
    e_min = scenario("solar_minimum", w=W["min"], save_total=True, save_delta=False)
    e_max = scenario("solar_maximum", w=W["max"], save_total=True, save_delta=False)
    inp.save("solar_cycle_range_pct_effective", 100 * (e_min["total"] - e_max["total"]) / eff["total"])
    inp.save("solar_cycle_range_pct_neutron", 100 * (e_min["neutron"] - e_max["neutron"]) / eff["neutron"])
    inp.save("solar_cycle_range_nSvh_effective", e_min["total"] - e_max["total"])

    # ---------------- contrafactuais fisicos ----------------
    rc_mean = inp.wmean(rc)
    summary["rc_mean_GV"] = rc_mean
    summary["elevation_mean_m"] = inp.wmean(inp.elev)
    e_alt = scenario("altitude_only", rc_=np.full(inp.n, rc_mean), save_total=True)
    e_geo = scenario("geomagnetism_only", d_=inp.depth_sea_level, save_total=True)
    for comp in ("neutron",):
        inp.save(f"effective_dose_rate_{comp}_nSvh_altitude_only", e_alt[comp])
        inp.save(f"effective_dose_rate_{comp}_nSvh_geomagnetism_only", e_geo[comp])
        inp.save(f"delta_pct_{comp}_reference_vs_altitude_only", pct(eff[comp], e_alt[comp]))

    # ---------------- assinatura da AMAS: campo real x dipolo ----------------
    e_dip = scenario("centred_dipole", rc_=inp.rc("dipole"))
    inp.save("delta_pct_neutron_reference_vs_centred_dipole", pct(eff["neutron"], e_dip["neutron"]))
    a_dip = evaluate("Air-pGy", W["avg"], inp.rc("dipole"), d, g)
    inp.save("delta_pct_air_reference_vs_centred_dipole", pct(air["total"], a_dip["total"]))
    scenario("dipole_quadrupole", rc_=inp.rc("quadrupole"))

    # ---------------- sensibilidades ----------------
    scenario("rc_parma_map", rc_=inp.rc("parma"))
    scenario("ussa1976_atmosphere", d_=inp.depth_ussa)
    scenario("soil_water_0p15", g_=c.G_DEFAULT)
    scenario("dry_soil", g_=0.0, save_delta=False)
    scenario("water_surface", g_=1.0, save_delta=False)

    # ---------------- variacao secular do campo ----------------
    import importlib
    rcr = importlib.import_module("04b_rc_rasters")
    secular = {}
    for year in (1955, 1965, 1975, 1985, 1995, 2005, 2015, 2030):
        rc_y = rcr.otso_to_30s(year, 13, 1)[inp.mask].astype(np.float64)
        e = evaluate("ICRP116", W["avg"], rc_y, d, g)
        secular[year] = {"rc_mean": inp.wmean(rc_y), "effective": inp.wmean(e["total"]),
                         "neutron": inp.wmean(e["neutron"]), "muon": inp.wmean(e["muon"])}
        if year == 1955:
            inp.save("delta_pct_effective_2025_vs_1955", pct(eff["total"], e["total"]))
            inp.save("delta_pct_neutron_2025_vs_1955", pct(eff["neutron"], e["neutron"]))
            inp.save("delta_GV_cutoff_2025_vs_1955", rc - rc_y)
    secular[2025] = {"rc_mean": rc_mean, "effective": inp.wmean(eff["total"]),
                     "neutron": inp.wmean(eff["neutron"]), "muon": inp.wmean(eff["muon"])}
    summary["secular"] = {str(k): v for k, v in sorted(secular.items())}
    for k, v in sorted(secular.items()):
        print(f"  {k}: Rc medio {v['rc_mean']:.2f} GV | efetiva {v['effective']:.2f} | neutrons {v['neutron']:.3f} nSv/h")

    # ---------------- variabilidade dentro da celula (picos de 30 m) ----------------
    emax = c.read_tif(c.raster("elevation_max_m.tif"))[inp.mask].astype(np.float64)
    e_peak = evaluate("ICRP116", W["avg"], rc, inp.depth_at(emax), g)
    inp.save("effective_dose_rate_nSvh_at_cell_max_elevation", e_peak["total"])
    summary["peak_30m"] = stats(e_peak["total"])

    (c.TABLES / "summary_dose.json").write_text(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
