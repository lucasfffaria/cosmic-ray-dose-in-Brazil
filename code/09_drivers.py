"""O que controla a variabilidade espacial da dose: altitude, geomagnetismo, atmosfera e solo.

Para cada subconjunto S dos quatro fatores, a dose e recalculada com os fatores de S
nos valores reais e os demais num valor de referencia:
    H  elevacao            -> elevacao media do pais
    R  rigidez de corte    -> Rc medio do pais
    A  atmosfera real      -> Atmosfera Padrao dos EUA de 1976
    G  agua no solo        -> fracao media do pais
A decomposicao de Shapley dessas 16 configuracoes da (i) a parcela da variancia espacial
de ln(dose) atribuida a cada fator e (ii) a contribuicao de cada fator em cada celula.
"""
import itertools
import json
import math

import numpy as np
import pandas as pd

import config as c
from atmos import ussa76_depth
from dosecalc import Inputs, evaluate

FACTORS = ("elevation", "geomagnetic", "atmosphere", "soil_water")
TARGETS = ("effective", "neutron", "muon", "air")


def wvar(x, w):
    m = np.sum(x * w) / np.sum(w)
    return float(np.sum(w * (x - m) ** 2) / np.sum(w))


def wcorr2(x, y, w):
    mx, my = np.sum(x * w) / w.sum(), np.sum(y * w) / w.sum()
    cov = np.sum(w * (x - mx) * (y - my))
    return float(cov ** 2 / (np.sum(w * (x - mx) ** 2) * np.sum(w * (y - my) ** 2)))


def shapley_weights(n):
    return {k: math.factorial(k) * math.factorial(n - k - 1) / math.factorial(n) for k in range(n)}


def main():
    inp = Inputs()
    w_avg = inp.W["avg"]
    rc = inp.rc("igrf2025")
    ref = {"h": inp.wmean(inp.elev), "rc": inp.wmean(rc), "g": inp.wmean(inp.g)}
    print("valores de referencia:", {k: round(v, 3) for k, v in ref.items()})

    subsets = [frozenset(s) for r in range(5) for s in itertools.combinations(range(4), r)]
    lnd = {t: {} for t in TARGETS}
    for s in subsets:
        h = inp.elev if 0 in s else np.full(inp.n, ref["h"])
        depth = inp.depth_at(h) if 2 in s else ussa76_depth(h)
        rc_s = rc if 1 in s else np.full(inp.n, ref["rc"])
        g_s = inp.g if 3 in s else np.full(inp.n, ref["g"])
        e = evaluate("ICRP116", w_avg, rc_s, depth, g_s)
        a = evaluate("Air-pGy", w_avg, rc_s, depth, g_s)
        lnd["effective"][s] = np.log(e["total"]).astype(np.float32)
        lnd["neutron"][s] = np.log(e["neutron"]).astype(np.float32)
        lnd["muon"][s] = np.log(e["muon"]).astype(np.float32)
        lnd["air"][s] = np.log(a["total"]).astype(np.float32)
    full, empty = frozenset(range(4)), frozenset()
    sw = shapley_weights(4)
    weights = {"area": inp.area, "population": inp.pop}
    result = {"reference_values": ref, "variance_shares_pct": {}, "counterfactual_r2": {}}

    # ---------- (i) parcelas da variancia espacial ----------
    for t in TARGETS:
        for wname, w in weights.items():
            v = {s: wvar(lnd[t][s].astype(np.float64), w) for s in subsets}
            phi = np.zeros(4)
            for i in range(4):
                for s in subsets:
                    if i not in s:
                        phi[i] += sw[len(s)] * (v[s | {i}] - v[s])
            shares = 100 * phi / v[full]
            result["variance_shares_pct"][f"{t}|{wname}"] = {
                **dict(zip(FACTORS, shares.round(3).tolist())),
                "sd_ln": float(np.sqrt(v[full])),
                "single_factor_variance_pct": {FACTORS[i]: round(100 * v[frozenset({i})] / v[full], 3) for i in range(4)},
                "two_factor_elev_geomag_variance_pct": round(100 * v[frozenset({0, 1})] / v[full], 3),
            }
            # Decomposicao em dois fatores, com atmosfera e solo sempre nos valores reais:
            # efeitos isolados de altitude e de Rc, termo conjunto (covariancia + interacao) e resto.
            ag, hag, rag = frozenset({2, 3}), frozenset({0, 2, 3}), frozenset({1, 2, 3})
            result.setdefault("two_factor_pct", {})[f"{t}|{wname}"] = {
                "elevation_alone": round(100 * (v[hag] - v[ag]) / v[full], 3),
                "geomagnetic_alone": round(100 * (v[rag] - v[ag]) / v[full], 3),
                "joint_covariance_interaction": round(100 * (v[full] - v[hag] - v[rag] + v[ag]) / v[full], 3),
                "pressure_field_and_soil_water": round(100 * v[ag] / v[full], 3),
                "elevation_shapley": round(100 * 0.5 * ((v[hag] - v[ag]) + (v[full] - v[rag])) / v[full], 3),
                "geomagnetic_shapley": round(100 * 0.5 * ((v[rag] - v[ag]) + (v[full] - v[hag])) / v[full], 3),
            }
            print(f"{t:9s} {wname:10s} sd(ln D) = {np.sqrt(v[full]):.4f} | Shapley %: "
                  + ", ".join(f"{f} {x:.1f}" for f, x in zip(FACTORS, shares)))
        # R2 entre o mapa completo e os mapas contrafactuais de um unico fator
        y = lnd[t][full].astype(np.float64)
        result["counterfactual_r2"][t] = {
            wname: {"elevation_only": wcorr2(y, lnd[t][frozenset({0})].astype(np.float64), w),
                    "geomagnetic_only": wcorr2(y, lnd[t][frozenset({1})].astype(np.float64), w),
                    "elevation_plus_geomagnetic": wcorr2(y, lnd[t][frozenset({0, 1})].astype(np.float64), w)}
            for wname, w in weights.items()}

    for key, val in result["two_factor_pct"].items():
        print(f"dois fatores {key:22s}", val)

    # ---------- (ii) contribuicao de cada fator em cada celula ----------
    classes = {}
    for t in ("effective", "neutron"):
        phi = [np.zeros(inp.n, dtype=np.float64) for _ in range(4)]
        for i in range(4):
            for s in subsets:
                if i not in s:
                    phi[i] += sw[len(s)] * (lnd[t][s | {i}].astype(np.float64) - lnd[t][s])
        check = np.abs(sum(phi) - (lnd[t][full].astype(np.float64) - lnd[t][empty])).max()
        assert check < 1e-4, check
        for i, f in enumerate(FACTORS):
            inp.save(f"driver_contribution_pct_{t}_{f}", 100 * np.expm1(phi[i]))
        ah, ar = np.abs(phi[0]), np.abs(phi[1])
        share = ah / np.maximum(ah + ar, 1e-12)
        inp.save(f"driver_elevation_share_{t}", share)
        # 1 = altitude domina, 2 = geomagnetismo domina, 3 = misto (nenhum fator e o dobro do outro)
        cls = np.where(ah >= 2 * ar, 1, np.where(ar >= 2 * ah, 2, 3)).astype(np.uint8)
        out = np.zeros((c.NY, c.NX), dtype=np.uint8)
        out[inp.mask] = cls
        c.write_tif(c.raster(f"driver_dominant_class_{t}.tif"), out, nodata=0, dtype="uint8")
        classes[t] = {
            wname: {name: float(w[cls == k].sum() / w.sum()) for k, name in ((1, "elevation"), (2, "geomagnetic"), (3, "mixed"))}
            for wname, w in weights.items()}
        classes[t]["mean_abs_contribution_pct"] = {
            f: {wname: float(np.sum(100 * np.abs(np.expm1(phi[i])) * w) / w.sum()) for wname, w in weights.items()}
            for i, f in enumerate(FACTORS)}
        classes[t]["contribution_range_pct"] = {
            f: [float(100 * np.expm1(phi[i].min())), float(100 * np.expm1(phi[i].max()))] for i, f in enumerate(FACTORS)}
        print(t, "classes dominantes (area):", {k: f"{100 * v:.1f}%" for k, v in classes[t]["area"].items()},
              "| (populacao):", {k: f"{100 * v:.1f}%" for k, v in classes[t]["population"].items()})
    result["dominant_driver"] = classes

    # ---------- assinatura da AMAS: quanto da variabilidade geomagnetica vem da parte nao dipolar ----------
    saa = {}
    for name in ("dipole", "quadrupole", "igrf2025"):
        rc_m = inp.rc(name)
        e_sl = evaluate("ICRP116", w_avg, rc_m, inp.depth_sea_level, inp.g)
        e_full = evaluate("ICRP116", w_avg, rc_m, inp.depth, inp.g)
        saa[name] = {
            "rc_mean": inp.wmean(rc_m), "rc_sd": float(np.sqrt(wvar(rc_m, inp.area))),
            "rc_min": float(rc_m.min()), "rc_max": float(rc_m.max()),
            "sea_level_effective_min_max": [float(e_sl["total"].min()), float(e_sl["total"].max())],
            "sea_level_neutron_min_max": [float(e_sl["neutron"].min()), float(e_sl["neutron"].max())],
            "sea_level_sd_ln_effective": float(np.sqrt(wvar(np.log(e_sl["total"]), inp.area))),
            "sea_level_sd_ln_neutron": float(np.sqrt(wvar(np.log(e_sl["neutron"]), inp.area))),
            "mean_effective_area": inp.wmean(e_full["total"]), "mean_effective_pop": inp.wmean(e_full["total"], inp.pop),
            "mean_neutron_area": inp.wmean(e_full["neutron"]), "mean_neutron_pop": inp.wmean(e_full["neutron"], inp.pop),
        }
        print(f"campo {name:10s}: Rc {saa[name]['rc_min']:.2f}-{saa[name]['rc_max']:.2f} GV | ao nivel do mar: "
              f"sd ln(E) {saa[name]['sea_level_sd_ln_effective']:.4f}, sd ln(neutron) {saa[name]['sea_level_sd_ln_neutron']:.4f}")
    result["saa_field_models"] = saa
    (c.TABLES / "summary_drivers.json").write_text(json.dumps(result, indent=1))

    # ---------- amostra para os modelos aditivos (GAM) no R ----------
    rng = np.random.default_rng(20261212)
    idx = rng.choice(inp.n, size=400_000, replace=False, p=inp.area / inp.area.sum())
    f_tot = c.read_tif(c.raster("geomag_total_intensity_nT_2025.tif"))[inp.mask]
    mlat = c.read_tif(c.raster("geomag_dipole_latitude_deg_2025.tif"))[inp.mask]
    pd.DataFrame({
        "ln_effective": lnd["effective"][full][idx], "ln_neutron": lnd["neutron"][full][idx],
        "ln_muon": lnd["muon"][full][idx], "ln_air": lnd["air"][full][idx],
        "elev": inp.elev[idx], "rc": rc[idx], "rc_dipole": inp.rc("dipole")[idx], "maglat": mlat[idx],
        "F": f_tot[idx], "depth": inp.depth[idx], "g": inp.g[idx], "lat": inp.lat[idx], "lon": inp.lon[idx],
        "pop": inp.pop[idx],
    }).to_csv(c.WORK / "gam_sample.csv", index=False, float_format="%.6g")
    print("amostra para o GAM gravada:", c.WORK / "gam_sample.csv")


if __name__ == "__main__":
    main()
