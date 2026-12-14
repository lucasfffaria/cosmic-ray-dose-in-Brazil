"""Conferencias da rigidez de corte (Texto S3 do material suplementar e Secao 2.3 do artigo).

1. Largura da penumbra (Ru - Rl) na grade de 0,5 grau de 2025.
2. Suavidade de Rc na grade de 0,5 grau: diferenca entre cada valor e a media dos quatro vizinhos.
3. Efeito do campo externo em doze pontos: Rc com o campo interno IGRF apenas e com o campo externo
   calmo de Tsyganenko (TSY89c, parametros padrao do OTSO).

Saida: results/validation_cutoff_checks.json.
"""
import json

import numpy as np
import pandas as pd

import config as c

POINTS = [[lat, lon] for lat in (-30, -15, 0) for lon in (-70, -55, -45, -35)]


def grid_checks():
    df = pd.read_csv(c.RC_DIR / "rc_otso_2025_n13_0.5deg.csv")
    width = (df.ru - df.rl).values
    g = df.pivot(index="lat", columns="lon", values="rc").sort_index().sort_index(axis=1).values
    neighbours = 0.25 * (g[:-2, 1:-1] + g[2:, 1:-1] + g[1:-1, :-2] + g[1:-1, 2:])
    dev = g[1:-1, 1:-1] - neighbours
    return {"grid_points": int(len(df)),
            "penumbra_width_GV": {"median": float(np.median(width)), "max": float(width.max())},
            "deviation_from_four_neighbours_GV": {"sd": float(dev.std()), "max_abs": float(np.abs(dev).max())}}


def external_field():
    from OTSO import planet

    def run(external):
        res = planet(
            cutoff_comp="Vertical",
            grid_params={"array_of_lats_and_longs": POINTS},
            datetime_params={"year": 2025, "month": 1, "day": 1, "hour": 12},
            magfield_params={"internalmag": "IGRF", "externalmag": external},
            rigidity_params={"rigiditystep": 0.01},
            computation_params={"corenum": 12, "Verbose": False},
        )
        df = res[0].rename(columns={"Latitude": "lat", "Longitude": "lon", "Rc [GV]": "rc"})
        return df.set_index(["lat", "lon"]).rc

    internal, quiet = run("NONE"), run("TSY89c")
    diff = (internal - quiet).reindex(internal.index)
    rows = [{"lat": float(la), "lon": float(lo), "rc_internal_GV": float(internal[(la, lo)]),
             "rc_with_TSY89c_GV": float(quiet[(la, lo)]), "lowering_GV": float(diff[(la, lo)])} for la, lo in internal.index]
    return {"points": rows, "lowering_GV": {"min": float(diff.min()), "max": float(diff.max())}}


def main():
    out = grid_checks()
    print("penumbra:", out["penumbra_width_GV"], "| vizinhos:", out["deviation_from_four_neighbours_GV"])
    out["external_field_TSY89c"] = external_field()
    print("campo externo (TSY89c): Rc diminui de", round(out["external_field_TSY89c"]["lowering_GV"]["min"], 3), "a",
          round(out["external_field_TSY89c"]["lowering_GV"]["max"], 3), "GV")
    (c.TABLES / "validation_cutoff_checks.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
