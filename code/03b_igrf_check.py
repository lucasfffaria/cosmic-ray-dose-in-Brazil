"""Confere a sintese do IGRF-14 (igrf.py) contra o pacote ppigrf em 20 pontos do dominio (Texto S3).

Saida: results/validation_igrf_synthesis.json, com a maior diferenca absoluta de cada componente (nT)
nas epocas tabuladas de 1965 e 2025.
"""
import datetime
import json

import numpy as np
import ppigrf

import config as c
import igrf

LATS = np.array([-34.0, -24.0, -14.0, -4.0, 6.0])
LONS = np.array([-74.0, -59.0, -44.0, -29.0])


def main():
    out = {"points": int(LATS.size * LONS.size), "latitudes": LATS.tolist(), "longitudes": LONS.tolist()}
    lo, la = np.meshgrid(LONS, LATS)
    for year in (1965, 2025):
        x, y, z, _ = igrf.field(LATS, LONS, float(year))
        be, bn, bu = ppigrf.igrf(lo, la, 0.0, datetime.datetime(year, 1, 1))
        be, bn, bu = (np.asarray(v).reshape(lo.shape) for v in (be, bn, bu))
        diff = {"north": float(np.abs(x - bn).max()), "east": float(np.abs(y - be).max()), "down": float(np.abs(z + bu).max())}
        out[str(year)] = {"max_abs_difference_nT": diff}
        print(year, "diferenca maxima (nT):", {k: f"{v:.2e}" for k, v in diff.items()})
    (c.TABLES / "validation_igrf_synthesis.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
