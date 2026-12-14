"""Rigidez de corte vertical efetiva (Rc) sobre o Brasil com o OTSO.

Tracado de trajetorias no campo interno IGRF (sem campo externo, fronteira
esferica em 25 Re), partindo de 20 km de altitude, passo de 0,01 GV.

Uso:
    python 04_cutoff_otso.py <ano> [grau_max] [passo_graus] [nucleos]

grau_max = 13 usa o IGRF completo; 1 = dipolo centrado; 2 = dipolo + quadrupolo.
O calculo e feito em lotes e pode ser interrompido e retomado.
"""
import sys
import time

import numpy as np
import pandas as pd

import config as c

LAT0, LAT1 = -35.0, 7.0
LON0, LON1 = -75.0, -27.0
OUTDIR = c.RC_DIR


def out_path(year, degree, step):
    return OUTDIR / f"rc_otso_{year}_n{degree:02d}_{step:g}deg.csv"


def main():
    from OTSO import planet

    year = int(sys.argv[1])
    degree = int(sys.argv[2]) if len(sys.argv) > 2 else 13
    step = float(sys.argv[3]) if len(sys.argv) > 3 else 0.5
    cores = int(sys.argv[4]) if len(sys.argv) > 4 else 20
    OUTDIR.mkdir(parents=True, exist_ok=True)
    path = out_path(year, degree, step)

    lats = np.arange(LAT0, LAT1 + 1e-9, step)
    lons = np.arange(LON0, LON1 + 1e-9, step)
    pts = [(round(float(la), 4), round(float(lo), 4)) for la in lats for lo in lons]
    done = set()
    if path.exists():
        prev = pd.read_csv(path)
        done = set(zip(prev.lat.round(4), prev.lon.round(4)))
    todo = [p for p in pts if p not in done]
    print(f"{path.name}: {len(pts)} pontos, faltam {len(todo)}", flush=True)

    chunk = 1000
    t0 = time.time()
    for i in range(0, len(todo), chunk):
        part = todo[i:i + chunk]
        res = planet(
            cutoff_comp="Vertical",
            grid_params={"array_of_lats_and_longs": [list(p) for p in part]},
            datetime_params={"year": year, "month": 1, "day": 1, "hour": 0},
            magfield_params={"internalmag": "IGRF", "externalmag": "NONE",
                             "magnetopause": "Sphere", "spheresize": 25},
            custom_field_params={"max_degree": degree},
            rigidity_params={"rigiditystep": 0.01},
            computation_params={"corenum": cores, "Verbose": False},
        )
        df = res[0].rename(columns={"Latitude": "lat", "Longitude": "lon", "Ru [GV]": "ru",
                                    "Rc [GV]": "rc", "Rl [GV]": "rl"})[["lat", "lon", "ru", "rc", "rl"]]
        if len(df) != len(part):
            sys.exit(f"OTSO devolveu {len(df)} pontos, esperados {len(part)}")
        df.to_csv(path, mode="a", header=not path.exists(), index=False)
        n = i + len(part)
        el = time.time() - t0
        print(f"  {n}/{len(todo)} em {el / 60:.1f} min (restam ~{el / n * (len(todo) - n) / 60:.1f} min)", flush=True)
    print("concluido:", path, flush=True)


if __name__ == "__main__":
    main()
