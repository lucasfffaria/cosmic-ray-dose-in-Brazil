"""Rigidez de corte vertical global (IGRF-14, 2025) em grade de 3 graus, para os mapas de contexto.

Mesma configuracao do OTSO usada sobre o Brasil (04_cutoff_otso.py).
"""
import sys
import time

import numpy as np
import pandas as pd

import config as c

OUT = c.RC_DIR / "rc_otso_2025_global_3deg.csv"


def main():
    from OTSO import planet

    cores = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    lats = np.arange(-87.0, 87.1, 3.0)
    lons = np.arange(-180.0, 180.1, 3.0)
    pts = [(float(la), float(lo)) for la in lats for lo in lons]
    done = set()
    if OUT.exists():
        prev = pd.read_csv(OUT)
        done = set(zip(prev.lat.round(4), prev.lon.round(4)))
    todo = [p for p in pts if p not in done]
    print(f"{OUT.name}: {len(pts)} pontos, faltam {len(todo)}", flush=True)
    t0 = time.time()
    for i in range(0, len(todo), 1000):
        part = todo[i:i + 1000]
        res = planet(
            cutoff_comp="Vertical",
            grid_params={"array_of_lats_and_longs": [list(p) for p in part]},
            datetime_params={"year": 2025, "month": 1, "day": 1, "hour": 0},
            magfield_params={"internalmag": "IGRF", "externalmag": "NONE",
                             "magnetopause": "Sphere", "spheresize": 25},
            rigidity_params={"rigiditystep": 0.01},
            computation_params={"corenum": cores, "Verbose": False},
        )
        df = res[0].rename(columns={"Latitude": "lat", "Longitude": "lon", "Ru [GV]": "ru",
                                    "Rc [GV]": "rc", "Rl [GV]": "rl"})[["lat", "lon", "ru", "rc", "rl"]]
        if len(df) != len(part):
            sys.exit(f"OTSO devolveu {len(df)} pontos, esperados {len(part)}")
        df.to_csv(OUT, mode="a", header=not OUT.exists(), index=False)
        print(f"  {i + len(part)}/{len(todo)} em {(time.time() - t0) / 60:.1f} min", flush=True)
    print("concluido:", OUT, flush=True)


if __name__ == "__main__":
    main()
