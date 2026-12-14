"""Indice W de modulacao solar do PARMA (FFPtable.day) e cenarios do ciclo solar."""
from functools import lru_cache

import numpy as np
import pandas as pd

import config as c

# Minimos solares que delimitam os ciclos 22 a 24 (SILSO): set/1986 a dez/2019.
CYCLES_22_24 = ("1986-09-01", "2019-11-30")


@lru_cache(maxsize=1)
def daily_w():
    lines = (c.PARMA_DIR / "input" / "FFPtable.day").read_text().splitlines()
    y0, y1 = (int(v) for v in lines[0].split()[:2])
    years = list(range(y0, y1 + 1))
    idx, vals = [], []
    for ln in lines[1:]:
        p = ln.split()
        if len(p) < 2 + len(years):
            continue
        month, day = int(p[0]), int(p[1])
        for y, v in zip(years, p[2:]):
            v = float(v)
            if v > 1000.0:      # dia com evento GLE: o PARMA soma 10000 ao indice
                v -= 10000.0
            if v > -99.0:
                try:
                    idx.append(pd.Timestamp(year=y, month=month, day=day))
                    vals.append(v)
                except ValueError:
                    pass
    return pd.Series(vals, index=pd.DatetimeIndex(idx)).sort_index()


def scenarios():
    """W medio (ciclos 22-24), minimo e maximo solar (anos-calendario extremos desde 1951)."""
    w = daily_w()
    annual = w.groupby(w.index.year).mean()
    counts = w.groupby(w.index.year).count()
    annual = annual[counts >= 330]
    ref = w[CYCLES_22_24[0]:CYCLES_22_24[1]].mean()
    return {
        "avg": float(round(ref, 1)),
        "min": float(round(annual.min(), 1)),
        "max": float(round(annual.max(), 1)),
        "year_min": int(annual.idxmin()),
        "year_max": int(annual.idxmax()),
        "annual": annual,
    }


if __name__ == "__main__":
    s = scenarios()
    print({k: v for k, v in s.items() if k != "annual"})
    a = s["annual"]
    print(a.loc[[1958, 1965, 1982, 1990, 1991, 2000, 2003, 2009, 2014, 2019, 2020, 2024, 2025]].round(1).to_string())
    print("media 1951-2025:", round(a.loc[1951:2025].mean(), 1), "| media 1991-2020:", round(a.loc[1991:2020].mean(), 1))
