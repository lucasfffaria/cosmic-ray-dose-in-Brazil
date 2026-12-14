"""Relacoes entre altitude, pressao e profundidade atmosferica."""
from functools import lru_cache

import numpy as np

import config as c

RD = 287.05       # J/(kg K)
LAPSE = 0.0060    # K/m, gradiente termico medio da baixa troposfera tropical


def sea_level_temperature(lat):
    """Temperatura virtual media anual ao nivel do mar (K), aproximacao zonal para o Brasil."""
    return 301.0 - 0.35 * np.clip(np.abs(lat) - 10.0, 0.0, None)


def pressure_ratio(h_to, h_from, lat):
    """p(h_to) / p(h_from) para uma coluna com gradiente termico constante."""
    t_from = sea_level_temperature(lat) - LAPSE * h_from
    return (1.0 - LAPSE * (h_to - h_from) / t_from) ** (c.G0 / (RD * LAPSE))


@lru_cache(maxsize=1)
def _ussa_table():
    rows = (c.PARMA_DIR / "input" / "AtomDepth.inp").read_text().splitlines()[1:76]
    return np.array([[float(v) for v in r.split()[:2]] for r in rows])


def ussa76_depth(h_m):
    """Profundidade atmosferica (g/cm2) pela tabela US Standard Atmosphere 1976 do PARMA."""
    tab = _ussa_table()
    return np.interp(np.asarray(h_m, dtype=np.float64) / 1000.0, tab[:, 0], tab[:, 1])
