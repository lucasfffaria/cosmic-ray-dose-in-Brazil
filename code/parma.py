"""Interpolador da tabela do PARMA 4.19 (ver 05_parma_table.py).

dose(quantity, W, rc, d, g) devolve as taxas de dose por componente, em nSv/h
(ICRP116 = dose efetiva ISO; h10ICRP = H*(10)) ou nGy/h (Air-pGy = dose
absorvida no ar). A interpolacao e linear em W e no logaritmo da dose em
(Rc, profundidade, g).
"""
from functools import lru_cache

import numpy as np
from scipy.interpolate import RegularGridInterpolator

import config as c

COMPONENTS = ("neutron", "proton", "ions", "muon", "electron", "photon")
G_FREE_AIR = 10.0


@lru_cache(maxsize=1)
def _table():
    t = np.load(c.PARMA_TABLE)
    return {k: t[k] for k in t.files}


@lru_cache(maxsize=None)
def _interp(quantity, w):
    """Interpoladores (Rc, d) das componentes carregadas e (Rc, d, g) dos neutrons, para um W."""
    t = _table()
    iq = list(t["quantities"]).index(quantity)
    W = t["W"]
    if not (W[0] <= w <= W[-1]):
        raise ValueError(f"W={w} fora da tabela")
    i = min(np.searchsorted(W, w, side="right") - 1, len(W) - 2)
    f = (w - W[i]) / (W[i + 1] - W[i])
    ch = (1 - f) * t["charged"][iq, i] + f * t["charged"][iq, i + 1]
    ne = (1 - f) * t["neutron"][iq, i] + f * t["neutron"][iq, i + 1]
    groups = list(t["groups"])
    merged = {
        "proton": ch[..., groups.index("proton")],
        "ions": ch[..., groups.index("ions")],
        "muon": ch[..., groups.index("muplus")] + ch[..., groups.index("muminus")],
        "electron": ch[..., groups.index("electron")] + ch[..., groups.index("positron")],
        "photon": ch[..., groups.index("photon")],
    }
    tiny = 1e-300
    out = {k: RegularGridInterpolator((t["RC"], t["D"]), np.log(v + tiny)) for k, v in merged.items()}
    ground = t["G"] <= 1.0
    out["neutron"] = RegularGridInterpolator((t["RC"], t["D"], t["G"][ground]), np.log(ne[..., ground] + tiny))
    out["neutron_free"] = RegularGridInterpolator((t["RC"], t["D"]), np.log(ne[..., ~ground][..., 0] + tiny))
    return out


def dose(quantity, w, rc, d, g=c.G_DEFAULT, components=COMPONENTS):
    """Taxas de dose por componente. rc (GV), d (g/cm2) e g aceitam arrays de mesmo formato.

    g entre 0 e 1 e a fracao em massa de agua no solo; g = 10 representa a atmosfera livre.
    """
    rc = np.asarray(rc, dtype=np.float64)
    d = np.asarray(d, dtype=np.float64)
    shape = np.broadcast_shapes(rc.shape, d.shape, np.shape(g))
    rc_b = np.broadcast_to(rc, shape).ravel()
    d_b = np.broadcast_to(d, shape).ravel()
    it = _interp(quantity, float(w))
    pts2 = np.column_stack([rc_b, d_b])
    out = {}
    for comp in components:
        if comp == "neutron":
            if np.ndim(g) == 0 and g >= G_FREE_AIR:
                val = it["neutron_free"](pts2)
            else:
                g_b = np.broadcast_to(np.asarray(g, dtype=np.float64), shape).ravel()
                val = it["neutron"](np.column_stack([rc_b, d_b, g_b]))
        else:
            val = it[comp](pts2)
        out[comp] = np.exp(val).reshape(shape)
    return out


def total(quantity, w, rc, d, g=c.G_DEFAULT, components=COMPONENTS):
    parts = dose(quantity, w, rc, d, g, components)
    return sum(parts.values())


def table_ranges():
    t = _table()
    return {k: (float(t[k][0]), float(t[k][-1])) for k in ("W", "RC", "D")}
