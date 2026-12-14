"""Insumos por celula (apenas celulas dentro do Brasil) e cenarios de calculo de dose."""
from functools import cached_property

import numpy as np

import config as c
import parma
import solar
from atmos import pressure_ratio, ussa76_depth

RC_FILES = {
    "igrf2025": "cutoff_rigidity_GV_igrf14_2025.tif",
    "dipole": "cutoff_rigidity_GV_centred_dipole_2025.tif",
    "quadrupole": "cutoff_rigidity_GV_dipole_quadrupole_2025.tif",
    "parma": "cutoff_rigidity_GV_parma_magnetocosmics.tif",
}


class Inputs:
    def __init__(self):
        uf = c.read_tif(c.raster("uf_code.tif"))
        elev = c.read_tif(c.raster("elevation_mean_m.tif"))
        self.mask = (uf > 0) & np.isfinite(elev)
        self.uf = uf[self.mask]
        self.elev = elev[self.mask].astype(np.float64)
        rows = np.nonzero(self.mask)[0]
        self.lat = c.lat_centers()[rows]
        self.area = c.cell_area_km2()[rows]
        self.n = int(self.mask.sum())
        self.W = solar.scenarios()

    def _load(self, name):
        return c.read_tif(c.raster(name))[self.mask].astype(np.float64)

    @cached_property
    def lon(self):
        return c.lon_centers()[np.nonzero(self.mask)[1]]

    @cached_property
    def depth(self):
        return self._load("atmospheric_depth_gcm2_era5land_1991_2020.tif")

    @cached_property
    def depth_sea_level(self):
        return self._load("atmospheric_depth_sea_level_gcm2_era5land_1991_2020.tif")

    @cached_property
    def depth_ussa(self):
        return ussa76_depth(self.elev)

    @cached_property
    def g(self):
        return self._load("soil_water_mass_fraction_era5land_1991_2020.tif")

    @cached_property
    def pop(self):
        return self._load("population_census2022.tif")

    @cached_property
    def mun(self):
        return c.read_tif(c.raster("municipality_code.tif"))[self.mask]

    def rc(self, name="igrf2025"):
        return self._load(RC_FILES[name])

    def depth_at(self, h):
        """Profundidade na atmosfera climatologica local para uma elevacao h (m) qualquer."""
        return self.depth_sea_level * pressure_ratio(np.asarray(h, dtype=np.float64), 0.0, self.lat)

    def to_raster(self, vec, dtype=np.float32, fill=np.nan):
        out = np.full((c.NY, c.NX), fill, dtype=dtype)
        out[self.mask] = vec
        return out

    def save(self, name, vec):
        c.write_tif(c.raster(f"{name}.tif"), self.to_raster(vec))

    def wmean(self, vec, weights=None):
        w = self.area if weights is None else weights
        return float(np.sum(vec * w) / np.sum(w))


def evaluate(quantity, w, rc, depth, g):
    """Componentes e total para um cenario; devolve dict com chave extra 'total'."""
    parts = parma.dose(quantity, w, rc, depth, g)
    parts["total"] = sum(parts.values())
    return parts
