"""Caminhos, grade nacional e constantes compartilhadas por todo o pipeline.

Pastas distribuidas com o pacote (relativas a pasta que contem code/):
    data/      dados derivados: grades de rigidez de corte do OTSO, tabela de doses do PARMA, nomes de UFs e municipios
    rasters/   rasters distribuidos (lista em PUBLISHED_RASTERS)
    results/   tabelas de resultados (CSV e JSON)

Pastas que nao sao distribuidas e podem ser indicadas por variaveis de ambiente:
    COSMIC_RAW    dados originais baixados das fontes       (padrao: raw_data/)
    COSMIC_WORK   intermediarios e demais rasters           (padrao: work/)
    COSMIC_PARMA  distribuicao do PARMA 4.19 em C++         (padrao: parma_cpp/)
"""
import os
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RASTERS = ROOT / "rasters"
TABLES = ROOT / "results"
BASE = Path(os.environ.get("COSMIC_RAW", ROOT / "raw_data"))
WORK = Path(os.environ.get("COSMIC_WORK", ROOT / "work"))
PARMA_DIR = Path(os.environ.get("COSMIC_PARMA", ROOT / "parma_cpp"))
RASTERS_WORK = WORK / "rasters"
PARMA_BUILD = WORK / "parma_build"
RC_DIR = DATA / "cutoff_rigidity"
PARMA_TABLE = DATA / "parma_dose_table.npz"
UNRAR = Path(os.environ.get("UNRAR", r"C:\Program Files\WinRAR\UnRAR.exe"))
GLO30_RAR = BASE / "03_Copernicus_GLO30.rar"

for _d in (WORK, RASTERS_WORK, RASTERS, TABLES, RC_DIR):
    _d.mkdir(parents=True, exist_ok=True)

# Rasters distribuidos em rasters/. Os demais rasters do pipeline sao gravados em COSMIC_WORK/rasters.
PUBLISHED_RASTERS = frozenset({
    "uf_code.tif", "municipality_code.tif",
    "elevation_mean_m.tif", "elevation_max_m.tif", "elevation_gtopo30_m.tif",
    "cutoff_rigidity_GV_igrf14_2025.tif",
    "atmospheric_depth_gcm2_era5land_1991_2020.tif", "atmospheric_depth_sea_level_gcm2_era5land_1991_2020.tif",
    "soil_water_mass_fraction_era5land_1991_2020.tif", "population_census2022.tif",
    "effective_dose_rate_nSvh.tif", "absorbed_dose_rate_air_nGyh.tif", "ambient_dose_equivalent_rate_nSvh.tif",
    "effective_dose_rate_neutron_nSvh.tif", "effective_dose_rate_muon_nSvh.tif",
})


def raster(name):
    """Caminho de um raster do pipeline, com ou sem a extensao .tif."""
    name = name if name.endswith(".tif") else name + ".tif"
    return (RASTERS if name in PUBLISHED_RASTERS else RASTERS_WORK) / name

# Grade geografica de 30 segundos de arco (~0,93 km), SIRGAS 2000 / WGS84.
RES = 1.0 / 120.0
LON_MIN, LON_MAX = -74.0, -28.0
LAT_MIN, LAT_MAX = -34.0, 6.0
NX = round((LON_MAX - LON_MIN) / RES)  # 5520
NY = round((LAT_MAX - LAT_MIN) / RES)  # 4800
CRS = "EPSG:4674"

# Epoca de referencia do campo geomagnetico (IGRF-14).
EPOCH = 2025.0

# Padrao do PARMA para fracao de agua no solo quando o valor local e desconhecido.
G_DEFAULT = 0.15
G0 = 9.80665  # m/s2; o PARMA converte pressao em profundidade com g0 fixo
HOURS_PER_YEAR = 8766.0


def lon_centers():
    return LON_MIN + (np.arange(NX) + 0.5) * RES


def lat_centers():
    """Centros das linhas, de norte para sul (linha 0 = norte)."""
    return LAT_MAX - (np.arange(NY) + 0.5) * RES


def transform():
    from rasterio.transform import from_origin
    return from_origin(LON_MIN, LAT_MAX, RES, RES)


def write_tif(path, arr, nodata=None, dtype=None):
    """Grava um raster na grade nacional como GeoTIFF comprimido."""
    import rasterio
    arr = np.asarray(arr)
    if dtype is None:
        dtype = arr.dtype
    if nodata is None and np.issubdtype(np.dtype(dtype), np.floating):
        nodata = np.nan
    profile = dict(
        driver="GTiff", height=NY, width=NX, count=1, dtype=dtype, crs=CRS,
        transform=transform(), compress="deflate", tiled=True,
        blockxsize=512, blockysize=512, nodata=nodata,
    )
    if np.issubdtype(np.dtype(dtype), np.floating):
        profile["predictor"] = 3
    else:
        profile["predictor"] = 2
    with rasterio.open(path, "w", **profile) as dst:
        dst.write(arr.astype(dtype), 1)


def read_tif(path):
    import rasterio
    with rasterio.open(path) as src:
        return src.read(1)


def cell_area_km2():
    """Area de cada linha da grade (km2), no elipsoide GRS80."""
    a, f = 6378.137, 1 / 298.257222101
    e2 = f * (2 - f)
    lat_n = np.deg2rad(LAT_MAX - np.arange(NY) * RES)
    lat_s = np.deg2rad(LAT_MAX - (np.arange(NY) + 1) * RES)

    def q(phi):
        s = np.sin(phi)
        e = np.sqrt(e2)
        return (1 - e2) * (s / (1 - e2 * s * s) - np.log((1 - e * s) / (1 + e * s)) / (2 * e))

    return a * a * np.deg2rad(RES) * (q(lat_n) - q(lat_s)) / 2
