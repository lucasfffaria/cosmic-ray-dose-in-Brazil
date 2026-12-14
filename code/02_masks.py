"""Rasteriza as malhas do IBGE (2025) na grade nacional de 30".

Saidas: codigo da UF e do municipio em cada celula (regra do centro da celula)
e limites simplificados para os mapas.
"""
import geopandas as gpd
import numpy as np
from rasterio import features

import config as c

LIM = c.BASE / "04_IBGE_Limites"


def read(name):
    gdf = gpd.read_file(f"zip://{LIM / (name + '.zip')}!{name}.shp")
    return gdf.to_crs(c.CRS) if gdf.crs is not None and gdf.crs.to_epsg() != 4674 else gdf


def burn(gdf, column, dtype):
    shapes = ((geom, int(val)) for geom, val in zip(gdf.geometry, gdf[column]))
    return features.rasterize(shapes, out_shape=(c.NY, c.NX), transform=c.transform(),
                              fill=0, dtype=dtype, all_touched=False)


def main():
    uf = read("BR_UF_2025")
    print("UF:", list(uf.columns), len(uf))
    uf_r = burn(uf, "CD_UF", "uint8")
    c.write_tif(c.raster("uf_code.tif"), uf_r, nodata=0)
    uf[["CD_UF", "NM_UF", "SIGLA_UF", "NM_REGIAO", "AREA_KM2"]].to_csv(c.DATA / "state_names.csv", index=False)

    simp = uf[["CD_UF", "SIGLA_UF", "geometry"]].copy()
    simp["geometry"] = simp.geometry.simplify(0.01, preserve_topology=True)
    simp.to_file(c.WORK / "uf_simplified.gpkg", driver="GPKG")

    mun = read("BR_Municipios_2025")
    print("Municipios:", list(mun.columns), len(mun))
    mun_r = burn(mun, "CD_MUN", "int32")
    c.write_tif(c.raster("municipality_code.tif"), mun_r, nodata=0)
    cols = [k for k in ("CD_MUN", "NM_MUN", "SIGLA_UF", "AREA_KM2") if k in mun.columns]
    mun[cols].to_csv(c.DATA / "municipality_names.csv", index=False)

    area = c.cell_area_km2()[:, None]
    print(f"area rasterizada do Brasil: {float((area * (uf_r > 0)).sum()):,.0f} km2 "
          f"({int((uf_r > 0).sum()):,} celulas); municipios com celula: {len(np.unique(mun_r)) - 1}")


if __name__ == "__main__":
    main()
