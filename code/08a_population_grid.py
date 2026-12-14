"""Grade Estatistica de 1 km do Censo 2022 (IBGE) -> populacao por celula de 30".

O shapefile tem registros de tamanho fixo (retangulos de 5 vertices), entao e
lido direto do ZIP como uma tabela binaria, sem montar geometrias. Cada celula
do IBGE e atribuida a celula de 30" que contem o seu centro.
"""
import json
import zipfile

import numpy as np
from scipy import ndimage

import config as c

ZIP = c.BASE / "05_IBGE_Grade" / "BR1KM_20251002.zip"

SHP_REC = np.dtype([
    ("num", ">i4"), ("len", ">i4"), ("type", "<i4"),
    ("xmin", "<f8"), ("ymin", "<f8"), ("xmax", "<f8"), ("ymax", "<f8"),
    ("nparts", "<i4"), ("npoints", "<i4"), ("part0", "<i4"), ("pts", "<f8", (10,)),
])
DBF_REC = np.dtype([("del", "S1"), ("nome", "S16"), ("quad", "S50"), ("total", "S10"), ("dom", "S10")])


def main():
    with zipfile.ZipFile(ZIP) as z:
        shp = z.read("BR1KM.shp")
        rec = np.frombuffer(shp, dtype=SHP_REC, offset=100)
        del shp
        if not ((rec["len"] == 64).all() and (rec["type"] == 5).all() and (rec["npoints"] == 5).all()):
            raise ValueError("o shapefile nao tem registros retangulares de tamanho fixo")
        lon = 0.5 * (rec["xmin"] + rec["xmax"])
        lat = 0.5 * (rec["ymin"] + rec["ymax"])
        dbf = z.read("BR1KM.dbf")
        n, hlen, rlen = np.frombuffer(dbf, dtype="<u4,<u2,<u2", count=1, offset=4)[0]
        assert rlen == DBF_REC.itemsize and n == len(rec), (rlen, n, len(rec))
        tab = np.frombuffer(dbf, dtype=DBF_REC, count=n, offset=hlen)
        pop = np.char.strip(tab["total"]).astype(np.int64)
        dom = np.char.strip(tab["dom"]).astype(np.int64)

    row = np.floor((c.LAT_MAX - lat) / c.RES).astype(np.int64)
    col = np.floor((lon - c.LON_MIN) / c.RES).astype(np.int64)
    inside = (row >= 0) & (row < c.NY) & (col >= 0) & (col < c.NX)
    print(f"celulas IBGE: {n:,}; com moradores: {(pop > 0).sum():,}; fora da grade: {(~inside).sum()}")
    print(f"populacao total na grade IBGE: {pop.sum():,}; domicilios: {dom.sum():,}")
    summary = {"census_cells": int(n), "census_cells_inhabited": int((pop > 0).sum()),
               "census_cells_outside_grid": int((~inside).sum()), "census_population": int(pop.sum()),
               "census_households": int(dom.sum())}

    # Celulas litoraneas cujo centro cai fora da mascara rasterizada do pais vao para a
    # celula valida mais proxima (ate 3 celulas de distancia).
    uf = c.read_tif(c.raster("uf_code.tif"))
    elev = c.read_tif(c.raster("elevation_mean_m.tif"))
    valid = (uf > 0) & np.isfinite(elev)
    dist, (near_r, near_c) = ndimage.distance_transform_edt(~valid, return_indices=True)
    row, col, pop = row[inside], col[inside], pop[inside]
    off = ~valid[row, col]
    moved = pop[off].sum()
    far = off & (dist[row, col] > 3)
    row, col = np.where(off, near_r[row, col], row), np.where(off, near_c[row, col], col)
    print(f"populacao realocada para a celula valida mais proxima: {moved:,} "
          f"({100 * moved / pop.sum():.3f}%); descartada (> 3 celulas): {pop[far].sum():,}")
    summary.update(population_moved_to_nearest_valid_cell=int(moved),
                   population_moved_pct=float(100 * moved / pop.sum()),
                   population_discarded=int(pop[far].sum()))
    pop = np.where(far, 0, pop)

    grid = np.zeros((c.NY, c.NX), dtype=np.float64)
    np.add.at(grid, (row, col), pop)
    c.write_tif(c.raster("population_census2022.tif"), grid.astype(np.float32), nodata=None, dtype="float32")
    print(f"populacao rasterizada: {grid.sum():,.0f} em {(grid > 0).sum():,} celulas de 30\"")
    summary.update(population_rasterized=float(grid.sum()), cells_30s_with_population=int((grid > 0).sum()))
    (c.TABLES / "summary_population_grid.json").write_text(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
