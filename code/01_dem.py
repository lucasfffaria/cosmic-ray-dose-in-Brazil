"""Copernicus GLO-30 (30 m) -> grade nacional de 30" (~1 km).

Cada bloco de 1 grau e extraido do RAR para uma pasta temporaria, agregado
em blocos de 30 x 30 pixels e apagado, de modo que o arquivo de 35 GB nunca
precisa ser descompactado inteiro.

Saidas: rasters de elevacao media, minima, maxima e desvio-padrao dentro de
cada celula de 30".
"""
import re
import shutil
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import rasterio

import config as c

TMP = c.WORK / "tmp_dem"
TILES = c.WORK / "dem_tiles"
NAME = re.compile(r"Copernicus_DSM_COG_10_([NS])(\d{2})_00_([EW])(\d{3})_00_DEM\.tif$")
BLOCK = 120  # celulas de 30" por grau


def list_tiles():
    out = subprocess.run([str(c.UNRAR), "lb", str(c.GLO30_RAR)], capture_output=True, text=True, check=True)
    return [ln.strip() for ln in out.stdout.splitlines() if NAME.search(ln.strip())]


def tile_origin(name):
    m = NAME.search(name)
    lat = int(m.group(2)) * (1 if m.group(1) == "N" else -1)
    lon = int(m.group(4)) * (1 if m.group(3) == "E" else -1)
    return lat, lon


def process(name):
    lat, lon = tile_origin(name)
    dst = TILES / f"{lat:+03d}_{lon:+04d}.npz"
    if dst.exists():
        return name, "cache"
    tmp = TMP / f"{lat:+03d}_{lon:+04d}"
    tmp.mkdir(parents=True, exist_ok=True)
    try:
        subprocess.run([str(c.UNRAR), "e", "-inul", "-o+", str(c.GLO30_RAR), name, str(tmp) + "\\"], check=True)
        tif = next(tmp.glob("*.tif"))
        with rasterio.open(tif) as src:
            if (src.width, src.height) != (3600, 3600):
                raise ValueError(f"dimensao inesperada {src.width}x{src.height}")
            z = src.read(1).astype(np.float32)
            nodata = src.nodata
            west, north = src.transform.c, src.transform.f
        # A grade do GLO-30 e deslocada meio pixel (15 m) em relacao ao grau inteiro.
        if abs(west - lon) > 1e-3 or abs(north - (lat + 1)) > 1e-3:
            raise ValueError(f"origem inesperada {west}, {north}")
        if nodata is not None:
            z[z == nodata] = np.nan
        b = z.reshape(BLOCK, 30, BLOCK, 30).transpose(0, 2, 1, 3).reshape(BLOCK, BLOCK, 900)
        np.savez(
            dst,
            mean=np.nanmean(b, axis=2).astype(np.float32),
            std=np.nanstd(b, axis=2).astype(np.float32),
            min=np.nanmin(b, axis=2).astype(np.float32),
            max=np.nanmax(b, axis=2).astype(np.float32),
        )
        return name, "ok"
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def mosaic():
    layers = {k: np.full((c.NY, c.NX), np.nan, dtype=np.float32) for k in ("mean", "std", "min", "max")}
    n = 0
    for f in sorted(TILES.glob("*.npz")):
        lat, lon = (int(v) for v in f.stem.split("_"))
        row = round((c.LAT_MAX - (lat + 1)) * BLOCK)
        col = round((lon - c.LON_MIN) * BLOCK)
        if not (0 <= row <= c.NY - BLOCK and 0 <= col <= c.NX - BLOCK):
            print("fora da grade nacional:", f.name)
            continue
        d = np.load(f)
        for k in layers:
            layers[k][row:row + BLOCK, col:col + BLOCK] = d[k]
        n += 1
    for k, arr in layers.items():
        c.write_tif(c.raster(f"elevation_{k}_m.tif"), arr)
    print(f"mosaico: {n} blocos | elevacao media max = {np.nanmax(layers['mean']):.1f} m | "
          f"pico de 30 m = {np.nanmax(layers['max']):.1f} m")


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    TMP.mkdir(parents=True, exist_ok=True)
    TILES.mkdir(parents=True, exist_ok=True)
    names = list_tiles()
    print(f"{len(names)} blocos GLO-30 no RAR; {workers} processos", flush=True)
    failed = []
    with ProcessPoolExecutor(workers) as ex:
        futs = {ex.submit(process, n): n for n in names}
        for i, fut in enumerate(as_completed(futs), 1):
            try:
                fut.result()
            except Exception as e:  # noqa: BLE001
                failed.append((futs[fut], repr(e)))
            if i % 50 == 0 or i == len(names):
                print(f"  {i}/{len(names)}", flush=True)
    shutil.rmtree(TMP, ignore_errors=True)
    if failed:
        for n, e in failed:
            print("FALHOU:", n, e)
        sys.exit(1)
    mosaic()


if __name__ == "__main__":
    main()
