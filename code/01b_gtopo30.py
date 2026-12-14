"""GTOPO30 (30") na grade nacional, para reproduzir a configuracao de Sato (2016)."""
import tarfile

import numpy as np

import config as c

SRC = c.BASE / "02_GTOPO30"
# nome do bloco: (longitude oeste, latitude norte); cada bloco tem 40 x 50 graus
TILES = {"w100n40": (-100, 40), "w060n40": (-60, 40), "w100s10": (-100, -10), "w060s10": (-60, -10)}
NCOL, NROW = 4800, 6000


def main():
    out = np.full((c.NY, c.NX), np.nan, dtype=np.float32)
    for name, (west, north) in TILES.items():
        with tarfile.open(SRC / f"{name}.tar.gz") as tar:
            member = next(m for m in tar.getmembers() if m.name.lower().endswith(".dem"))
            raw = tar.extractfile(member).read()
        z = np.frombuffer(raw, dtype=">i2").reshape(NROW, NCOL).astype(np.float32)
        z[z == -9999] = np.nan
        # janela do bloco que cai na grade nacional
        r0 = round((north - c.LAT_MAX) * 120)
        c0 = round((c.LON_MIN - west) * 120)
        rows = np.arange(c.NY) + r0
        cols = np.arange(c.NX) + c0
        ok_r = (rows >= 0) & (rows < NROW)
        ok_c = (cols >= 0) & (cols < NCOL)
        if ok_r.any() and ok_c.any():
            out[np.ix_(ok_r, ok_c)] = z[np.ix_(rows[ok_r], cols[ok_c])]
    c.write_tif(c.raster("elevation_gtopo30_m.tif"), out)
    glo = c.read_tif(c.raster("elevation_mean_m.tif"))
    uf = c.read_tif(c.raster("uf_code.tif")) > 0
    m = uf & np.isfinite(out) & np.isfinite(glo)
    d = out[m] - glo[m]
    print(f"GTOPO30 menos GLO-30 no Brasil: media {d.mean():+.1f} m, desvio {d.std():.1f} m, "
          f"sem dado GTOPO30 em {int((uf & ~np.isfinite(out)).sum())} celulas")


if __name__ == "__main__":
    main()
