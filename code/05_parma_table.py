"""Gera a tabela de taxas de dose do PARMA 4.19 em (W, Rc, profundidade, g).

Roda um processo de parma_table.exe por valor de W e junta tudo em
data/parma_dose_table.npz. A tabela e depois interpolada pelo modulo parma.py.

O executavel e compilado a partir de parma_table.cpp e de subroutines.cpp (PARMA 4.19)
e deve estar em COSMIC_WORK/parma_build (ver o README).
"""
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import config as c

EXE = c.PARMA_BUILD / "parma_table.exe"
TMP = c.WORK / "parma_table"
W = np.arange(0.0, 151.0, 10.0)
RC = np.arange(81) * 0.25
D = 600.0 + np.arange(93) * 5.0
G = np.array([0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.065, 0.08, 0.10, 0.12, 0.14, 0.16,
              0.18, 0.20, 0.225, 0.25, 0.30, 0.35, 0.40, 0.50, 0.60, 0.80, 1.0, 10.0])
QUANTITIES = ("ICRP116", "Air-pGy", "h10ICRP")
GROUPS = ("proton", "ions", "muplus", "muminus", "electron", "positron", "photon")


def run(w):
    out = TMP / f"W{int(w):03d}.bin"
    if not out.exists():
        tmp = out.with_suffix(".part")
        subprocess.run([str(EXE), f"{w:.1f}", str(tmp)], cwd=c.PARMA_DIR, check=True,
                       stdout=subprocess.DEVNULL)
        tmp.replace(out)
    return out


def main():
    if not EXE.exists():
        sys.exit(f"Nao encontrei {EXE}. Compile parma_table.cpp antes (ver o README).")
    TMP.mkdir(parents=True, exist_ok=True)
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    with ThreadPoolExecutor(workers) as ex:
        files = list(ex.map(run, W))
    nrec = 2 + len(QUANTITIES) * (len(GROUPS) + len(G))
    charged = np.empty((len(QUANTITIES), len(W), len(RC), len(D), len(GROUPS)))
    neutron = np.empty((len(QUANTITIES), len(W), len(RC), len(D), len(G)))
    for iw, f in enumerate(files):
        a = np.fromfile(f, dtype="<f8").reshape(len(RC), len(D), nrec)
        assert np.allclose(a[:, 0, 0], RC) and np.allclose(a[0, :, 1], D)
        b = a[:, :, 2:].reshape(len(RC), len(D), len(QUANTITIES), len(GROUPS) + len(G))
        charged[:, iw] = np.moveaxis(b[..., :len(GROUPS)], 2, 0)
        neutron[:, iw] = np.moveaxis(b[..., len(GROUPS):], 2, 0)
    assert np.isfinite(charged).all() and np.isfinite(neutron).all()
    np.savez_compressed(c.PARMA_TABLE, W=W, RC=RC, D=D, G=G,
                        quantities=np.array(QUANTITIES), groups=np.array(GROUPS),
                        charged=charged, neutron=neutron)
    print("tabela PARMA:", charged.shape, neutron.shape)


if __name__ == "__main__":
    main()
