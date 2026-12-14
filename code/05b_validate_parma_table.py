"""Confere a tabela interpolada contra o PARMA original (parma_main.exe) em 400 pontos aleatorios.

Saida: results/validation_parma_table.json, com o maior erro relativo do total e de cada
componente para as tres grandezas (Texto S1 do material suplementar).
"""
import json
import shutil
import subprocess

import numpy as np

import config as c
import parma

SCRATCH = c.WORK / "parma_check"
EXE = c.PARMA_BUILD / "parma_main.exe"
COLS = {"neutron": [0], "proton": [1], "ions": list(range(2, 29)), "muon": [29, 30],
        "electron": [31, 32], "photon": [33]}


def prepare_scratch():
    """Copia de trabalho do PARMA, para nao sobrescrever as saidas de exemplo distribuidas."""
    for d in ("Condition", "dcc", "input"):
        if not (SCRATCH / d).exists():
            shutil.copytree(c.PARMA_DIR / d, SCRATCH / d)
    for d in ("DoseOut", "SpecOut", "AngOut"):
        (SCRATCH / d).mkdir(parents=True, exist_ok=True)


def main():
    prepare_scratch()
    rng = np.random.default_rng(1)
    n = 400
    W = rng.uniform(0, 150, n)
    RC = rng.uniform(5, 16, n)
    D = rng.uniform(700, 1045, n)
    G = rng.uniform(0.0, 0.6, n)
    G[:40] = 10.0
    cond = SCRATCH / "Condition" / "Ang-EnergyDep.inp"
    cond.write_text("0 0\n" + "\n".join(f"{w:.6f} {r:.6f} {d:.6f} {g:.6f}" for w, r, d, g in zip(W, RC, D, G)) + "\n")

    result = {"points": n, "ranges": {"W": [0, 150], "cutoff_GV": [5, 16], "depth_gcm2": [700, 1045],
                                      "water_fraction": [0.0, 0.6], "free_atmosphere_points": 40}}
    for q in ("ICRP116", "Air-pGy", "h10ICRP"):
        # main.cpp le sempre dcc/ICRP116.inp; troca-se o arquivo na pasta de rascunho.
        shutil.copy(c.PARMA_DIR / "dcc" / f"{q}.inp", SCRATCH / "dcc" / "ICRP116.inp")
        subprocess.run([str(EXE)], cwd=SCRATCH, check=True, stdout=subprocess.DEVNULL)
        ref = np.loadtxt(SCRATCH / "DoseOut" / "Ang-EnergyDep.ICRP116", skiprows=3)
        assert np.allclose(ref[:, 0], W, atol=1e-4) and len(ref) == n
        ref_d = ref[:, 4:38] * 1000.0  # uSv/h -> nSv/h
        worst = {}
        tot_ref = ref[:, 38] * 1000.0
        tot = np.zeros(n)
        for i in range(n):
            parts = parma.dose(q, W[i], RC[i], D[i], G[i])
            for k, cols in COLS.items():
                r = ref_d[i, cols].sum()
                if r > 1e-6 * tot_ref[i]:
                    worst[k] = max(worst.get(k, 0.0), abs(parts[k] / r - 1))
                tot[i] += parts[k]
        err = np.abs(tot / tot_ref - 1)
        result[q] = {"max_relative_error_total": float(err.max()),
                     "max_relative_error_by_component": {k: float(v) for k, v in worst.items()}}
        print(f"{q}: erro relativo maximo do total = {err.max():.2e}; por componente: "
              + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))
    shutil.copy(c.PARMA_DIR / "dcc" / "ICRP116.inp", SCRATCH / "dcc" / "ICRP116.inp")

    # Amostra distribuida com o PARMA: Tokyo, minimo solar (W=0, Rc=12 GV).
    ref = np.loadtxt(c.PARMA_DIR / "DoseOut" / "Tokyo-Smin.ICRP116", skiprows=3)
    sample = []
    for row in ref:
        if row[2] >= 600:
            mine = float(parma.total("ICRP116", row[0], row[1], row[2], row[3]))
            sample.append({"depth_gcm2": float(row[2]), "water_fraction": float(row[3]),
                           "parma_nSvh": float(row[38] * 1000), "table_nSvh": mine})
            print(f"Tokyo-Smin d={row[2]:6.0f} g={row[3]:5.2f}: PARMA {row[38] * 1000:8.3f} nSv/h | tabela {mine:8.3f}")
    result["distributed_sample_Tokyo_Smin"] = sample
    (c.TABLES / "validation_parma_table.json").write_text(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
