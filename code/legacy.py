"""Metodos analiticos antigos, usados apenas para comparacao com o PARMA."""
import numpy as np

import config as c

# UNSCEAR 2000, Anexo B: dose efetiva ao nivel do mar por faixa de latitude (nSv/h),
# como reproduzido na Tabela 1 de Rochedo et al. (2013).
_LAT_EDGES = np.array([0, 10, 20, 30, 40, 50, 60, 70, 80, 90])
_IONIZING = np.array([30, 30, 30, 32, 32, 32, 32, 32, 32], dtype=float)
_NEUTRON = np.array([3.6, 3.7, 4.0, 5.3, 7.8, 10.0, 10.9, 11.0, 11.0])

# Fator de blindagem 0,8 e ocupacao interna de 80% (UNSCEAR 2000/2008).
UNSCEAR_OCCUPANCY_FACTOR = 0.2 + 0.8 * 0.8


def unscear2000(lat, elev_m):
    """Dose efetiva ao ar livre (nSv/h): componente diretamente ionizante e neutrons."""
    band = np.clip(np.digitize(np.abs(lat), _LAT_EDGES) - 1, 0, len(_IONIZING) - 1)
    z = np.clip(np.asarray(elev_m, dtype=np.float64), 0.0, None) / 1000.0
    ion = _IONIZING[band] * (0.21 * np.exp(-1.649 * z) + 0.79 * np.exp(0.4528 * z))
    neu = _NEUTRON[band] * np.where(z < 2.0, np.exp(z), 2.0 * np.exp(0.7 * z))
    return ion, neu


def boltneva(lat, elev_m):
    """Dose absorvida no ar sem neutrons (nGy/h), equacoes de Boltneva et al. (1974)
    como usadas pelo USGS (Open-File Report 2005-1413). Resultado original em mrad/ano."""
    phi = np.abs(np.asarray(lat, dtype=np.float64))
    h = np.asarray(elev_m, dtype=np.float64) / 1000.0
    a = np.where(phi < 25, 15.0, np.where(phi < 42, 15.0 + 0.118 * (phi - 25.0), 17.0))
    cc = np.where(phi < 10, 1.96, np.where(phi < 50, 1.96 * np.exp(-0.0028 * (phi - 10.0)), 1.75))
    mrad_per_year = a + 11.0 * np.exp(h / cc)
    return mrad_per_year * 1e-5 / c.HOURS_PER_YEAR * 1e9  # 1 mrad = 1e-5 Gy
