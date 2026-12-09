"""Les reglages par defaut du GFL2 (``GFL2_DEFAULT``, comme ``GFL2.m``).

Le convertisseur tire une puissance constante de son bus continu, d'ou un pole
instable vers ``wb.P0/Cdc`` que sa boucle de courant doit rattraper. Avec le
condensateur par defaut, 2 pu, le GFL2 seul est stable de 0,1 a 1 pu sur le
reseau d'essai, fort (SCR 67) comme faible (SCR 7) ; avec l'ancien defaut,
0,2 pu, il ne l'etait plus des 0,5 pu (``docs/equivalence_matlab.md``,
section F). Une station a port continu (GFL2DC) garde 0,2 pu, la capacite sur
laquelle les reseaux continus du catalogue sont regles.
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from aide_modeles import reseau

from g2egrid.elements import CDC_STATION_GFL2, GFL2, GFL2_DEFAULT, GFL2DC
from g2egrid.reseau.tables import CDC_DEFAUT, assembler

SN = 30e6


def _max_re(P0: float, X: float = 0.05, **params) -> float:
    """La plus grande partie reelle du spectre : un GFL2 de 30 MVA injecte
    ``P0`` pu (et un quart de reactif) au bus 2 du reseau d'essai de
    ``tests/aide_modeles.py``, sa ligne de reactance ``X`` (pu, base 100 MVA)."""
    t = reseau({}, P0 * SN, 0.25 * P0 * SN)
    t.T_Blocs, t.MODELES_BLOCS = [], {}
    t.T_Lines_pu = [(1, 1, 2, 1.0, 0.01, X, 0.0, 20e3, 100e6)]
    net = assembler(t)
    net.add(GFL2("gfl", 2, Sn=SN, Sb=t.Sb, wb=net.wb, **params))
    assert net.run_loadflow().converged
    net.solve_equilibrium()
    return float(np.linalg.eigvals(net.build_state_space().A).real.max())


def test_les_valeurs_par_defaut():
    assert GFL2_DEFAULT["Cdc_pu"] == 2.0
    assert CDC_STATION_GFL2 == CDC_DEFAUT["T_GFL2s"] == 0.2
    wb = 2 * math.pi * 50
    isole = GFL2("g", 1, Sn=SN, Sb=SN, wb=wb)
    station = GFL2DC("d", 1, 2, Sn=SN, Sb=SN, wb=wb)
    assert isole.pdict["Cdc_pu"] == 2.0 and station.pdict["Cdc_pu"] == 0.2
    # une valeur donnee prime
    assert GFL2DC("e", 1, 2, Sn=SN, Sb=SN, wb=wb, Cdc_pu=0.7).pdict["Cdc_pu"] == 0.7


@pytest.mark.parametrize("X", [0.05, 0.5], ids=["SCR67", "SCR7"])
@pytest.mark.parametrize("P0", [0.1, 0.5, 1.0])
def test_stable_jusqu_a_pleine_puissance(P0, X):
    assert _max_re(P0, X) < 1e-6


def test_l_ancien_defaut_etait_instable():
    """Le mode a 69 Hz (tension continue, courant d'axe d, boucle de courant)
    que l'ancien condensateur laissait instable a 0,67 pu."""
    assert _max_re(2 / 3, Cdc_pu=0.2) > 100.0
