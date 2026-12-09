"""Aides communes des tests des equipements decrits en JSON, sans test propre.

* :func:`reseau` : le reseau d'essai (bus infini, ligne, bus 2 ou se pose
  l'equipement) ; :func:`banc_smib` : le meme, au reglage d'un GFL ou d'un GFM ;
* :func:`spectre`, :func:`sans_jauge`, :func:`ecart_spectres` : resoudre un
  reseau et comparer deux spectres apres appariement optimal ;
* :data:`CAS`, :func:`natif`, :func:`vers_modele` : des elements natifs dans
  leur reseau du catalogue, et le meme reseau ou un modele prend leur place.
"""

from __future__ import annotations

import copy

import g2egrid.catalogue as cat
import numpy as np
from g2egrid.tables import Tables, assembler
from scipy.optimize import linear_sum_assignment

from g2egrid.elements import (
    GFL1,
    GFL2,
    GFM1,
    GFM2,
    IB,
    GFMdVOC,
    GFMMatching,
    RLLoad,
    SynchronousMachine,
)

#: tolerances des comparaisons a un element natif
TOL_SPECTRE = 1e-8
TOL_LF = 1e-10
#: parametres que le reseau fournit
RESERVES = ("kS", "wb")


def reseau(modele: dict, P: float = 20e6, Q: float = 5e6) -> Tables:
    """Un bus infini (bus 1) relie par une ligne au bus 2, ou l'equipement
    ``modele`` injecte ``P``, ``Q`` (bus PQ, type 3 ; le slack est le
    type 1)."""
    return Tables(
        Y_DER=[
            (1, 1, 20e3, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0),
            (2, 3, 20e3, 1.0, 0.0, P, Q, 0.0, 0.0),
        ],
        T_Lines_pu=[(1, 1, 2, 1.0, 0.01, 0.05, 0.0, 20e3, 100e6)],
        T_IBs=[(1, 1, 1e9, 1.0, 0.0, 0.001, 0.01)],
        # un condensateur au bus 2 : sans lui, le noeud n'a que sa resistance
        # de causalite, et une injection a puissance constante y est instable
        T_Shunts=[(1, 2, 0.01)],
        T_Blocs=[(1, 2, "src")],
        MODELES_BLOCS={"src": modele},
    )


def banc_smib(modele: dict, genre: str, X: float = 0.15) -> Tables:
    """Bus infini, ligne de reactance ``X``, equipement de 10 MVA au bus 2
    (``genre`` : ``"gfl"`` PQ a 8 MW / 1 Mvar, ``"gfm"`` PV a 8 MW)."""
    return Tables(
        Y_DER=[
            (1, 1, 20e3, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0),
            (2, 3 if genre == "gfl" else 2, 20e3, 1.01, 0.0, 8e6, 1e6, 0.0, 0.0),
        ],
        T_Lines_pu=[(1, 1, 2, 1.0, 0.01, X, 0.0, 20e3, 100e6)],
        T_IBs=[(1, 1, 1e9, 1.0, 0.0, 0.001, 0.01)],
        T_Blocs=[(1, 2, "m", 10e6)],
        MODELES_BLOCS={"m": modele},
    )


def spectre(t: Tables):
    """(net, lf, valeurs propres de A) ; le load flow doit converger."""
    net = assembler(t)
    lf = net.run_loadflow()
    assert lf.converged, "le load flow ne converge pas"
    net.solve_equilibrium()
    ss = net.build_state_space()
    return net, lf, np.linalg.eigvals(ss.A)


def sans_jauge(lam: np.ndarray, seuil: float = 1e-6) -> np.ndarray:
    """Retire le(s) mode(s) de jauge (valeur propre nulle)."""
    return lam[np.abs(lam) > seuil]


def ecart_spectres(a: np.ndarray, b: np.ndarray) -> float:
    """Ecart relatif maximal entre deux spectres apres appariement optimal
    (probleme d'affectation) : trier par partie reelle serait fragile quand
    deux modes ont des parties reelles voisines. Relatif a ``max(1, |a|)`` :
    les modes de module inferieur a 1 rad/s sont juges en absolu (le bruit
    numerique de ``eig`` est de l'ordre de 1e-11 sur ces matrices)."""
    assert a.size == b.size, f"{a.size} modes contre {b.size}"
    cout = np.abs(a[:, None] - b[None, :])
    i, j = linear_sum_assignment(cout)
    return float(np.max(cout[i, j] / np.maximum(1.0, np.abs(a[i]))))


# --------------------------------------------- des natifs dans leur reseau
def _charger(nom: str):
    return copy.deepcopy(cat.charger(nom))


def _gfl1():
    t = _charger("smib_gfl")
    t.T_GFL1s, t.T_GFL2s = t.T_GFL2s, []
    return t, "T_GFL1s", 0, "GFL2"


def _gfl2():
    return _charger("smib_gfl"), "T_GFL2s", 0, "GFL2"


def _gfm1():
    return _charger("wscc9_gfm"), "T_GFM1s", 0, "GFM2"


def _gfm2():
    t = _charger("smib_gfm")
    t.T_GFM2s, t.T_GFM3s = t.T_GFM3s, []
    return t, "T_GFM2s", 0, "GFM2"


def _gfm_dvoc():
    t, table, idx, nom = _gfm2()
    t.GFM_PARAMS = dict(t.GFM_PARAMS, loi="dvoc")
    return t, table, idx, nom


def _gfm_matching():
    t = _charger("smib_gfm")
    t.GFM_PARAMS = dict(t.GFM_PARAMS, loi="matching")
    return t, "T_GFM3s", 0, "GFM2"


def _ib():
    return _charger("smib_sm"), "T_IBs", 0, "IB1"


def _sm():
    return _charger("smib"), "T_SMs", 0, "SM1"


def _charge():
    return _charger("wscc9"), "Y_DER", 4, "Load5"


#: un element natif par classe : sa classe et la fabrique de son reseau
#: ``(tables, table, indice, nom de l'element)``
CAS = {
    "GFL1": (GFL1, _gfl1),
    "GFL2": (GFL2, _gfl2),
    "GFM1": (GFM1, _gfm1),
    "GFM2": (GFM2, _gfm2),
    "GFMdVOC": (GFMdVOC, _gfm_dvoc),
    "GFMMatching": (GFMMatching, _gfm_matching),
    "IB": (IB, _ib),
    "SM": (SynchronousMachine, _sm),
    "RLLoad": (RLLoad, _charge),
}


def vers_modele(t, table: str, index: int, modele: dict):
    """Pose ``modele`` a la place de la ligne ``table[index]`` : meme bus, meme
    ``Sn_VA``. Pour une charge (ligne de ``Y_DER``), la meme puissance est
    declaree en generation negative."""
    if table == "Y_DER":
        ligne = list(t.Y_DER[index])
        bus, Pl, Ql = int(ligne[0]), ligne[7], ligne[8]
        ligne[5], ligne[6], ligne[7], ligne[8] = -Pl, -Ql, 0.0, 0.0
        t.Y_DER[index] = tuple(ligne)
        Sn = t.Sb
    else:
        ligne = getattr(t, table).pop(index)
        bus, Sn = int(ligne[1]), ligne[2]
    t.T_Blocs = [*t.T_Blocs, (len(t.T_Blocs) + 1, bus, "modele", Sn)]
    t.MODELES_BLOCS = {**t.MODELES_BLOCS, "modele": modele}
    return t


_NATIFS: dict[str, tuple] = {}


def natif(cas: str):
    """(tables, table, index, load flow, spectre, parametres natifs), calcule
    une fois par cas."""
    if cas not in _NATIFS:
        cls, fab = CAS[cas]
        t, table, index, nom = fab()
        net, lf, lam = spectre(copy.deepcopy(t))
        el = next(e for e in net.all_elements if e.name == nom)
        assert type(el) is cls, (type(el), cls)
        params = {k: v for k, v in el.pdict.items() if k not in RESERVES}
        _NATIFS[cas] = (t, table, index, lf, lam, params)
    return _NATIFS[cas]
