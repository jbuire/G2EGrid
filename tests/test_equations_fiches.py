"""Les equations des convertisseurs ecrites comme leur fiche.

Le modele a equations d'un convertisseur (:func:`equations_depuis_instance`)
et ses equations a lire (:func:`equations_reseau._lignes_lisibles`) suivent
sa fiche (:mod:`g2egrid.elements.fiches`) : signaux intermediaires nommes,
equations rangees par sous-systeme. On verifie qu'ils disent EXACTEMENT la
meme chose que les equations developpees -- memes derivees, memes sorties,
une fois les signaux substitues --, en des points tires au hasard.
"""

from __future__ import annotations

import random

import pytest
import sympy as sp

from g2egrid.elements import modele_json as be
from g2egrid.elements.natifs import instance_native

CLASSES = ("GFM1", "GFM2", "GFM3", "GFM4", "GFL1", "GFL2", "GFMdVOC", "GFMMatching")


def _developpe(el) -> dict:
    """Le modele a equations d'avant : les expressions developpees."""
    garde = be._depuis_fiche
    be._depuis_fiche = lambda *a, **k: None
    try:
        return be.equations_depuis_instance(el)
    finally:
        be._depuis_fiche = garde


def _substitue(m: dict):
    """``(derivees, sorties)`` d'un modele, ses algebriques explicites
    substituees (elles s'enchainent sans boucle)."""
    alg = {a["nom"]: sp.sympify(a["expr"]) for a in m["algebriques"]}
    sy = {n: sp.Symbol(n) for n in alg}
    for _ in range(len(alg) + 1):
        avant = dict(alg)
        alg = {
            n: e.xreplace({sy[k]: avant[k] for k in avant}) for n, e in avant.items()
        }
        if alg == avant:
            break
    sub = {sy[k]: v for k, v in alg.items()}
    f = {e["nom"]: sp.sympify(e["derivee"]).xreplace(sub) for e in m["etats"]}
    h = {k: sp.sympify(v).xreplace(sub) for k, v in m["sorties"].items()}
    return f, h


@pytest.mark.parametrize("nom", CLASSES)
def test_meme_modele_que_les_equations_developpees(nom):
    el = instance_native(nom)
    fiche = be.equations_depuis_instance(el)
    ancien = _developpe(el)
    fn, hn = _substitue(fiche)
    fa, ha = _substitue(ancien)
    assert set(fn) == set(fa) and set(hn) == set(ha)
    params = fiche["parametres"]
    symboles = set().union(
        *(
            e.free_symbols
            for e in [*fn.values(), *fa.values(), *hn.values(), *ha.values()]
        )
    )
    rng = random.Random(1234)
    for _ in range(4):
        val = {}
        for s in symboles:
            if params.get(s.name):
                val[s] = float(params[s.name]) * (1 + 0.1 * rng.uniform(-1, 1))
            elif s.name == "V":
                val[s] = rng.uniform(0.9, 1.1)
            else:
                val[s] = rng.uniform(-1, 1)
        for k in fn:
            a, b = float(fn[k].evalf(subs=val)), float(fa[k].evalf(subs=val))
            assert a == pytest.approx(b, rel=1e-9, abs=1e-9), (nom, k)
        for k in hn:
            a, b = float(hn[k].evalf(subs=val)), float(ha[k].evalf(subs=val))
            assert a == pytest.approx(b, rel=1e-9, abs=1e-9), (nom, k)


@pytest.mark.parametrize("nom", CLASSES)
def test_lisible_et_range_par_sous_systeme(nom):
    m = be.equations_depuis_instance(instance_native(nom))
    assert max(len(e["derivee"]) for e in m["etats"]) < 120
    etats = [e["nom"] for e in m["etats"]]
    # la commande avant le filtre qu'elle pilote
    assert etats.index("M_CLd") < etats.index("isd")
    noms = [a["nom"] for a in m["algebriques"]]
    assert "v_gd" in noms and "w" not in noms  # w est l'entree du reseau


def test_kRv_actif_garde_les_equations_developpees():
    """La fiche suppose l'impedance virtuelle de limitation inactive."""
    el = instance_native("GFM1", {"kRv": 0.5})
    m = be.equations_depuis_instance(el)
    assert not any(a["nom"] == "v_gd" for a in m["algebriques"])


def test_les_equations_a_lire_d_un_convertisseur_a_port_continu():
    from g2egrid.elements import GFL2DC
    from g2egrid.reseau.equations_reseau import _lignes_fiche

    lignes = _lignes_fiche(GFL2DC)
    assert lignes is not None
    genres = [li["genre"] for li in lignes]
    # les etats, puis les signaux, puis les sorties
    assert genres == sorted(genres, key=["etat", "algebrique", "sortie"].index)
    assert {li["variable"] for li in lignes if li["genre"] == "etat"} == set(
        GFL2DC.states
    )
    assert max(len(li["expression"]) for li in lignes) < 200
