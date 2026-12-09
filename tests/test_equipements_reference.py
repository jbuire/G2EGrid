"""Les equipements charges depuis leurs fichiers JSON rendent les nombres des
classes Python qu'ils remplacent.

``tests/donnees/equipements_reference.json`` a ete calcule avec les classes
d'origine (``gfl.py``, ``gfm.py``, ``sync_machine.py``...) le jour de leur
remplacement par les fichiers de ``g2egrid/equipements/`` : pour chaque classe,
plusieurs constructions (et leurs refus), les parametres obtenus, deux
initialisations sur des points de fonctionnement differents (consignes,
recalages, refus), les equations ``f``, ``g``, ``h`` et les gardes en deux
points tires au hasard. Un changement de l'une de ces valeurs est un
changement de modele : il s'explique, le fichier de reference ne se corrige
pas pour le faire passer.
"""

from __future__ import annotations

import copy
import json
import pathlib

import numpy as np
import pytest

from g2egrid.elements import chargeur, lignes_arbre
from g2egrid.noyau.element import InitContext

REFERENCE = json.loads(
    (
        pathlib.Path(__file__).parent / "donnees" / "equipements_reference.json"
    ).read_text(encoding="utf-8")
)
#: les equations compilees ne different d'une version de SymPy a l'autre que
#: par l'ordre des sous-expressions communes ; tout le reste est exact
TOL = {"rel": 1e-12, "abs": 1e-13}


def _ctx(c) -> InitContext:
    return InitContext(
        v={k: complex(*v) for k, v in c["v"].items()},
        s={k: complex(*v) for k, v in c["s"].items()},
        w=c["w"],
        theta_g=c["theta_g"],
    )


def _valeur(v):
    return complex(*v) if isinstance(v, list) else v


def _verifier(el, ref) -> None:
    assert el.pdict == pytest.approx(ref["pdict"], rel=1e-15, abs=0.0)
    for k, v in ref["attributs"].items():
        w = getattr(el, k)
        assert (w == pytest.approx(v, rel=1e-15)) if isinstance(v, float) else w == v, k
    for meth in ("scheduled_injection", "scheduled_injection_dc", "admittance_ybus"):
        attendu = ref.get(meth)
        obtenu = getattr(el, meth)()
        if attendu is None:
            assert obtenu is None, meth
        else:
            assert complex(obtenu) == pytest.approx(complex(_valeur(attendu)), **TOL)
    for ini in ref["init"]:
        e = copy.deepcopy(el)
        if "erreur" in ini:
            with pytest.raises(ValueError) as err:
                e.initialize(_ctx(ini["ctx"]))
            assert str(err.value) == ini["erreur"]
            continue
        r = e.initialize(_ctx(ini["ctx"]))
        # les classes d'origine laissaient dans ce dictionnaire des valeurs de
        # travail (``_md``, ``_mq``, ``_vdc`` des convertisseurs), que rien ne
        # lisait : seuls comptent les etats, les variables algebriques et les
        # consignes
        attendu = {k: v for k, v in ini["resultat"].items() if not k.startswith("_")}
        assert set(r) == set(attendu)
        for k, v in attendu.items():
            assert complex(r[k]) == pytest.approx(complex(_valeur(v)), **TOL), k
        assert e.pdict == pytest.approx(ini["pdict"], **TOL)
    cm = type(el).compiled()
    p = np.array(el.p, dtype=float)
    for pt in ref["points"]:
        x, z, u = (np.array(pt[k]) for k in ("x", "z", "u"))
        for k in ("f", "g", "h"):
            assert list(getattr(cm, k)(x, z, u, p)) == pytest.approx(pt[k], **TOL), k
        for valeur, attendu in zip((0.0, 1.0), pt["gardes"]):
            q = p.copy()
            for m in el.modes:
                q[el.params.index(m)] = valeur
            obtenu = el.gardes(cm, x, z, u, q)
            assert [[g[0], g[2], g[3]] for g in obtenu] == [
                [g[0], g[2], g[3]] for g in attendu
            ]
            assert [g[1] for g in obtenu] == pytest.approx(
                [g[1] for g in attendu], **TOL
            )


CAS = [
    pytest.param(nom, k, id=f"{nom}-{k}")
    for nom, lignes in REFERENCE["classes"].items()
    for k in range(len(lignes))
]


@pytest.mark.parametrize(("nom", "k"), CAS)
def test_la_classe_json_rend_les_nombres_de_la_classe_d_origine(nom, k):
    ref = REFERENCE["classes"][nom][k]
    cls = chargeur.classe_depuis_json(nom)
    args = [tuple(a) if isinstance(a, list) else a for a in ref["args"]]
    if "erreur" in ref:
        with pytest.raises((ValueError, TypeError)) as err:
            cls(*args, **ref["kwargs"])
        assert str(err.value) == ref["erreur"]
        return
    _verifier(cls(*args, **ref["kwargs"]), ref)


@pytest.mark.parametrize("k", range(len(REFERENCE["lignes_arbre"])))
def test_les_machines_a_ligne_d_arbre_aussi(k):
    ref = REFERENCE["lignes_arbre"][k]
    wb = 2 * np.pi * 50
    if "arbre" in ref:
        el = lignes_arbre.turbo_alternateur_nomme(
            "t", 2, 900e6, 100e6, wb, arbre=ref["arbre"], **ref["kwargs"]
        )
    else:
        ligne = lignes_arbre.ligne_deux_masses(*ref["ligne_deux_masses"])[0]
        el = lignes_arbre.turbo_alternateur("t", 2, 300e6, 100e6, wb, ligne=ligne)
    _verifier(el, ref)


def test_chaque_equipement_a_sa_reference():
    """Toute classe d'equipement du paquet est couverte par la reference."""
    couvertes = set(REFERENCE["classes"])
    assert set(chargeur.classes()) - {"Branch"} <= couvertes
