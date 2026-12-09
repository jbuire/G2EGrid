"""Les descriptions de la fiche : chaque parametre et chaque symbole des
equations d'un element a quelques mots qui disent ce qu'il est, en francais
et en anglais (:mod:`g2egrid.elements.descriptions`).

Deux niveaux : chaque nom de chaque classe de la bibliotheque (parametres,
etats, variables algebriques, entrees, sorties), puis la fiche elle-meme
(:func:`g2egrid_api.analyse.fiche.fiche_element`) sur des reseaux du catalogue,
qui montre aussi les noms des modeles a equations (``vd``, ``V``, ``w``,
``id``...).
"""

from __future__ import annotations

import pytest
from g2egrid.catalogue import charger

from g2egrid.elements.descriptions import decrire, description, famille
from g2egrid.elements.equations import classes
from g2egrid.reseau.tables import TABLES


def _noms(cls):
    # les noms de la classe, sans la compiler (la compilation SymPy d'un GFM
    # prend plusieurs secondes et ne change pas les noms)
    yield from ((n, "parametre") for n in cls.params)
    yield from ((n, "etat") for n in cls.states)
    yield from ((n, "algebrique") for n in cls.algebs)
    yield from ((n, "entree") for n in cls.input_names())
    yield from ((n, "sortie") for n in cls.output_names())


@pytest.mark.parametrize("nom", sorted(classes()))
def test_chaque_nom_de_chaque_classe_est_decrit(nom):
    cls = classes()[nom]
    manques = [(n, g) for n, g in _noms(cls) if decrire(nom, n, g) is None]
    assert not manques, f"{nom} : sans description {manques}"
    for n, g in _noms(cls):
        fr, en = decrire(nom, n, g)
        assert fr.strip() and en.strip() and fr != en, (nom, n)


def test_un_meme_nom_selon_l_element():
    """``R`` d'une ligne n'est pas ``R`` d'une charge ; ``w`` en entree d'un
    modele a equations est la pulsation du repere, pas celle du formeur."""
    assert "branche" in description("Line", "R")
    assert "charge" in description("RLLoad", "R")
    assert "repere" in description("GFM1", "w", "entree")
    assert "formeur" in description("GFM1", "w", "etat")
    assert description("SynchronousMachine", "theta", "etat").startswith(
        "angle du rotor"
    )
    assert description("Line", "R", langue="en").startswith("branch resistance")
    assert famille("GFL2DC") == "convertisseur" and famille("Line") == "branche"
    assert description("Inconnue", "pas_un_nom") == ""


# ----------------------------------------------------------------- la fiche
def _variantes():
    """Des reseaux du catalogue, et des variantes pour les tables qu'il ne
    couvre pas (statisme du 2e ordre, bus continu, charge a courant) :
    ``nom -> (tables, tables a decrire ou None pour toutes)``."""
    gfm = charger("wscc9_cigre")
    out = {
        "wscc9": (charger("wscc9"), None),
        "smib_sm": (charger("smib_sm"), None),
        "smib_gfl": (charger("smib_gfl"), None),
        "wscc9_cigre": (gfm, None),
        "cigre_b4": (charger("cigre_b4"), None),
    }
    for cible in ("T_GFM2s", "T_GFM4s"):
        t = gfm.copie()
        setattr(t, cible, list(t.T_GFM1s))
        t.T_GFM1s = []
        out[f"wscc9_cigre_{cible}"] = (t, (cible,))
    t = charger("cigre_b4").copie()
    t.T_Loads = [(*r[:4], "I") for r in t.T_Loads]
    out["cigre_b4_I"] = (t, ("T_Loads",))
    return out


@pytest.fixture(scope="module")
def fiches():
    pytest.importorskip("fastapi")
    from g2egrid_api.analyse.fiche import fiche_element

    out = []
    for nom, (t, tables) in _variantes().items():
        for table in tables or TABLES:
            if getattr(t, table):
                out.append((nom, table, fiche_element(t, table, 0)))
    return out


def test_la_fiche_decrit_tout(fiches):
    manques = []
    for nom, table, f in fiches:
        c = f["element"]["classe"]
        manques += [
            (nom, table, c, p["nom"]) for p in f["parametres"] if not p["description"]
        ]
        manques += [
            (nom, table, c, s["nom"]) for s in f["symboles"] if not s["description"]
        ]
    assert not manques


def test_la_fiche_traduit_ce_qu_elle_montre(fiches):
    for _nom, _table, f in fiches:
        textes = [p["description"] for p in f["parametres"]]
        textes += [p["pourquoi"] for p in f["parametres"] if p["pourquoi"]]
        textes += [s["description"] for s in f["symboles"]]
        textes += [s["genre"] for s in f["symboles"]]
        textes += [f["note"]] if "note" in f else []
        assert all(x in f["traductions"] for x in textes)


def test_la_fiche_couvre_les_classes(fiches):
    vues = {f["element"]["classe"] for _n, _t, f in fiches}
    assert {
        "SynchronousMachine",
        "SynchronousMachineTR",
        "GFM1",
        "GFM2",
        "GFM3DC",
        "GFM4",
        "GFL1",
        "GFL2",
        "GFL2DC",
        "IB",
        "Line",
        "Transformer",
        "PLoad",
        "ILoad",
        "BusDC",
        "LineDC",
    } <= vues
