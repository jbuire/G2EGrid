"""La fiche d'une ligne qui ne porte pas elle-meme son element.

* un condensateur shunt (``T_Shunts`` a B >= 0, ``T_ShuntsDC``) n'a pas
  d'equation propre : sa capacite s'ajoute a celle de son noeud. Sa fiche
  refusait (« aucun element dynamique a decrire ») ; c'est maintenant celle de
  son noeud, avec une note qui le dit (traduite) ;
* la ligne d'un VSC (``T_VSCs``) designe le convertisseur de son bus
  alternatif : la section Equations de sa fiche cherchait le GFL du bus quand
  c'etait un GFM (« l'element 'GFL16' n'existe pas »).

Voir :func:`g2egrid.reseau.noms.ligne_portee`.
"""

from __future__ import annotations

import pytest

from g2egrid.reseau.catalogue import charger

pytest.importorskip("fastapi")

from g2egrid_api.analyse.equations_edition import equations_element
from g2egrid_api.analyse.fiche import fiche_element


def test_condensateur_shunt_fiche_de_son_noeud():
    t = charger("ieee39_mixte")
    i = next(k for k, r in enumerate(t.T_Shunts) if float(r[2]) >= 0)
    b = int(t.T_Shunts[i][1])
    f = fiche_element(t, "T_Shunts", i)
    assert f["element"]["nom"] == f"bus{b}"
    assert "condensateur shunt" in f["note"]
    assert f["traductions"][f["note"]].startswith(f"Csh{int(t.T_Shunts[i][0])}_{b} is")
    # ses equations : celles du noeud, a lire
    d = equations_element(t, "T_Shunts", i)
    assert d["modele"] is None and d["lignes"] and "noeud" in d["pourquoi"]


def test_condensateur_continu_fiche_de_son_noeud():
    t = charger("cigre_mv_dc")
    f = fiche_element(t, "T_ShuntsDC", 0)
    assert f["element"]["classe"] == "BusDC"
    assert f["element"]["nom"] == f"bus{int(t.T_ShuntsDC[0][1])}"
    assert "condensateur continu" in f["note"].lower()


def test_la_ligne_d_un_vsc_designe_son_convertisseur():
    t = charger("cigre_mv_dc")
    for i, r in enumerate(t.T_VSCs):
        f = fiche_element(t, "T_VSCs", i)
        assert f["element"]["nom"][3:] == str(int(r[1]))
        d = equations_element(t, "T_VSCs", i)
        assert d["en_place"]
        assert d["modele"]["surcharge"]["classe"] == f["element"]["classe"]


def test_une_reactance_shunt_reste_elle_meme():
    t = charger("smib")
    b = next(int(r[0]) for r in t.Y_DER if int(r[1]) != 1)
    t = t.copie(T_Shunts=[(1, b, -0.05)])
    f = fiche_element(t, "T_Shunts", 0)
    assert f["element"]["classe"] == "ReactanceShunt" and "note" not in f
