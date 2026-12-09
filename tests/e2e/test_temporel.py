"""L'onglet Temporel dans Chromium.

* le modele (lineaire, non lineaire, les deux) et le solveur se choisissent ;
  le non lineaire garde toujours ses non-linearites (pas de case limiteurs) ;
* les variables affichables -- consignes et mesures, pas les etats bruts --
  sont dans une colonne a droite, avec une case a cocher chacune ;
* plusieurs graphes, chaque variable sur le graphe choisi ;
* tout l'onglet en pu ou en unites SI.

Les fixtures (serveur, navigateur, page) sont celles de ``test_navigateur``.
"""

from __future__ import annotations

import pytest

pytest.importorskip("fastapi")
pytest.importorskip("playwright.sync_api")

import test_navigateur as _nav

serveur = _nav.serveur
navigateur = _nav.navigateur
page = _nav.page


def test_variables_graphes_et_unites(page):
    _nav._charger(page, "wscc9")
    page.click('nav button[data-onglet="temporel"]')
    page.wait_for_function("E.res.signaux", timeout=60000)
    # plus d'etats traces ni de case limiteurs ; « Modele » et « Solveur »
    assert page.locator("#etats, #mesures, #limiteurs").count() == 0
    assert page.inner_text('label[for="voie"]') == "Modele"
    assert page.inner_text('label[for="integrateur"]') == "Solveur"
    # la colonne des variables : consignes et mesures
    groupes = page.locator("#var-liste details").evaluate_all(
        "l => l.map(d => d.dataset.groupe)"
    )
    assert groupes == ["Consignes", "Mesures"]
    # trois graphes au depart : frequence, tension, consigne perturbee
    graphes = page.evaluate("TP.graphes.map(g => g.vars)")
    assert len(graphes) == 3
    assert graphes[0][0].startswith("fm_") and graphes[1][0].startswith("V_")
    assert graphes[2] == [page.input_value("#entree")]
    page.click("#btn-temporel")
    page.wait_for_function("E.res.temporel", timeout=300000)
    courbes = page.locator("#graphes-temporel polyline").evaluate_all(
        "l => l.map(p => p.dataset.courbe)"
    )
    fm = graphes[0][0]
    # les deux modeles pour une mesure, une courbe pour une consigne
    assert f"{fm} (lineaire)" in courbes and f"{fm} (non lineaire)" in courbes
    assert graphes[2][0] in courbes
    # pu puis SI : la frequence en Hz, la tension en kV
    legende = page.inner_text("#graphes-temporel")
    assert f"{fm} [pu]" in legende
    page.check('input[name="unites-temporel"][value="si"]')
    legende = page.inner_text("#graphes-temporel")
    assert f"{fm} [Hz]" in legende and f"{graphes[1][0]} [kV]" in legende
    # un graphe de plus, une puissance dessus : a calculer, puis tracee
    page.click("#btn-graphe-ajouter")
    page.fill("#var-filtre", "P_SM2")
    page.locator('#var-liste input[data-variable="P_SM2"]').check()
    assert page.evaluate("TP.graphes[3].vars") == ["P_SM2"]
    assert "non calculees : P_SM2" in page.inner_text("#graphes-temporel")
    page.click("#btn-temporel")
    page.wait_for_function(
        "E.res.temporel && (E.res.temporel.mesures || {}).P_SM2", timeout=300000
    )
    assert "P_SM2 [MW]" in page.inner_text("#graphes-temporel")
    # la deplacer sur le premier graphe
    page.select_option('#var-liste select[data-graphe-de="P_SM2"]', "1")
    assert "P_SM2" in page.evaluate("TP.graphes[0].vars")
    assert page.evaluate("TP.graphes[3].vars") == []
