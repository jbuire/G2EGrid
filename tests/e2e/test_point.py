"""Le point de fonctionnement dans Chromium : au double-clic, et en recapitulatif.

* la fiche d'un equipement (double-clic sur le schema) a une section Point de
  fonctionnement : ce qui le fixe au load flow, modifiable sur place, et ce
  que le load flow en donne ;
* une charge R-L s'y regle par sa puissance (P, Q, dans les colonnes
  ``Pl_W``, ``Ql_var`` de son bus) ; R, X et L se recalculent a la tension du
  load flow, ``R + jX = |V|^2/conj(P + jQ)`` ; un reactif nul ou negatif est
  refuse (une R-L ne le consomme pas) ;
* une source s'y regle par le type de son bus et ses consignes, ecrits dans
  ``Y_DER`` : un PQ tient P et Q, un PV P et V ;
* l'onglet Point de fonctionnement recapitule tous les equipements, charges
  speciales comprises, avec ce que le load flow en donne : il se calcule a
  l'ouverture ; une valeur corrigee la est celle de la fiche.

Les fixtures (serveur, navigateur, page) sont celles de ``test_navigateur``.
"""

from __future__ import annotations

import math

import pytest

pytest.importorskip("fastapi")
pytest.importorskip("playwright.sync_api")

import test_navigateur as _nav

serveur = _nav.serveur
navigateur = _nav.navigateur
page = _nav.page


def _fiche(page, table, index):
    page.evaluate(f"ouvrirFiche('{table}', {index})")
    page.wait_for_function(
        f"E.fiche && E.fiche.element.table === '{table}' && !$('#fiche').hidden",
        timeout=60000,
    )
    return page.locator("#fiche [data-section-point]")


def _attendre(page, js, timeout=60000):
    page.wait_for_function(js, timeout=timeout)


def test_charge_rl_par_sa_puissance(page):
    _nav._charger(page, "wscc9")
    i = page.evaluate("E.tables.Y_DER.findIndex(r => r[0] === 5)")
    sec = _fiche(page, "Y_DER", i)
    assert page.evaluate("E.fiche.element.classe") == "RLLoad"
    # P et Q de la charge, en MW et Mvar
    assert sec.locator('input[data-champ="P"]').input_value() == "125"
    assert sec.locator('input[data-champ="Q"]').input_value() == "50"
    z0 = page.evaluate("E.fiche.point.impedance")
    V = page.evaluate("E.fiche.point.V")
    # R + jX = |V|^2/conj(S), en pu de la base du reseau (100 MVA)
    s = complex(1.25, 0.5)
    attendu = V**2 / s.conjugate()
    assert z0["R"] == pytest.approx(attendu.real, rel=1e-9)
    assert z0["X"] == pytest.approx(attendu.imag, rel=1e-9)
    zb = 230e3**2 / 100e6
    assert z0["L_mH"] == pytest.approx(
        attendu.imag * zb / (2 * math.pi * 60) * 1e3, rel=1e-9
    )
    assert "mH" in sec.locator('[data-impedance="L"]').inner_text()
    # la puissance se change dans la fiche : la ligne de Y_DER suit, et
    # l'impedance se recalcule au nouveau point
    champ = sec.locator('input[data-champ="P"]')
    champ.fill("90")
    champ.press("Enter")
    _attendre(page, f"E.tables.Y_DER[{i}][7] === 90e6")
    _attendre(page, "E.fiche.point && E.fiche.point.P === 90")
    z1 = page.evaluate("E.fiche.point.impedance")
    V1 = page.evaluate("E.fiche.point.V")
    attendu = V1**2 / complex(0.9, 0.5).conjugate()
    assert z1["R"] == pytest.approx(attendu.real, rel=1e-9)
    assert z1["R"] > z0["R"]
    # un reactif nul est refuse : la cellule ne bouge pas
    q = sec.locator('input[data-champ="Q"]')
    q.fill("0")
    q.press("Enter")
    page.wait_for_timeout(300)
    assert page.evaluate(f"E.tables.Y_DER[{i}][8]") == 50e6
    assert q.input_value() == "50"
    assert "Q > 0" in page.locator("#etat").inner_text()


def test_source_par_le_type_de_son_bus(page):
    _nav._charger(page, "wscc9")
    k = page.evaluate("E.tables.T_SMs.findIndex(r => r[1] === 2)")
    sec = _fiche(page, "T_SMs", k)
    iy = page.evaluate("E.tables.Y_DER.findIndex(r => r[0] === 2)")
    # un PV : P et V se reglent, Q non
    assert page.evaluate(f"E.tables.Y_DER[{iy}][1]") == 2
    assert sec.locator('input[data-champ="Q"]').is_disabled()
    assert not sec.locator('input[data-champ="P"]').is_disabled()
    p = sec.locator('input[data-champ="P"]')
    p.fill("150")
    p.press("Enter")
    _attendre(page, f"E.tables.Y_DER[{iy}][5] === 150e6")
    _attendre(page, "E.fiche.point && Math.abs(E.fiche.point.P - 150) < 1e-6")
    assert "produite" in sec.locator('[data-point="puissance"]').inner_text()
    # passe en PQ : Q se regle, V non
    sec.locator('select[data-champ="type"]').select_option("3")
    _attendre(page, f"E.tables.Y_DER[{iy}][1] === 3")
    _attendre(
        page, "!$('#fiche [data-section-point] input[data-champ=\"Q\"]').disabled"
    )
    assert sec.locator('input[data-champ="V"]').is_disabled()


def test_recapitulatif_du_point_de_fonctionnement(page):
    _nav._charger(page, "wscc9")
    # une charge speciale de plus, posee par sa table
    page.evaluate("E.tables.T_Loads = [[1, 6, 20e6, 5e6, 'P']]; modifie();")
    page.click('nav button[data-onglet="loadflow"]')
    # le load flow se lance a l'ouverture de l'onglet
    _attendre(page, "E.res && E.res.lf")
    noms = page.evaluate(
        "[...document.querySelectorAll('#table-point tr[data-point-nom]')]"
        ".map(t => t.dataset.pointNom)"
    )
    for n in ("SM1", "SM2", "SM3", "Load5", "Load6", "Load8", "LoadP1_6"):
        assert n in noms, (n, noms)
    # la charge speciale : sa puissance, modifiable ici comme dans sa fiche
    ligne = page.locator('#table-point tr[data-point-nom="LoadP1_6"]')
    assert ligne.locator('input[data-champ="P"]').input_value() == "20"
    ligne.locator('input[data-champ="P"]').fill("25")
    ligne.locator('input[data-champ="P"]').press("Enter")
    _attendre(page, "E.tables.T_Loads[0][2] === 25e6")
    # recalcul : la production du slack suit, et le recapitulatif la montre
    page.click("#btn-loadflow")
    _attendre(page, "E.res && E.res.lf")
    sm1 = page.locator('#table-point tr[data-point-nom="SM1"] td.chiffre')
    assert sm1.count() == 4 and sm1.nth(0).inner_text() != "--"
    # la fiche ouverte depuis le recapitulatif montre la meme valeur
    page.locator('#table-point tr[data-point-nom="LoadP1_6"] a').click()
    _attendre(
        page, "E.fiche && E.fiche.element.nom === 'LoadP1_6' && !$('#fiche').hidden"
    )
    sec = page.locator("#fiche [data-section-point]")
    assert sec.locator('input[data-champ="P"]').input_value() == "25"


def test_traduit(page):
    """Chaque texte nouveau de la fiche et du recapitulatif a son anglais."""
    _nav._charger(page, "wscc9")
    page.click('[data-langue="en"]')
    try:
        i = page.evaluate("E.tables.Y_DER.findIndex(r => r[0] === 5)")
        _fiche(page, "Y_DER", i)
        page.wait_for_timeout(500)
        page.keyboard.press("Escape")
        page.click('nav button[data-onglet="loadflow"]')
        _attendre(page, "E.res && E.res.lf")
        page.wait_for_timeout(500)
        manquants = page.evaluate("I18N.manquants()")
        nouveaux = [
            m
            for m in manquants
            if any(
                mot in m
                for mot in (
                    "consomm",
                    "produite",
                    "consigne",
                    "recapitulatif",
                    "Au load flow",
                    "Impedance",
                    "type du bus",
                    "au bus",
                )
            )
        ]
        assert not nouveaux, nouveaux
    finally:
        page.click('[data-langue="fr"]')


def test_modele_de_charge_par_sa_puissance(page):
    """Un modele de charge du catalogue (T_Blocs) dont la consommation est
    ``kS*P0`` : P0 est en pu de l'equipement (Sn = 30 MVA). La fiche montre
    P0.Sn en MW, et ce qu'on y ecrit revient a P0 (PARAMS_PAR_ELEMENT)."""
    import json
    import pathlib

    m = json.loads(
        (
            pathlib.Path(__file__).parents[2] / "equipements" / "charge_rl.json"
        ).read_text(encoding="utf-8")
    )
    assert m["load_flow"]["P"] == "kS*P0"
    _nav._charger(page, "wscc9")
    page.evaluate(
        "m => { E.tables.MODELES_BLOCS = {chg: m}; "
        "E.tables.T_Blocs = [[1, 5, 'chg', 30e6]]; modifie(); }",
        m,
    )
    sec = _fiche(page, "T_Blocs", 0)
    p0 = m["parametres"]["P0"]
    assert float(sec.locator('input[data-champ="P"]').input_value()) == pytest.approx(
        p0 * 30
    )
    _attendre(page, f"E.fiche.point && Math.abs(E.fiche.point.P - {p0 * 30}) < 1e-9")
    champ = sec.locator('input[data-champ="P"]')
    champ.fill("15")
    champ.press("Enter")
    _attendre(
        page,
        "((E.tables.PARAMS_PAR_ELEMENT || {}).Blocs1_5 || {}).P0 === 0.5",
    )
    _attendre(page, "E.fiche.point && Math.abs(E.fiche.point.P - 15) < 1e-9")


def test_le_comportement_par_defaut_vient_du_fichier(page):
    """Le type du bus d'un equipement pose est le comportement PAR DEFAUT de
    sa classe, la cle load_flow de son fichier : un formeur seul dans son ile
    en devient la reference, une machine synchrone (slack) la lui prend --
    il passe PV --, un suiveur est PQ. La fiche le montre et sait le
    retablir apres un changement."""
    page.evaluate("poser(reseauVide(), {}, 'vide')")
    page.wait_for_function("E.tables && E.tables.nom === 'vide'")
    page.evaluate("poserBus([300, 300])")
    hote = page.evaluate("E.tables.Y_DER[0][0]")
    assert page.evaluate("E.defauts.comportements.SynchronousMachine") == "slack"
    assert page.evaluate("E.defauts.comportements.GFM1") == "PV"
    assert page.evaluate("E.defauts.comportements.GFL1") == "PQ"

    def type_du_bus(table):
        return page.evaluate(
            f"(() => {{ const b = E.tables.{table}.at(-1)[1];"
            " return E.tables.Y_DER.find(r => r[0] === b)[1]; })()"
        )

    page.evaluate(f"poserEquipement('GFM1', {hote})")
    assert type_du_bus("T_GFM1s") == 1  # seul formeur : la reference
    page.evaluate(f"poserEquipement('SM', {hote})")
    assert type_du_bus("T_SMs") == 1  # slack par defaut : il la prend
    assert type_du_bus("T_GFM1s") == 2  # le formeur passe PV
    page.evaluate(f"poserEquipement('GFL1', {hote})")
    assert type_du_bus("T_GFL1s") == 3
    # la fiche de la machine : son comportement par defaut, et le retablir
    bsm = page.evaluate("E.tables.T_SMs[0][1]")
    page.evaluate("ouvrirFiche('T_SMs', 0)")
    page.wait_for_function(
        "E.fiche && E.fiche.element.table === 'T_SMs' && !$('#fiche').hidden",
        timeout=60000,
    )
    sec = page.locator("#fiche [data-section-point]")
    assert sec.locator('[data-defaut="slack"]').count() == 1
    bouton = sec.locator('[data-action="comportement-defaut"]')
    assert bouton.is_disabled()
    sec.locator('select[data-champ="type"]').select_option("2")
    _attendre(page, f"E.tables.Y_DER.find(r => r[0] === {bsm})[1] === 2")
    _attendre(
        page,
        "!$('#fiche [data-action=\"comportement-defaut\"]').disabled",
    )
    page.locator('#fiche [data-action="comportement-defaut"]').click()
    _attendre(page, f"E.tables.Y_DER.find(r => r[0] === {bsm})[1] === 1")
