"""La fiche d'un element dans Chromium : Equations, Parametres, Symboles.

* les parametres se modifient sur place : un reglage de machine s'ecrit dans
  ``PARAMS_PAR_BUS`` (comme dans ses proprietes), la reactance d'une ligne
  dans ``PARAMS_PAR_ELEMENT`` ; la valeur modifiee est en gras ;
* « Charger les parametres par defaut » retire ce que la fiche a ecrit ;
  annuler (Ctrl+Z) le rend ;
* un parametre fourni par le reseau ou recale au point de fonctionnement ne
  se modifie pas, et dit pourquoi ;
* les equations d'une ligne se lisent (elles ne se modifient pas) ;
* les proprietes d'un element sans reglages de famille ont la meme section
  Parametres.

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


def _fiche(page, table, index):
    page.evaluate(f"ouvrirFiche('{table}', {index})")
    page.wait_for_function(
        f"E.fiche && E.fiche.element.table === '{table}' && !$('#fiche').hidden",
        timeout=60000,
    )
    return page.locator('#fiche [data-section-parametres-element="fiche"]')


def _attendre_relue(page, nom, valeur):
    page.wait_for_function(
        f"(() => {{ const p = E.fiche.parametres.find(x => x.nom === '{nom}');"
        f" return p && Math.abs(p.valeur - {valeur!r}) < 1e-9; }})()",
        timeout=60000,
    )


def test_parametres_de_machine_modifies_puis_defaut(page):
    _nav._charger(page, "wscc9")
    par = _fiche(page, "T_SMs", 0)
    bus = page.evaluate("E.fiche.element.bus_reglages")
    h0 = page.evaluate("E.fiche.parametres.find(p => p.nom === 'H').valeur")
    champ = par.locator('input[data-parametre="H"]')
    champ.fill("9.5")
    champ.press("Enter")
    # un reglage de machine : dans PARAMS_PAR_BUS, comme dans ses proprietes
    page.wait_for_function(
        f"((E.tables.PARAMS_PAR_BUS || {{}})['{bus}'] || {{}}).H === 9.5"
    )
    _attendre_relue(page, "H", 9.5)
    ligne = page.locator(
        '#fiche [data-section-parametres-element="fiche"] tr[data-parametre="H"]'
    )
    assert "param-modifie" in ligne.get_attribute("class")
    # fourni par le reseau, recale : pas de champ, une raison
    for nom in ("wb", "theta_g0"):
        tr = page.locator(
            f'#fiche [data-section-parametres-element="fiche"] tr[data-parametre="{nom}"]'
        )
        assert tr.locator("input").count() == 0
        assert tr.locator("td.fiche-fige").get_attribute("title")
    # retour aux defauts
    page.wait_for_timeout(700)  # une nouvelle entree d'historique
    page.locator('#fiche [data-action="parametres-defaut"]').click()
    page.wait_for_function(f"!(((E.tables.PARAMS_PAR_BUS || {{}})['{bus}'] || {{}}).H)")
    _attendre_relue(page, "H", h0)
    # annuler rend la valeur ecrite
    page.wait_for_timeout(700)
    page.keyboard.press("Control+z")
    page.wait_for_function(
        f"((E.tables.PARAMS_PAR_BUS || {{}})['{bus}'] || {{}}).H === 9.5"
    )


def test_reactance_de_ligne_propre_a_l_element(page):
    _nav._charger(page, "wscc9")
    par = _fiche(page, "T_Lines_pu", 0)
    nom = page.evaluate("E.fiche.element.nom")
    x0 = page.evaluate("E.fiche.parametres.find(p => p.nom === 'X').valeur")
    champ = par.locator('input[data-parametre="X"]')
    champ.fill(str(2 * x0))
    champ.press("Enter")
    page.wait_for_function(
        f"((E.tables.PARAMS_PAR_ELEMENT || {{}})['{nom}'] || {{}}).X === {2 * x0!r}"
    )
    _attendre_relue(page, "X", 2 * x0)
    # les equations d'une ligne se lisent : aucune n'est modifiable
    eq = page.locator('#fiche [data-section-equations="fiche"]')
    eq.locator("tr.eq-ligne").first.wait_for(timeout=60000)
    assert eq.locator('tr.eq-ligne[data-modifiable="1"]').count() == 0
    assert "a lire seulement" in eq.inner_text()
    # le load flow tient avec la ligne modifiee
    page.keyboard.press("Escape")
    page.evaluate("calculerLoadflow()")
    page.wait_for_function("E.res.lf", timeout=60000)
    assert page.evaluate("E.res.lf.converge") is not False
    # retour aux defauts : la ligne n'a plus de valeur propre
    _fiche(page, "T_Lines_pu", 0)
    page.wait_for_timeout(700)
    page.locator('#fiche [data-action="parametres-defaut"]').click()
    page.wait_for_function(f"!(E.tables.PARAMS_PAR_ELEMENT || {{}})['{nom}']")
    _attendre_relue(page, "X", x0)


def test_parametres_dans_les_proprietes(page):
    """Un element sans reglages de famille (une ligne) a sa section
    Parametres dans ses proprietes ; une machine garde les siens."""
    _nav._charger(page, "wscc9")
    page.click('nav button[data-onglet="constructeur"]')
    page.evaluate("selectionner('T_Lines_pu', 1)")
    sec = page.locator('#inspecteur [data-section-parametres-element="inspecteur"]')
    sec.wait_for()
    sec.locator("summary").click()
    champ = sec.locator('input[data-parametre="R"]')
    champ.wait_for(timeout=60000)
    champ.fill("0.02")
    champ.press("Enter")
    page.wait_for_function(
        "Object.values(E.tables.PARAMS_PAR_ELEMENT || {}).some(p => p.R === 0.02)"
    )
    page.evaluate("selectionner('T_SMs', 0)")
    assert page.locator("#inspecteur [data-section-parametres-element]").count() == 0
    assert page.locator('#inspecteur [data-action="parametres-defaut"]').count() == 1


def test_supprimer_un_element_retire_ses_parametres(page):
    _nav._charger(page, "wscc9")
    page.click('nav button[data-onglet="constructeur"]')
    page.evaluate(
        "E.tables.PARAMS_PAR_ELEMENT = {L1_4_5: {X: 0.2}, SM2: {H: 3}}; modifie()"
    )
    i = page.evaluate(
        "E.tables.T_Lines_pu.findIndex(r => nomsElementLigne('T_Lines_pu', r)[0] === 'L1_4_5')"
    )
    assert i >= 0
    page.evaluate(f"selectionner('T_Lines_pu', {i}); supprimerSelection()")
    assert page.evaluate("Object.keys(E.tables.PARAMS_PAR_ELEMENT)") == ["SM2"]


def test_onglet_code_python_et_matlab(page):
    """L'onglet Code donne le script Python (un Atelier) et le script G2Egrid
    V2 (MATLAB, au gabarit de reseaux_test) ; le choix du catalogue ne vaut
    que pour Python."""
    _nav._charger(page, "wscc9")
    page.click('nav button[data-onglet="export"]')
    page.click("#btn-code")
    page.wait_for_function(
        "document.querySelector('#code-python').value.includes('Atelier')"
    )
    page.select_option("#code-langage", "matlab")
    assert page.locator("#code-catalogue-choix").is_hidden()
    page.wait_for_function(
        "document.querySelector('#code-python').value.includes('buildFromMatrices')",
        timeout=60000,
    )
    src = page.input_value("#code-python")
    assert "Section IV : Analyse petit-signal" in src and "Y_DER = [" in src
    assert page.evaluate("E.codeFichier").endswith("_script.m")
    page.select_option("#code-langage", "python")
    assert page.locator("#code-catalogue-choix").is_visible()


def test_condensateur_shunt_ouvre_la_fiche_de_son_noeud(page):
    """Un condensateur shunt n'a pas d'equation propre : sa fiche refusait
    (« aucun element dynamique a decrire »). C'est celle de son noeud, avec
    une note qui le dit ; ses equations (celles du noeud) se lisent."""
    _nav._charger(page, "kundur_mazauric")
    i = page.evaluate("E.tables.T_Shunts.findIndex((r) => +r[2] >= 0)")
    assert i >= 0
    page.evaluate(f"ouvrirFiche('T_Shunts', {i})")
    page.wait_for_selector("#fiche-corps .fiche-note", timeout=60000)
    assert "condensateur shunt" in page.inner_text("#fiche-corps .fiche-note")
    assert page.locator("#fiche-corps > .pb.erreur").count() == 0
    sec = page.locator('#fiche [data-section-equations="fiche"]')
    sec.locator("tr.eq-ligne").first.wait_for(timeout=60000)
    assert sec.locator(".eq-pas-modifiable").count() == 0


def test_puissance_nominale_modifiable_et_affichee(page):
    """La puissance nominale : en tete des parametres de la fiche, en MVA,
    ecrite sur la ligne de table (pas dans les reglages) ; kS = Sn/Sb la
    suit ; le schema l'affiche a cote des symboles, la case de la palette
    la masque, et annuler la rend."""
    _nav._charger(page, "wscc9")
    etiquettes = "[...document.querySelectorAll('#canevas [data-puissance]')].map(n => n.textContent)"
    textes = page.evaluate(etiquettes)
    assert "247.5 MVA" in textes and textes.count("100 MVA") == 3  # 3 SM, 3 transfos
    par = _fiche(page, "T_SMs", 0)
    tr = par.locator('tr[data-parametre="Sn"]')
    assert tr.get_attribute("data-cible") == "ligne" and "[MVA]" in tr.inner_text()
    champ = tr.locator("input")
    assert float(champ.input_value()) == 247.5
    champ.fill("300")
    champ.press("Enter")
    page.wait_for_function("E.tables.T_SMs[0][2] === 300e6")
    assert not page.evaluate("(E.tables.PARAMS_PAR_ELEMENT || {}).SM1")
    _attendre_relue(page, "Sn", 300e6)
    _attendre_relue(page, "kS", 3.0)
    # une puissance nulle est refusee : la ligne garde 300 MVA
    champ = page.locator(
        '#fiche [data-section-parametres-element="fiche"] tr[data-parametre="Sn"] input'
    )
    champ.fill("0")
    champ.press("Enter")
    page.wait_for_timeout(300)
    assert page.evaluate("E.tables.T_SMs[0][2]") == 300e6
    assert "strictement positive" in page.locator("#etat").inner_text()
    # le schema suit ; la case masque les etiquettes, puis les rend
    page.keyboard.press("Escape")
    page.wait_for_function(f"{etiquettes}.includes('300 MVA')")
    page.uncheck("#voir-puissances")
    assert page.locator("#canevas [data-puissance]").count() == 0
    page.check("#voir-puissances")
    assert page.locator("#canevas [data-puissance]").count() == 6
    # annuler rend la puissance d'origine
    page.evaluate("document.activeElement && document.activeElement.blur()")
    page.wait_for_timeout(700)
    page.keyboard.press("Control+z")
    page.wait_for_function("E.tables.T_SMs[0][2] === 247.5e6")


def test_puissance_nominale_dans_les_proprietes_d_un_bus_infini(page):
    """Un element sans reglages de famille (ici un bus infini) : la section
    Parametres de ses proprietes a la meme ligne Sn que sa fiche."""
    _nav._charger(page, "smib")
    page.click('nav button[data-onglet="constructeur"]')
    page.evaluate("selectionner('T_IBs', 0)")
    det = page.locator('#inspecteur [data-section-parametres-element="inspecteur"]')
    det.wait_for()
    det.locator("summary").click()
    tr = det.locator('tr[data-parametre="Sn"]')
    tr.wait_for(timeout=60000)
    assert tr.get_attribute("data-cible") == "ligne"
    sn0 = page.evaluate("E.tables.T_IBs[0][2]")
    assert float(tr.locator("input").input_value()) == sn0 / 1e6
