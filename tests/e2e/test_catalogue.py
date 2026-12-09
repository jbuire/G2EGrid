"""L'onglet Catalogue d'equipements dans Chromium : creer un equipement
depuis un modele natif, le voir dans la liste et dans la palette de l'onglet
Reseau, le poser sur un bus, l'ouvrir sous la liste pour le modifier, le
retirer.

La bibliotheque est celle du serveur (partagee) : le test retire ce qu'il a
cree. Les fixtures (serveur, navigateur, page) sont celles de
``test_navigateur``.
"""

from __future__ import annotations

import uuid

import pytest

pytest.importorskip("fastapi")
pytest.importorskip("playwright.sync_api")

import test_navigateur as _nav

serveur = _nav.serveur
navigateur = _nav.navigateur
page = _nav.page


def test_creer_poser_modifier_retirer(page):
    nom = f"essai_{uuid.uuid4().hex[:8]}"
    _nav._charger(page, "wscc9")
    page.click('nav button[data-onglet="catalogue"]')
    page.wait_for_function(
        "CAT.charge && document.querySelector('#cat-natif').options.length > 5"
    )
    try:
        page.fill("#cat-nom", nom)
        page.select_option("#cat-natif", "GFM1")
        page.click("#btn-cat-creer")
        ligne = page.locator(f'#cat-liste tr[data-equipement="{nom}"]')
        ligne.wait_for(timeout=60000)
        assert "equations" in ligne.inner_text() and "GFM1" in ligne.inner_text()
        # la palette de l'onglet Reseau le propose
        assert page.locator(f'#palette-catalogue [data-catalogue="{nom}"]').count() == 1
        # le poser : l'outil d'equipement (T_Blocs), puis un clic sur un bus
        n0 = page.evaluate("(E.tables.T_Blocs || []).length")
        ligne.locator('[data-action="poser-equipement"]').click()
        page.wait_for_function("E.outil === 'Blocs'")
        assert page.evaluate("MOD.courant") == nom
        assert page.evaluate(f"!!E.tables.MODELES_BLOCS['{nom}']")
        page.locator('#canevas circle[data-bus="5"]').first.click()
        page.wait_for_function(f"(E.tables.T_Blocs || []).length === {n0 + 1}")
        assert page.evaluate("E.tables.T_Blocs.at(-1)[2]") == nom
        # le modifier : il s'ouvre sous la liste, ses equations et son JSON
        page.click('nav button[data-onglet="catalogue"]')
        page.locator(
            f'#cat-liste tr[data-equipement="{nom}"] [data-action="modifier-equipement"]'
        ).click()
        page.wait_for_selector("#cat-edition", state="visible", timeout=30000)
        # le titre est en capitales a l'affichage (CSS) : son texte, lui, garde le nom
        assert nom in page.text_content("#cat-edition h2")
        assert page.evaluate("CAT.edition.nom") == nom
    finally:
        page.evaluate(
            f"fetch('/api/catalogue/bibliotheque/{nom}', {{method: 'DELETE'}})"
        )
    page.click('nav button[data-onglet="catalogue"]')
    page.wait_for_function(
        f"!document.querySelector('#cat-liste tr[data-equipement=\"{nom}\"]')",
        timeout=30000,
    )


def test_equipements_json_livres_et_deposes(page):
    """Un equipement = un fichier JSON. Ceux de g2egrid/equipements/ sont au
    catalogue, marques livres, sans bouton de retrait ; un fichier depose dans
    la bibliotheque apparait a la reouverture de l'onglet, un fichier casse
    avec son erreur (et sans « Poser ») ; l'equipement pose a dans sa fiche les
    descriptions de son JSON."""
    import pathlib

    from g2egrid_api.analyse import bibliotheque as be

    livres = pathlib.Path(__file__).resolve().parents[2] / "equipements"
    bib = be.dossier_bibliotheque()
    bon, casse = f"depose_{uuid.uuid4().hex[:8]}", f"casse_{uuid.uuid4().hex[:8]}"
    _nav._charger(page, "wscc9")
    page.click('nav button[data-onglet="catalogue"]')
    ligne = page.locator('#cat-liste tr[data-equipement="source_pq"]')
    ligne.wait_for(timeout=30000)
    assert ligne.get_attribute("data-source") == "livre"
    assert "equipements/source_pq.json" in ligne.inner_text()
    assert ligne.locator('[data-action="supprimer-equipement"]').count() == 0
    try:
        bib.mkdir(parents=True, exist_ok=True)
        (bib / f"{bon}.json").write_text(
            (livres / "source_pq.json").read_text(encoding="utf-8"), encoding="utf-8"
        )
        (bib / f"{casse}.json").write_text("{ pas du json", encoding="utf-8")
        # la liste se relit a chaque ouverture de l'onglet
        page.click('nav button[data-onglet="constructeur"]')
        page.click('nav button[data-onglet="catalogue"]')
        page.locator(f'#cat-liste tr[data-equipement="{bon}"]').wait_for(timeout=30000)
        ko = page.locator(f'#cat-liste tr[data-equipement="{casse}"]')
        ko.wait_for(timeout=30000)
        assert "JSON invalide" in ko.inner_text()
        assert ko.locator('[data-action="poser-equipement"]').count() == 0
        assert page.locator(f'#palette-catalogue [data-catalogue="{bon}"]').count() == 1
        assert (
            page.locator(f'#palette-catalogue [data-catalogue="{casse}"]').count() == 0
        )
        # poser l'equipement livre sur le bus 5, puis lire sa fiche
        n0 = page.evaluate("(E.tables.T_Blocs || []).length")
        ligne.locator('[data-action="poser-equipement"]').click()
        page.wait_for_function("E.outil === 'Blocs'")
        page.locator('#canevas circle[data-bus="5"]').first.click()
        page.wait_for_function(f"(E.tables.T_Blocs || []).length === {n0 + 1}")
        page.evaluate(f"ouvrirFiche('T_Blocs', {n0})")
        page.wait_for_function(
            "E.fiche && E.fiche.element.table === 'T_Blocs'", timeout=60000
        )
        tf = page.evaluate("E.fiche.parametres.find(p => p.nom === 'Tf').description")
        assert tf == "constante de temps du courant [s]"
    finally:
        for n in (bon, casse):
            (bib / f"{n}.json").unlink(missing_ok=True)


#: ce qui sort de sa carte dans l'onglet Catalogue, et la page plus large que
#: la fenetre
_DEBORDS_CATALOGUE = """() => {
  const out = [];
  const d = document.documentElement;
  if (d.scrollWidth > d.clientWidth + 1) out.push(`page ${d.scrollWidth} > ${d.clientWidth}`);
  for (const carte of document.querySelectorAll('#onglet-catalogue .carte')) {
    const c = carte.getBoundingClientRect();
    for (const e of carte.querySelectorAll('*')) {
      const r = e.getBoundingClientRect();
      if (r.width && r.right > c.right + 1)
        out.push(`${e.tagName} ${e.id || ''} ${(e.textContent || '').slice(0, 40)}`);
    }
  }
  return out.slice(0, 10);
}"""

#: les boutons de la palette dont le texte deborde
_DEBORDS_PALETTE = """() => [...document.querySelectorAll('.palette button')]
  .filter((b) => b.offsetParent && b.scrollWidth > b.clientWidth + 1)
  .map((b) => b.textContent)"""


@pytest.mark.parametrize("largeur", [1500, 1100])
def test_les_libelles_longs_ne_debordent_pas(serveur, navigateur, largeur):
    """Les titres des modeles natifs (« Formeur de reseau, statisme du 2e
    ordre et bus continu · GFM4 »), les noms sans espace
    (« SynchronousMachineTR ») et les chemins des fichiers livres restent dans
    leur carte, la page ne defile pas en largeur, et la palette de l'onglet
    Reseau garde ces noms dans leurs boutons."""
    ctx = navigateur.new_context(
        viewport={"width": largeur, "height": 1000}, locale="fr-FR"
    )
    pg = ctx.new_page()
    erreurs: list[str] = []
    pg.on("pageerror", lambda e: erreurs.append(str(e)))
    try:
        pg.goto(f"{serveur}/?jeton={_nav.JETON}")
        pg.wait_for_function("typeof E !== 'undefined' && E.defauts", timeout=30000)
        pg.click('nav button[data-onglet="catalogue"]')
        pg.wait_for_function(
            "CAT.charge && document.querySelector("
            "'#cat-liste tr[data-equipement=\"SynchronousMachineTR\"]')",
            timeout=60000,
        )
        assert pg.evaluate(_DEBORDS_CATALOGUE) == []
        pg.click('nav button[data-onglet="constructeur"]')
        pg.wait_for_selector(
            '#palette-catalogue [data-catalogue="SynchronousMachineTR"]'
        )
        assert pg.evaluate(_DEBORDS_PALETTE) == []
        assert not erreurs, erreurs
    finally:
        ctx.close()


def test_poser_un_equipement_continu_et_un_convertisseur(page):
    """Le catalogue dit le genre des ports de chaque equipement. Un equipement
    purement continu se pose sur un noeud CONTINU (un bus alternatif est
    refuse) ; un convertisseur (un port de chaque genre) se pose sur un bus
    alternatif, avec son bus continu et la ligne de T_VSCs qui l'y raccorde,
    dans un mode que son modele sait tenir. Le load flow accepte les deux."""
    _nav._charger(page, "hvdc2t")
    page.click('nav button[data-onglet="catalogue"]')
    charge = page.locator('#cat-liste tr[data-equipement="ChargeDC_P"]')
    charge.wait_for(timeout=60000)
    assert charge.locator(".cat-ports").inner_text() == "DC"
    gfm = page.locator('#cat-liste tr[data-equipement="GFM3DC"]')
    assert gfm.locator(".cat-ports").inner_text() == "AC + DC"
    n0 = page.evaluate("(E.tables.T_Blocs || []).length")
    charge.locator('[data-action="poser-equipement"]').click()
    page.wait_for_function("E.outil === 'Blocs'")
    page.locator('#canevas circle[data-bus="3"]').first.click()
    assert page.evaluate("(E.tables.T_Blocs || []).length") == n0
    page.locator('#canevas [data-bus="10"][data-dc="1"]').first.click()
    page.wait_for_function(f"(E.tables.T_Blocs || []).length === {n0 + 1}")
    assert page.evaluate("E.tables.T_Blocs.at(-1).slice(1, 3)") == [10, "ChargeDC_P"]
    # le convertisseur, au bus alternatif 3 : son bus, son transformateur, son
    # bus continu et sa ligne de T_VSCs
    page.click('nav button[data-onglet="catalogue"]')
    gfm.locator('[data-action="poser-equipement"]').click()
    page.wait_for_function("E.outil === 'Blocs'")
    nv, nd = page.evaluate("[E.tables.T_VSCs.length, E.tables.T_BusDC.length]")
    page.locator('#canevas circle[data-bus="3"]').first.click()
    page.wait_for_function(f"E.tables.T_VSCs.length === {nv + 1}")
    bus_ac, bus_dc, mode = page.evaluate("E.tables.T_VSCs.at(-1).slice(1, 4)")
    assert mode == "VdcV"
    assert page.evaluate("E.tables.T_Blocs.at(-1).slice(1, 3)") == [bus_ac, "GFM3DC"]
    assert page.evaluate("E.tables.T_BusDC.length") == nd + 1
    assert page.evaluate(f"E.tables.T_BusDC.find(r => r[0] === {bus_dc})[1]") == 1
    page.evaluate("calculerLoadflow()")
    page.wait_for_function(
        f"E.res.lf && E.res.lf.bus_dc.length === {nd + 1}", timeout=60000
    )


def test_poser_une_charge_une_branche_et_un_slack(page):
    """Le catalogue dit le comportement au load flow de chaque equipement.
    Une charge se pose sur le bus clique, sans bus ni transformateur a elle ;
    une branche relie les deux bus cliques (from, puis to : colonne BusTo de
    T_Blocs) ; une machine synchrone decrite en JSON (slack) laisse le slack
    de son ile au bus infini qui le tient. Le load flow accepte le tout."""
    _nav._charger(page, "hvdc2t")
    page.click('nav button[data-onglet="catalogue"]')
    rl = page.locator('#cat-liste tr[data-equipement="charge_rl"]')
    rl.wait_for(timeout=60000)
    lf = {
        nom: page.locator(
            f'#cat-liste tr[data-equipement="{nom}"] .cat-lf'
        ).inner_text()
        for nom in ("charge_rl", "Line", "SynchronousMachine", "GFM1", "GFL1")
    }
    assert lf == {
        "charge_rl": "charge",
        "Line": "branche",
        "SynchronousMachine": "slack",
        "GFM1": "PV",
        "GFL1": "PQ",
    }
    assert rl.locator(".cat-ports").inner_text() == "AC"
    ligne = page.locator('#cat-liste tr[data-equipement="Line"]')
    assert ligne.locator(".cat-ports").inner_text() == "AC + AC"
    nb, n0 = page.evaluate("[E.tables.Y_DER.length, (E.tables.T_Blocs || []).length]")
    # la charge, sur le bus 3 lui-meme
    rl.locator('[data-action="poser-equipement"]').click()
    page.wait_for_function("E.outil === 'Blocs'")
    page.locator('#canevas circle[data-bus="3"]').first.click()
    page.wait_for_function(f"(E.tables.T_Blocs || []).length === {n0 + 1}")
    sb = page.evaluate("E.tables.Sb")
    assert page.evaluate("E.tables.T_Blocs.at(-1).slice(1)") == [
        3,
        "charge_rl",
        sb / 10,
    ]
    assert page.evaluate("E.tables.Y_DER.length") == nb
    # la branche, du bus 3 au bus 4 : un bus continu est refuse
    page.click('nav button[data-onglet="catalogue"]')
    ligne.locator('[data-action="poser-equipement"]').click()
    page.wait_for_function("E.outil === 'Blocs'")
    page.locator('#canevas [data-bus="10"][data-dc="1"]').first.click()
    assert page.evaluate("E.attente") is None
    page.locator('#canevas circle[data-bus="3"]').first.click()
    page.wait_for_function("E.attente === 3")
    page.locator('#canevas circle[data-bus="4"]').first.click()
    page.wait_for_function(f"E.tables.T_Blocs.length === {n0 + 2}")
    assert page.evaluate("E.tables.T_Blocs.at(-1).slice(1)") == [3, "Line", sb, 4]
    assert page.evaluate("E.tables.Y_DER.length") == nb
    # la machine synchrone : son bus est PV, le bus infini garde le slack
    page.click('nav button[data-onglet="catalogue"]')
    sm = page.locator('#cat-liste tr[data-equipement="SynchronousMachine"]')
    sm.locator('[data-action="poser-equipement"]').click()
    page.wait_for_function("E.outil === 'Blocs'")
    page.locator('#canevas circle[data-bus="3"]').first.click()
    page.wait_for_function(f"E.tables.Y_DER.length === {nb + 1}")
    types = page.evaluate("Object.fromEntries(E.tables.Y_DER.map(r => [r[0], r[1]]))")
    nouveau = page.evaluate("E.tables.T_Blocs.at(-1)[1]")
    assert types[str(nouveau)] == 2 and types["4"] == 1
    page.evaluate("calculerLoadflow()")
    page.wait_for_function("E.res.lf && E.res.lf.converge !== undefined", timeout=60000)
    assert page.evaluate("E.res.lf.converge") is True
