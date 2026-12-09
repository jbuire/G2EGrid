"""Les parametres propres a UN element (``Tables.PARAMS_PAR_ELEMENT``).

C'est ce qu'ecrit la fiche d'un element dans l'atelier : ``{nom: {parametre:
valeur}}``, applique apres la construction de l'element. On verifie qu'ils
s'appliquent (et l'emportent sur les reglages de famille et de bus), qu'ils
gardent la valeur d'avant, que ce qui ne peut pas s'appliquer est dit et
reparable, et qu'ils traversent les formats (JSON, zones, cellule, notebook).
"""

from __future__ import annotations

import json

import pytest
from g2egrid.catalogue import charger

from g2egrid.formats.export import exporter, vers_matlab
from g2egrid.reseau.noms import nom_principal, noms_element
from g2egrid.reseau.tables import (
    PARAMS_RESEAU,
    Tables,
    assembler,
    lire_params_par_element,
    tables_depuis_json,
    tables_vers_json,
)
from g2egrid.reseau.zones import Instance, Reseau, Zone, aplatir, renumeroter


def _el(net, nom):
    return next(e for e in net.all_elements if e.name == nom)


@pytest.fixture(scope="module")
def wscc9():
    return charger("wscc9")


# ------------------------------------------------------------ application
def test_surcharge_appliquee_et_valeur_d_avant_gardee(wscc9):
    t = wscc9.copie()
    h0 = _el(assembler(t), "SM1").pdict["H"]
    t.PARAMS_PAR_ELEMENT = {"SM1": {"H": h0 + 4.0}}
    net = assembler(t)
    sm1 = _el(net, "SM1")
    assert sm1.pdict["H"] == pytest.approx(h0 + 4.0)
    assert sm1.params_avant_surcharge == {"H": pytest.approx(h0)}
    # les autres machines ne bougent pas
    assert _el(net, "SM2").pdict["H"] == pytest.approx(
        _el(assembler(wscc9), "SM2").pdict["H"]
    )
    assert net.surcharges_ignorees == []


def test_surcharge_l_emporte_sur_le_reglage_du_bus(wscc9):
    t = wscc9.copie()
    t.PARAMS_PAR_BUS = {1: {"H": 7.0}}
    t.PARAMS_PAR_ELEMENT = {"SM1": {"H": 9.0}}
    sm1 = _el(assembler(t), "SM1")
    assert sm1.pdict["H"] == pytest.approx(9.0)
    assert sm1.params_avant_surcharge == {"H": pytest.approx(7.0)}


def test_surcharge_d_une_branche_change_le_modele(wscc9):
    """La reactance d'une ligne surchargee change la matrice d'etat."""
    t = wscc9.copie()
    ligne = nom_principal(t, "T_Lines_pu", 0)
    x0 = _el(assembler(t), ligne).pdict["X"]
    t.PARAMS_PAR_ELEMENT = {ligne: {"X": 2 * x0}}
    net = assembler(t)
    assert _el(net, ligne).pdict["X"] == pytest.approx(2 * x0)
    assert net.run_loadflow().converged


def test_parametre_inconnu_ou_du_reseau_ignore_et_signale(wscc9):
    t = wscc9.copie()
    t.PARAMS_PAR_ELEMENT = {"SM2": {"pas_un_parametre": 1.0, "wb": 1.0, "H": 6.0}}
    net = assembler(t)
    ignores = {(n, k) for n, k, _ in net.surcharges_ignorees}
    assert ignores == {("SM2", "pas_un_parametre"), ("SM2", "wb")}
    assert "wb" in PARAMS_RESEAU
    sm2 = _el(net, "SM2")
    assert sm2.pdict["H"] == pytest.approx(6.0)
    assert sm2.pdict["wb"] == pytest.approx(_el(assembler(wscc9), "SM2").pdict["wb"])


def test_element_absent_sans_objet(wscc9):
    t = wscc9.copie()
    t.PARAMS_PAR_ELEMENT = {"SM42": {"H": 1.0}}
    net = assembler(t)
    assert net.surcharges_ignorees == []
    assert net.run_loadflow().converged


# ------------------------------------------------------------ lecture
@pytest.mark.parametrize(
    "mauvais",
    [
        [1, 2],
        {"SM1": 3.0},
        {"SM1": {"H": "beaucoup"}},
        {"SM1": {"H": True}},
        {"SM1": {"H": float("nan")}},
        {"SM1": {"H": float("inf")}},
    ],
)
def test_lecture_refuse_ce_qui_n_est_pas_un_nombre_fini(mauvais):
    with pytest.raises(ValueError, match="PARAMS_PAR_ELEMENT"):
        lire_params_par_element(mauvais)


def test_lecture_ecarte_les_elements_vides():
    assert lire_params_par_element(None) == {}
    assert lire_params_par_element({"SM1": {}, "SM2": {"H": 3}}) == {"SM2": {"H": 3.0}}


# ------------------------------------------------------------ formats
def test_aller_retour_json(wscc9):
    t = wscc9.copie()
    t.PARAMS_PAR_ELEMENT = {"SM1": {"H": 9.0}, "GFL5": {"Kppll": 0.5}}
    d = json.loads(json.dumps(tables_vers_json(t)))
    assert tables_depuis_json(d).PARAMS_PAR_ELEMENT == t.PARAMS_PAR_ELEMENT
    # absent du fichier quand il est vide
    assert "PARAMS_PAR_ELEMENT" not in tables_vers_json(wscc9)


def test_cellule_et_notebook_le_portent(wscc9):
    t = wscc9.copie()
    t.PARAMS_PAR_ELEMENT = {"SM1": {"H": 9.0}}
    src = exporter(t)
    assert "PARAMS_PAR_ELEMENT = {'SM1': {'H': 9.0}}" in src
    g: dict = {}
    exec(src, g)  # noqa: S102 -- la cellule que l'on vient d'ecrire
    assert g["PARAMS_PAR_ELEMENT"] == {"SM1": {"H": 9.0}}


def test_export_matlab_previent(wscc9):
    t = wscc9.copie()
    t.PARAMS_PAR_ELEMENT = {"SM1": {"H": 9.0}}
    _, avertissements = vers_matlab(t)
    assert any("PARAMS_PAR_ELEMENT" in a for a in avertissements)


# ------------------------------------------------------------ zones
def _zone():
    zt = Tables(
        Y_DER=[
            (0, 3, 20e3, 1.0, 0, 0, 0, 0, 0),
            (1, 3, 20e3, 1.0, 0, 1e6, 0.2e6, 2e6, 0.4e6),
        ],
        T_Lines_SI=[(1, 0, 1, 2.0, 0.5, 0.7, 4e-5)],
        T_GFL2s=[(3, 1, 5e6, 40e3)],
        f0=50.0,
        Sb=100e6,
        nom="z",
    )
    zt.PARAMS_PAR_ELEMENT = {"GFL1": {"Kppll": 0.25}, "L1_0_1": {"X": 0.3}}
    return zt


def test_renumeroter_renomme_les_cles():
    zt = _zone()
    r = renumeroter(zt, 100, 7)
    assert set(r.PARAMS_PAR_ELEMENT) == {
        noms_element(r, "T_GFL2s", 0)[0],
        noms_element(r, "T_Lines_SI", 0)[0],
    }
    assert r.PARAMS_PAR_ELEMENT[noms_element(r, "T_GFL2s", 0)[0]] == {"Kppll": 0.25}


def test_aplatir_applique_les_surcharges_d_une_zone():
    transport = Tables(
        Y_DER=[
            (1, 1, 20e3, 1.0, 0, 0, 0, 0, 0),
            (2, 3, 20e3, 1.0, 0, 0, 0, 1e6, 0.5e6),
        ],
        T_Lines_pu=[(1, 1, 2, 1, 0.01, 0.1, 0.02, 20e3, 100e6)],
        T_IBs=[(1, 1, 500e6, 1.0, 0, 0.001, 0.01)],
        f0=50.0,
        Sb=100e6,
        nom="transport",
    )
    r = Reseau(
        transport=transport,
        zones={"z": Zone(tables=_zone(), bus_pcc=0, nom="z")},
        instances=[Instance("z", 100, 2, K=1, transfo=None)],
    )
    t = aplatir(r)
    gfl = nom_principal(t, "T_GFL2s", 0)
    assert t.PARAMS_PAR_ELEMENT[gfl] == {"Kppll": 0.25}
    net = assembler(t)
    assert _el(net, gfl).pdict["Kppll"] == pytest.approx(0.25)
    assert net.surcharges_ignorees == []


# ------------------------------------------------------------ validation
def test_validation_signale_et_repare():
    pytest.importorskip("fastapi")
    from g2egrid_api import analyse

    t = charger("wscc9").copie()
    t.PARAMS_PAR_ELEMENT = {"SM1": {"H": 9.0, "pas_un_parametre": 1.0}}
    pbs = [p for p in analyse.valider(t) if "pas_un_parametre" in p["message"]]
    assert len(pbs) == 1
    assert pbs[0]["gravite"] == "avis"
    r = pbs[0]["reparation"]
    assert r["action"] == "retirer_parametre"
    t2 = analyse.reparer(t, r["action"], r["args"])
    assert t2.PARAMS_PAR_ELEMENT == {"SM1": {"H": 9.0}}
    assert not [p for p in analyse.valider(t2) if "ignore" in p["message"]]
