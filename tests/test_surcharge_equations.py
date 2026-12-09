"""Les equations de TOUS les equipements se modifient : la surcharge sur place
(``Tables.EQUATIONS_PAR_ELEMENT``, :mod:`g2egrid.elements.surcharge`).

Un equipement qui ne passe pas dans ``T_Blocs`` -- convertisseur raccorde a un
bus continu (``GFM3DC``, ``GFL2DC``, ``MMC``), convertisseur DC/DC, charge
continue, reactance shunt -- se modifie sur place : sa ligne reste (bus
continu, mode de la station, load flow), ses equations modifiees vont dans
``EQUATIONS_PAR_ELEMENT``. Ce qu'on verifie :

* seuls les noeuds et les branches restent a lire ;
* un modele inchange rend le spectre natif, famille par famille ;
* une modification change le spectre et la simulation temporelle ; le point
  de fonctionnement reste un point fixe du reseau (consignes recalees) ; le
  retour au natif rend les tables et le spectre de depart ;
* parametres dans ``PARAMS_PAR_ELEMENT``, etats natifs non retirables, etats
  ajoutables ; pas de passage dans ``T_Blocs`` ;
* fichiers (JSON, enregistrement de l'atelier, zones), exports Python et
  MATLAB, validation et reparation, API de l'atelier.
"""

from __future__ import annotations

import copy
import json

import numpy as np
import pytest

from g2egrid.elements.modele import SchemaInvalide
from g2egrid.elements.surcharge import compiler_surcharge
from g2egrid.reseau import equations_reseau as er
from g2egrid.reseau.catalogue import charger
from g2egrid.reseau.noms import nom_principal
from g2egrid.reseau.tables import (
    Tables,
    assembler,
    tables_depuis_json,
    tables_vers_json,
)
from g2egrid.reseau.zones import Instance, Reseau, Zone, aplatir, renumeroter
from g2egrid.temporel import ModeleNonLineaire

NOEUDS_ET_BRANCHES = {"Bus", "IdealBus", "BusDC", "Line", "Transformer", "LineDC"}
CONTINUS = {"GFM3DC", "GFL2DC", "ConvertisseurDCDC", "ChargeDC_P", "ChargeDC_R"}


def _equilibre(t: Tables):
    net = assembler(t)
    net.run_loadflow()
    net.solve_equilibrium()
    return net


def _spectre(t: Tables) -> np.ndarray:
    return np.sort_complex(np.linalg.eigvals(_equilibre(t).build_state_space().A))


def _ecart(a: np.ndarray, b: np.ndarray) -> float:
    assert len(a) == len(b)
    return float(np.max(np.abs(a - b) / np.maximum(1.0, np.abs(a))))


def _el(net, nom: str):
    return next(e for e in net.all_elements if e.name == nom)


def _derivee(m: dict, etat: str) -> str:
    return next(e["derivee"] for e in m["etats"] if e["nom"] == etat)


def _surcharge_inchangee(t: Tables, classes: set[str]) -> tuple[Tables, list[str]]:
    """Les tables ou chaque equipement des ``classes`` porte ses equations
    natives en surcharge -- ce que garderait une modification sans effet."""
    t2 = t.copie()
    noms = sorted(
        {
            li["element"]
            for li in er.equations_reseau(t)
            if li.get("en_place") and li["classe"] in classes
        }
    )
    for n in noms:
        m = er.modele_element(t, n)
        t2.EQUATIONS_PAR_ELEMENT[n] = {k: v for k, v in m.items() if k != "parametres"}
    return t2, noms


@pytest.fixture(scope="module")
def mtdc() -> Tables:
    """Un reseau multi-terminal avec toutes les familles continues : GFM3DC,
    GFL2DC, convertisseurs DC/DC (PV, batterie), charges continues (P, R)."""
    return charger("mtdc3t").copie(
        T_DCDC=[(1, 12, 5e4, "pv", 2e4), (2, 12, 5e4, "batterie", 0.0)],
        T_LoadsDC=[(1, 12, 1e4, "P"), (2, 12, 1e4, "R")],
    )


@pytest.fixture(scope="module")
def spectre_mtdc(mtdc) -> np.ndarray:
    return _spectre(mtdc)


def _shunt() -> Tables:
    """Un SMIB et une reactance shunt sur son bus de charge."""
    t = charger("smib")
    b = next(int(r[0]) for r in t.Y_DER if int(r[1]) != 1)
    return t.copie(T_Shunts=[(1, b, -0.05)])


# ------------------------------------------------------------ perimetre
@pytest.mark.parametrize("nom", ["cigre_b4", "cigre_b4_mmc"])
def test_seuls_les_noeuds_et_les_branches_restent_a_lire(nom):
    lignes = er.equations_reseau(charger(nom))
    assert {li["classe"] for li in lignes if not li["modifiable"]} <= NOEUDS_ET_BRANCHES
    en_place = {li["classe"] for li in lignes if li.get("en_place")}
    assert en_place >= ({"GFM3DC", "GFL2DC"} if nom == "cigre_b4" else {"MMC"})


def test_familles_continues_et_shunt_en_place(mtdc):
    lignes = er.equations_reseau(mtdc) + er.equations_reseau(_shunt())
    assert {li["classe"] for li in lignes if not li["modifiable"]} <= NOEUDS_ET_BRANCHES
    assert {li["classe"] for li in lignes if li.get("en_place")} >= CONTINUS | {
        "ReactanceShunt"
    }
    # un equipement a un seul port alternatif passe toujours par T_Blocs
    assert not any(li.get("en_place") for li in lignes if li["classe"] == "GFL1")


# ------------------------------------------------ modele inchange = natif
def test_surcharge_inchangee_rend_le_spectre_natif(mtdc, spectre_mtdc):
    t2, noms = _surcharge_inchangee(mtdc, CONTINUS)
    assert len(noms) == 7
    assert _ecart(spectre_mtdc, _spectre(t2)) < 1e-9


def test_surcharge_inchangee_cigre_b4():
    t = charger("cigre_b4")
    t2, noms = _surcharge_inchangee(t, {"GFM3DC", "GFL2DC"})
    assert len(noms) == 11
    assert _ecart(_spectre(t), _spectre(t2)) < 1e-9


def test_surcharge_inchangee_mmc():
    t = charger("cigre_b4_mmc")
    t2, noms = _surcharge_inchangee(t, {"MMC", "MMCEnergie"})
    assert noms
    assert _ecart(_spectre(t), _spectre(t2)) < 1e-9


def test_surcharge_inchangee_reactance_shunt():
    t = _shunt()
    t2, noms = _surcharge_inchangee(t, {"ReactanceShunt"})
    assert noms == ["Xsh1_" + str(t.T_Shunts[0][1])]
    assert _ecart(_spectre(t), _spectre(t2)) < 1e-12


# ----------------------------------------------------------- modifier
def test_modifier_puis_revenir(mtdc, spectre_mtdc):
    m = er.modele_element(mtdc, "GFM2")
    assert m["surcharge"] == {"classe": "GFM3DC"}
    assert set(m["sorties"]) == {"id", "iq", "i_dc", "theta", "w"}
    t2 = er.modifier_equation(mtdc, "GFM2", "pm", f"4*({_derivee(m, 'pm')})")
    # la ligne reste ou elle est : seules les equations changent
    assert list(t2.EQUATIONS_PAR_ELEMENT) == ["GFM2"]
    assert "parametres" not in t2.EQUATIONS_PAR_ELEMENT["GFM2"]
    assert t2.T_GFM3s == mtdc.T_GFM3s and t2.T_VSCs == mtdc.T_VSCs
    assert not t2.T_Blocs
    modifiees = {li["element"] for li in er.equations_reseau(t2) if li["modifiee"]}
    assert modifiees == {"GFM2"}
    l2 = _spectre(t2)
    assert _ecart(spectre_mtdc, l2) > 1e-3
    # le fichier garde la modification
    t3 = tables_depuis_json(json.loads(json.dumps(tables_vers_json(t2))))
    assert _ecart(l2, _spectre(t3)) < 1e-12
    # le retour au natif rend les tables de depart, et leur spectre
    t4 = er.revenir_au_natif(t2, "GFM2")
    assert tables_vers_json(t4) == tables_vers_json(mtdc)
    assert _ecart(spectre_mtdc, _spectre(t4)) < 1e-12
    with pytest.raises(SchemaInvalide, match="deja natif"):
        er.revenir_au_natif(t4, "GFM2")


def test_modification_sans_effet_ne_change_rien(mtdc):
    m = er.modele_element(mtdc, "GFL3")
    t2 = er.modifier_equation(mtdc, "GFL3", "M_d", _derivee(m, "M_d"))
    assert not t2.EQUATIONS_PAR_ELEMENT


def test_point_fixe_apres_une_modification_qui_deplace_l_equilibre(mtdc):
    """``omega`` decale de 0,002 pu : a l'equilibre, ``p_ref`` se recale de
    -0,002/mp pour que le convertisseur rende la puissance du load flow, et le
    reseau entier reste un point fixe du modele non lineaire."""
    t2 = er.modifier_equation(mtdc, "GFM2", "omega", "mp*(p_ref - pm) + w + 0.002")
    net = _equilibre(t2)
    dx, dz = ModeleNonLineaire(net).residu_equilibre()
    assert dx < 1e-8 and dz < 1e-8
    el, natif = _el(net, "GFM2"), _el(_equilibre(mtdc), "GFM2")
    i = el.svc_inputs.index("p_ref")
    assert el.u0[i] - natif.u0[i] == pytest.approx(-0.002 / el.pdict["mp"], rel=1e-6)


def test_charge_continue_modifiee_garde_le_point_fixe(mtdc):
    m = er.modele_element(mtdc, "LoadDC1_12")
    assert m["sorties"] == {"i_t": "-i"} and "v_t" in _derivee(m, "i")
    t2 = er.modifier_equation(mtdc, "LoadDC1_12", "i", f"({_derivee(m, 'i')})/2")
    dx, dz = ModeleNonLineaire(_equilibre(t2)).residu_equilibre()
    assert dx < 1e-8 and dz < 1e-8


def test_la_simulation_temporelle_suit_les_equations_modifiees(mtdc):
    m = er.modele_element(mtdc, "GFM2")
    t2 = er.modifier_equation(mtdc, "GFM2", "pm", f"4*({_derivee(m, 'pm')})")
    traces = []
    for t in (mtdc, t2):
        net = _equilibre(t)
        mn = ModeleNonLineaire(net)
        i = list(net.build_state_space().states).index("GFM2.pm")
        tr = mn.simuler((0, 0.2), uext_fn=mn.echelon("GFM2.p_ref", 0.02, t0=0.05))
        x = np.asarray(tr.x)
        traces.append((np.asarray(tr.t), x[:, i]))
    (ta, xa), (tb, xb) = traces
    assert xa[0] == pytest.approx(xb[0], abs=1e-12)  # meme equilibre
    assert np.max(np.abs(xa - np.interp(ta, tb, xb))) > 1e-3  # filtre plus rapide


# ------------------------------------------------- ce qui reste natif
def test_parametre_va_dans_params_par_element(mtdc):
    t2 = er.modifier_parametre(mtdc, "GFM2", "KiCL", 3.0)
    assert t2.PARAMS_PAR_ELEMENT["GFM2"] == {"KiCL": 3.0}
    assert not t2.EQUATIONS_PAR_ELEMENT and t2.T_GFM3s == mtdc.T_GFM3s
    assert er.modele_element(t2, "GFM2")["parametres"]["KiCL"] == 3.0
    with pytest.raises(SchemaInvalide, match="fourni par le reseau"):
        er.modifier_parametre(mtdc, "GFM2", "wb", 300.0)
    with pytest.raises(SchemaInvalide, match="pas de parametre"):
        er.modifier_parametre(mtdc, "GFM2", "inconnu", 1.0)


def test_etat_ajoute_et_etat_natif(mtdc):
    t2 = er.ajouter_equation(mtdc, "LoadDC1_12", "etat", "xf", "(i - xf)/0.01", 0.0)
    m = er.modele_element(t2, "LoadDC1_12")
    assert [e["nom"] for e in m["etats"]] == ["i", "xf"]
    assert "LoadDC1_12.xf" in _equilibre(t2).build_state_space().states
    t3 = er.supprimer_equation(t2, "LoadDC1_12", "xf")
    assert [e["nom"] for e in er.modele_element(t3, "LoadDC1_12")["etats"]] == ["i"]
    # un etat natif ne se retire pas d'un element modifie sur place
    sans_i = copy.deepcopy(m)
    sans_i["etats"] = []
    sans_i["sorties"]["i_t"] = "0"
    with pytest.raises(SchemaInvalide, match="ne se retire pas"):
        compiler_surcharge(sans_i)


def test_noms_et_sorties_verifies(mtdc):
    m = er.modele_element(mtdc, "GFM2")
    with pytest.raises(SchemaInvalide, match="inconnu"):
        er.modifier_equation(mtdc, "GFM2", "pm", "v_t + 1")  # pas un port de GFM3DC
    sans_idc = copy.deepcopy(m)
    del sans_idc["sorties"]["i_dc"]
    with pytest.raises(SchemaInvalide, match="manquante"):
        compiler_surcharge(sans_idc)
    autre = copy.deepcopy(m)
    autre["consignes"] = [{"nom": "p_ref"}]
    with pytest.raises(SchemaInvalide, match="consignes"):
        compiler_surcharge(autre)


def test_pas_de_passage_dans_t_blocs(mtdc):
    with pytest.raises(SchemaInvalide, match="port continu"):
        er.remplacer_par_modele(mtdc, "GFM2")
    with pytest.raises(SchemaInvalide, match="T_Blocs"):
        from g2egrid.elements.modele_json import compiler_equations

        compiler_equations(er.modele_element(mtdc, "GFM2"))


# ------------------------------------------------------------ fichiers
def test_enregistrer_puis_rouvrir_garde_les_modifications(mtdc):
    """L'enregistrement de l'atelier gardait les parametres propres mais pas
    les modeles : un equipement remplace dans T_Blocs revenait sans son
    modele. Les deux sortes de modification traversent maintenant le
    fichier."""
    pytest.importorskip("fastapi")
    from g2egrid_api.analyse import fichiers_reseaux as fr

    m = er.modele_element(mtdc, "GFM2")
    surcharge = er.modifier_equation(mtdc, "GFM2", "pm", f"2*({_derivee(m, 'pm')})")
    converti, _cle = er.remplacer_par_modele(charger("smib"), ("T_SMs", 0))
    for t in (surcharge, converti):
        f = fr.convertir_fichier(
            {"nom": "essai", "tables": tables_vers_json(t), "positions": {}}
        )
        relu = tables_depuis_json(fr.lire_fichier(f)["tables"])
        avant = json.loads(json.dumps(tables_vers_json(t)))
        apres = json.loads(json.dumps(tables_vers_json(relu)))
        for cle in ("EQUATIONS_PAR_ELEMENT", "MODELES_BLOCS", "T_Blocs"):
            assert apres.get(cle) == avant.get(cle), cle


def _zone() -> Tables:
    zt = Tables(
        Y_DER=[
            (0, 3, 20e3, 1.0, 0, 0, 0, 0, 0),
            (1, 3, 20e3, 1.0, 0, 1e6, 0.2e6, 2e6, 0.4e6),
        ],
        T_Lines_SI=[(1, 0, 1, 2.0, 0.5, 0.7, 4e-5)],
        T_Shunts=[(1, 1, -0.02)],
        f0=50.0,
        Sb=100e6,
        nom="z",
    )
    m = er.modele_element(
        Tables(
            Y_DER=[(1, 1, 20e3, 1.0, 0, 0, 0, 0, 0)],
            T_IBs=[(1, 1, 100e6, 1.0, 0, 0.001, 0.01)],
            T_Shunts=[(1, 1, -0.02)],
            f0=50.0,
            Sb=100e6,
        ),
        "Xsh1_1",
    )
    m = {k: v for k, v in m.items() if k != "parametres"}
    m["etats"][0]["derivee"] = f"0.5*({m['etats'][0]['derivee']})"
    zt.EQUATIONS_PAR_ELEMENT = {"Xsh1_1": m}
    return zt


def test_zones_renomment_les_equations():
    r = renumeroter(_zone(), 100, 7)
    nom = nom_principal(r, "T_Shunts", 0)
    assert list(r.EQUATIONS_PAR_ELEMENT) == [nom] and nom != "Xsh1_1"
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
    t = aplatir(
        Reseau(
            transport=transport,
            zones={"z": Zone(tables=_zone(), bus_pcc=0, nom="z")},
            instances=[Instance("z", 100, 2, K=1, transfo=None)],
        )
    )
    nom = nom_principal(t, "T_Shunts", 0)
    assert list(t.EQUATIONS_PAR_ELEMENT) == [nom]
    assert hasattr(type(_el(assembler(t), nom)), "_modele_surcharge")


# ------------------------------------------------------------ exports
def test_exports_python_et_matlab():
    from g2egrid.formats.export import exporter
    from g2egrid.formats.script_matlab import script_matlab

    t = _shunt()
    nom = nom_principal(t, "T_Shunts", 0)
    m = er.modele_element(t, nom)
    t2 = er.modifier_equation(t, nom, "i_d", f"0.5*({_derivee(m, 'i_d')})")
    g: dict = {}
    exec(exporter(t2), g)  # noqa: S102 -- la cellule de donnees que l'outil ecrit
    assert g["EQUATIONS_PAR_ELEMENT"] == t2.EQUATIONS_PAR_ELEMENT
    _source, avertissements = script_matlab(t2)
    assert any("EQUATIONS_PAR_ELEMENT" in a for a in avertissements)


# ------------------------------------------------- validation et API
def test_validation_signale_et_repare(mtdc):
    pytest.importorskip("fastapi")
    from g2egrid_api import analyse

    m = er.modele_element(mtdc, "GFM2")
    m = {k: v for k, v in m.items() if k != "parametres"}
    # des equations d'une autre classe (le type de l'element a change)
    autre = {**m, "surcharge": {"classe": "GFL2DC"}}
    t2 = mtdc.copie(EQUATIONS_PAR_ELEMENT={"GFM2": autre})
    pbs = [
        p for p in analyse.valider(t2) if "equations modifiees de GFM2" in p["message"]
    ]
    assert len(pbs) == 1 and pbs[0]["gravite"] == "avis"
    r = pbs[0]["reparation"]
    assert r["action"] == "retirer_equations"
    assert not analyse.reparer(t2, r["action"], r["args"]).EQUATIONS_PAR_ELEMENT
    # des equations qui ne compilent pas (fichier retouche a la main)
    casse = copy.deepcopy(m)
    casse["etats"][0]["derivee"] = "inconnu + 1"
    t3 = mtdc.copie(EQUATIONS_PAR_ELEMENT={"GFM2": casse})
    pbs = [p for p in analyse.valider(t3) if p["gravite"] == "erreur"]
    assert len(pbs) == 1 and "EQUATIONS_PAR_ELEMENT['GFM2']" in pbs[0]["message"]
    r = pbs[0]["reparation"]
    assert not analyse.reparer(t3, r["action"], r["args"]).EQUATIONS_PAR_ELEMENT


def test_api_de_l_atelier(mtdc):
    pytest.importorskip("fastapi")
    from g2egrid_api.analyse import equations_edition as ee

    d = ee.equations_element(mtdc, element="GFM2")
    assert d["en_place"] and not d["modifie"]
    assert "v_dc" in d["entrees"] and "vd" in d["entrees"]
    assert {"pm", "theta", "M_CLd"} <= set(d["natives"])
    assert "p_e" not in d["natives"]  # un signal de la fiche, pas une variable native
    assert "vd" not in ee.equations_element(mtdc, element="LoadDC1_12")["entrees"]
    # un parametre : dans ses parametres propres, l'element reste natif
    r = ee.equations_parametre(mtdc, "KiCL", 3.0, element="GFM2")
    assert r["tables"]["PARAMS_PAR_ELEMENT"]["GFM2"] == {"KiCL": 3.0}
    assert (r["table"], r["index"]) == ("T_GFM3s", 0)
    # une equation : sur place, la reference ne change pas
    expr = f"2*({_derivee(d['modele'], 'pm')})"
    r = ee.equations_modifier(mtdc, "pm", expr, element="GFM2")
    assert (r["table"], r["index"]) == ("T_GFM3s", 0)
    t2 = tables_depuis_json(r["tables"])
    assert ee.equations_element(t2, element="GFM2")["modifie"]
    r = ee.equations_revenir(t2, element="GFM2")
    assert "EQUATIONS_PAR_ELEMENT" not in r["tables"]
    assert (r["table"], r["index"]) == ("T_GFM3s", 0)


def test_l_onglet_code_reprend_les_modeles(mtdc):
    """Le script de l'onglet Code (cellule de donnees, puis ``Atelier``)
    s'assemble avec des equations modifiees sur place, et avec un equipement
    remplace dans T_Blocs -- dont le modele manquait au script."""
    pytest.importorskip("fastapi")
    from g2egrid_api.analyse.generation import code_python

    m = er.modele_element(mtdc, "GFM2")
    surcharge = er.modifier_equation(mtdc, "GFM2", "pm", f"2*({_derivee(m, 'pm')})")
    converti, _cle = er.remplacer_par_modele(charger("smib"), ("T_SMs", 0))
    for t in (surcharge, converti):
        src = code_python({"nom": "x", "tables": tables_vers_json(t), "positions": {}})
        g: dict = {}
        exec(src["python"].split("# --- point de fonctionnement")[0], g)  # noqa: S102
        relu = g["a"].tables
        assert relu.EQUATIONS_PAR_ELEMENT == t.EQUATIONS_PAR_ELEMENT
        assert relu.MODELES_BLOCS == t.MODELES_BLOCS
        assembler(relu)
