"""Les CHARGES decrites en JSON et le COMPORTEMENT AU LOAD FLOW des equipements.

* ``load_flow`` dit ce que l'equipement tient au point de fonctionnement :
  ``slack``, ``PV``, ``PQ`` ou ``charge`` pour un port alternatif (les
  familles ``sg``, ``gfm``, ``gfl`` en sont des raccourcis), ``Vdc``, ``P`` ou
  ``charge`` pour un port continu, ``branche`` pour deux ports de meme genre,
  ``convertisseur`` pour un port de chaque ; sans la cle, PV pour un formeur,
  PQ sinon ;
* une charge (``charge``) se pose sur le bus qu'elle alimente : sa
  consommation (``P``, ``Q`` du ``load_flow``, pu de la base du reseau,
  ``PARAMS_PAR_ELEMENT`` compris) rejoint celle du bus, un generateur du meme
  bus garde sa production, et ses deux consignes sont calees sur cette
  consommation a la tension du load flow ;
* les trois charges livrees : R-L (R et X calees : impedance constante en
  petit signal), puissance constante (consignes egales a P0, Q0) et centre de
  donnees (redresseur et PLL, bus continu regule, informatique, moteurs du
  refroidissement), ce dernier stable du reseau fort (SCR 40) au reseau
  faible (SCR 2).
"""

from __future__ import annotations

import json
import pathlib

import numpy as np
import pytest
from aide_modeles import reseau, sans_jauge

from g2egrid.elements import modele_json, raccordement
from g2egrid.elements.modele import SchemaInvalide, compiler
from g2egrid.reseau.tables import assembler

LIVRES = pathlib.Path(__file__).resolve().parents[1] / "equipements"
SN = 50e6


def _livre(nom: str) -> dict:
    return json.loads((LIVRES / f"{nom}.json").read_text(encoding="utf-8"))


def _pose(modele: dict, X: float = 0.05, Sn: float = SN, **tables):
    """La charge ``modele`` au bus 2 du reseau d'essai de
    ``tests/aide_modeles.py`` (sa ligne de reactance ``X``), resolue : ``(net,
    element, valeurs propres)``."""
    t = reseau({}, 0.0, 0.0)
    t.T_Lines_pu = [(1, 1, 2, 1.0, 0.01, X, 0.0, 20e3, 100e6)]
    t.MODELES_BLOCS = {"ch": modele}
    t.T_Blocs = [(1, 2, "ch", Sn)]
    for k, v in tables.items():
        setattr(t, k, v)
    net = assembler(t)
    assert net.run_loadflow().converged
    net.solve_equilibrium()
    el = next(e for e in net.elements if e.name == "Blocs1_2")
    return net, el, np.linalg.eigvals(net.build_state_space().A)


def _consignes(el) -> dict[str, float]:
    return dict(zip(el.svc_inputs, el.u0[: len(el.svc_inputs)]))


def _tension(el) -> complex:
    """La tension du port alternatif de l'element, repere dq global."""
    kd, kq = el.port_input_idx(0)
    return complex(el.u0[kd], el.u0[kq])


def _consommee(net, el) -> complex:
    """La puissance que l'element consomme, pu base systeme."""
    i = complex(*el.compiled().h(el.x0, el.z0, el.u0, el.p)[:2])
    return -_tension(el) * np.conj(i)


# ------------------------------------------------------- comportements
@pytest.mark.parametrize(
    ("load_flow", "formeur", "attendu"),
    [
        (None, False, "PQ"),
        (None, True, "PV"),
        ("gfl", False, "PQ"),
        ("gfm", True, "PV"),
        ("sg", True, "slack"),
        ("Slack", True, "slack"),
        ("pv", False, "PV"),
    ],
)
def test_les_comportements_types(load_flow, formeur, attendu):
    m = {} if load_flow is None else {"load_flow": load_flow}
    ports = raccordement.lire_ports({})
    assert raccordement.lire_load_flow(m, ports, formeur)["type"] == attendu
    assert raccordement.PRESETS == {"sg": "slack", "gfm": "PV", "gfl": "PQ"}


def test_le_slack_demande_un_formeur():
    """Tenir l'angle du reseau demande les sorties theta et w."""
    m = _livre("source_tension") | {"load_flow": "sg"}
    assert compiler(m).comportement["type"] == "slack"
    with pytest.raises(SchemaInvalide, match="sorties theta et w"):
        compiler(_livre("source_pq") | {"load_flow": "slack"})


@pytest.mark.parametrize(
    ("load_flow", "message"),
    [
        ({"type": "charge", "P": "kS*P0"}, "P et Q"),
        ("turbine", "slack, PV, PQ, charge"),
        (["PQ"], "un nom"),
    ],
)
def test_les_erreurs_de_comportement(load_flow, message):
    with pytest.raises(SchemaInvalide, match=message):
        compiler(_livre("charge_rl") | {"load_flow": load_flow})


# ------------------------------------------------------------- charges
def test_une_charge_rl_cale_son_impedance():
    """R + jX = |V|^2 / conj(S0) a la tension du load flow (pu de la charge) ;
    sa consommation, kS.(P0 + jQ0), est celle du bus."""
    m = _livre("charge_rl")
    net, el, lam = _pose(m)
    P0, Q0 = m["parametres"]["P0"], m["parametres"]["Q0"]
    kS = SN / 100e6
    assert net.bus_specs[2].Pl == pytest.approx(kS * P0)
    assert net.bus_specs[2].Ql == pytest.approx(kS * Q0)
    V = abs(net.lf.V[1])
    c = _consignes(el)
    assert complex(c["R"], c["X"]) == pytest.approx(V**2 / complex(P0, -Q0), rel=1e-9)
    assert _consommee(net, el) == pytest.approx(kS * complex(P0, Q0), rel=1e-9)
    assert el.passif and el.comportement == "charge"
    assert lam.real.max() < 1e-6


def test_une_charge_a_puissance_constante():
    m = _livre("charge_p_constante")
    net, el, lam = _pose(m, X=0.3)
    c = _consignes(el)
    assert (c["p_ch"], c["q_ch"]) == pytest.approx((0.8, 0.2), rel=1e-10)
    assert _consommee(net, el) == pytest.approx(0.5 * complex(0.8, 0.2), rel=1e-9)
    assert lam.real.max() < 1e-6


def test_une_charge_et_un_generateur_au_meme_bus():
    """La source P-Q du bus 2 garde sa production (Pg de Y_DER), la charge
    consomme la sienne : le bus porte les deux."""
    t = reseau(_livre("source_pq"), 20e6, 5e6)
    t.MODELES_BLOCS["ch"] = _livre("charge_rl")
    t.T_Blocs = [(1, 2, "src", 30e6), (2, 2, "ch", SN)]
    net = assembler(t)
    assert net.run_loadflow().converged
    net.solve_equilibrium()
    src = next(e for e in net.elements if e.name == "Blocs1_2")
    ch = next(e for e in net.elements if e.name == "Blocs2_2")
    assert -_consommee(net, src) == pytest.approx(complex(0.2, 0.05), rel=1e-9)
    assert _consommee(net, ch) == pytest.approx(0.5 * complex(0.8, 0.3), rel=1e-9)
    assert np.linalg.eigvals(net.build_state_space().A).real.max() < 1e-6


def test_la_consommation_suit_les_parametres_de_l_element():
    """``PARAMS_PAR_ELEMENT`` regle P0 : le load flow et le calage le voient."""
    net, el, _ = _pose(
        _livre("charge_p_constante"), PARAMS_PAR_ELEMENT={"Blocs1_2": {"P0": 0.4}}
    )
    assert net.bus_specs[2].Pl == pytest.approx(0.5 * 0.4)
    assert _consignes(el)["p_ch"] == pytest.approx(0.4, rel=1e-10)


def test_une_charge_au_bus_d_un_noeud_absent():
    t = reseau({}, 0.0, 0.0)
    t.MODELES_BLOCS = {"ch": _livre("charge_rl")}
    t.T_Blocs = [(1, 7, "ch", SN)]
    with pytest.raises(ValueError, match="absent de Y_DER"):
        assembler(t)


# ---------------------------------------------------- centre de donnees
def test_le_centre_de_donnees_au_point_de_fonctionnement():
    """Le redresseur tient la tension continue a sa consigne et travaille a
    facteur de puissance unitaire (Q0 vaut le reactif des moteurs) ; les
    serveurs tirent ce qui reste de P0, pertes du filtre deduites ; les
    moteurs tournent sur la branche stable de leur couple (glissement de
    1,4 %, sous celui du couple maximal, 6,4 %)."""
    m = _livre("charge_datacenter")
    net, el, lam = _pose(m)
    x = dict(zip(el.states, el.x0))
    z = dict(zip(el.algebs, el.z0))
    c = _consignes(el)
    p = m["parametres"]
    assert x["v_dc"] == pytest.approx(p["Vdc_ref"], abs=1e-10)
    assert abs(z["v_gq"]) < 1e-10 and abs(c["q_ref"]) < 2e-3
    assert 0.01 < z["s_m"] < 0.02
    pertes = p["R_f"] * (x["i_d"] ** 2 + x["i_q"] ** 2)
    moteurs = p["k_f"] * (_tension(el) * np.conj(complex(z["i_md"], z["i_mq"]))).real
    assert c["P_it"] + pertes + moteurs == pytest.approx(p["P0"], rel=1e-9)
    assert _consommee(net, el) == pytest.approx(0.5 * complex(0.8, 0.13), rel=1e-9)
    assert lam.real.max() < 1e-6


@pytest.mark.parametrize(("X", "Sn"), [(0.05, 50e6), (0.5, 50e6), (0.5, 100e6)])
def test_le_centre_de_donnees_est_stable(X, Sn):
    _net, _el, lam = _pose(_livre("charge_datacenter"), X=X, Sn=Sn)
    assert sans_jauge(lam).real.max() < -1.0


def test_une_consigne_calee_peut_dire_d_ou_partir():
    """``depart`` sur une consigne calee : la reactance d'une charge R-L, qui
    divise une derivee, ne part pas de zero."""
    c = compiler(_livre("charge_rl"))
    assert c.departs == {"R": 1.0, "X": 0.3}
    assert c.calees == ["R", "X"]


def test_le_catalogue_dit_le_comportement():
    from g2egrid_api.analyse.bibliotheque import _resume_modele

    r = _resume_modele(_livre("charge_datacenter"))
    assert (r["genre"], r["ports"], r["load_flow"], r["formeur"]) == (
        "equations",
        ["AC"],
        "charge",
        False,
    )
    r = _resume_modele(modele_json.equations_depuis_element("Line"))
    assert (r["ports"], r["load_flow"]) == (["AC", "AC"], "branche")


def test_une_charge_native_au_catalogue():
    """Le modele a equations d'une charge native prend la puissance du load
    flow, comme la ligne qu'il remplace dans un reseau (FR-052) ;
    au catalogue, il porte sa consommation (``charge_native``) : c'est la
    forme des fichiers livres et des equipements que cree l'atelier."""
    m = modele_json.equations_depuis_element("RLLoad")
    assert "load_flow" not in m
    c = modele_json.charge_native(m)
    assert c["load_flow"] == {"type": "charge", "P": "P0", "Q": "Q0"}
    assert (c["parametres"]["P0"], c["parametres"]["Q0"]) == (0.5, 0.2)
    assert _livre("RLLoad")["load_flow"] == c["load_flow"]
    assert compiler(c).comportement["type"] == "charge"
    # un generateur est rendu tel quel, avec le comportement de sa famille
    gfl = modele_json.equations_depuis_element("GFL1")
    assert modele_json.charge_native(gfl) is gfl and gfl["load_flow"] == "PQ"
