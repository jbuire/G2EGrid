"""Les PORTS d'un equipement decrit en equations : un ou deux, alternatifs
(AC) ou continus (DC), dits par la cle ``"ports"`` de son JSON
(:mod:`g2egrid.elements.raccordement`).

* un port alternatif a pour entrees ``vd``, ``vq`` (et ``V``), pour sorties
  ``id``, ``iq`` ; un port continu ``vdc`` et ``idc`` ; deux ports, ``from``
  et ``to``, suffixent les memes noms (``vd_from``, ``idc_to``...) ;
* un equipement purement continu se pose sur un noeud de ``T_BusDC`` et n'a
  pas de consigne calee (le load flow continu lit son courant a la tension
  du noeud) ;
* un convertisseur (``from`` alternatif, ``to`` continu) se pose sur son bus
  alternatif ; ``T_VSCs`` le raccorde a son noeud continu dans un de ses
  modes, ou la colonne ``BusTo`` de ``T_Blocs`` (mode par defaut du reseau) ;
  la capacite qu'il declare rejoint celle de son noeud, comme celle d'une
  station native ;
* deux ports de meme genre font une BRANCHE (``BusID`` pour ``from``,
  ``BusTo`` pour ``to``) : le load flow la voit par son impedance serie
  (``load_flow`` ``branche``), et une ligne R-L ecrite en JSON a le load flow
  et les valeurs propres de la ligne native, alternative comme continue ;
* les erreurs disent ce qui manque (type de port, courant, ligne de
  ``T_VSCs``, ``BusTo``, genre du bus...).
"""

from __future__ import annotations

import json
import pathlib

import numpy as np
import pytest
from aide_modeles import ecart_spectres, sans_jauge
from g2egrid.catalogue import charger

from g2egrid.elements import modele_json
from g2egrid.elements.modele import SchemaInvalide, compiler
from g2egrid.reseau.tables import assembler

#: une charge continue a puissance constante, courant filtre au 1er ordre
CHARGE_DC = {
    "genre": "equations",
    "nom": "charge_dc",
    "ports": [{"type": "DC"}],
    "parametres": {"P": 0.1, "Tf": 0.01},
    "etats": [{"nom": "i", "derivee": "(P/vdc - i)/Tf"}],
    "sorties": {"idc": "-i"},
}
#: une ligne R-L alternative : le courant de from vers to est un etat
LIGNE = {
    "genre": "equations",
    "nom": "ligne_rl",
    "ports": [{"nom": "from", "type": "AC"}, {"nom": "to", "type": "AC"}],
    "parametres": {"R": 0.01, "X": 0.1},
    "etats": [
        {"nom": "i_d", "derivee": "wb/X*(vd_from - vd_to - R*i_d) + wb*w*i_q"},
        {"nom": "i_q", "derivee": "wb/X*(vq_from - vq_to - R*i_q) - wb*w*i_d"},
    ],
    "sorties": {"id_from": "-i_d", "iq_from": "-i_q", "id_to": "i_d", "iq_to": "i_q"},
    "load_flow": {"type": "branche", "R": "R", "X": "X"},
}
#: un cable continu R-L ; sa capacite va par moities a ses deux noeuds
CABLE = {
    "genre": "equations",
    "nom": "cable_rl",
    "ports": [
        {"nom": "from", "type": "DC", "capacite": "C/2"},
        {"nom": "to", "type": "DC", "capacite": "C/2"},
    ],
    "parametres": {"R": 0.01, "X": 0.02, "C": 0.0},
    "etats": [{"nom": "i", "derivee": "wb/X*(vdc_from - vdc_to - R*i)"}],
    "sorties": {"idc_from": "-i", "idc_to": "i"},
    "load_flow": {"type": "branche", "R": "R"},
}


def _hvdc2t():
    t = charger("hvdc2t").copie()
    t.GFM_PARAMS, t.GFL_PARAMS = {}, {}
    return t


def _resolu(t):
    net = assembler(t)
    assert net.run_loadflow().converged
    net.solve_equilibrium()
    return net, np.linalg.eigvals(net.build_state_space().A)


def test_sans_ports_un_port_alternatif():
    m = {k: v for k, v in CHARGE_DC.items() if k != "ports"}
    with pytest.raises(SchemaInvalide, match="idc"):
        compiler(m)  # sans ports, idc n'est pas une sortie
    source = (
        pathlib.Path(__file__).resolve().parents[1] / "equipements" / "source_pq.json"
    )
    c = compiler(json.loads(source.read_text(encoding="utf-8")))
    assert (c.ports, c.ports_dc) == (("t",), ())


def test_un_equipement_continu_sur_son_noeud():
    c = compiler(CHARGE_DC)
    assert (c.ports, c.ports_dc, c.calees) == ((), ("t",), [])
    assert c.comportement["type"] == "P"  # le comportement continu par defaut
    t = _hvdc2t()
    t.MODELES_BLOCS = {"charge": CHARGE_DC}
    t.T_Blocs = [(1, 10, "charge", 10e6)]
    net, lam = _resolu(t)
    el = next(e for e in net.elements if e.name == "Blocs1_10")
    assert (el.ports, el.ports_dc, el.buses) == ((), ("t",), [10])
    v = net.v_dc[10]
    i = dict(zip(el.states, el.x0))["i"]
    assert i == pytest.approx(0.1 / v, rel=1e-10)
    assert lam.real.max() < 1e-6
    # la station du bus 3 tient la tension de son noeud, charge ou pas ; celle
    # du noeud 10, ou la charge tire, baisse
    net0, _ = _resolu(_hvdc2t())
    assert net.v_dc[11] == pytest.approx(net0.v_dc[11], abs=1e-12)
    assert net.v_dc[10] < net0.v_dc[10]


def _gfm3dc_json(t, **ligne_vsc):
    """Le GFM3DC du bus 2 de hvdc2t decrit en equations (``T_Blocs``)."""
    m = modele_json.equations_depuis_element("GFM3DC", None, f0=t.f0)
    t.T_GFM3s = []
    t.MODELES_BLOCS = {"gfm": m}
    t.T_Blocs = [(1, 2, "gfm", 200e6)]
    return m


def test_un_convertisseur_comme_sa_station_native():
    """Le GFM3DC du bus 2 de hvdc2t, natif (``T_GFM3s``) ou decrit en
    equations (``T_Blocs``, meme ligne ``T_VSCs``) : meme capacite du noeud
    continu, meme load flow, memes valeurs propres."""
    t = _hvdc2t()
    natif, lam_natif = _resolu(t)
    m = _gfm3dc_json(t)
    assert [p["type"] for p in m["ports"]] == ["AC", "DC"]
    assert {"id_from", "iq_from", "idc_to"} <= set(m["sorties"])
    assert "vd_from" in str(m) and "vdc_to" in str(m)
    json_, lam_json = _resolu(t)
    el = next(e for e in json_.elements if e.name == "Blocs1_2")
    assert (el.ports, el.ports_dc, el.buses) == (("from",), ("to",), [2, 10])
    assert json_.vsc_modes[2] == "PV"
    for b in (10, 11):
        assert json_.bus_specs_dc[b].C == pytest.approx(natif.bus_specs_dc[b].C)
        assert json_.v_dc[b] == pytest.approx(natif.v_dc[b], abs=1e-10)
    assert np.max(np.abs(json_.lf.V - natif.lf.V)) < 1e-10
    assert ecart_spectres(sans_jauge(lam_natif), sans_jauge(lam_json)) < 1e-8


def test_un_convertisseur_raccorde_par_bus_to():
    """Sans ligne de ``T_VSCs``, ``BusTo`` raccorde le convertisseur a son
    noeud continu ; il tient le mode par defaut du reseau (PV pour un
    formeur), celui de la ligne qu'on a retiree : meme reseau."""
    t = _hvdc2t()
    _gfm3dc_json(t)
    ref, lam_ref = _resolu(t)
    t.T_VSCs = [r for r in t.T_VSCs if int(r[1]) != 2]
    t.T_Blocs = [(1, 2, "gfm", 200e6, 10)]
    net, lam = _resolu(t)
    el = next(e for e in net.elements if e.name == "Blocs1_2")
    assert el.buses == [2, 10] and 2 not in net.vsc_modes
    assert np.max(np.abs(net.lf.V - ref.lf.V)) < 1e-10
    assert ecart_spectres(sans_jauge(lam_ref), sans_jauge(lam)) < 1e-8


def test_une_ligne_json_est_la_ligne_native():
    """La ligne 3-4 de hvdc2t (``T_Lines_SI``) remplacee par la ligne R-L
    ecrite en JSON, de meme R et X, sa susceptance dans ``T_Shunts`` (par
    moities) : meme load flow, memes valeurs propres. Le Y-bus lit son
    impedance dans son ``load_flow``."""
    t = _hvdc2t()
    natif, lam_natif = _resolu(t)
    ligne = next(
        e for e in natif.elements if type(e).__name__ == "Line" and e.buses == [3, 4]
    )
    t.T_Lines_SI = [r for r in t.T_Lines_SI if r[0] != 2]
    b_demi = 4e-6 * 150 * (230e3**2 / t.Sb) / 2
    t.T_Shunts = [*t.T_Shunts, (1, 3, b_demi), (2, 4, b_demi)]
    R, X = ligne.pdict["R"], ligne.pdict["X"]
    t.MODELES_BLOCS = {"ligne": LIGNE | {"parametres": {"R": R, "X": X}}}
    t.T_Blocs = [(1, 3, "ligne", None, 4)]
    net, lam = _resolu(t)
    el = next(e for e in net.elements if e.name == "Blocs1_3")
    assert el.buses == [3, 4] and el.serie_ybus() == (R, X, 1.0) and el.passif
    assert np.max(np.abs(net.lf.V - natif.lf.V)) < 1e-10
    assert ecart_spectres(sans_jauge(lam_natif), sans_jauge(lam)) < 1e-8


def test_un_cable_json_est_le_cable_natif():
    """Le cable de hvdc2t (``T_LinesDC``) remplace par le cable R-L ecrit en
    JSON, de memes R, X et capacite (par moities a ses noeuds, par la
    ``capacite`` de ses ports) : memes tensions continues, memes valeurs
    propres. Le load flow continu lit sa conductance dans son ``load_flow``."""
    t = _hvdc2t()
    natif, lam_natif = _resolu(t)
    cable = next(e for e in natif.elements if type(e).__name__ == "LineDC")
    c_pu = 2 * np.pi * t.f0 * 0.012e-6 * 100 * (200e3**2 / t.Sb)
    t.T_LinesDC = []
    params = {"R": cable.pdict["R"], "X": cable.pdict["X"], "C": c_pu}
    t.MODELES_BLOCS = {"cable": CABLE | {"parametres": params}}
    t.T_Blocs = [(1, 10, "cable", None, 11)]
    net, lam = _resolu(t)
    el = next(e for e in net.elements if e.name == "Blocs1_10")
    assert el.buses == [10, 11]
    assert el.conductance_dc() == pytest.approx(1 / cable.pdict["R"])
    for b in (10, 11):
        assert net.bus_specs_dc[b].C == pytest.approx(natif.bus_specs_dc[b].C)
        assert net.v_dc[b] == pytest.approx(natif.v_dc[b], abs=1e-10)
    assert ecart_spectres(sans_jauge(lam_natif), sans_jauge(lam)) < 1e-8


def _avec(base=CHARGE_DC, **cles):
    return {**base, **cles}


@pytest.mark.parametrize(
    ("modele", "message"),
    [
        (_avec(ports=[{"nom": "dc", "type": "CC"}]), "AC ou DC"),
        (_avec(ports=[]), "un ou deux ports"),
        (_avec(ports=[{"type": "DC"}] * 3), "un ou deux ports"),
        (
            _avec(ports=[{"nom": "a", "type": "DC"}, {"nom": "b", "type": "DC"}]),
            "from et to",
        ),
        (
            _avec(ports=[{"nom": "from", "type": "DC"}, {"nom": "to", "type": "AC"}]),
            "alternatif en from",
        ),
        (_avec(sorties={}), "idc manquante"),
        (_avec(sorties={"idc": "-i", "id": "0"}), "inconnue"),
        (
            _avec(consignes=[{"nom": "u", "calee": True}]),
            "purement continu n'en a aucune",
        ),
        (_avec(etats=[{"nom": "i", "derivee": "(P/vd - i)/Tf"}]), "vd"),
        (_avec(parametres={"vdc": 1.0, "P": 0.1, "Tf": 0.01}), "reserve"),
        (_avec(load_flow="slack"), "un equipement DC est Vdc, P, charge"),
        (_avec(LIGNE, sorties={"id_from": "-i_d", "iq_from": "-i_q"}), "manquante"),
        (_avec(LIGNE, load_flow={"type": "branche", "R": "R"}), "R, X"),
        (_avec(LIGNE, load_flow="PQ"), "un equipement AC\\+AC est branche"),
        (
            _avec(LIGNE, consignes=[{"nom": "u", "calee": True}]),
            "une branche n'en a aucune",
        ),
    ],
)
def test_les_erreurs_de_ports(modele, message):
    with pytest.raises(SchemaInvalide, match=message):
        compiler(modele)


def test_un_convertisseur_dit_ses_modes():
    m = modele_json.equations_depuis_element("GFL2DC", None, f0=50.0)
    assert m["load_flow"]["type"] == "convertisseur"
    assert compiler(m).modes_dc == ("VdcQ", "PQ", "droop", "droopI")
    m["load_flow"]["modes"] = ["PQ"]
    assert compiler(m).modes_dc == ("PQ",)
    m["load_flow"]["modes"] = ["PQ", "turbo"]
    with pytest.raises(SchemaInvalide, match="turbo"):
        compiler(m)


def test_les_erreurs_de_raccordement():
    t = _hvdc2t()
    # un convertisseur sans sa ligne de T_VSCs ni BusTo
    _gfm3dc_json(t)
    t.T_VSCs = [r for r in t.T_VSCs if int(r[1]) != 2]
    with pytest.raises(ValueError, match="BusTo, ou par une ligne de T_VSCs"):
        assembler(t)
    # un mode qu'il ne sait pas tenir
    t.T_VSCs = [*t.T_VSCs, (3, 2, 10, "VdcQ")]
    with pytest.raises(ValueError, match="mode 'VdcQ' impossible"):
        assembler(t)
    # un equipement continu sur un bus alternatif
    t = _hvdc2t()
    t.MODELES_BLOCS = {"charge": CHARGE_DC, "ligne": LIGNE, "cable": CABLE}
    t.T_Blocs = [(1, 4, "charge", 10e6)]
    with pytest.raises(ValueError, match="noeud continu de T_BusDC"):
        assembler(t)
    # une branche sans son bus to, ou entre un bus et lui-meme
    t.T_Blocs = [(1, 3, "ligne")]
    with pytest.raises(ValueError, match="renseigner BusTo"):
        assembler(t)
    t.T_Blocs = [(1, 3, "ligne", None, 3)]
    with pytest.raises(ValueError, match="au meme bus 3"):
        assembler(t)
    # le port to d'une ligne sur un noeud continu, d'un cable sur un bus
    t.T_Blocs = [(1, 3, "ligne", None, 10)]
    with pytest.raises(ValueError, match="son bus 10 doit etre un bus de Y_DER"):
        assembler(t)
    t.T_Blocs = [(1, 10, "cable", None, 4)]
    with pytest.raises(ValueError, match="son bus 4 doit etre un noeud continu"):
        assembler(t)
