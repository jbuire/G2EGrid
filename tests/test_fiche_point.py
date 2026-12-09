"""Le point de fonctionnement dans la fiche d'un element
(:func:`g2egrid_api.analyse.fiche.fiche_element`, cle ``point``).

* une charge R-L : la puissance qu'elle demande (``Pl_W``, ``Ql_var`` de son
  bus) et l'impedance qui la consomme a la tension du load flow,
  ``R + jX = |V|^2/conj(S)`` en pu de la base du reseau, en ohms
  (``Zb = Un^2/Sb``) et l'inductance ``L = X/(2.pi.f0)`` ;
* une source : la production de son bus, injection nette plus charges ; un
  PV produit sa consigne ``Pg`` ;
* une charge speciale : sa ligne de ``T_Loads`` ;
* un convertisseur a port continu : la tension de son noeud continu ;
* sans load flow converge, rien que le bus et ``converge`` faux.
"""

from __future__ import annotations

import math

import pytest
from g2egrid.catalogue import charger

from g2egrid.reseau.tables import assembler

pytest.importorskip("fastapi")

from g2egrid_api.analyse.fiche import fiche_element


def _lf(t):
    net = assembler(t)
    lf = net.run_loadflow()
    return net, lf


def test_charge_rl_et_son_impedance():
    t = charger("wscc9")
    i = next(k for k, r in enumerate(t.Y_DER) if int(r[0]) == 5)
    pt = fiche_element(t, "Y_DER", i)["point"]
    assert pt["converge"] and pt["bus"] == 5 and pt["sens"] == "consommee"
    assert (pt["P"], pt["Q"]) == (125.0, 50.0)
    net, lf = _lf(t)
    v = abs(lf.V[net._bus_index()[5]])
    assert pt["V"] == pytest.approx(v, rel=1e-12)
    z = v**2 / complex(1.25, -0.5)  # |V|^2 / conj(S), S en pu de 100 MVA
    imp = pt["impedance"]
    assert imp["R"] == pytest.approx(z.real, rel=1e-9)
    assert imp["X"] == pytest.approx(z.imag, rel=1e-9)
    zb = 230e3**2 / 100e6
    assert imp["R_ohm"] == pytest.approx(z.real * zb, rel=1e-9)
    assert imp["L_mH"] == pytest.approx(
        z.imag * zb / (2 * math.pi * 60) * 1e3, rel=1e-9
    )
    assert imp["Un_kV"] == 230.0


def test_source_pv_et_slack():
    t = charger("wscc9")
    k = next(k for k, r in enumerate(t.T_SMs) if int(r[1]) == 2)
    pt = fiche_element(t, "T_SMs", k)["point"]
    pg = next(float(r[5]) for r in t.Y_DER if int(r[0]) == 2)
    assert pt["sens"] == "produite"
    assert pt["P"] == pytest.approx(pg / 1e6, abs=1e-9)
    assert pt["V"] == pytest.approx(
        next(float(r[3]) for r in t.Y_DER if int(r[0]) == 2), abs=1e-12
    )
    assert "impedance" not in pt
    # le slack : la production de son bus, celle que le load flow calcule
    k = next(k for k, r in enumerate(t.T_SMs) if int(r[1]) == 1)
    pt = fiche_element(t, "T_SMs", k)["point"]
    net, lf = _lf(t)
    s = lf.S[net._bus_index()[1]] * t.Sb / 1e6
    assert (pt["P"], pt["Q"]) == pytest.approx((s.real, s.imag), abs=1e-9)


def test_charge_speciale():
    t = charger("wscc9").copie()
    t.T_Loads = [(1, 6, 20e6, 5e6, "P")]
    pt = fiche_element(t, "T_Loads", 0)["point"]
    assert pt["sens"] == "consommee" and (pt["P"], pt["Q"]) == (20.0, 5.0)
    assert pt["bus"] == 6 and "impedance" not in pt


def test_convertisseur_a_port_continu():
    t = charger("cigre_b4_dcs1")
    i = next(k for k, r in enumerate(t.T_GFL2s) if int(r[1]) == 121)
    pt = fiche_element(t, "T_GFL2s", i)["point"]
    assert pt["converge"] and pt["bus"] == 121
    assert 0.9 < pt["V_dc"] < 1.1


def test_sans_load_flow_converge():
    t = charger("wscc9").copie()
    t.Y_DER = [(*r[:7], 1e12, 1e11) if int(r[0]) == 5 else r for r in t.Y_DER]
    i = next(k for k, r in enumerate(t.Y_DER) if int(r[0]) == 5)
    pt = fiche_element(t, "Y_DER", i)["point"]
    assert pt == {"bus": 5, "converge": False}


def _reseau_blocs(fichier: str, P: float, Q: float):
    import json
    import pathlib
    import sys

    sys.path.insert(0, str(pathlib.Path(__file__).parent))
    from aide_modeles import reseau

    m = json.loads(
        (pathlib.Path(__file__).parents[1] / "equipements" / fichier).read_text(
            encoding="utf-8"
        )
    )
    t = reseau(m, P, Q)
    t.T_Blocs = [(1, 2, "src", 30e6)]
    return t


def test_modele_de_charge_et_modele_source():
    """Un modele de charge (T_Blocs) consomme ses parametres de puissance ;
    un modele source produit ce que produit son bus."""
    t = _reseau_blocs("charge_rl.json", 0.0, 0.0)
    pt = fiche_element(t, "T_Blocs", 0)["point"]
    m = t.MODELES_BLOCS["src"]
    # sa consommation : kS*P0, kS*Q0 (P0, Q0 en pu de l'equipement, Sn = 30 MVA)
    assert m["load_flow"]["P"] == "kS*P0"
    kS = 30e6 / t.Sb
    p0, q0 = m["parametres"]["P0"], m["parametres"]["Q0"]
    attendu = complex(kS * p0, kS * q0) * t.Sb / 1e6
    assert pt["sens"] == "consommee"
    assert (pt["P"], pt["Q"]) == pytest.approx((attendu.real, attendu.imag), rel=1e-12)
    t = _reseau_blocs("source_pq.json", 20e6, 5e6)
    pt = fiche_element(t, "T_Blocs", 0)["point"]
    assert pt["sens"] == "produite"
    assert (pt["P"], pt["Q"]) == pytest.approx((20.0, 5.0), abs=1e-9)


def test_une_reactance_shunt_n_a_que_sa_tension():
    t = charger("wscc9").copie()
    t.T_Shunts = [(1, 5, -0.2)]
    pt = fiche_element(t, "T_Shunts", 0)["point"]
    assert pt["converge"] and pt["bus"] == 5 and "V" in pt
    assert "P" not in pt and "sens" not in pt
