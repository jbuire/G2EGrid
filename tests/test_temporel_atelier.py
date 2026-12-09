"""L'onglet Temporel cote serveur : unites pu / SI, valeur des consignes,
mesures du modele lineaire (:func:`g2egrid_api.analyse.resultats.temporel`)."""

from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("fastapi")

from g2egrid.catalogue import charger

from g2egrid_api.analyse.resultats import signaux, temporel


@pytest.fixture(scope="module")
def wscc9():
    return charger("wscc9")


def test_unites_pu_et_si(wscc9):
    s = signaux(wscc9)
    u = s["unites"]
    un5 = next(float(r[2]) for r in wscc9.Y_DER if int(r[0]) == 5)
    assert u["V_bus5"]["pu"] == ["pu", 1.0]
    assert u["V_bus5"]["si"] == ["kV", pytest.approx(un5 / 1e3)]
    assert u["fm_bus5"]["pu"] == ["pu", pytest.approx(1 / wscc9.f0)]
    assert u["fm_bus5"]["si"] == ["Hz", 1.0]
    assert u["P_SM1"]["si"] == ["MW", pytest.approx(wscc9.Sb / 1e6)]
    # une consigne de puissance se rapporte a SON equipement
    sn1 = float(wscc9.T_SMs[0][2])
    assert u["SM1.p_ref"]["si"] == ["MW", pytest.approx(sn1 / 1e6)]
    assert "SM1.p_ref" in s["consignes0"]


def test_mesures_lineaires_et_consigne(wscc9):
    d = temporel(
        wscc9,
        "SM1.p_ref",
        0.01,
        duree=1.0,
        n=201,
        t0=0.1,
        voie="les_deux",
        mesures=["V_bus5", "fm_bus5", "P_SM1"],
        consignes=["SM1.p_ref"],
    )
    assert d["avertissements"] == []
    for q in ("V_bus5", "fm_bus5", "P_SM1"):
        nl, li = np.array(d["mesures"][q]), np.array(d["mesures_lineaires"][q])
        assert li[0] == pytest.approx(nl[0], abs=1e-9)  # meme equilibre
        ampl = np.abs(nl - nl[0]).max()
        assert ampl > 0
        # un echelon de 1 % : le lineaire suit le non lineaire a 5 % pres
        assert np.abs(nl - li).max() < 0.05 * ampl
    s0 = signaux(wscc9)["consignes0"]["SM1.p_ref"]
    c = np.array(d["consignes"]["SM1.p_ref"])
    t = np.array(d["t"])
    assert c[t < 0.1] == pytest.approx(s0)
    assert c[t >= 0.1] == pytest.approx(s0 + 0.01)


def test_consigne_inconnue_refusee(wscc9):
    with pytest.raises(ValueError, match="consigne"):
        temporel(wscc9, "SM1.p_ref", 0.01, duree=0.2, n=21, consignes=["SM9.p_ref"])


def test_reponse_lineaire_d_un_echelon_retarde(wscc9):
    """Un echelon pose a t0 > 0 : la reponse lineaire est nulle avant, et
    suit la non lineaire apres (elle etait identiquement nulle)."""
    d = temporel(wscc9, "SM1.p_ref", 0.01, duree=1.0, n=201, t0=0.3, voie="les_deux")
    t = np.array(d["t"])
    for e, s in d["series"].items():
        li, nl = np.array(s["lineaire"]), np.array(s["non_lineaire"])
        assert np.all(li[t < 0.3] == 0.0), e
        if np.abs(nl).max() > 1e-6:
            assert np.abs(li[t > 0.35]).max() > 0.1 * np.abs(nl).max(), e
    assert d["ecart"]["relatif"] < 0.05
