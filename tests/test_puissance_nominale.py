"""La puissance nominale dans la fiche d'un element
(:func:`g2egrid_api.analyse.fiche.fiche_element`).

Un equipement dont la table a une colonne de puissance nominale (``Sn_VA`` :
machines, convertisseurs, bus infinis, transformateurs, elements a modele ;
``Pn_W`` d'un DC/DC) la montre en tete de ses parametres, modifiable et
ecrite sur sa ligne de table (``cible = "ligne"``), la ou l'assembleur la
lit. ``kS``, rapport Sn/Sb, la suit et le dit.
"""

from __future__ import annotations

import pytest
from g2egrid.catalogue import charger

pytest.importorskip("fastapi")

from g2egrid_api.analyse.fiche import COLONNES_PUISSANCE, POURQUOI, fiche_element


def _param(f, nom):
    return next((p for p in f["parametres"] if p["nom"] == nom), None)


def test_les_tables_qui_ont_une_puissance_nominale():
    assert COLONNES_PUISSANCE == {
        "T_Transfos": "Sn_VA",
        "T_IBs": "Sn_VA",
        "T_SMs": "Sn_VA",
        "T_GFM1s": "Sn_VA",
        "T_GFM2s": "Sn_VA",
        "T_GFM3s": "Sn_VA",
        "T_GFM4s": "Sn_VA",
        "T_GFL1s": "Sn_VA",
        "T_GFL2s": "Sn_VA",
        "T_DCDC": "Pn_W",
        "T_Blocs": "Sn_VA",
    }


def test_machine_sn_en_tete_et_ks_qui_le_suit():
    t = charger("wscc9")
    f = fiche_element(t, "T_SMs", 0)
    sn = f["parametres"][0]
    assert sn["nom"] == "Sn" and sn["cible"] == "ligne"
    assert sn["colonne"] == "Sn_VA" and sn["unite"] == "MVA" and sn["echelle"] == 1e6
    assert sn["valeur"] == t.T_SMs[0][2] == f["element"]["Sn"]
    assert sn["description"] in f["traductions"]
    ks = _param(f, "kS")
    assert ks["cible"] is None and ks["pourquoi"] == POURQUOI["sn"][0]
    assert ks["valeur"] == pytest.approx(t.T_SMs[0][2] / t.Sb)


def test_modifier_la_ligne_change_sn_et_ks():
    """Ce que l'interface ecrit (la colonne Sn_VA de la ligne) est ce que la
    fiche relit, et kS = Sn/Sb suit."""
    t = charger("wscc9").copie()
    t.T_SMs = [(1, 1, 300e6), *t.T_SMs[1:]]
    f = fiche_element(t, "T_SMs", 0)
    assert _param(f, "Sn")["valeur"] == 300e6
    assert _param(f, "kS")["valeur"] == pytest.approx(3.0)


@pytest.mark.parametrize(
    ("reseau", "table"),
    [("wscc9", "T_Transfos"), ("wscc9_cigre", "T_GFM1s"), ("smib", "T_IBs")],
)
def test_transformateur_convertisseur_bus_infini(reseau, table):
    t = charger(reseau)
    f = fiche_element(t, table, 0)
    sn = f["parametres"][0]
    j = 3 if table == "T_Transfos" else 2
    assert (sn["nom"], sn["colonne"], sn["valeur"]) == (
        "Sn",
        "Sn_VA",
        getattr(t, table)[0][j],
    )


def test_dcdc_pn_en_mw():
    t = charger("mtdc3t").copie()
    bus_dc = int(t.T_BusDC[-1][0])
    t.T_DCDC = [(1, bus_dc, 20e6, "pv", 5e6)]
    f = fiche_element(t, "T_DCDC", 0)
    pn = f["parametres"][0]
    assert (pn["nom"], pn["colonne"], pn["unite"], pn["valeur"]) == (
        "Pn",
        "Pn_W",
        "MW",
        20e6,
    )
    assert pn["description"] in f["traductions"]


def test_element_a_modele_sans_puissance_prend_celle_du_reseau():
    """Une ligne de T_Blocs sans Sn_VA a kS = 1 : sa puissance est Sb ; avec
    Sn_VA, c'est la sienne (la source P-Q livree, au reseau d'essai de
    ``tests/aide_modeles.py``)."""
    import json
    import pathlib

    from aide_modeles import reseau

    livre = pathlib.Path(__file__).resolve().parents[1] / "equipements"
    t = reseau(json.loads((livre / "source_pq.json").read_text(encoding="utf-8")))
    sn = fiche_element(t, "T_Blocs", 0)["parametres"][0]
    assert (sn["nom"], sn["colonne"], sn["valeur"]) == ("Sn", "Sn_VA", t.Sb)
    t.T_Blocs = [(1, 2, "src", 10e6)]
    assert fiche_element(t, "T_Blocs", 0)["parametres"][0]["valeur"] == 10e6


def test_sans_puissance_nominale_pas_de_ligne():
    t = charger("wscc9")
    for table in ("T_Lines_pu", "Y_DER"):
        f = fiche_element(t, table, 4 if table == "Y_DER" else 0)
        assert _param(f, "Sn") is None and _param(f, "Pn") is None
