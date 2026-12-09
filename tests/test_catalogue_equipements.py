"""Le catalogue d'equipements de l'atelier : la bibliotheque de modeles
(partagee entre les reseaux), avec la forme de chaque equipement, et la
creation d'un equipement depuis un modele natif."""

from __future__ import annotations

import pytest

pytest.importorskip("fastapi")

from g2egrid.catalogue import charger

from g2egrid.elements.modele import SchemaInvalide
from g2egrid.reseau import catalogue as cat
from g2egrid.reseau.tables import Tables, assembler
from g2egrid_api.analyse import bibliotheque as be


@pytest.fixture
def bibliotheque(monkeypatch, tmp_path):
    monkeypatch.setattr(cat, "DOSSIER_RESEAUX", tmp_path)
    return tmp_path


def test_creer_depuis_un_natif_en_equations(bibliotheque):
    d = be.catalogue_creer("mon_gfm", "GFM1", 50.0)
    assert d["nom"] == "mon_gfm" and d["schema"]["genre"] == "equations"
    c = be.catalogue_equipements()
    m = next(x for x in c["modeles"] if x["nom"] == "mon_gfm")
    assert m["genre"] == "equations" and m["origine"] == "GFM1"
    assert m["formeur"] is True and m["etats"] == 13
    assert {"classe": "GFM1", "titre": be.NATIFS_CATALOGUE["GFM1"]} in c["natifs"]


def test_creer_sans_classe_part_de_l_exemple(bibliotheque):
    """Sans classe native, l'equipement part de la source P-Q d'exemple
    (``source_pq.json``) ; un suiveur cree depuis GFL1 n'est pas un
    formeur."""
    livres = bibliotheque.parent / "equipements"
    livres.mkdir(exist_ok=True)
    source = cat.DOSSIER_RESEAUX.parent / "equipements" / "source_pq.json"
    import json
    import pathlib

    vrai = (
        pathlib.Path(__file__).resolve().parents[1] / "equipements" / "source_pq.json"
    )
    source.write_text(vrai.read_text(encoding="utf-8"), encoding="utf-8")
    v = be.catalogue_creer("a_completer")
    assert v["schema"]["nom"] == "a_completer" and v["schema"]["genre"] == "equations"
    assert json.loads(vrai.read_text())["etats"] == v["schema"]["etats"]
    be.catalogue_creer("mon_gfl", "GFL1", 50.0)
    noms = {x["nom"]: x for x in be.catalogue_equipements()["modeles"]}
    assert (
        noms["mon_gfl"]["genre"] == "equations" and noms["mon_gfl"]["formeur"] is False
    )


def test_un_nom_pris_ou_un_natif_inconnu_est_refuse(bibliotheque):
    be.catalogue_creer("deja", "IB")
    with pytest.raises(SchemaInvalide, match="existe deja"):
        be.catalogue_creer("deja", "IB")
    # un noeud n'est pas un equipement du catalogue (une branche, Line, l'est
    # depuis que le format admet deux ports)
    with pytest.raises(SchemaInvalide, match="modele natif"):
        be.catalogue_creer("autre", "Bus")


def test_un_equipement_du_catalogue_se_pose_sur_un_reseau(bibliotheque):
    """L'equipement cree se pose dans T_Blocs d'un reseau, et le reseau
    s'assemble et converge."""
    be.catalogue_creer("source_eq", "GFM1", 60.0)
    modele = be.bibliotheque_lire("source_eq")["schema"]
    t: Tables = charger("wscc9").copie()
    t.MODELES_BLOCS = {"source_eq": modele}
    # sur le bus 2, a la place de la machine
    t.T_SMs = [r for r in t.T_SMs if int(r[1]) != 2]
    t.T_Blocs = [(1, 2, "source_eq", 100e6)]
    net = assembler(t)
    assert any(e.name == "Blocs1_2" for e in net.all_elements)
    assert net.run_loadflow().converged
