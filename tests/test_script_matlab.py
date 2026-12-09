"""Le script G2Elin V2 (MATLAB) de l'onglet Code
(:mod:`g2egrid.formats.script_matlab`).

Il suit le gabarit des scripts de ``matlab/G2Elin_V2/reseaux_test``
(``wscc/WSCC_script.m``) : Sections I a IV, les memes tables que le fichier
reseau, puis les reglages des equipements en valeurs, poses sur les objets
apres la construction.
"""

from __future__ import annotations

import pathlib

import pytest
from g2egrid.catalogue import charger

from g2egrid.formats.export import donnees_matlab, vers_matlab
from g2egrid.formats.script_matlab import script_matlab

GABARIT = (
    pathlib.Path(__file__).resolve().parents[2]
    / "matlab"
    / "G2Elin_V2"
    / "reseaux_test"
    / "wscc"
    / "WSCC_script.m"
)


def _section(src: str, titre: str) -> str:
    debut = src.index(titre)
    fin = src.find("%% =====", debut + 1)
    fin = src.find("%% =====", fin + 1) if fin != -1 else -1
    return src[debut : fin if fin != -1 else len(src)]


def test_le_gabarit_et_ses_sections():
    src, av = script_matlab(charger("wscc9"))
    assert av == []
    for titre in (
        "Section I : Parametres",
        "Section II : Description du reseau (unites SI)",
        "Section III : Construction du reseau et load flow",
        "Section IV : Analyse petit-signal",
    ):
        assert titre in src
        if GABARIT.exists():
            assert titre in GABARIT.read_text(encoding="utf-8", errors="replace")
    assert "net = Network(Parameters.fb, Parameters.Sb);" in src
    assert "net.buildFromMatrices(Y_DER, T_Lines_SI, T_Lines_pu, T_Transfos, ..." in src
    assert "[R_Nodes, conv] = net.Load_flow(Y_DER, true);" in src
    assert "net.displayModalAnalysis(" in src
    assert 'step_input             = "SM_1_p_ref";' in src


def test_memes_tables_que_le_fichier_reseau():
    """Les donnees sont celles de l'export .m (meme rendu, sans retrait)."""
    t = charger("wscc3sm_cigre3")
    src, av_script = script_matlab(t)
    av = []
    for ligne in donnees_matlab(t, av, indent=""):
        assert ligne in src
    fichier, av_fichier = vers_matlab(t)
    # les shunts passent en option, dans les deux
    for src_ in (src, fichier):
        assert "'T_Shunts', T_Shunts);" in src_
    assert [a for a in av_script if a.startswith("T_")] == [
        a for a in av_fichier if a.startswith("T_")
    ]


def test_reglages_en_valeurs_sur_les_objets():
    t = charger("wscc9_gfm").copie()
    t.PARAMS_PAR_BUS = {1: {"H": 7.5}}
    t.GFM_PARAMS = {"mp": 0.02, "tau_CL": 2e-4}
    src, _av = script_matlab(t)
    reglages = _section(src, "Section III")
    sm = "el = net.Elements{cellfun(@(e) strcmp(class(e), 'SM') && e.ID == 1, net.Elements)};"
    assert sm in reglages and "el.Mechanical.H = 7.5;" in reglages
    # le GFM du bus 2 : ID 1 de T_GFM1s
    gfm = "strcmp(class(e), 'GFM1') && e.ID == 1"
    assert gfm in reglages and "el.mp = 0.02;" in reglages
    # un temps de reponse ne se traduit pas : ses GAINS si, apres le reste
    bloc = reglages[reglages.index(gfm) :]
    assert "tau_CL" not in bloc and "el.KpCL = " in bloc
    assert bloc.index("el.mp = ") < bloc.index("el.KpCL = ")
    # et rien pour ce qui n'a pas change
    assert "strcmp(class(e), 'SM') && e.ID == 2" not in reglages


def test_parametre_sans_equivalent_dit_et_commente():
    t = charger("wscc9").copie()
    t.PARAMS_PAR_ELEMENT = {"L1_4_5": {"X": 0.2}}
    src, av = script_matlab(t)
    assert any("L1_4_5" in a and "sans equivalent" in a for a in av)
    assert "% L1_4_5 (Line) : X = 0.2 -- sans equivalent G2Elin V2" in src


def test_le_continu_non_porte_est_refuse():
    with pytest.raises(ValueError, match="partie continue"):
        script_matlab(charger("cigre_b4"))
    with pytest.raises(ValueError, match="MMC"):
        script_matlab(charger("cigre_b4_mmc"))


def test_stations_du_continu():
    """Les stations se reglent comme les autres convertisseurs, sous leur
    classe a port continu ; leur Cdc_pu est celui du CONVERTISSEUR et le
    tau_VL du GFL vient avant ses gains (G2Elin V2 recale Kpdc dessus)."""
    t = charger("hvdc2t").copie()
    src, _av = script_matlab(t)
    reglages = _section(src, "Section III")
    gfl = "strcmp(class(e), 'GFL2DC') && e.ID == 1"
    assert gfl in reglages
    bloc = reglages[reglages.index(gfl) :]
    assert bloc.index("el.tau_VL = 0.02;") < bloc.index("el.KpCL = ")
    assert "el.Kpdc" not in bloc and "el.Cdc_pu" not in bloc
    assert "strcmp(class(e), 'GFM3DC') && e.ID == 1" in reglages
    assert "'T_VSCs', T_VSCs);" in src
    # l'echelon : la consigne continue de la premiere station
    assert 'step_input             = "GFM3DC_1_p_ref";' in src
    # un condensateur propre et un Kpdc impose
    t.PARAMS_PAR_BUS = {3: {"Cdc_pu": 0.3, "Kpdc": 2.0}}
    bloc = _section(script_matlab(t)[0], "Section III")
    bloc = bloc[bloc.index(gfl) :]
    assert "el.tau_VL = [];" in bloc and "el.Cdc_pu = 0.3;" in bloc
    assert "el.Kpdc = 2;" in bloc and "el.Kidc = 0;" in bloc
    assert bloc.index("el.tau_VL = [];") < bloc.index("el.Kpdc = 2;")


def test_api_code_matlab():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient

    from g2egrid.reseau.tables import tables_vers_json
    from g2egrid_api.app import app

    client = TestClient(app, headers={"Host": "127.0.0.1"})
    corps = {"reseau": {"tables": tables_vers_json(charger("wscc9"))}}
    r = client.post("/api/code/matlab", json=corps)
    if r.status_code == 403:
        pytest.skip("atelier protege par jeton dans cet environnement")
    assert r.status_code == 200, r.text
    d = r.json()
    assert "buildFromMatrices" in d["matlab"] and d["fichier"].endswith("_script.m")
    corps = {"reseau": {"tables": tables_vers_json(charger("cigre_b4"))}}
    r = client.post("/api/code/matlab", json=corps)
    assert r.status_code == 422 and "partie continue" in r.json()["detail"]
    corps = {"reseau": {"tables": tables_vers_json(charger("hvdc2t"))}}
    r = client.post("/api/code/matlab", json=corps)
    assert r.status_code == 200 and "'T_VSCs', T_VSCs" in r.json()["matlab"]
