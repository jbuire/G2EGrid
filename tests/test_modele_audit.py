"""FR-052, audit du 2026-11-12 : ce que la relecture d'ensemble a trouve,
verrouille, sur les modeles a equations (``"genre": "equations"``).

* FORME : un modele mal forme (``etats`` qui n'est pas une liste, entree
  sans nom, ``parametres`` en liste...) est REFUSE avec la raison
  (``SchemaInvalide``, 422 par l'API) -- ces cas donnaient une erreur
  interne 500 ;
* VALEURS : un parametre NaN ou infini, une constante ``1e999``, un diviseur
  nul (``Tf = 0`` d'un premier ordre) sont refuses a la compilation au lieu
  de donner un modele qui divise par zero ;
* REMPLACEMENT par le serveur : un element natif remplace par son modele a
  equations garde son load flow et son spectre (1e-8), une charge de
  ``T_Loads`` comprise (sa puissance etait perdue par le remplacement fait
  dans le navigateur), et REVIENT a son etat natif exactement ;
* RETOUR AU NATIF robuste : apres des editions faites entre-temps (consigne
  de tension du bus de la charge, bus ajoute, identifiant repris, equation
  modifiee), il rend les puissances de l'element sans ecraser ces editions ;
* le PARAMETRE d'un modele se modifie par l'API pour un element converti, et
  est refuse (avec la marche a suivre) pour un element natif ;
* la BIBLIOTHEQUE refuse un modele mal forme ou trop gros, accepte un modele
  a equations, et rend 404 pour un modele absent.
"""

from __future__ import annotations

import copy
import json
import pathlib

import numpy as np
import pytest

import g2egrid.reseau.catalogue as cat
from g2egrid.elements.modele import SchemaInvalide, compiler
from g2egrid.reseau import equations_reseau as er
from g2egrid.reseau.catalogue import charger
from g2egrid.reseau.tables import assembler, tables_vers_json

TOL_SPECTRE = 1e-8
SOURCE_PQ = (
    pathlib.Path(__file__).resolve().parents[1] / "equipements" / "source_pq.json"
)


def _base() -> dict:
    """La source P-Q livree : deux etats, une constante de temps ``Tf``."""
    return json.loads(SOURCE_PQ.read_text(encoding="utf-8"))


def _spectre(t):
    net = assembler(t)
    lf = net.run_loadflow()
    assert lf.converged
    net.solve_equilibrium()
    lam = np.linalg.eigvals(net.build_state_space().A)
    return lf, lam[np.abs(lam) > 1e-6]


def _ecart(a, b) -> float:
    """Ecart relatif entre deux spectres, apparies au plus proche."""
    from scipy.optimize import linear_sum_assignment

    assert len(a) == len(b), (len(a), len(b))
    d = np.abs(a[:, None] - b[None, :])
    i, j = linear_sum_assignment(d)
    return float(np.max(d[i, j] / np.maximum(np.abs(a[i]), 1.0)))


# ------------------------------------------------------------------ forme
def _mal_formes() -> dict[str, dict]:
    def v(f):
        m = _base()
        f(m)
        return m

    return {
        "etats_texte": v(lambda m: m.update(etats="abc")),
        "etat_nombre": v(lambda m: m.update(etats=[3])),
        "etat_sans_nom": v(lambda m: m["etats"][0].pop("nom")),
        "algebriques_objet": v(lambda m: m.update(algebriques={"a": 1})),
        "consigne_nombre": v(lambda m: m.update(consignes=[3])),
        "sorties_liste": v(lambda m: m.update(sorties=["id"])),
        "parametres_texte": v(lambda m: m.update(parametres="x")),
        "parametres_liste": v(lambda m: m.update(parametres=[1])),
        "parametre_texte": v(lambda m: m["parametres"].update(Tf="abc")),
        "parametre_nan": v(lambda m: m["parametres"].update(Tf=float("nan"))),
        "parametre_infini": v(lambda m: m["parametres"].update(Tf=float("inf"))),
        "parametre_booleen": v(lambda m: m["parametres"].update(Tf=True)),
        "angles_texte": v(lambda m: m.update(angles="theta")),
        "ports_texte": v(lambda m: m.update(ports="AC")),
        "load_flow_nombre": v(lambda m: m.update(load_flow=3)),
    }


@pytest.mark.parametrize("cas", list(_mal_formes()))
def test_modele_mal_forme_refuse_avec_sa_raison(cas):
    compiler(_base())  # temoin : le modele sain compile
    with pytest.raises(SchemaInvalide):
        compiler(_mal_formes()[cas])


def test_une_entree_sans_nom_dit_pourquoi():
    """Le message nommait ``dNone/dt`` et un etat ``i_d`` inconnu."""
    with pytest.raises(SchemaInvalide, match="entree sans nom"):
        compiler(_mal_formes()["etat_sans_nom"])


# ---------------------------------------------------------------- valeurs
def test_constante_hors_de_portee_refusee():
    """``1e999`` se lit comme l'infini : SymPy en faisait un flottant fini,
    NumPy un ``inf`` a l'execution."""
    m = _base()
    m["etats"][0]["derivee"] = "1e999"
    with pytest.raises(SchemaInvalide, match="hors de portee"):
        compiler(m)


def test_diviseur_nul_refuse_et_negatif_admis():
    m = _base()
    m["parametres"]["Tf"] = 0.0
    with pytest.raises(SchemaInvalide, match="le parametre Tf vaut 0"):
        compiler(m)
    m["parametres"]["Tf"] = -0.05  # instable mais bien pose : admis
    compiler(m)


# ------------------------------------------------- remplacement par le serveur
def test_remplacer_par_un_modele_puis_revenir_gfl():
    t = charger("smib_gfl")
    lf0, lam0 = _spectre(t)
    avant = tables_vers_json(t)
    n, cle = er.remplacer_par_modele(t, ("T_GFL2s", 0))
    assert tables_vers_json(t) == avant, "les tables recues ne bougent pas"
    assert not n.T_GFL2s and [r[2] for r in n.T_Blocs] == [cle]
    assert n.MODELES_BLOCS[cle]["genre"] == "equations"
    assert n.MODELES_BLOCS[cle]["origine"]["element"].startswith("GFL")
    lf1, lam1 = _spectre(n)
    assert np.max(np.abs(lf0.V - lf1.V)) < 1e-10
    assert _ecart(lam0, lam1) < TOL_SPECTRE
    retour = er.revenir_au_natif(n, ("T_Blocs", 0))
    assert tables_vers_json(retour) == avant


def test_remplacer_deja_modele_ou_non_remplacable_refuse():
    t = charger("smib_gfl")
    n, _cle = er.remplacer_par_modele(t, ("T_GFL2s", 0))
    with pytest.raises(SchemaInvalide, match="deja"):
        er.remplacer_par_modele(n, ("T_Blocs", 0))
    with pytest.raises(SchemaInvalide, match="ne se remplace pas"):
        er.remplacer_par_modele(t, ("T_Lines_SI", 0))


def _reseau_a_charge_speciale():
    """Un reseau du catalogue qui porte une charge de ``T_Loads`` seule a son
    bus, et l'indice de sa ligne."""
    for nom in ("cigre_b4", "nordic44", "ieee118"):
        t = charger(nom)
        for i in range(len(t.T_Loads)):
            try:
                er.remplacer_par_modele(t, ("T_Loads", i))
            except SchemaInvalide:
                continue
            return nom, t, i
    pytest.skip("aucune charge de T_Loads remplacable dans le catalogue")


def test_charge_de_t_loads_remplacee_garde_sa_puissance():
    """Le remplacement fait dans le navigateur retirait la ligne de
    ``T_Loads`` sans reporter sa puissance au bus : la charge disparaissait du
    load flow. Le serveur la declare en generation negative."""
    _nom, t, i = _reseau_a_charge_speciale()
    lf0 = assembler(t).run_loadflow()
    avant = tables_vers_json(t)
    n, _cle = er.remplacer_par_modele(t, ("T_Loads", i))
    lf1 = assembler(n).run_loadflow()
    assert lf1.converged
    assert np.max(np.abs(lf0.V - lf1.V)) < 1e-10
    k = next(
        j
        for j, r in enumerate(n.T_Blocs)
        if r[2].startswith(("PLoad", "ILoad", "ZLoad", "RLLoad"))
    )
    assert tables_vers_json(er.revenir_au_natif(n, ("T_Blocs", k))) == avant


# ----------------------------------------------------- retour au natif robuste
def test_revenir_au_natif_garde_les_editions_faites_entre_temps():
    """Charge de ``Y_DER`` (wscc9, bus 5) convertie ; l'utilisateur change
    ensuite la consigne de tension de CE bus et ajoute un bus en tete de
    table. Le retour rend Pl, Ql et Pg, Qg de la charge, a la bonne ligne,
    sans ecraser la consigne."""
    t = charger("wscc9")
    i5 = next(i for i, r in enumerate(t.Y_DER) if int(r[0]) == 5)
    origine = list(t.Y_DER[i5])
    assert origine[7] or origine[8], "le bus 5 porte une charge"
    n = er.modifier_equation(
        t, "Load5", "i_d", "0*i_d + " + _derivee(t, "Load5", "i_d")
    )
    if not n.T_Blocs:  # equation inchangee -> pas de conversion : la forcer
        n, _ = er.remplacer_par_modele(t, "Load5")
    k = next(i for i, r in enumerate(n.Y_DER) if int(r[0]) == 5)
    ligne = list(n.Y_DER[k])
    assert ligne[7] == 0 and ligne[8] == 0
    ligne[3] = 1.02  # l'utilisateur retouche la consigne de tension du bus
    n.Y_DER[k] = tuple(ligne)
    n.Y_DER.insert(
        0, (99, 3, origine[2], 1.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    )  # et ajoute un bus
    retour = er.revenir_au_natif(n, ("T_Blocs", 0))
    assert not retour.T_Blocs
    r5 = next(r for r in retour.Y_DER if int(r[0]) == 5)
    assert r5[3] == 1.02, "la retouche de l'utilisateur reste"
    for c in (5, 6, 7, 8):
        assert r5[c] == pytest.approx(origine[c], abs=1e-6), c
    assert int(retour.Y_DER[0][0]) == 99, "le bus ajoute n'est pas ecrase"


def _derivee(t, element, variable) -> str:
    m = er.modele_element(t, element)
    return next(e["derivee"] for e in m["etats"] if e["nom"] == variable)


def test_revenir_au_natif_identifiant_repris_entre_temps():
    t = charger("smib_gfl")
    ligne = t.T_GFL2s[0]
    n, _cle = er.remplacer_par_modele(t, ("T_GFL2s", 0))
    n.T_GFL2s.append((ligne[0], 99, *ligne[2:]))  # un autre prend le meme ID
    retour = er.revenir_au_natif(n, ("T_Blocs", 0))
    ids = [int(r[0]) for r in retour.T_GFL2s]
    assert len(ids) == 2 and len(set(ids)) == 2, ids


def test_revenir_au_natif_bus_supprime_dit_pourquoi():
    t = charger("wscc9")
    n, _ = er.remplacer_par_modele(t, "Load5")
    n.Y_DER[:] = [r for r in n.Y_DER if int(r[0]) != 5]
    with pytest.raises(SchemaInvalide, match="n'est plus dans"):
        er.revenir_au_natif(n, ("T_Blocs", 0))


def test_modifier_une_equation_d_un_modele_converti_garde_son_origine():
    """L'equation modifiee change le modele de l'element (les tables recues
    ne bougent pas) ; l'origine reste : le retour au natif marche encore. Un
    modele PARTAGE est d'abord duplique (``test_fr052_equations``)."""
    t = charger("smib_gfl")
    n, cle = er.remplacer_par_modele(t, ("T_GFL2s", 0))
    premier = copy.deepcopy(n.MODELES_BLOCS[cle])
    e = er.modele_element(n, ("T_Blocs", 0))["etats"][0]
    n2 = er.modifier_equation(
        n, ("T_Blocs", 0), e["nom"], f"2*({e['derivee']})", "etat"
    )
    assert n.MODELES_BLOCS[cle] == premier, "les tables recues ne bougent pas"
    m = n2.MODELES_BLOCS[n2.T_Blocs[0][2]]
    assert m["genre"] == "equations" and m["origine"] == premier["origine"]
    assert (
        next(x for x in m["etats"] if x["nom"] == e["nom"])["derivee"] != (e["derivee"])
    )
    retour = er.revenir_au_natif(n2, ("T_Blocs", 0))
    assert retour.T_GFL2s == t.T_GFL2s and not retour.T_Blocs


# -------------------------------------------------------------------- API
@pytest.fixture
def client(tmp_path, monkeypatch):
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient

    from g2egrid_api.app import app

    monkeypatch.setattr(cat, "DOSSIER_RESEAUX", tmp_path)
    c = TestClient(app, headers={"Host": "127.0.0.1"})
    if c.get("/api/catalogue/equipements").status_code == 403:
        pytest.skip("atelier protege par jeton dans cet environnement")
    return c


@pytest.fixture(scope="module")
def smib_gfl():
    return tables_vers_json(charger("smib_gfl"))


def _post_brut(client, route, corps):
    """Envoie le JSON tel quel, NaN compris (``json.loads`` du serveur l'accepte)."""
    return client.post(
        route,
        content=json.dumps(corps, allow_nan=True),
        headers={"Content-Type": "application/json"},
    )


@pytest.mark.parametrize("cas", list(_mal_formes()))
def test_api_verifier_mal_forme_jamais_500(client, cas):
    """La verification dit le refus (``ok`` faux, la raison), sans erreur
    interne."""
    r = _post_brut(client, "/api/equations/verifier", {"modele": _mal_formes()[cas]})
    assert r.status_code == 200, (r.status_code, r.text[:200])
    assert r.json()["ok"] is False and r.json()["message"]
    assert "erreur interne" not in r.text


def test_api_verifier_modele_mal_forme_dit_pourquoi(client):
    m = _base()
    m["etats"] = "abc"
    r = client.post("/api/equations/verifier", json={"modele": m})
    assert r.status_code == 200 and r.json()["ok"] is False
    assert "liste" in r.json()["message"]


def test_api_modifier_puis_revenir(client, smib_gfl):
    """Une equation modifiee sur le natif le fait passer dans ``T_Blocs`` ;
    le retour rend les tables d'origine. Une ligne ne se modifie pas."""
    natif = client.post(
        "/api/equations/element",
        json={"tables": smib_gfl, "table": "T_GFL2s", "index": 0},
    ).json()
    e = natif["modele"]["etats"][0]
    r = client.post(
        "/api/equations/modifier",
        json={
            "tables": smib_gfl,
            "table": "T_GFL2s",
            "index": 0,
            "variable": e["nom"],
            "expression": f"2*({e['derivee']})",
        },
    )
    assert r.status_code == 200, r.text[:300]
    d = r.json()
    assert d["tables"]["T_Blocs"][0][2] in d["tables"]["MODELES_BLOCS"]
    assert not d["tables"]["T_GFL2s"]
    r2 = client.post(
        "/api/equations/revenir",
        json={"tables": d["tables"], "table": "T_Blocs", "index": 0},
    )
    assert r2.status_code == 200, r2.text[:300]
    assert r2.json()["tables"] == smib_gfl
    r3 = client.post(
        "/api/equations/modifier",
        json={
            "tables": smib_gfl,
            "table": "T_Lines_SI",
            "index": 0,
            "variable": "i_d",
            "expression": "0",
        },
    )
    assert r3.status_code == 422 and "ne se modifie pas" in r3.json()["detail"]


def test_api_parametre_d_un_modele(client, smib_gfl):
    r = client.post(
        "/api/equations/parametre",
        json={
            "tables": smib_gfl,
            "table": "T_GFL2s",
            "index": 0,
            "nom": "Kipll",
            "valeur": 1.0,
        },
    )
    assert r.status_code == 422 and "PARAMS_PAR_BUS" in r.json()["detail"]
    n, cle = er.remplacer_par_modele(charger("smib_gfl"), ("T_GFL2s", 0))
    p0 = n.MODELES_BLOCS[cle]["parametres"]["Kipll"]
    corps = {
        "tables": tables_vers_json(n),
        "table": "T_Blocs",
        "index": 0,
        "nom": "Kipll",
        "valeur": 2 * p0,
    }
    r = client.post("/api/equations/parametre", json=corps)
    assert r.status_code == 200, r.text[:300]
    t2 = r.json()["tables"]
    cle2 = t2["T_Blocs"][0][2]
    assert t2["MODELES_BLOCS"][cle2]["parametres"]["Kipll"] == pytest.approx(2 * p0)
    r = client.post("/api/equations/parametre", json={**corps, "nom": "nexiste_pas"})
    assert r.status_code == 422
    r = _post_brut(
        client, "/api/equations/parametre", {**corps, "valeur": float("nan")}
    )
    assert r.status_code == 422


@pytest.mark.parametrize("cas", ["etats_texte", "etat_nombre", "parametres_liste"])
def test_api_bibliotheque_refuse_un_modele_mal_forme(client, cas):
    r = _post_brut(
        client, "/api/catalogue/bibliotheque", {"modele": _mal_formes()[cas]}
    )
    assert r.status_code == 422, (r.status_code, r.text[:200])
    assert "erreur interne" not in r.text


def test_bibliotheque_taille_equations_et_404(client):
    gros = _base()
    gros["nom"] = "gros"
    gros["algebriques"] = [
        {"nom": f"a{k}", "expr": "0", "description": "z" * 2000} for k in range(1500)
    ]
    r = client.post("/api/catalogue/bibliotheque", json={"modele": gros})
    assert r.status_code == 422 and "trop gros" in r.json()["detail"]
    m = _base()
    m["nom"] = "modele_eq"
    r = client.post("/api/catalogue/bibliotheque", json={"modele": m})
    assert r.status_code == 200, r.text[:200]
    assert client.get("/api/catalogue/bibliotheque/modele_eq").json()["schema"] == m
    assert client.get("/api/catalogue/bibliotheque/absent").status_code == 404
    assert client.delete("/api/catalogue/bibliotheque/absent").status_code == 404
    assert client.delete("/api/catalogue/bibliotheque/modele_eq").status_code == 200


# ------------------------------------------- le lieu de l'element, rendu
def test_retour_au_natif_rend_le_lieu_de_l_element():
    """L'interface suit l'element sans le deviner : la ligne reinseree pour
    un convertisseur, celle de ``Y_DER`` pour la charge d'un bus."""
    t = charger("smib_gfl")
    n, _cle = er.remplacer_par_modele(t, ("T_GFL2s", 0))
    retour, lieu = er.retour_au_natif(n, ("T_Blocs", 0))
    assert lieu == ("T_GFL2s", 0)
    assert tables_vers_json(retour) == tables_vers_json(t)
    w = charger("wscc9")
    n, _cle = er.remplacer_par_modele(w, "Load5")
    _retour, (table, k) = er.retour_au_natif(n, ("T_Blocs", 0))
    assert table == "Y_DER" and int(w.Y_DER[k][0]) == 5


def test_api_reponses_donnent_le_lieu(client, smib_gfl):
    corps = {"tables": smib_gfl, "table": "T_GFL2s", "index": 0}
    n, _cle = er.remplacer_par_modele(charger("smib_gfl"), ("T_GFL2s", 0))
    converti = tables_vers_json(n)
    e = client.post(
        "/api/equations/element",
        json={"tables": converti, "table": "T_Blocs", "index": 0},
    ).json()
    assert e["natif"] == "GFL2"
    natif = client.post("/api/equations/element", json=corps).json()
    assert "natif" not in natif
    r = client.post(
        "/api/equations/revenir",
        json={"tables": converti, "table": "T_Blocs", "index": 0},
    ).json()
    assert (r["table"], r["index"]) == ("T_GFL2s", 0)
    # une equation modifiee sur le natif : l'element est passe dans T_Blocs
    m = natif["modele"]["etats"][0]
    r = client.post(
        "/api/equations/modifier",
        json={**corps, "variable": m["nom"], "expression": f"2*({m['derivee']})"},
    ).json()
    assert (r["table"], r["index"]) == ("T_Blocs", 0)
    e = client.post(
        "/api/equations/element",
        json={"tables": r["tables"], "table": "T_Blocs", "index": 0},
    ).json()
    assert e["natif"] == "GFL2"


def test_api_element_modele_ecrit_a_la_main_sans_natif(client):
    """Un modele pose a la main dans ``T_Blocs`` ne remplace aucun element
    natif : ``natif`` est ``None`` (l'interface ne propose pas d'y revenir),
    et le retour est refuse avec la raison."""
    t = charger("smib_gfl")
    n, cle = er.remplacer_par_modele(t, ("T_GFL2s", 0))
    n.MODELES_BLOCS[cle].pop("origine")
    tables = tables_vers_json(n)
    corps = {"tables": tables, "table": "T_Blocs", "index": 0}
    e = client.post("/api/equations/element", json=corps).json()
    assert e["natif"] is None
    r = client.post("/api/equations/revenir", json=corps)
    assert r.status_code == 422 and "origine native" in r.json()["detail"]


# ---------------------------------------- le parametre d'un modele converti
def test_parametre_d_un_modele_converti():
    """Changer une VALEUR garde les equations et l'origine ; le spectre suit
    la valeur, les tables recues ne bougent pas, et le retour au natif marche
    encore."""
    t = charger("smib_gfl")
    n, cle = er.remplacer_par_modele(t, ("T_GFL2s", 0))
    _lf, lam0 = _spectre(n)
    k0 = n.MODELES_BLOCS[cle]["parametres"]["Kipll"]
    n2 = er.modifier_parametre(n, ("T_Blocs", 0), "Kipll", 3 * k0)
    m = n2.MODELES_BLOCS[n2.T_Blocs[0][2]]
    assert m["genre"] == "equations"
    assert m["etats"] == n.MODELES_BLOCS[cle]["etats"]
    assert m["parametres"]["Kipll"] == pytest.approx(3 * k0)
    assert m["origine"] == n.MODELES_BLOCS[cle]["origine"]
    assert n.MODELES_BLOCS[cle]["parametres"]["Kipll"] == k0, "les tables recues"
    _lf, lam2 = _spectre(n2)
    assert _ecart(lam0, lam2) > 1e-3, "tripler le gain de la PLL deplace le spectre"
    with pytest.raises(SchemaInvalide, match="pas de parametre"):
        er.modifier_parametre(n, ("T_Blocs", 0), "nexiste_pas", 1.0)
    retour = er.revenir_au_natif(n2, ("T_Blocs", 0))
    assert tables_vers_json(retour) == tables_vers_json(t)


def test_parametre_refuse_ne_change_rien():
    """Une valeur que la compilation refuse (diviseur nul) laisse les tables
    intactes."""
    t = charger("smib_gfl")
    n, cle = er.remplacer_par_modele(t, ("T_GFL2s", 0))
    avant = tables_vers_json(n)
    diviseurs = [p for p in ("L1_pu", "C_pu", "L2_pu", "Cdc_pu", "Tdc")
                 if p in n.MODELES_BLOCS[cle]["parametres"]]  # fmt: skip
    refus = 0
    for p in diviseurs:
        try:
            er.modifier_parametre(n, ("T_Blocs", 0), p, 0.0)
        except SchemaInvalide:
            refus += 1
    assert refus, f"aucun diviseur nul refuse parmi {diviseurs}"
    assert tables_vers_json(n) == avant


def test_loadflow_converge_dit_ce_que_dit_le_noyau():
    """``converge`` de l'API etait ``iterations > 0`` : c'est maintenant le
    drapeau du load flow lui-meme."""
    from g2egrid_api.analyse import loadflow

    d = loadflow(charger("wscc9"))
    assert d["converge"] is True and d["mismatch"] < 1e-8
