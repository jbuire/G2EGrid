"""Les equipements decrits en JSON : un fichier = un equipement.

* deux dossiers : ``g2egrid/equipements/`` (les equipements livres, suivis par
  git) et la bibliotheque de l'atelier ; un modele enregistre masque
  l'equipement livre du meme nom, et l'atelier ne retire que les siens ;
* un fichier depose apparait a la lecture suivante ; un fichier illisible
  (JSON casse, forme fausse, description mal formee, nom de fichier invalide)
  est liste avec son erreur ;
* les descriptions du JSON passent dans la fiche de l'equipement pose ;
* chaque equipement livre decrit tous ses noms, en francais et en anglais, se
  compile, se pose sur un reseau et s'y equilibre ; les exemples ecrits a la
  main (``source_pq``, ``source_tension``) y sont stables ;
* les EQUIPEMENTS DU PAQUET (``"genre": "equipement"`` : la classe elle-meme,
  lue par :mod:`g2egrid.elements.chargeur`) entrent au catalogue par leur
  modele a equations, calcule a la lecture ; chacun, pose sur un reseau, a le
  meme load flow (1e-10, tensions alternatives et continues) et les memes
  valeurs propres (1e-8 relatif) que sa classe posee aux memes bus avec ses
  parametres par defaut. Un equipement a port alternatif se pose au bus 2 du
  reseau d'essai de ``tests/aide_modeles.py`` (une charge y consomme ce que dit
  son ``load_flow``) ; un convertisseur (un port de chaque genre) prend la
  place d'une station de la liaison ``hvdc2t`` (un formeur celle du GFM3DC du
  bus 2, sinon celle du GFL2DC du bus 3, qui tient la tension continue) ; un
  equipement continu se pose au noeud 10 de ``hvdc2t`` ; une branche
  alternative double la ligne 1-2 du reseau d'essai (une source P-Q au bus
  2), une branche continue le cable 10-11 de ``hvdc2t``. Ces valeurs propres
  sont celles de la classe : GFMMatching, regle par defaut, est instable sur
  le petit reseau d'essai, natif comme en JSON (voir
  ``docs/guide/equipements_json.md``) ;
* chaque equipement livre a le comportement au load flow de sa famille
  (machine synchrone et bus infini : slack ; formeur : PV ; suiveur : PQ ;
  charge : sa consommation ; branche : son impedance serie).
"""

from __future__ import annotations

import inspect
import json
import pathlib

import numpy as np
import pytest

pytest.importorskip("fastapi")

from aide_modeles import ecart_spectres, reseau, sans_jauge
from g2egrid.catalogue import charger

import g2egrid.elements as E
from g2egrid.elements import chargeur, descriptions
from g2egrid.elements.modele import SchemaInvalide, compiler
from g2egrid.elements.modele_json import lire_ports
from g2egrid.elements.natifs import _ARGUMENTS_NATIFS
from g2egrid.reseau import catalogue as cat
from g2egrid.reseau.tables import assembler
from g2egrid_api.analyse import bibliotheque as be
from g2egrid_api.analyse.fiche import fiche_element

LIVRES = pathlib.Path(__file__).resolve().parents[1] / "equipements"


def _contenu(p: pathlib.Path) -> dict:
    return json.loads(p.read_text(encoding="utf-8"))


def _du_catalogue(brut: dict) -> bool:
    """Un fichier d'equipement du paquet qui entre au catalogue (pas une
    classe commune, un defaut ni un gabarit : ``"catalogue": false``)."""
    return (
        brut.get("genre") == "equipement"
        and (brut.get("classe") or {}).get("catalogue") is not False
    )


#: les equipements du paquet (leur classe) qui entrent au catalogue
NATIFS = sorted(p for p in LIVRES.glob("*.json") if _du_catalogue(_contenu(p)))
#: les classes du paquet qui n'y entrent pas (classe commune, defauts, charges
#: et redresseur sans deux consignes a caler), et les fichiers de donnees
#: (gabarit et lignes d'arbre des turbo-alternateurs)
HORS_CATALOGUE = sorted(
    p
    for p in LIVRES.glob("*.json")
    if p not in NATIFS and _contenu(p).get("genre") != "equations"
)
#: les charges natives : leur constructeur demande la consommation (P, Q)
CHARGES = {"RLLoad", "PLoad", "ILoad", "ChargeACPref"}
SN = 30e6
TOL_LF, TOL_SPECTRE = 1e-10, 1e-8


@pytest.fixture
def dossiers(monkeypatch, tmp_path):
    """Un catalogue redirige : ``reseaux/`` et ``equipements/`` dans tmp_path.
    Rend ``(equipements livres, bibliotheque de l'atelier)``."""
    reseaux = tmp_path / "reseaux"
    reseaux.mkdir()
    monkeypatch.setattr(cat, "DOSSIER_RESEAUX", reseaux)
    livres = tmp_path / "equipements"
    livres.mkdir()
    assert be.dossier_equipements() == livres
    return livres, be.dossier_bibliotheque()


def _ecrire(d: pathlib.Path, nom: str, modele) -> None:
    d.mkdir(parents=True, exist_ok=True)
    (d / f"{nom}.json").write_text(json.dumps(modele), encoding="utf-8")


def _source_pq() -> dict:
    return json.loads((LIVRES / "source_pq.json").read_text(encoding="utf-8"))


def test_le_dossier_des_equipements_livres_est_a_cote_des_reseaux():
    assert be.dossier_equipements() == cat.DOSSIER_RESEAUX.parent / "equipements"
    assert be.dossier_equipements().name == "equipements"


def test_un_fichier_depose_apparait(dossiers):
    livres, _ = dossiers
    assert be.catalogue_equipements()["modeles"] == []
    _ecrire(livres, "ma_source", _source_pq())
    (m,) = be.catalogue_equipements()["modeles"]
    assert (m["nom"], m["source"], m["genre"], m["etats"]) == (
        "ma_source",
        "livre",
        "equations",
        2,
    )
    assert m["titre"] == "Source P-Q a courant filtre" and "erreur" not in m
    # l'equipement porte le nom de son fichier, quoi qu'en dise le fichier
    assert be.bibliotheque_lire("ma_source")["schema"]["nom"] == "ma_source"


def test_un_modele_enregistre_masque_le_livre(dossiers):
    livres, _bib = dossiers
    _ecrire(livres, "src", _source_pq())
    be.bibliotheque_enregistrer(_source_pq() | {"nom": "src", "titre": "ma version"})
    (m,) = be.bibliotheque_liste()
    assert (m["source"], m["titre"]) == ("bibliotheque", "ma version")
    assert be.bibliotheque_lire("src")["schema"]["titre"] == "ma version"
    # retirer la copie de l'atelier rend l'equipement livre
    be.bibliotheque_supprimer("src")
    (m,) = be.bibliotheque_liste()
    assert m["source"] == "livre"
    # un equipement livre ne se retire pas de l'atelier, ni ne se recree
    with pytest.raises(SchemaInvalide, match="livre"):
        be.bibliotheque_supprimer("src")
    with pytest.raises(SchemaInvalide, match="existe deja"):
        be.catalogue_creer("src", "IB")
    assert (livres / "src.json").is_file()


def test_un_fichier_illisible_est_liste_avec_son_erreur(dossiers):
    livres, _ = dossiers
    livres.joinpath("casse.json").write_text(
        '{"genre": "equations", "etats": [', encoding="utf-8"
    )
    _ecrire(livres, "faux", {"genre": "equations", "etats": "pas une liste"})
    _ecrire(livres, "mal_decrit", _source_pq() | {"descriptions": {"Tf": 3}})
    livres.joinpath("nom invalide.json").write_text(
        json.dumps(_source_pq()), encoding="utf-8"
    )
    _ecrire(livres, "bon", _source_pq())
    par_nom = {m["nom"]: m for m in be.catalogue_equipements()["modeles"]}
    assert "erreur" not in par_nom["bon"] and par_nom["bon"]["genre"] == "equations"
    assert "JSON invalide, ligne 1" in par_nom["casse"]["erreur"]
    assert "etats est une liste" in par_nom["faux"]["erreur"]
    assert "descriptions.Tf" in par_nom["mal_decrit"]["erreur"]
    assert "nom de modele invalide" in par_nom["nom invalide"]["erreur"]
    assert par_nom["casse"]["genre"] is None
    with pytest.raises(SchemaInvalide, match="JSON invalide"):
        be.bibliotheque_lire("casse")


def test_les_deux_facons_d_ecrire_une_description():
    m = {
        "descriptions": {"Tf": "filtre [s]", "K": {"fr": "gain", "en": "gain (en)"}},
        "etats": [{"nom": "x", "derivee": "0", "description": "etat x"}],
        "consignes": [
            {"nom": "u", "calee": True, "description": "c", "description_en": "s"}
        ],
    }
    assert descriptions.du_modele(m) == {
        "Tf": ("filtre [s]", "filtre [s]"),
        "K": ("gain", "gain (en)"),
        "x": ("etat x", "etat x"),
        "u": ("c", "s"),
    }
    with pytest.raises(ValueError, match="descriptions est un objet"):
        descriptions.du_modele({"descriptions": ["Tf"]})


def test_les_descriptions_du_json_dans_la_fiche():
    t = reseau(_source_pq())
    t.T_Blocs = [(1, 2, "src", 30e6)]
    f = fiche_element(t, "T_Blocs", 0)
    par = {p["nom"]: p for p in f["parametres"]}
    sym = {(s["nom"], s["genre"]): s for s in f["symboles"]}
    assert par["Tf"]["description"] == "constante de temps du courant [s]"
    assert f["traductions"][par["Tf"]["description"]] == "current time constant [s]"
    assert sym[("i_d", "etat")]["description"].startswith("courant injecte, axe D")
    assert sym[("P_ref", "consigne")]["description"].startswith(
        "consigne de puissance active"
    )
    # les noms que donne le reseau gardent leurs descriptions communes
    assert sym[("vd", "entree")]["description"] and par["kS"]["description"]


def _classe(m: dict) -> str | None:
    return (m.get("amorce") or {}).get("classe")


def _hvdc2t() -> object:
    """La liaison ``hvdc2t``, ses convertisseurs a leurs reglages par defaut."""
    t = charger("hvdc2t").copie()
    t.GFM_PARAMS, t.GFL_PARAMS = {}, {}
    return t


def _forme(m: dict) -> str:
    return "+".join(pt.genre for pt in lire_ports(m))


def _pose(m: dict) -> tuple:
    """Le reseau ou se pose l'equipement ``m`` (nomme ``src`` dans
    ``T_Blocs``), et le nom de son element."""
    forme = _forme(m)
    if forme == "AC":
        # le reseau d'essai de tests/aide_modeles.py : une charge consomme au
        # bus 2 ce que dit son load_flow, un autre equipement y produit
        charge = compiler(m).comportement["type"] == "charge"
        P, Q = (0.0, 0.0) if charge else (20e6, 5e6)
        t = reseau(m, P, Q)
        t.T_Blocs = [(1, 2, "src", SN)]
        return t, "Blocs1_2"
    if forme == "AC+AC":
        # une branche double la ligne 1-2 ; une source P-Q produit au bus 2
        t = reseau(_source_pq(), 20e6, 5e6)
        t.MODELES_BLOCS["br"] = m
        t.T_Blocs = [(1, 2, "src", SN), (2, 1, "br", None, 2)]
        return t, "Blocs2_1"
    t = _hvdc2t()
    t.MODELES_BLOCS = {"src": m}
    if forme == "DC":
        t.T_Blocs = [(1, 10, "src", 20e6)]  # sur le noeud continu 10
        return t, "Blocs1_10"
    if forme == "DC+DC":
        t.T_Blocs = [(1, 10, "src", None, 11)]  # double le cable 10-11
        return t, "Blocs1_10"
    # un convertisseur prend la place d'une station (et de sa ligne T_VSCs)
    formeur = "theta" in (m.get("sorties") or {})
    bus, table = (2, "T_GFM3s") if formeur else (3, "T_GFL2s")
    setattr(t, table, [r for r in getattr(t, table) if int(r[1]) != bus])
    t.T_Blocs = [(1, bus, "src", 200e6)]
    return t, f"Blocs1_{bus}"


def _resolu(net):
    lf = net.run_loadflow()
    assert lf.converged, "le load flow ne converge pas"
    net.solve_equilibrium()
    return net, lf, np.linalg.eigvals(net.build_state_space().A)


def _modele(fichier: pathlib.Path) -> dict:
    """Le modele a equations du fichier : le sien, ou celui que le catalogue
    calcule pour un equipement du paquet."""
    m = _contenu(fichier)
    if m.get("genre") == "equipement":
        return be.bibliotheque_lire(fichier.stem)["schema"]
    return m


@pytest.mark.parametrize(
    "fichier",
    [p for p in sorted(LIVRES.glob("*.json")) if p not in HORS_CATALOGUE],
    ids=lambda p: p.stem,
)
def test_chaque_equipement_livre(fichier):
    """Il se lit sans erreur, decrit chacun de ses noms dans les deux langues,
    se compile, se pose sur un reseau et s'y equilibre ; un exemple ecrit a
    la main y est stable (un equipement du paquet a les valeurs propres de sa
    classe : :func:`test_le_json_natif_est_sa_classe`)."""
    m = _modele(fichier)
    be._verifier_modele(m)
    assert m.get("titre") and m.get("description")
    c = compiler(m)
    d = descriptions.du_modele(m)
    propres = [*c.consignes, *(m.get("parametres") or {})]
    propres += [*c.etats, *c.algebriques]
    assert not [n for n in propres if n not in d], "noms sans description"
    assert all(fr != en for fr, en in d.values()), "description sans anglais"
    t, _ = _pose(m)
    _net, _lf, lam = _resolu(assembler(t))
    if _classe(m) is None:
        assert lam.real.max() < 1e-6, lam.real.max()


@pytest.mark.parametrize("fichier", HORS_CATALOGUE, ids=lambda p: p.stem)
def test_chaque_fichier_hors_catalogue(fichier):
    """Une classe hors catalogue se construit et decrit chacun de ses noms
    dans les deux langues ; un gabarit et les lignes d'arbre se lisent (ils
    font les turbo-alternateurs multi-masses : ``tests/test_turbo_alternateur.py``)."""
    brut = _contenu(fichier)
    assert brut.get("titre") and brut.get("description")
    if brut.get("genre") == "lignes_arbre":
        from g2egrid.elements import lignes_arbre

        assert set(brut["lignes"]) == set(lignes_arbre.LIGNES_ARBRE)
        return
    spec = chargeur.json_classe(fichier.stem)
    assert spec["classe"].get("catalogue") is False
    if spec["classe"].get("gabarit"):
        return
    assert spec["classe"].get("hors_catalogue"), "hors du catalogue : pourquoi ?"
    cls = chargeur.classe_depuis_json(fichier.stem)
    noms = [*cls.params, *cls.states, *cls.algebs, *cls.svc_inputs]
    d = {n: descriptions.decrire(fichier.stem, n) for n in noms}
    assert not [n for n, v in d.items() if v is None], "noms sans description"
    assert all(fr != en for fr, en in d.values()), "description sans anglais"


@pytest.mark.parametrize("fichier", NATIFS, ids=lambda p: p.stem)
def test_le_json_natif_est_sa_classe(fichier):
    """Pose sur son reseau (:func:`_pose`), le modele a equations du
    catalogue a le load flow et les valeurs propres de sa classe : le meme
    reseau, ou l'element du modele est remplace par une instance de la
    classe, aux memes bus, a la meme puissance nominale, avec ses parametres
    par defaut (ceux du fichier)."""
    m = _modele(fichier)
    assert _classe(m) == fichier.stem
    cls = getattr(E, _classe(m))
    t, nom = _pose(m)
    net_json, lf_json, lam_json = _resolu(assembler(t))

    net = assembler(t)
    k, el = next((k, e) for k, e in enumerate(net.elements) if e.name == nom)
    kw = {}
    for n in inspect.signature(cls.__init__).parameters:
        if n in ("Sn", "Sb"):
            kw[n] = el.Sn if n == "Sn" else t.Sb
        elif n == "wb":
            kw[n] = net.wb
        elif n in ("P", "Q") and cls.__name__ in CHARGES:
            kw[n] = el.pdict[f"{n}0"]  # la consommation de son load_flow
    for n, (source, essai) in _ARGUMENTS_NATIFS.get(cls.__name__, {}).items():
        kw[n] = el.pdict.get(source, essai)
    natif = cls(el.name, *el.buses, **kw)
    assert type(el) is not cls and natif.buses == el.buses
    net.elements[k] = natif
    net_natif, lf_natif, lam_natif = _resolu(net)
    assert np.max(np.abs(lf_json.V - lf_natif.V)) < TOL_LF
    for b, v in net_json.v_dc.items():
        assert abs(v - net_natif.v_dc[b]) < TOL_LF, b
    assert ecart_spectres(sans_jauge(lam_natif), sans_jauge(lam_json)) < TOL_SPECTRE


def test_le_catalogue_propose_les_equipements_du_paquet():
    """La liste « A partir de » de l'onglet Catalogue propose exactement les
    equipements du paquet qui entrent au catalogue, sous le titre de leur
    fichier. Restent hors du catalogue les classes sans deux consignes a
    caler (charge a impedance constante, reactance shunt, redresseur a
    diodes), les defauts, qui ne sont pas des equipements, et ``Branch``, la
    classe commune des lignes et des transformateurs ; les noeuds ne sont pas
    des equipements (ecrits en Python, :mod:`g2egrid.elements.bus`)."""
    assert list(be.NATIFS_CATALOGUE) == list(be.natifs_catalogue())
    assert set(be.NATIFS_CATALOGUE) == {p.stem for p in NATIFS}
    assert all(be.NATIFS_CATALOGUE[p.stem] == _contenu(p)["titre"] for p in NATIFS)
    hors = {p.stem for p in HORS_CATALOGUE}
    for nom in ("ZLoad", "ReactanceShunt", "RedresseurDiode", "Defaut", "DefautDC"):
        assert nom in hors, nom
    assert {"Branch", "TurboAlternateur", "lignes_arbre"} <= hors
    # les convertisseurs a port continu, les equipements continus et les
    # branches (deux ports de meme genre) y sont
    for nom in ("GFM3DC", "GFL2DC", "MMC", "SourceDC", "ChargeDC_P", "BatterieDCDC"):
        assert nom in be.NATIFS_CATALOGUE, nom
    for nom in ("Line", "Transformer", "LineDC"):
        assert nom in be.NATIFS_CATALOGUE, nom


def test_les_exemples_sont_au_catalogue():
    """Sans redirection, le catalogue de l'atelier montre les equipements
    livres du depot : les exemples et les natifs."""
    noms = {
        m["nom"]: m
        for m in be.catalogue_equipements()["modeles"]
        if m.get("source") == "livre"
    }
    assert {"source_pq", "source_tension", *(p.stem for p in NATIFS)} <= set(noms)
    assert not [n for n, m in noms.items() if m.get("erreur")]
    formeurs = {n for n, m in noms.items() if m["formeur"]}
    assert {"source_tension", "SynchronousMachine", "GFM1", "IB"} <= formeurs
    assert not {"source_pq", "GFL1", "GFL2", "RLLoad", "PLoad"} & formeurs
    assert noms["GFM1"]["titre"] == be.NATIFS_CATALOGUE["GFM1"]
    # le genre de leurs ports
    assert noms["GFM1"]["ports"] == ["AC"] and noms["source_pq"]["ports"] == ["AC"]
    assert noms["GFM3DC"]["ports"] == ["AC", "DC"]
    assert noms["GFM3DC"]["modes_dc"] == ["PV", "VdcV", "Vtheta"]
    assert (
        noms["ChargeDC_P"]["ports"] == ["DC"] and noms["ChargeDC_P"]["modes_dc"] == []
    )
    assert noms["Line"]["ports"] == ["AC", "AC"]
    assert noms["LineDC"]["ports"] == ["DC", "DC"]
    # le comportement au load flow de chaque famille
    lf = {n: m["load_flow"] for n, m in noms.items()}
    assert {lf[n] for n in ("SynchronousMachine", "GroupeElectrogene", "IB")} == {
        "slack"
    }
    assert {lf[n] for n in ("GFM1", "GFM4", "GFMdVOC", "source_tension")} == {"PV"}
    assert {lf[n] for n in ("GFL1", "GFL2", "source_pq")} == {"PQ"}
    charges = ("RLLoad", "PLoad", "charge_rl", "charge_datacenter")
    assert {lf[n] for n in charges} == {"charge"}
    assert {lf[n] for n in ("Line", "Transformer", "LineDC")} == {"branche"}
    assert (lf["SourceDC"], lf["ChargeDC_R"], lf["ConvertisseurDCDC"]) == (
        "Vdc",
        "charge",
        "P",
    )
    assert lf["GFM3DC"] == "convertisseur"


def test_le_comportement_par_defaut_est_celui_du_fichier():
    """Le comportement au load flow de chaque fichier d'equipement est le
    comportement PAR DEFAUT de sa classe : l'atelier le recoit tel quel
    (``/api/defauts``, cle ``comportements``) et en fait le type du bus d'un
    equipement qu'on pose -- slack pour une machine synchrone ou un bus
    infini, PV pour un formeur, PQ pour un suiveur."""
    from g2egrid_api.analyse.reglages_defaut import defauts

    c = defauts()["comportements"]
    for nom in chargeur.classes():
        lf = chargeur.json_classe(nom).get("load_flow")
        attendu = lf.get("type") if isinstance(lf, dict) else lf
        assert c.get(nom) == attendu, nom
    assert {c[n] for n in ("SynchronousMachine", "SynchronousMachineTR", "IB")} == {
        "slack"
    }
    assert {c[n] for n in ("GFM1", "GFM2", "GFM3", "GFM4", "GFMdVOC")} == {"PV"}
    assert {c[n] for n in ("GFL1", "GFL2")} == {"PQ"}
