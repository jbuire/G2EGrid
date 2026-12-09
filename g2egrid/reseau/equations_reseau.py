"""Les EQUATIONS DYNAMIQUES du reseau, par element et en liste globale, et leur
edition (FR-052).

``dx/dt = f(x, u)`` de chaque equipement est lisible et MODIFIABLE :

* :func:`equations_reseau` : la liste globale, une ligne par equation de tous
  les elements assembles (equipements, branches, noeuds), avec ce qui se peut
  modifier et pourquoi le reste ne se peut pas ;
* :func:`modele_element` : le modele a equations
  (:mod:`g2egrid.elements.modele_json`) d'UN element ;
* :func:`modifier_equation`, :func:`ajouter_equation`,
  :func:`supprimer_equation`, :func:`modifier_parametre` : l'edition, qui
  rend de NOUVELLES tables (les tables recues ne bougent jamais, un refus non
  plus) ;
* :func:`revenir_au_natif` : l'element retrouve sa ligne d'origine (ou ses
  equations natives, s'il a ete modifie sur place).

COMMENT UN ELEMENT NATIF EST MODIFIE -- il est d'abord REMPLACE par son modele
a equations, ecrit avec SES parametres (ceux de la ligne de table et de
``PARAMS_PAR_BUS``), range dans ``MODELES_BLOCS`` sous le nom libre
``<classe>_<element>`` et pose dans ``T_Blocs`` a sa place (meme bus, meme
``Sn_VA``) ; l'equation est ensuite remplacee dans ce modele. La ligne native
est retiree de sa table ; le modele garde en ``"origine"`` ce qu'il faut pour
la lui rendre (:func:`revenir_au_natif`). Un modele partage par plusieurs
elements est d'abord duplique : seul l'element vise change.

Une CHARGE R-L de ``Y_DER`` (ou de ``T_Loads``) n'est pas une ligne a part :
elle est la consommation du bus. Elle est remplacee comme dans FR-051 : sa
puissance est declaree en generation negative au meme bus (meme injection
nette pour le load flow) avant d'y poser l'element a equations.

LES EQUIPEMENTS MODIFIES SUR PLACE -- un convertisseur raccorde a un bus
continu (``GFM3DC``, ``GFM4DC``, ``GFL2DC``, ``MMC``), un convertisseur DC/DC,
une charge continue, une reactance shunt ne passent pas dans ``T_Blocs`` : sa
ligne dit ce que ``T_Blocs`` ne sait pas dire (bus continu, mode de la station,
admittance du Y-bus). Il garde donc sa ligne, et ses equations modifiees vont
dans ``Tables.EQUATIONS_PAR_ELEMENT`` (:mod:`g2egrid.elements.surcharge`) ; ses
parametres se reglent dans ``PARAMS_PAR_ELEMENT``, comme dans sa fiche.

CE QUI NE SE MODIFIE PAS (et la raison s'affiche) : les noeuds (loi des
noeuds, capacite du bus) et les branches (deux ports : lignes,
transformateurs, cables continus), dont les equations sont celles du reseau.
Un element ouvert par un disjoncteur ou cite par ``SIMPLIFICATIONS`` n'est pas
remplace dans ``T_Blocs`` non plus : le message dit lequel.
"""

from __future__ import annotations

import copy
import math
from typing import Any

import sympy as sp

from g2egrid.elements.bus import Bus
from g2egrid.elements.modele import SchemaInvalide
from g2egrid.elements.modele_json import (
    _Imprimeur,
    ajouter_equation_modele,
    compiler_equations,
    equations_depuis_instance,
    est_modele_equations,
    lignes_modele,
    modifier_equation_modele,
    modifier_parametre_modele,
    supprimer_equation_modele,
)
from g2egrid.elements.surcharge import compiler_surcharge, est_surcharge
from g2egrid.noyau.element import Element
from g2egrid.reseau.noms import ligne_portee, noms_element
from g2egrid.reseau.tables import PARAMS_RESEAU, TABLES, Tables, assembler

__all__ = [
    "MODIFIABLES",
    "ajouter_equation",
    "equations_lisibles",
    "equations_reseau",
    "modele_element",
    "modifier_equation",
    "modifier_parametre",
    "noms_element",
    "remplacer_par_modele",
    "retour_au_natif",
    "revenir_au_natif",
    "se_modifie_en_place",
    "supprimer_equation",
]

#: les tables dont une ligne se remplace par un element a equations
MODIFIABLES = (
    "T_GFM1s",
    "T_GFM2s",
    "T_GFM3s",
    "T_GFM4s",
    "T_GFL1s",
    "T_GFL2s",
    "T_SMs",
    "T_IBs",
    "T_Loads",
    "Y_DER",
    "T_Blocs",
)
_RAISONS_TABLE = {
    "T_Lines_SI": "branche a deux ports alternatifs : equations imposees par le reseau",
    "T_Lines_pu": "branche a deux ports alternatifs : equations imposees par le reseau",
    "T_Transfos": "branche a deux ports alternatifs : equations imposees par le reseau",
}


# ------------------------------------------------------------ les noms
def _correspondance(t: Tables) -> dict[str, tuple[str, int]]:
    """Nom d'element assemble -> ``(table, indice de ligne)``. Le premier
    gagne : les tables de reseau alternatif d'abord, le continu ensuite."""
    out: dict[str, tuple[str, int]] = {}
    for table in TABLES:
        for i in range(len(getattr(t, table))):
            for nom in noms_element(t, table, i):
                out.setdefault(nom, (table, i))
    return out


def _localiser(t: Tables, element: Any) -> tuple[str, str, int]:
    """``(nom, table, indice)`` de l'element designe par son nom
    (``"GFL3"``), par ``(table, indice)`` ou par ``{"table", "index"}``."""
    if isinstance(element, dict):
        element = (element.get("table"), element.get("index"))
    if isinstance(element, (tuple, list)) and len(element) == 2:
        table, index = element
        if table not in TABLES:
            raise SchemaInvalide(
                f"table inconnue : {table!r} (tables connues : {', '.join(TABLES)})"
            )
        n = len(getattr(t, table))
        if not isinstance(index, int) or not 0 <= index < n:
            raise SchemaInvalide(
                f"{table} n'a pas de ligne d'indice {index} : "
                + (f"l'indice va de 0 a {n - 1}" if n else "la table est vide")
            )
        # la ligne d'un VSC designe son convertisseur, celle d'un condensateur
        # shunt son noeud (voir ligne_portee)
        table, index, nom_porte = ligne_portee(t, table, index)
        if nom_porte:
            return nom_porte, table, index
        noms = noms_element(t, table, index)
        if not noms:
            raise SchemaInvalide(f"{table}[{index}] : aucun element dynamique")
        nom = noms[0]
        if table == "Y_DER":
            r = t.Y_DER[index]
            if not (float(r[7]) or float(r[8])):
                nom = noms[1]  # un bus sans charge : le noeud
        return nom, table, index
    corr = _correspondance(t)
    nom = str(element)
    if nom not in corr:
        raise SchemaInvalide(f"element {nom!r} inconnu des tables")
    return (nom, *corr[nom])


# ----------------------------------------------- modeles des natifs (cache)
_CACHE: dict[Any, dict] = {}
_CACHE_MAX = 256


def _modele_natif(el: Element, surcharge: bool = False) -> dict:
    """Le modele a equations d'un element natif assemble (copie : le cache
    est partage, par classe et par valeur de parametres). ``surcharge`` : le
    modele qui surcharge ses equations en place (voir le module)."""
    cls = getattr(type(el), "_classe_native", type(el))
    if surcharge:
        # les equations d'une surcharge ne dependent que de la classe (et de
        # l'impedance virtuelle de limitation, active ou non) : les valeurs des
        # parametres, elles, sont lues sur l'element (_parametres_montres)
        cle = (cls, "surcharge", float(el.pdict.get("kRv", 0.0) or 0.0) != 0.0)
    else:
        cle = (cls, tuple(sorted((k, float(v)) for k, v in el.pdict.items())))
    if cle not in _CACHE:
        if len(_CACHE) >= _CACHE_MAX:
            _CACHE.pop(next(iter(_CACHE)))
        _CACHE[cle] = equations_depuis_instance(el, surcharge=surcharge)
    return copy.deepcopy(_CACHE[cle])


def _modele_en_equations(modele: dict) -> dict:
    """Le modele de ``MODELES_BLOCS`` (un modele a equations)."""
    if not est_modele_equations(modele):
        raise SchemaInvalide(
            f"le modele {modele.get('nom') if isinstance(modele, dict) else modele!r} "
            'n\'est pas un modele a equations ("genre": "equations")'
        )
    return modele


# --------------------------------------------------------- liste globale
def _raison(el: Element, table: str | None) -> str | None:
    """Pourquoi l'element ne se modifie pas, ``None`` s'il se modifie (dans
    ``T_Blocs`` ou sur place, voir :func:`_en_place`)."""
    if isinstance(el, Bus):
        return (
            "noeud du reseau : la loi des noeuds et la capacite du bus sont "
            "imposees par le reseau"
        )
    if not (el.ports or el.ports_dc):
        return (
            f"{type(el).__name__} n'a aucun port : un element interne du reseau "
            "(repere de reference...), dont les equations ne se modifient pas"
        )
    if len(el.ports) > 1:
        return (
            f"{type(el).__name__} a {len(el.ports)} ports alternatifs : une "
            "branche, dont les equations sont imposees par le reseau"
        )
    if len(el.ports_dc) > 1:
        return (
            f"{type(el).__name__} a {len(el.ports_dc)} ports continus : une "
            "branche continue, dont les equations sont imposees par le reseau"
        )
    if el.ports and tuple(el.ports) != ("t",):
        return f"{type(el).__name__} a un port alternatif {el.ports[0]!r} (attendu : t)"
    if table is None:
        return "element sans ligne de table : on ne sait pas ou garder ses equations"
    if table in _RAISONS_TABLE:
        return _RAISONS_TABLE[table]
    return None


def _en_place(el: Element, table: str | None) -> bool:
    """L'equipement se modifie SUR PLACE (ses equations surchargees dans
    ``EQUATIONS_PAR_ELEMENT``, sa ligne gardee) plutot qu'en passant dans
    ``T_Blocs`` : un port continu, ou une table que ``T_Blocs`` ne remplace
    pas (reactance shunt, convertisseur DC/DC, charge continue)."""
    return bool(el.ports_dc) or table not in MODIFIABLES or tuple(el.ports) != ("t",)


def _parametres_montres(modele: dict, el: Element) -> dict:
    """Le modele de surcharge avec, en ``parametres``, les valeurs ACTUELLES
    de l'element (ses parametres propres compris) : celles que le modele
    garde ne sont que montrees, l'element fait foi."""
    from g2egrid.elements.modele_json import _CACHES_SURCHARGE

    m = copy.deepcopy(modele)
    m["parametres"] = {
        k: float(v)
        for k, v in el.pdict.items()
        if k not in _CACHES_SURCHARGE
        and not k.startswith("mode_")
        and math.isfinite(float(v))
    }
    return m


def _modele_en_place(t: Tables, nom: str, el: Element) -> dict:
    """Le modele de surcharge de l'equipement : celui qu'il a deja dans
    ``EQUATIONS_PAR_ELEMENT``, ou ses equations natives ecrites comme tel."""
    stocke = t.EQUATIONS_PAR_ELEMENT.get(nom)
    if stocke is not None:
        return _parametres_montres(stocke, el)
    return _parametres_montres(_modele_natif(el, surcharge=True), el)


def _lignes_spec(cls: type, sorties_noeud: bool = False) -> list[dict]:
    """Les equations (etats, algebriques, courants de port) d'une classe,
    lues sur son modele compile. ``sorties_noeud`` : pour un NOEUD (une
    classe sans port), ses sorties aussi -- la tension qu'il donne au reseau,
    seule equation d'un noeud a resistance de causalite."""
    from types import SimpleNamespace

    spec = cls.compiled().spec
    ns = SimpleNamespace()
    for noms in (spec.states, spec.algebs, spec.inputs, spec.params):
        for n in noms:
            setattr(ns, n, sp.Symbol(n))
    f, g, h = spec.equations(ns)
    out = []
    imp = _Imprimeur()
    for n, e in zip(spec.states, f):
        out.append(
            {"genre": "etat", "variable": n, "expression": imp.doprint(sp.sympify(e))}
        )
    for n, e in zip(spec.algebs, g):
        out.append(
            {
                "genre": "algebrique",
                "variable": n,
                "expression": imp.doprint(sp.sympify(e)),
                "implicite": True,
            }
        )
    n_sorties = cls.n_port_signaux()
    if sorties_noeud and not cls.ports and not cls.ports_dc:
        n_sorties = len(spec.outputs)
    for n, e in list(zip(spec.outputs, h))[:n_sorties]:
        out.append(
            {"genre": "sortie", "variable": n, "expression": imp.doprint(sp.sympify(e))}
        )
    return out


def _lignes_fiche(cls: type) -> list[dict] | None:
    """Les equations d'une classe qui a une FICHE (les convertisseurs,
    :mod:`g2egrid.elements.fiches`), ecrites comme elle : signaux
    intermediaires nommes (``v_gd``, ``isd_ref``, ``md``...) en variables
    algebriques, chaque groupe range par sous-systeme -- les etats, puis les
    signaux, puis les sorties, comme le modele a equations d'un equipement.
    Fonctionnement libre (limitation, saturation et impedance virtuelle de
    limitation inactives). ``None`` pour une classe sans fiche."""
    from g2egrid.elements import fiches
    from g2egrid.elements.modele_json import _LIBRES_FICHE, _RENOMMES_FICHE

    if fiches.fiche_de(cls) is None or hasattr(cls, "_classe_complete"):
        return None
    r = fiches._rediger(cls)
    renom = {
        sp.Symbol(f"\u00a7{li.nom}", real=True): sp.Symbol(
            _RENOMMES_FICHE.get(li.nom, li.nom), real=True
        )
        for b in r.blocs
        for li in b.lignes
        if li.genre == "def"
    }
    libre = {sp.Symbol(n, real=True): sp.Integer(0) for n in _LIBRES_FICHE}
    imp = _Imprimeur()
    par_genre: dict[str, list[dict]] = {"etat": [], "algebrique": [], "sortie": []}
    for b in r.blocs:
        for li in b.lignes:
            e = sp.sympify(li.expr).xreplace(renom).xreplace(libre)
            genre = {"def": "algebrique", "alg": "algebrique"}.get(li.genre, li.genre)
            if genre not in par_genre:
                return None
            par_genre[genre].append(
                {
                    "genre": genre,
                    "variable": _RENOMMES_FICHE.get(li.nom, li.nom),
                    "expression": imp.doprint(e),
                }
            )
    return par_genre["etat"] + par_genre["algebrique"] + par_genre["sortie"]


def _lignes_lisibles(el: Element, sorties_noeud: bool = False) -> list[dict]:
    """Les equations a LIRE d'un element qui ne se modifie pas : celles de la
    fiche de sa classe quand elle le decrit (convertisseur sans impedance
    virtuelle de limitation active), ses equations compilees sinon."""
    cls = type(el)
    kRv = float(el.pdict.get("kRv", 0.0) or 0.0) if "kRv" in el.pdict else 0.0
    if kRv == 0.0:
        lignes = _lignes_fiche(cls)
        if lignes is not None:
            return lignes
    return _lignes_spec(cls, sorties_noeud=sorties_noeud)


def equations_reseau(tables: Tables) -> list[dict]:
    """La liste globale des equations du reseau : une ligne par equation de
    chaque element assemble (equipements, branches et noeuds compris) ::

        {"element": "GFL3", "table": "T_GFL1s", "index": 0, "bus": 3,
         "classe": "GFL1", "genre": "etat" | "algebrique" | "sortie",
         "variable": "theta_pll", "expression": "wb*(w_pll - w)",
         "modifiable": True, "modifiee": False}

    ``modifiable`` dit si la ligne se modifie (:func:`modifier_equation`) ;
    sinon ``pourquoi`` donne la raison. ``modifiee`` : l'element est deja
    remplace par un modele a equations (on montre SON modele), ou
    ses equations sont deja surchargees. ``en_place`` (present et vrai) : il
    se modifie sur place, sans passer dans ``T_Blocs``.
    Une algebrique qui n'est pas explicitee (``0 = residu``) porte
    ``implicite``. Les noeuds, branches et elements a port continu sont
    ecrits comme ils sont compiles (noms de signaux du modele), sans les
    entrees renommees des equipements. Chaque etat de ``build_state_space``
    apparait une fois, ``<element_reseau>.<variable>``. ``element`` est le nom
    a montrer : pour un element deja converti (``T_Blocs``), son nom natif
    d'origine ; ``element_reseau``, son nom dans le reseau assemble."""
    net = assembler(tables)
    corr = _correspondance(tables)
    t_blocs = {f"Blocs{int(r[0])}_{int(r[1])}": r for r in tables.T_Blocs}
    modeles_blocs: dict[str, dict] = {}
    cache_spec: dict[tuple, list[dict]] = {}
    lignes: list[dict] = []
    for el in net.all_elements:
        table, index = corr.get(el.name, (None, None))
        raison = _raison(el, table)
        en_place = raison is None and table != "T_Blocs" and _en_place(el, table)
        modifiee = el.name in t_blocs or (
            en_place and el.name in tables.EQUATIONS_PAR_ELEMENT
        )
        modele = None
        if raison is None:
            try:
                if en_place:
                    modele = _modele_en_place(tables, el.name, el)
                elif modifiee:
                    nom_m = t_blocs[el.name][2]
                    if nom_m not in modeles_blocs:
                        modeles_blocs[nom_m] = _modele_en_equations(
                            tables.MODELES_BLOCS[nom_m]
                        )
                    modele = modeles_blocs[nom_m]
                else:
                    modele = _modele_natif(el)
            except SchemaInvalide as err:
                raison = str(err)
        # Un element converti s'appelle Blocs<id>_<bus> dans le reseau
        # assemble ; la liste garde le nom NATIF d'origine (celui que
        # l'utilisateur connait) et donne le nom assemble a part.
        nom_affiche = el.name
        if el.name in t_blocs:
            ligne_b = t_blocs[el.name]
            org = (tables.MODELES_BLOCS.get(ligne_b[2]) or {}).get("origine") or {}
            if org.get("element") and org.get("id_bloc") == int(ligne_b[0]):
                nom_affiche = str(org["element"])
        base = {
            "element": nom_affiche,
            "element_reseau": el.name,
            "table": table,
            "index": index,
            "bus": int(el.buses[0])
            if getattr(el, "buses", None)
            else getattr(el, "bus", None),
            "classe": type(el).__name__,
        }
        if modele is not None:
            marque = {"modifiable": True, "modifiee": modifiee}
            if en_place:
                marque["en_place"] = True
            for ligne in lignes_modele(modele):
                lignes.append(base | ligne | marque)
            continue
        cle = (type(el), float(el.pdict.get("kRv", 0.0) or 0.0) != 0.0)
        if cle not in cache_spec:
            cache_spec[cle] = _lignes_lisibles(el)
        for ligne in cache_spec[cle]:
            lignes.append(
                base
                | ligne
                | {"modifiable": False, "modifiee": False, "pourquoi": raison}
            )
    return lignes


# --------------------------------------------------------- edition
def _element_assemble(net, nom: str) -> Element:
    for el in net.all_elements:
        if el.name == nom:
            return el
    raise SchemaInvalide(
        f"l'element {nom!r} n'existe pas dans le reseau assemble (ligne ouverte "
        "par un disjoncteur, ou sans puissance ?)"
    )


def _modele(t: Tables, nom: str, table: str, index: int, net=None):
    """``(modele, element, reseau)`` : le modele a equations de l'element
    (le natif converti, ou le modele de ``T_Blocs``) ; ``element`` et
    ``reseau`` (assemble) sont ``None`` pour un
    element deja a modele."""
    if table == "T_Blocs":
        return (
            copy.deepcopy(_modele_en_equations(t.MODELES_BLOCS[t.T_Blocs[index][2]])),
            None,
            None,
        )
    net = net or assembler(t)
    el = _element_assemble(net, nom)
    raison = _raison(el, table)
    if raison:
        raise SchemaInvalide(f"{nom} ne se modifie pas : {raison}")
    if _en_place(el, table):
        return _modele_en_place(t, nom, el), el, net
    return _modele_natif(el), el, net


def equations_lisibles(tables: Tables, element: Any) -> dict | None:
    """Les equations compilees d'un element qui ne se modifie pas, a LIRE :
    ``{"element", "classe", "lignes", "pourquoi"}`` (les lignes de
    :func:`_lignes_spec`), ou ``None`` si l'element se modifie -- son modele
    a equations est alors :func:`modele_element` -- ou n'est pas dans le
    reseau assemble."""
    nom, table, _index = _localiser(tables, element)
    if table == "T_Blocs":
        return None
    net = assembler(tables)
    el = next((e for e in net.all_elements if e.name == nom), None)
    if el is None:
        return None
    raison = _raison(el, table)
    if raison is None:
        return None
    return {
        "element": nom,
        "classe": type(el).__name__,
        "lignes": [
            ligne | {"modifiable": False, "modifiee": False, "pourquoi": raison}
            for ligne in _lignes_lisibles(el, sorties_noeud=True)
        ],
        "pourquoi": raison,
    }


def modele_element(tables: Tables, element: Any) -> dict:
    """Le modele a equations de l'element : le natif converti (avec ses
    parametres), le modele deja pose dans ``T_Blocs``, ou le modele qui
    surcharge ses equations en place (celui de
    ``EQUATIONS_PAR_ELEMENT``, ou ses equations natives ecrites comme tel).
    Leve :class:`SchemaInvalide` si l'element ne se modifie pas (la raison est
    dans le message)."""
    nom, table, index = _localiser(tables, element)
    return _modele(tables, nom, table, index)[0]


def se_modifie_en_place(tables: Tables, element: Any) -> bool:
    """L'element se modifie-t-il SUR PLACE (voir le module) ? Faux pour un
    element de ``T_Blocs``, un natif qui y passerait, ou un element qui ne se
    modifie pas."""
    nom, table, _index = _localiser(tables, element)
    if table == "T_Blocs":
        return False
    el = next((e for e in assembler(tables).all_elements if e.name == nom), None)
    return el is not None and _raison(el, table) is None and _en_place(el, table)


def _equivalents(a: dict, b: dict) -> bool:
    """Les deux modeles compilent en les memes equations (meme structure
    SymPy) : une modification qui ne change rien ne change rien. Les
    parametres d'un modele de surcharge ne sont que montres (l'element fait
    foi) : ils ne comptent pas."""
    if est_surcharge(a) or est_surcharge(b):
        if not (est_surcharge(a) and est_surcharge(b)):
            return False
        ca, cb = compiler_surcharge(a), compiler_surcharge(b)
        return (
            ca.classe is cb.classe
            and ca.f == cb.f
            and ca.g == cb.g
            and ca.h == cb.h
            and ca.sorties == cb.sorties
            and ca.etats == cb.etats
            and ca.algebriques == cb.algebriques
            and ca.departs == cb.departs
        )
    ca, cb = compiler_equations(a), compiler_equations(b)
    return (
        ca.f == cb.f
        and ca.g == cb.g
        and ca.h == cb.h
        and ca.parametres == cb.parametres
        and ca.etats == cb.etats
        and ca.algebriques == cb.algebriques
        and ca.valeurs == cb.valeurs
        and ca.departs == cb.departs
    )


def _nom_libre(t: Tables, base: str) -> str:
    nom, k = base, 1
    while nom in t.MODELES_BLOCS:
        k += 1
        nom = f"{base}_{k}"
    return nom


def _poser_natif(
    t: Tables, nom: str, table: str, index: int, el, net, modele: dict
) -> str:
    """Remplace, DANS ``t`` (une copie privee), l'element natif ``nom`` par
    ``modele`` dans ``T_Blocs`` ; rend le nom du modele."""
    raison = _raison(el, table)
    if raison is None and _en_place(el, table):
        raison = "il se modifie sur place, sa ligne ne passe pas dans T_Blocs"
    if raison:
        raise SchemaInvalide(f"{nom} ne se modifie pas : {raison}")
    if t.SIMPLIFICATIONS and nom in t.SIMPLIFICATIONS:
        raise SchemaInvalide(
            f"{nom} est cite par SIMPLIFICATIONS : retirer cette hypothese avant "
            "de remplacer l'element par un modele a equations"
        )
    row = list(getattr(t, table)[index])
    if (table, int(row[0])) in {(a, int(b)) for a, b in t.OUVERTS}:
        raise SchemaInvalide(
            f"{nom} est ouvert par un disjoncteur : le refermer d'abord"
        )
    bus = int(row[1]) if table != "Y_DER" else int(row[0])
    retraits: list[dict] = []
    remplacements: list[dict] = []
    if table == "Y_DER":
        Sn = float(t.Sb)
        nouveau = list(row)
        nouveau[5] = float(row[5]) - float(row[7])
        nouveau[6] = float(row[6]) - float(row[8])
        nouveau[7] = nouveau[8] = 0.0
        remplacements.append(
            {"table": "Y_DER", "index": index, "ligne": list(row), "posee": nouveau}
        )
        t.Y_DER[index] = tuple(nouveau)
    elif table == "T_Loads":
        Sn = float(t.Sb)
        i_bus = next((k for k, r in enumerate(t.Y_DER) if int(r[0]) == bus), None)
        if i_bus is None:
            raise SchemaInvalide(f"{nom} : le bus {bus} n'est pas dans Y_DER")
        old = list(t.Y_DER[i_bus])
        nouveau = list(old)
        nouveau[5] = float(old[5]) - float(row[2])
        nouveau[6] = float(old[6]) - float(row[3])
        remplacements.append(
            {"table": "Y_DER", "index": i_bus, "ligne": old, "posee": nouveau}
        )
        t.Y_DER[i_bus] = tuple(nouveau)
        retraits.append({"table": table, "index": index, "ligne": list(row)})
        getattr(t, table).pop(index)
    else:
        Sn = float(row[2])
        retraits.append({"table": table, "index": index, "ligne": list(row)})
        getattr(t, table).pop(index)
    if table in ("Y_DER", "T_Loads"):
        autres = [
            e.name
            for e in net.all_elements
            if e.name != nom
            and len(e.ports) == 1
            and not e.ports_dc
            and e.buses[0] == bus
            and not isinstance(e, Bus)
            and e.admittance_ybus() is None
            and getattr(e, "scheduled_injection", lambda: None)() is None
        ]
        if autres:
            raise SchemaInvalide(
                f"{nom} : le bus {bus} porte deja {', '.join(autres)}, dont "
                "l'injection n'est pas programmee ; une charge remplacee par un "
                "modele a equations prend la puissance du load flow, il lui "
                "faut un bus a elle"
            )
    rid = max((int(r[0]) for r in t.T_Blocs), default=0) + 1
    cle = _nom_libre(t, f"{type(el).__name__}_{nom}")
    modele = copy.deepcopy(modele)
    modele["nom"] = cle
    modele["origine"] = {
        "element": nom,
        "id_bloc": rid,
        "retraits": retraits,
        "remplacements": remplacements,
    }
    if modele.get("amorce"):
        # la ligne native d'origine, a portee de la lecture de l'amorce
        premiere = (retraits or remplacements)[0]
        modele["amorce"]["natif"] = {
            "table": premiere["table"],
            "ligne": list(premiere["ligne"]),
        }
    t.MODELES_BLOCS = {**t.MODELES_BLOCS, cle: modele}
    t.T_Blocs = [*t.T_Blocs, (rid, bus, cle, Sn)]
    return cle


def _remplacer_modele(t: Tables, index: int, modele: dict) -> str:
    """Dans ``t`` (copie privee) : le modele de la ligne ``T_Blocs[index]`` est
    ``modele`` (un modele partage est d'abord duplique) ; rend sa cle."""
    row = t.T_Blocs[index]
    rid, bus, cle = int(row[0]), int(row[1]), row[2]
    partage = sum(1 for r in t.T_Blocs if r[2] == cle) > 1
    modele = copy.deepcopy(modele)
    ancien = t.MODELES_BLOCS[cle]
    origine = (ancien.get("origine") if isinstance(ancien, dict) else None) or None
    if partage:
        nouvelle = _nom_libre(t, f"{cle}_Blocs{rid}_{bus}")
        if origine and origine.get("id_bloc") != rid:
            origine = None
        elif origine:
            # le proprietaire de l'origine part avec sa copie
            ancien = dict(ancien)
            ancien.pop("origine", None)
            t.MODELES_BLOCS = {**t.MODELES_BLOCS, cle: ancien}
        cle = nouvelle
        modele["nom"] = cle
        t.T_Blocs = [
            (*r[:2], cle, *r[3:]) if k == index else r for k, r in enumerate(t.T_Blocs)
        ]
    if origine:
        modele["origine"] = origine
    else:
        modele.pop("origine", None)
    t.MODELES_BLOCS = {**t.MODELES_BLOCS, cle: modele}
    return cle


def _editer(tables: Tables, element: Any, transformer) -> tuple[Tables, dict, int]:
    """Applique ``transformer(modele) -> modele`` au modele de l'element, dans
    de NOUVELLES tables ; rend ``(tables, modele, bus)``. Les tables recues ne
    changent pas, un refus non plus. Si le modele reste le meme, les tables
    sont rendues telles quelles (une copie)."""
    t = tables.copie()
    nom, table, index = _localiser(t, element)
    ligne = t.Y_DER[index] if table == "Y_DER" else getattr(t, table)[index]
    bus = int(ligne[0]) if table == "Y_DER" else int(ligne[1])
    courant, el, net = _modele(t, nom, table, index)
    nouveau = transformer(copy.deepcopy(courant))
    if _equivalents(courant, nouveau):
        return t, courant, bus
    if table == "T_Blocs":
        cle = _remplacer_modele(t, index, nouveau)
    elif est_surcharge(nouveau):
        _poser_surcharge(t, nom, nouveau)
        return t, nouveau, bus
    else:
        cle = _poser_natif(t, nom, table, index, el, net, nouveau)
    return t, t.MODELES_BLOCS[cle], bus


def _poser_surcharge(t: Tables, nom: str, modele: dict) -> None:
    """Dans ``t`` (copie privee) : les equations de l'element ``nom`` sont
    celles de ``modele`` (``EQUATIONS_PAR_ELEMENT``). Les valeurs des
    parametres ne sont pas gardees : celles de l'element font foi. La classe
    est construite ici, pour qu'un modele qui ne compile pas soit refuse
    AVANT d'etre ecrit."""
    from g2egrid.elements.surcharge import classe_surchargee

    garde = {k: copy.deepcopy(v) for k, v in modele.items() if k != "parametres"}
    try:
        classe_surchargee(garde)
    except (ValueError, TypeError, AttributeError) as err:
        raise SchemaInvalide(f"{nom} : {err}") from None
    t.EQUATIONS_PAR_ELEMENT = {**t.EQUATIONS_PAR_ELEMENT, nom: garde}


def modifier_equation(
    tables: Tables,
    element: Any,
    variable: str,
    expression: str,
    genre: str | None = None,
) -> Tables:
    """De nouvelles tables ou l'equation de ``variable`` de ``element`` est
    ``expression`` : la derivee d'un etat (``d<variable>/dt``), l'expression
    d'une variable algebrique, une sortie (``id``, ``iq``...). ``genre``
    leve l'ambiguite d'un nom a la fois etat et sortie (``theta``).

    L'expression est verifiee AVANT toute ecriture (analyseur sur, noms
    connus, compilation) : une erreur leve :class:`SchemaInvalide` et les
    tables recues ne bougent pas. Une equation inchangee ne change rien (pas de
    conversion inutile). Voir le module pour le remplacement d'un natif."""
    t, _m, _bus = _editer(
        tables,
        element,
        lambda m: modifier_equation_modele(m, variable, expression, genre),
    )
    return t


def ajouter_equation(
    tables: Tables,
    element: Any,
    genre: str,
    variable: str,
    expression: str,
    depart: float | None = None,
) -> Tables:
    """De nouvelles tables ou ``element`` a une equation de plus : un ETAT
    (``genre="etat"``, ``d<variable>/dt = expression``), une variable
    ALGEBRIQUE (``"algebrique"``, ``variable = expression``) ou implicite
    (``"implicite"``, ``0 = expression``). ``depart`` : la valeur d'ou part le
    Newton de l'initialisation pour cette variable."""
    t, _m, _bus = _editer(
        tables,
        element,
        lambda m: ajouter_equation_modele(m, genre, variable, expression, depart),
    )
    return t


def supprimer_equation(tables: Tables, element: Any, variable: str) -> Tables:
    """De nouvelles tables sans l'etat ou la variable algebrique ``variable``
    de ``element`` ; elle ne doit plus etre employee par une autre equation
    (le message dit par qui)."""
    t, _m, _bus = _editer(
        tables, element, lambda m: supprimer_equation_modele(m, variable)
    )
    return t


def modifier_parametre(tables: Tables, element: Any, nom: str, valeur: float) -> Tables:
    """De nouvelles tables ou le parametre ``nom`` du modele de ``element``
    vaut ``valeur``. ``PARAMS_PAR_BUS`` surcharge les parametres d'un element
    a equations ; un reglage de ce bus pour ``nom`` est donc retire (sinon il
    l'emporterait sur la valeur donnee). Un element modifie SUR PLACE garde ses
    parametres : la valeur va dans ``PARAMS_PAR_ELEMENT``."""
    if not math.isfinite(float(valeur)):
        raise SchemaInvalide(f"parametre {nom!r} : la valeur doit etre finie")
    if se_modifie_en_place(tables, element):
        # un element modifie sur place garde SES parametres : la valeur va
        # dans ses parametres propres, comme depuis sa fiche
        t = tables.copie()
        nom_el, _table, _index = _localiser(t, element)
        el = _element_assemble(assembler(t), nom_el)
        if nom in PARAMS_RESEAU:
            raise SchemaInvalide(
                f"parametre {nom!r} : fourni par le reseau, il ne se regle pas "
                "par element"
            )
        if nom not in el.params:
            raise SchemaInvalide(f"{nom_el} n'a pas de parametre {nom!r}")
        propres = dict(t.PARAMS_PAR_ELEMENT.get(nom_el) or {})
        propres[nom] = float(valeur)
        t.PARAMS_PAR_ELEMENT = {**t.PARAMS_PAR_ELEMENT, nom_el: propres}
        return t
    t, _m, bus = _editer(
        tables, element, lambda m: modifier_parametre_modele(m, nom, valeur)
    )
    par_bus = t.PARAMS_PAR_BUS.get(bus)
    if par_bus and nom in par_bus:
        t.PARAMS_PAR_BUS = {
            **t.PARAMS_PAR_BUS,
            bus: {k: v for k, v in par_bus.items() if k != nom},
        }
    return t


def _rendre_ligne(t: Tables, r: dict, nom: str) -> int:
    """Defait un remplacement de ligne (``Y_DER`` d'une charge). La ligne est
    retrouvee par son BUS, pas par son indice (des bus ont pu etre ajoutes ou
    retires depuis). Si elle est restee telle que le remplacement l'a posee,
    la ligne d'origine revient EXACTEMENT ; si l'utilisateur l'a retouchee
    entre-temps (consigne de tension, type du bus...), seules les puissances
    deplacees par le remplacement reviennent, et ses retouches restent."""
    liste = getattr(t, r["table"])
    gardee = list(r["ligne"])
    k = next((i for i, x in enumerate(liste) if int(x[0]) == int(gardee[0])), None)
    if k is None:
        raise SchemaInvalide(
            f"{nom} : le bus {int(gardee[0])} n'est plus dans {r['table']} ; "
            "le retour au modele natif n'est plus possible (Ctrl+Z annule les "
            "dernieres editions)"
        )
    posee = r.get("posee")
    actuelle = list(liste[k])
    if posee is None or actuelle == list(posee):
        liste[k] = tuple(gardee)
        return k
    for c in (5, 6, 7, 8):  # Pg, Qg, Pl, Ql
        actuelle[c] = float(actuelle[c]) + float(gardee[c]) - float(posee[c])
    liste[k] = tuple(actuelle)
    return k


def _reinserer(t: Tables, r: dict) -> int:
    """Rend une ligne retiree a sa table, a sa place si elle existe encore ;
    si un autre element a pris son identifiant depuis, elle en recoit un neuf."""
    liste = getattr(t, r["table"])
    ligne = list(r["ligne"])
    pris = {int(x[0]) for x in liste}
    if int(ligne[0]) in pris:
        ligne[0] = max(pris) + 1
    k = min(int(r["index"]), len(liste))
    liste.insert(k, tuple(ligne))
    return k


def remplacer_par_modele(tables: Tables, element: Any) -> tuple[Tables, str]:
    """De nouvelles tables ou l'element NATIF est remplace par son modele a
    equations, ecrit avec SES parametres. Rend ``(tables, nom du modele)``.

    C'est le meme remplacement que celui d'une equation modifiee (voir le
    module) : la puissance d'une charge passe en generation negative a son
    bus, un element ouvert ou cite par ``SIMPLIFICATIONS`` est refuse, et le
    modele garde son ``origine`` -- :func:`revenir_au_natif` rend l'element."""
    t = tables.copie()
    nom, table, index = _localiser(t, element)
    if table == "T_Blocs":
        raise SchemaInvalide(
            f"{nom} est deja decrit par un modele (T_Blocs) : ses equations se "
            "modifient directement"
        )
    net = assembler(t)
    el = _element_assemble(net, nom)
    raison = _raison(el, table)
    if raison is None and _en_place(el, table):
        port = (
            f"un port continu ({', '.join(el.ports_dc)})"
            if el.ports_dc
            else f"une ligne de {table}"
        )
        raison = (
            f"{type(el).__name__} a {port}, que T_Blocs ne sait pas porter : ses "
            "equations se modifient sur place (fiche de l'element)"
        )
    if raison:
        raise SchemaInvalide(f"{nom} ne se remplace pas : {raison}")
    cle = _poser_natif(t, nom, table, index, el, net, _modele_natif(el))
    return t, cle


def revenir_au_natif(tables: Tables, element: Any) -> Tables:
    """De nouvelles tables ou l'element, remplace par un modele a equations
    issu d'un natif, retrouve sa ligne d'origine : les
    tables sont celles d'avant le remplacement (le spectre aussi, exactement).
    Un element modifie SUR PLACE retrouve ses equations natives. Leve
    :class:`SchemaInvalide` si l'element n'a pas d'origine native (modele
    ecrit a la main, ou partage)."""
    return retour_au_natif(tables, element)[0]


def retour_au_natif(tables: Tables, element: Any) -> tuple[Tables, tuple[str, int]]:
    """:func:`revenir_au_natif`, avec le LIEU de l'element rendu :
    ``(tables, (table, indice))`` -- la ligne reinseree (``T_GFL2s``,
    ``T_Loads``...), ou celle de ``Y_DER`` pour la charge d'un bus."""
    t = tables.copie()
    nom, table, index = _localiser(t, element)
    if table != "T_Blocs":
        if nom in t.EQUATIONS_PAR_ELEMENT:
            # modifie sur place : ses equations natives reviennent
            t.EQUATIONS_PAR_ELEMENT = {
                k: v for k, v in t.EQUATIONS_PAR_ELEMENT.items() if k != nom
            }
            return t, (table, index)
        raise SchemaInvalide(f"{nom} est deja natif")
    row = t.T_Blocs[index]
    cle = row[2]
    modele = t.MODELES_BLOCS[cle]
    origine = modele.get("origine") if isinstance(modele, dict) else None
    if not origine or origine.get("id_bloc") != int(row[0]):
        raise SchemaInvalide(
            f"{nom} n'a pas d'origine native connue : il ne vient pas du "
            "remplacement d'un element de la bibliotheque"
        )
    lieu = None
    for r in origine.get("remplacements") or []:
        k = _rendre_ligne(t, r, nom)
        lieu = lieu or (r["table"], k)
    retraits = sorted(origine.get("retraits") or [], key=lambda r: r["index"])
    for r in retraits:
        k = _reinserer(t, r)
        if r is retraits[0]:
            lieu = (r["table"], k)  # la ligne de l'element prime sur celle du bus
    if lieu is None:
        raise SchemaInvalide(
            f"{nom} : l'origine native du modele est vide, rien a rendre"
        )
    t.T_Blocs = [r for k, r in enumerate(t.T_Blocs) if k != index]
    if not any(r[2] == cle for r in t.T_Blocs):
        t.MODELES_BLOCS = {k: v for k, v in t.MODELES_BLOCS.items() if k != cle}
    return t, lieu
