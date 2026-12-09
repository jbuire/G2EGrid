"""Le FORMAT JSON d'un equipement : un modele decrit par ses equations ecrites,
en texte, nom par nom. On le reconnait a ``"genre": "equations"``::

    {
      "genre": "equations",
      "nom": "GFL1_GFL3",
      "parametres": {"Kipll": 1200.0, ...},
      "consignes": [{"nom": "p_ref", "calee": true},
                    {"nom": "q_ref", "calee": true}],
      "etats": [{"nom": "theta_pll", "derivee": "wb*(w_pll - w)"}, ...],
      "algebriques": [{"nom": "w_pll", "expr": "1 + Kppll*veq + M_pll"},
                      {"nom": "z", "residu": "...", "implicite": true}, ...],
      "sorties": {"id": "...", "iq": "...", "theta": "...", "w": "..."},
      "ports": [{"type": "AC"}],
      "load_flow": "PQ"
    }

:func:`compiler_equations` le compile (:class:`~g2egrid.elements.modele.Compilation`)
et :func:`~g2egrid.elements.modele.classe_element` en fait une classe
d'element, posee dans ``T_Blocs``.

LES NOMS -- une expression s'ecrit avec les noms des etats, des variables
algebriques, des consignes, des parametres, les reserves ``wb`` et ``kS``, et
les entrees du reseau : la tension de chaque port (``vd``, ``vq``, ``V`` ;
``vdc`` ; suffixes ``_from``, ``_to`` pour deux ports), ``w`` (la vitesse du
repere) et ``theta_g``. Le texte passe par l'analyseur SUR de
:mod:`g2egrid.elements.modele` (liste blanche : arithmetique, fonctions
usuelles, aucun appel, attribut ni indice) : rien d'autre n'est jamais evalue.

LES PORTS ET LE LOAD FLOW -- voir :mod:`g2egrid.elements.raccordement` : un ou
deux ports, alternatifs ou continus, et le comportement au load flow
(``slack``, ``PV``, ``PQ``, ``charge``, ``branche``, ``convertisseur``...).

``etats`` : ``d<nom>/dt = derivee``. ``algebriques`` : ``nom = expr`` quand la
variable s'explicite ; ``0 = residu`` (``"implicite": true``) sinon, la
variable etant alors determinee par le residu. ``sorties`` : le courant
injecte a chaque port (pu base reseau), ou la puissance ``P`` et ``Q`` pour un
seul port alternatif ; ``theta`` et ``w`` facultatives font un FORMEUR. Un
etat, une algebrique ou une consigne calee peut porter un ``depart`` : la
valeur d'ou part le Newton de l'initialisation.

LES CONVERSIONS -- :func:`equations_depuis_element` et
:func:`equations_depuis_instance` ecrivent un element natif LISIBLEMENT : les
variables algebriques explicites restent des signaux NOMMES (jamais
developpees dans les derivees), les parametres gardent leur nom, une
expression a chaque etat et chaque algebrique de la classe, et le modele porte
l'``amorce`` qui fait partir l'initialisation de celle du natif.
"""

from __future__ import annotations

import copy
import math
from typing import Any

import sympy as sp
from sympy.printing.str import StrPrinter

from g2egrid.elements import raccordement
from g2egrid.elements.modele import (
    _APPELS,
    _CONSTANTES,
    PARAMS_RESERVES,
    Compilation,
    SchemaInvalide,
    _conclure,
    _expr,
    _nom_ok,
    lire_parametres,
)

__all__ = [
    "ENTREES_RESEAU",
    "LONGUEUR_MAX",
    "TYPES_PORT",
    "ajouter_equation_modele",
    "charge_native",
    "compiler_equations",
    "equations_depuis_element",
    "equations_depuis_instance",
    "est_modele_equations",
    "lignes_modele",
    "lire_ports",
    "modifier_equation_modele",
    "modifier_parametre_modele",
    "supprimer_equation_modele",
]

#: les entrees du reseau, telles qu'une expression les nomme
ENTREES_RESEAU = ("vd", "vq", "V", "w", "theta_g")
#: longueur maximale d'une expression d'un modele a equations (une derivee
#: native de GFM en fait 600)
LONGUEUR_MAX = 2000
#: ce que les expressions appellent ``vd``, ``vq``, ``w`` : le moteur les
#: nomme ``vd_t``, ``vq_t``, ``w_ref`` (et ``V`` est sqrt(vd_t^2 + vq_t^2))
_VERS_MOTEUR = {
    sp.Symbol("vd"): sp.Symbol("vd_t"),
    sp.Symbol("vq"): sp.Symbol("vq_t"),
    sp.Symbol("w"): sp.Symbol("w_ref"),
    sp.Symbol("V"): sp.sqrt(sp.Symbol("vd_t") ** 2 + sp.Symbol("vq_t") ** 2),
}
_VERS_UTILISATEUR = {"vd_t": "vd", "vq_t": "vq", "w_ref": "w"}
#: noms que le compilateur emploie pour ses propres variables
_NOMS_MOTEUR = {"vd_t", "vq_t", "w_ref"}
_SIGNAUX_SORTIE = ("id", "iq", "P", "Q", "theta", "w")
_INTERDITS = set(ENTREES_RESEAU) | set(_APPELS) | _CONSTANTES | _NOMS_MOTEUR
#: les ports et le comportement au load flow : g2egrid.elements.raccordement
TYPES_PORT = raccordement.TYPES_PORT
lire_ports = raccordement.lire_ports


def _modes_dc(modele: dict, formeur: bool, modes=None) -> tuple[str, ...]:
    """Les modes de load flow d'un convertisseur : ``modes`` (ceux de son
    ``load_flow``) ou ``modes_dc`` du modele, ceux de la classe de son amorce,
    ou, a defaut, le mode ou sa puissance alternative vient du load flow
    (``PV`` pour un formeur, ``PQ`` sinon)."""
    from g2egrid.noyau.loadflow import MODES_VSC

    if modes is None:
        modes = modele.get("modes_dc")
    if modes is None:
        from g2egrid.elements.natifs import classe_native

        natif = classe_native((modele.get("amorce") or {}).get("classe"))
        modes = getattr(natif, "modes_dc", ()) or (("PV",) if formeur else ("PQ",))
    if isinstance(modes, str) or not isinstance(modes, (list, tuple)) or not modes:
        raise SchemaInvalide("modes_dc est une liste non vide de modes")
    inconnus = [m for m in modes if m not in MODES_VSC]
    if inconnus:
        raise SchemaInvalide(
            f"modes_dc : {inconnus} inconnu(s) (attendu : {', '.join(MODES_VSC)})"
        )
    return tuple(modes)


def est_modele_equations(modele: Any) -> bool:
    """Vrai pour un modele a equations (``"genre": "equations"``)."""
    return isinstance(modele, dict) and modele.get("genre") == "equations"


# ------------------------------------------------------------- ecriture
class _Imprimeur(StrPrinter):
    """L'ecriture d'une expression SymPy que l'analyseur sur relit : les
    flottants au plus court qui redonne le meme double (``repr``), ``min`` et
    ``max`` en minuscules."""

    def _print_Float(self, expr):
        return repr(float(expr))

    def _print_Min(self, expr):
        return "min(" + ", ".join(self._print(a) for a in expr.args) + ")"

    def _print_Max(self, expr):
        return "max(" + ", ".join(self._print(a) for a in expr.args) + ")"


def _ecrire(e: sp.Expr) -> str:
    return _Imprimeur().doprint(e)


def _lisible(e: sp.Expr, renomme: dict[str, str] | None = None) -> sp.Expr:
    """``e`` sur les noms de l'utilisateur : symboles simples (sans
    hypothese), ``vd_t`` -> ``vd``..., et ``sqrt(vd^2 + vq^2)`` -> ``V``.
    ``renomme`` : la correspondance des noms du moteur vers ceux du modele
    (celle d'un seul port alternatif par defaut)."""
    renomme = _VERS_UTILISATEUR if renomme is None else renomme
    sub = {s: sp.Symbol(renomme.get(s.name, s.name)) for s in e.free_symbols}
    e = sp.sympify(e).xreplace(sub)
    # ``1.0*x`` des natifs : un flottant entier est ecrit en entier (meme valeur)
    entiers = {
        x: sp.Integer(int(x))
        for x in e.atoms(sp.Float)
        if math.isfinite(float(x)) and abs(float(x)) < 1e15 and float(x).is_integer()
    }
    if entiers:
        e = e.xreplace(entiers)
    # le module de la tension de chaque port alternatif : V, V_from...
    for suffixe in {n[2:] for n in renomme.values() if n.startswith("vd")}:
        vd, vq = sp.Symbol(f"vd{suffixe}"), sp.Symbol(f"vq{suffixe}")
        V = sp.Symbol(f"V{suffixe}")
        carre = vd**2 + vq**2
        if e.has(vd) and e.has(vq):
            e = e.replace(
                lambda x, carre=carre: (
                    x.is_Pow and x.base == carre and x.exp.is_Rational and x.exp.q == 2
                ),
                lambda x, V=V: V ** (2 * x.exp),
            )
    return e


def _texte(e: sp.Expr, renomme: dict[str, str] | None = None) -> str:
    return _ecrire(_lisible(e, renomme))


# ----------------------------------------------------------- compilation
def verifier_forme_equations(modele: Any) -> None:
    """La FORME d'un modele a equations, avant toute lecture (il vient d'un
    fichier ou d'une requete) : ``etats`` et ``algebriques`` sont des listes
    d'objets, ``consignes`` une liste de noms ou d'objets, ``sorties`` et
    ``parametres`` des objets. Leve :class:`SchemaInvalide` avec la raison."""
    if not isinstance(modele, dict):
        raise SchemaInvalide("un modele a equations est un objet {genre, etats, ...}")
    for cle in ("etats", "algebriques", "consignes"):
        v = modele.get(cle)
        if v is None:
            continue
        if not isinstance(v, list):
            raise SchemaInvalide(f"{cle} est une liste")
        for x in v:
            if cle == "consignes" and isinstance(x, str):
                continue
            if isinstance(x, dict):
                nom = x.get("nom")
                if isinstance(nom, str) and nom.strip():
                    continue
                raise SchemaInvalide(f"{cle} : une entree sans nom (recu : {x!r})")
            attendu = "{nom, ...}" if cle != "consignes" else "un nom ou {nom, calee}"
            raise SchemaInvalide(f"{cle} : chaque entree est {attendu} (recu : {x!r})")
    for cle in ("sorties", "parametres"):
        v = modele.get(cle)
        if v is not None and not isinstance(v, dict):
            raise SchemaInvalide(f"{cle} est un objet {{nom: valeur}}")
    angles = modele.get("angles")
    if angles is not None and not isinstance(angles, list):
        raise SchemaInvalide("angles est une liste de noms")
    ports = modele.get("ports")
    if ports is not None and not isinstance(ports, list):
        raise SchemaInvalide('ports est une liste [{"nom": ..., "type": "AC" ou "DC"}]')
    modes = modele.get("modes_dc")
    if modes is not None and (
        not isinstance(modes, list) or not all(isinstance(m, str) for m in modes)
    ):
        raise SchemaInvalide("modes_dc est une liste de noms de modes")


def _lire(
    valeur: Any, noms: set[str], contexte: str, vers: dict | None = None
) -> sp.Expr:
    """L'expression ``valeur`` (texte ou nombre) sur les symboles du moteur ;
    ``vers`` : la correspondance des noms des ports (``_VERS_MOTEUR`` pour un
    seul port alternatif)."""
    if isinstance(valeur, bool) or valeur is None:
        raise SchemaInvalide(f"{contexte} : expression manquante")
    if isinstance(valeur, (int, float)):
        valeur = repr(valeur)
    if not isinstance(valeur, str):
        raise SchemaInvalide(f"{contexte} : une expression est un texte ou un nombre")
    if not valeur.strip():
        raise SchemaInvalide(f"{contexte} : expression vide")
    try:
        e = _expr(valeur, noms, LONGUEUR_MAX)
    except SchemaInvalide as err:
        raise SchemaInvalide(f"{contexte} : {err}") from None
    if e.has(sp.zoo, sp.nan, sp.oo, -sp.oo):
        raise SchemaInvalide(f"{contexte} : {valeur!r} n'est pas un nombre fini")
    return e.xreplace(_VERS_MOTEUR if vers is None else vers)


def _angles(
    expressions: list[sp.Expr], variables: set[str], th_g: sp.Symbol
) -> list[str]:
    """Les variables qui portent un angle de repere : celles dont le sinus ou
    le cosinus apparait (``sin(theta - theta_g)``) -- l'initialisation les
    fait partir de l'angle de la tension du bus."""
    out: list[str] = []
    for e in expressions:
        for a in e.atoms(sp.sin, sp.cos):
            arg = a.args[0].xreplace({th_g: 0})
            if arg.could_extract_minus_sign():
                arg = -arg
            if arg.is_Symbol and arg.name in variables and arg.name not in out:
                out.append(arg.name)
    return out


def compiler_equations(modele: dict) -> Compilation:
    """Compile un modele a equations ; leve :class:`SchemaInvalide` avec la
    raison (et le nom de l'equation en cause)."""
    if not est_modele_equations(modele):
        raise SchemaInvalide('un modele a equations porte "genre": "equations"')
    if isinstance(modele.get("surcharge"), dict):
        raise SchemaInvalide(
            "ce modele surcharge les equations d'un element natif en place "
            f"({modele['surcharge'].get('classe')}) : il se range dans "
            "EQUATIONS_PAR_ELEMENT, pas dans T_Blocs"
        )
    verifier_forme_equations(modele)
    nom = str(modele.get("nom") or "equations")
    if not _nom_ok(nom):
        raise SchemaInvalide(
            f"nom de modele {nom!r} : lettres, chiffres et _ seulement"
        )
    ports = lire_ports(modele)
    ports_ac = [pt for pt in ports if pt.alternatif]
    ports_dc = [pt for pt in ports if not pt.alternatif]
    # un seul port alternatif : ses sorties peuvent aussi etre P et Q
    un_ac = len(ports) == 1 and ports[0].alternatif
    # les signaux des ports (tensions et courants) et leurs noms dans le moteur
    signaux = {n for pt in ports for n in (*pt.entrees(), *pt.sorties())}
    vers = {sp.Symbol("w"): sp.Symbol("w_ref")}
    for pt in ports:
        vers |= pt.vers_moteur()

    def nom_variable(n: Any, role: str) -> str:
        n = str(n)
        if not _nom_ok(n):
            raise SchemaInvalide(f"{role} {n!r} : nom invalide (lettres, chiffres, _)")
        if n in _INTERDITS or n in PARAMS_RESERVES or n in signaux:
            raise SchemaInvalide(
                f"{role} {n!r} : nom reserve (signaux des ports "
                f"{', '.join(sorted(signaux))}, w, theta_g, fonctions, wb, kS)"
            )
        return n

    params: dict[str, float] = {}
    for k, v in lire_parametres(modele.get("parametres")).items():
        if k in PARAMS_RESERVES:
            raise SchemaInvalide(
                f"parametre {k!r} reserve : il est fourni par le reseau "
                "(wb : pulsation de base ; kS : Sn/Sb, colonne Sn_VA de T_Blocs)"
            )
        params[nom_variable(k, "parametre")] = v
    admis_params = set(params) | set(PARAMS_RESERVES)

    consignes: list[str] = []
    noncalees_txt: dict[str, Any] = {}
    for c in modele.get("consignes") or []:
        c = {"nom": c} if isinstance(c, str) else c
        n = nom_variable(c.get("nom"), "consigne")
        calee = c.get("calee", True)
        if not isinstance(calee, bool):
            raise SchemaInvalide(f"consigne {n} : calee doit etre vrai ou faux")
        consignes.append(n)
        if not calee:
            noncalees_txt[n] = c.get("valeur", 0)

    etats: list[str] = []
    algebs: list[str] = []
    for e in modele.get("etats") or []:
        etats.append(nom_variable(e.get("nom"), "etat"))
    for a in modele.get("algebriques") or []:
        algebs.append(nom_variable(a.get("nom"), "variable algebrique"))
    tous = etats + algebs + consignes + list(params)
    doubles = sorted({n for n in tous if tous.count(n) > 1})
    if doubles:
        raise SchemaInvalide(f"nom(s) en double : {', '.join(doubles)}")

    sorties_txt = dict(modele.get("sorties") or {})
    # les courants injectes ; theta et w (un formeur) pour un port alternatif
    # qui n'est pas une branche ; P et Q a la place de id, iq pour un seul port
    admises = [n for pt in ports for n in pt.sorties()]
    if ports_ac and raccordement.forme(ports) in ("AC", "AC+DC"):
        admises += ["theta", "w"]
    if un_ac:
        admises += ["P", "Q"]
    inconnus = sorted(set(sorties_txt) - set(admises))
    if inconnus:
        raise SchemaInvalide(
            f"sortie(s) {inconnus} inconnue(s) (attendu : {', '.join(admises)})"
        )
    manquants = (
        []
        if un_ac
        else [n for pt in ports for n in pt.sorties() if n not in sorties_txt]
    )
    if manquants:
        raise SchemaInvalide(
            f"sortie(s) {', '.join(manquants)} manquante(s) : le courant injecte "
            "a chaque port"
        )
    if {"P", "Q"} <= set(sorties_txt) and not ({"id", "iq"} & set(sorties_txt)):
        for n in ("vd_mes", "vq_mes", "tau_mes"):
            if n in tous:
                raise SchemaInvalide(
                    f"{n!r} est reserve a la mesure de tension d'une sortie en puissance"
                )

    entrees = {"w", "theta_g"} | {n for pt in ports for n in pt.entrees()}
    noms = set(tous) | admis_params | entrees
    noncalees = {
        n: _lire(v, admis_params, f"consigne {n}, valeur")
        for n, v in noncalees_txt.items()
    }
    f: list[sp.Expr] = []
    g: list[sp.Expr] = []
    lignes: list[tuple[str, str, sp.Expr]] = []
    departs: dict[str, float] = {}

    def depart(entree: dict, n: str) -> None:
        if entree.get("depart") is None:
            return
        try:
            departs[n] = float(entree["depart"])
        except (TypeError, ValueError):
            raise SchemaInvalide(
                f"{n} : depart {entree['depart']!r} illisible"
            ) from None
        if not math.isfinite(departs[n]):
            raise SchemaInvalide(f"{n} : le depart doit etre fini")

    # une consigne calee peut dire d'ou partir (une reactance calee, qui
    # divise une derivee, ne part pas de zero)
    for c in modele.get("consignes") or []:
        if isinstance(c, dict) and c.get("calee", True):
            depart(c, str(c.get("nom")))
    for n, e in zip(etats, modele.get("etats") or []):
        d = _lire(e.get("derivee"), noms, f"d{n}/dt", vers)
        f.append(d)
        lignes.append(("etat", n, d))
        depart(e, n)
    for n, a in zip(algebs, modele.get("algebriques") or []):
        s = sp.Symbol(n)
        if a.get("implicite"):
            r = _lire(a.get("residu"), noms, f"0 = residu de {n}", vers)
            g.append(r)
            lignes.append(("implicite", n, r))
        else:
            if a.get("expr") is None:
                raise SchemaInvalide(
                    f"{n} : une variable algebrique porte une expression (expr) "
                    'ou un residu (residu, "implicite": true)'
                )
            r = _lire(a.get("expr"), noms, n, vers)
            g.append(s - r)
            lignes.append(("algebrique", n, r))
        depart(a, n)
    sortie = {k: _lire(v, noms, f"sortie {k}", vers) for k, v in sorties_txt.items()}
    formeur = {"theta", "w"} <= set(sortie)
    # les courants des ports, dans le moteur : ceux d'un seul port alternatif
    # restent dans ``sortie`` (id, iq ou P, Q)
    courants_ac = {}
    if not un_ac:
        courants_ac = {
            pt.moteur: (sortie.pop(f"id{pt.suffixe}"), sortie.pop(f"iq{pt.suffixe}"))
            for pt in ports_ac
        }
    courants_dc = {pt.moteur: sortie.pop(f"idc{pt.suffixe}") for pt in ports_dc}
    capacites = {
        pt.moteur: _lire(pt.capacite, admis_params, f"port {pt.nom}, capacite")
        for pt in ports_dc
        if pt.capacite is not None
    }
    comportement = raccordement.lire_load_flow(modele, ports, formeur)
    modes = ()
    if comportement["type"] == "convertisseur":
        modes = _modes_dc(modele, formeur, comportement.get("modes"))
    vd, vq = (
        sp.Symbol(f"vd_{ports_ac[0].moteur}") if ports_ac else sp.Symbol("vd_t"),
        sp.Symbol(f"vq_{ports_ac[0].moteur}") if ports_ac else sp.Symbol("vq_t"),
    )
    th_g = sp.Symbol("theta_g")
    angles = _angles(
        f
        + g
        + list(sortie.values())
        + [e for ii in courants_ac.values() for e in ii]
        + list(courants_dc.values()),
        set(etats) | set(algebs),
        th_g,
    )
    for a in modele.get("angles") or []:
        if a in etats + algebs and a not in angles:
            angles.append(a)
    return _conclure(
        modele,
        nom,
        params,
        etats,
        algebs,
        consignes,
        noncalees,
        f,
        g,
        lignes,
        sortie,
        (vd, vq),
        angles,
        departs,
        ports=tuple(pt.moteur for pt in ports_ac),
        ports_dc=tuple(pt.moteur for pt in ports_dc),
        courants_ac=courants_ac,
        courants_dc=courants_dc,
        modes_dc=modes,
        capacites_dc=capacites,
        ports_json=ports,
        comportement=comportement,
    )


# --------------------------------------------------- lecture d'un modele
def lignes_modele(modele: dict) -> list[dict]:
    """Les equations d'un modele a equations, une par ligne :
    ``{genre, variable, expression}`` (+ ``implicite`` pour ``0 = residu``).
    ``genre`` : ``etat`` (``d<variable>/dt = expression``), ``algebrique`` ou
    ``sortie``. Les deux etats de la mesure de tension d'une sortie en
    puissance, que la compilation ajoute d'elle-meme, y figurent aussi."""
    out = []
    for e in modele.get("etats") or []:
        out.append(
            {"genre": "etat", "variable": e["nom"], "expression": str(e["derivee"])}
        )
    sorties = modele.get("sorties") or {}
    if {"P", "Q"} <= set(sorties) and not ({"id", "iq"} & set(sorties)):
        for axe in ("d", "q"):
            out.append(
                {
                    "genre": "etat",
                    "variable": f"v{axe}_mes",
                    "expression": f"(v{axe} - v{axe}_mes)/tau_mes",
                    "auto": True,
                }
            )
    for a in modele.get("algebriques") or []:
        if a.get("implicite"):
            out.append(
                {
                    "genre": "algebrique",
                    "variable": a["nom"],
                    "expression": str(a.get("residu")),
                    "implicite": True,
                }
            )
        else:
            out.append(
                {
                    "genre": "algebrique",
                    "variable": a["nom"],
                    "expression": str(a.get("expr")),
                }
            )
    for k, v in sorties.items():
        out.append({"genre": "sortie", "variable": k, "expression": str(v)})
    return out


# ------------------------------------------------------ depuis un natif
def _modele_de_dae(
    nom: str,
    parametres: dict[str, float],
    consignes: list[dict],
    etats: list[tuple[str, sp.Expr]],
    algebs: list[tuple[str, sp.Expr, bool]],
    sorties: dict[str, sp.Expr],
    amorce: dict | None,
    renomme: dict[str, str] | None = None,
) -> dict:

    def t(e: sp.Expr) -> str:
        return _texte(e, renomme)

    modele: dict[str, Any] = {
        "genre": "equations",
        "nom": nom,
        "parametres": dict(parametres),
        "consignes": consignes,
        "etats": [{"nom": n, "derivee": t(e)} for n, e in etats],
        "algebriques": [
            {"nom": n, "residu": t(e), "implicite": True}
            if implicite
            else {"nom": n, "expr": t(e)}
            for n, e, implicite in algebs
        ],
        "sorties": {k: t(e) for k, e in sorties.items()},
    }
    if amorce:
        modele["amorce"] = amorce
    return modele


#: les signaux d'une fiche dont le nom est celui d'une entree du reseau :
#: renommes dans le modele (``w`` est la pulsation du REPERE en entree)
_RENOMMES_FICHE = {"w": "omega"}
#: les drapeaux et le gain que la fiche suppose nuls (fonctionnement libre)
_LIBRES_FICHE = ("mode_lim", "mode_vsat", "bloque", "kRv")


def _depuis_fiche(cls: type, pdict: dict[str, float]):
    """``(etats, algebriques, sorties)`` du modele ecrit comme la FICHE de sa
    classe (:mod:`g2egrid.elements.fiches`) : chaque signal intermediaire
    (``v_gd``, ``p_e``, ``isd_ref``, ``md``...) devient une variable
    algebrique explicite, et les equations sont rangees par sous-systeme --
    repere, mesure, synchronisation, boucles externes, boucle de courant,
    filtre, bus continu --, comme celles d'une machine synchrone. La fiche
    est verifiee egale au modele compile en fonctionnement libre
    (``tests/test_fiches.py``) ; le modele a equations decrit lui aussi le
    fonctionnement libre.

    ``None`` -- on garde alors les equations developpees -- pour une classe
    sans fiche, une variante reduite, ou un element dont l'impedance
    virtuelle de limitation est active (``kRv`` non nul : la fiche la
    suppose inactive)."""
    from g2egrid.elements import fiches

    if fiches.fiche_de(cls) is None or hasattr(cls, "_classe_complete"):
        return None
    if float(pdict.get("kRv", 0.0) or 0.0) != 0.0:
        return None
    r = fiches._rediger(cls)
    renom: dict[sp.Symbol, sp.Symbol] = {}
    for b in r.blocs:
        for li in b.lignes:
            if li.genre == "def":
                renom[sp.Symbol(f"\u00a7{li.nom}", real=True)] = sp.Symbol(
                    _RENOMMES_FICHE.get(li.nom, li.nom), real=True
                )
    libre = {sp.Symbol(n, real=True): sp.Integer(0) for n in _LIBRES_FICHE}

    def net(e):
        return sp.sympify(e).xreplace(renom).xreplace(libre)

    etats: list[tuple[str, sp.Expr]] = []
    algebs: list[tuple[str, sp.Expr, bool]] = []
    sorties: dict[str, sp.Expr] = {}
    for b in r.blocs:
        for li in b.lignes:
            if li.genre in ("def", "alg"):
                algebs.append(
                    (_RENOMMES_FICHE.get(li.nom, li.nom), net(li.expr), False)
                )
            elif li.genre == "etat":
                etats.append((li.nom, net(li.expr)))
            elif li.genre == "sortie":
                sorties[li.nom] = net(li.expr)
            else:
                return None  # une ligne que le modele a equations ne sait pas porter
    noms_alg = [n for n, _e, _i in algebs]
    if (
        sorted(n for n, _e in etats) != sorted(cls.states)
        or not set(cls.algebs) <= set(noms_alg)
        or len(set(noms_alg)) != len(noms_alg)
        or not {"id_t", "iq_t"} <= set(sorties)
    ):
        return None
    # le courant de chaque port : ``id``, ``iq`` du port alternatif, ``i_<p>``
    # d'un port continu (que seul le modele de surcharge emploie)
    out = {{"id_t": "id", "iq_t": "iq"}.get(k, k): e for k, e in sorties.items()}
    if "theta" in cls.states:
        out["theta"] = sp.Symbol("theta", real=True)
    if "omega" in noms_alg:
        out["w"] = sp.Symbol("omega", real=True)
    return etats, algebs, out


#: les parametres que le modele de SURCHARGE ne montre pas : ceux que le
#: reseau fournit (ils ne se reglent pas par element) et les drapeaux que le
#: fonctionnement libre met a zero
_CACHES_SURCHARGE = ("wb", "kS", "kVdc", "Sb", *_LIBRES_FICHE)


def equations_depuis_instance(
    el, nom: str | None = None, surcharge: bool = False
) -> dict:
    """Le modele a equations d'un element natif DEJA construit (avec SES
    parametres : ceux d'une ligne de table par exemple).

    Une variable algebrique que son equation resout (lineaire en elle : toutes
    celles de la bibliotheque) s'ecrit ``nom = expr`` ; elle reste un signal
    nomme dans les derivees. Un port alternatif ``t``, un port continu, ou un
    de chaque (un convertisseur : ``ports``, ``modes_dc``, et la capacite que
    sa ligne de table donne a son noeud continu) ; une branche ou un noeud
    est refuse.

    ``surcharge`` : le modele qui SURCHARGE les equations de l'element en place
    (:mod:`g2egrid.elements.surcharge`) -- tout equipement, port continu
    compris (sorties ``i_<p>``, entrees ``v_<p>``) ; les consignes et les
    parametres restent ceux de la classe, sans amorce."""
    from g2egrid.elements import natifs as bi

    cls = getattr(type(el), "_classe_native", type(el)) if surcharge else type(el)
    if surcharge:
        from g2egrid.elements.surcharge import surchargeable

        raison = surchargeable(cls)
        if raison:
            raise SchemaInvalide(f"{raison} : ses equations ne se surchargent pas")
    else:
        bi._controler_classe(cls)
    nom_classe = cls.__name__
    reduit = hasattr(cls, "_classe_complete")  # une variante ``reduire(...)``
    pdict = {k: float(v) for k, v in el.pdict.items()}
    wb = float(pdict.get("wb", bi._WB))
    f, g, h, sy = bi._equations(cls, pdict)
    etats, algebs = list(cls.states), list(cls.algebs)
    entrees_svc = list(cls.svc_inputs)
    parametres = {
        k: v for k, v in pdict.items() if k not in PARAMS_RESERVES and math.isfinite(v)
    }
    if surcharge:
        parametres = {
            k: v
            for k, v in pdict.items()
            if k not in _CACHES_SURCHARGE
            and not k.startswith("mode_")
            and math.isfinite(v)
        }
        consignes = [{"nom": n} for n in entrees_svc]
        recales = {}
    else:
        calees, fixes = bi.consignes_natives(nom_classe, entrees_svc, reduit)
        recales = bi._sonder_recales(el, wb)
        consignes = []
        for n in entrees_svc:
            if n in calees:
                consignes.append({"nom": n, "calee": True})
            else:
                valeur, recalee = fixes.get(n, (0.0, False))
                consignes.append({"nom": n, "calee": False, "valeur": valeur})
                if recalee:
                    recales[n] = valeur

    n_port = cls.n_port_signaux()
    branche = not surcharge and (len(cls.ports) == 2 or len(cls.ports_dc) == 2)
    if branche:
        # une branche : ses ports f et t deviennent from et to
        cles = (
            ("id_from", "iq_from", "id_to", "iq_to")
            if cls.ports
            else ("idc_from", "idc_to")
        )
        sorties = dict(zip(cles, h[:n_port]))
    elif surcharge or cls.ports_dc:
        from g2egrid.elements.surcharge import sorties_de_port

        sorties = dict(zip(sorties_de_port(cls), h[:n_port]))
    else:
        sorties = {"id": h[0], "iq": h[1]}
    svc = list(cls.svc_outputs)
    angle = next((k for k, s in enumerate(svc) if s in bi._SERVICE_ANGLE), None)
    vitesse = next((k for k, s in enumerate(svc) if s in bi._SERVICE_VITESSE), None)
    if angle is not None and vitesse is not None:
        sorties["theta"] = h[n_port + angle]
        sorties["w"] = h[n_port + vitesse]

    structure = _depuis_fiche(cls, pdict)
    if structure is not None:
        # les equations comme on les dessine : signaux nommes, sous-systemes
        etats_eq, lignes_alg, sorties_fiche = structure
        sorties = {k: sorties_fiche.get(k, v) for k, v in sorties.items()}
    else:
        etats_eq = list(zip(etats, f))
        appariement = bi._apparier(g, [sy[a] for a in algebs])
        lignes_alg = []
        for k, a in enumerate(algebs):
            eq = g[appariement[k]]
            sol = bi._resoudre(eq, sy[a])
            lignes_alg.append((a, eq if sol is None else sol, sol is None))

    amorce = None
    if not reduit and not surcharge:
        amorce = {
            "classe": nom_classe,
            "correspondance": {n: n for n in (*etats, *algebs, *entrees_svc)},
            "recales": {
                k: v for k, v in recales.items() if k in parametres or k in entrees_svc
            },
        }
    # un port continu : les noms du modele (vdc, idc ; vd_from... idc_to d'un
    # convertisseur), pas ceux du moteur ; la surcharge garde les siens
    renomme = None
    if branche:
        renomme = (
            {"vd_f": "vd_from", "vq_f": "vq_from", "vd_t": "vd_to", "vq_t": "vq_to"}
            if cls.ports
            else {"v_f": "vdc_from", "v_t": "vdc_to"}
        ) | {"w_ref": "w"}
    elif cls.ports_dc and not surcharge:
        renomme, sorties = _noms_ports(cls, sorties)
    modele = _modele_de_dae(
        bi._identifiant(nom) if nom else bi._identifiant(nom_classe),
        parametres,
        consignes,
        etats_eq,
        lignes_alg,
        sorties,
        amorce,
        renomme,
    )
    if surcharge:
        modele["surcharge"] = {"classe": nom_classe}
    elif branche:
        genre = "AC" if cls.ports else "DC"
        modele["ports"] = [{"nom": "from", "type": genre}, {"nom": "to", "type": genre}]
        lf = {"type": "branche", "R": "R"}
        if cls.ports:
            lf |= {"X": "X", "n": "n" if "n" in modele["parametres"] else 1}
        modele["load_flow"] = lf
    elif cls.ports_dc:
        _ports_natifs(modele, cls)
    else:
        _load_flow_natif(modele, cls)
    try:
        _valider(modele)
    except SchemaInvalide as err:
        raise SchemaInvalide(f"{nom_classe} : {err}") from None
    return modele


#: la consommation de depart d'une charge construite sans reseau
#: (``natifs._pq``), par cle de son ``load_flow``
_CONSOMMATION_ESSAI = {"P": 0.5, "Q": 0.2}


def _load_flow_fichier(nom: str | None):
    """Le ``load_flow`` que le fichier de l'equipement ``nom`` declare
    (``g2egrid/equipements/<nom>.json``) ; ``None`` pour une classe qui n'a pas
    de fichier a elle (un noeud, une machine a ligne d'arbre depliee d'un
    gabarit)."""
    from g2egrid.elements import chargeur

    if not nom:
        return None
    try:
        return chargeur.json_classe(str(nom)).get("load_flow")
    except chargeur.EquipementInvalide:
        return None


def _load_flow_natif(modele: dict, cls: type) -> None:
    """Le ``load_flow`` d'un modele ecrit depuis une classe a un port
    alternatif : celui de son fichier quand c'est le comportement d'une
    famille (:data:`g2egrid.elements.raccordement.PRESETS` : machine synchrone
    ou bus infini ``slack``, formeur ``PV``, suiveur ``PQ``). Une charge garde
    le defaut : elle prend la puissance que le load flow donne a son bus,
    comme la ligne native qu'elle remplace (FR-051) ; :func:`charge_native`
    en fait une charge qui porte sa consommation, la forme du catalogue."""
    lf = _load_flow_fichier(cls.__name__)
    if isinstance(lf, str) and lf in raccordement.PRESETS.values():
        modele["load_flow"] = lf


def charge_native(modele: dict) -> dict:
    """Le modele a equations d'une CHARGE -- son amorce est une classe dont
    le fichier declare ``"load_flow": {"type": "charge", "P": ..., "Q": ...}``
    (``RLLoad``, ``PLoad``, ``ILoad``, ``ChargeACPref``) -- devenu une charge
    qui porte sa consommation : comportement au load flow ``charge`` sur ses
    parametres ``P0``, ``Q0`` (pu de la base du reseau), ajoutes s'il ne les
    a pas (``RLLoad``, dont R et X sont recales au load flow). C'est la forme
    des equipements du catalogue : poses sur un bus, ils y consomment ``P0``,
    ``Q0``. Un autre modele est rendu tel quel."""
    lf = _load_flow_fichier((modele.get("amorce") or {}).get("classe"))
    if not (isinstance(lf, dict) and lf.get("type") == "charge"):
        return modele
    out = copy.deepcopy(modele)
    params = dict(out.get("parametres") or {})
    for cle, essai in _CONSOMMATION_ESSAI.items():
        if isinstance(lf.get(cle), str):
            params.setdefault(lf[cle], essai)
    out["parametres"] = params
    out["load_flow"] = dict(lf)
    return out


#: la capacite qu'un convertisseur a port continu donne a son noeud quand sa
#: classe ne la porte pas en parametre (``g2egrid.reseau.tables.CDC_DEFAUT``)
_CDC_NATIFS = {"GFM3DC": "T_GFM3s", "GFM4DC": "T_GFM4s"}


def _noms_ports(cls: type, sorties: dict) -> tuple[dict[str, str], dict]:
    """``(renomme, sorties)`` d'une classe a port continu : du moteur vers les
    noms du modele. Un port continu seul : ``v_<p>`` -> ``vdc``, ``i_<p>`` ->
    ``idc`` ; un convertisseur : port alternatif ``from`` (``vd_from``,
    ``id_from``...), port continu ``to`` (``vdc_to``, ``idc_to``)."""
    p = cls.ports_dc[0]
    if cls.ports:
        renomme = {"vd_t": "vd_from", "vq_t": "vq_from", f"v_{p}": "vdc_to"}
        cles = {"id": "id_from", "iq": "iq_from", f"i_{p}": "idc_to"}
    else:
        renomme = {f"v_{p}": "vdc"}
        cles = {f"i_{p}": "idc"}
    renomme["w_ref"] = "w"
    return renomme, {cles.get(k, k): v for k, v in sorties.items()}


def _ports_natifs(modele: dict, cls: type) -> None:
    """Les ``ports`` d'un modele ecrit depuis une classe a port continu, son
    ``load_flow`` (les modes d'un convertisseur), et la capacite que la classe
    donne a son noeud continu : son parametre ``Cdc_pu``, ou celle de sa table
    (``CDC_DEFAUT``), devenue un parametre du modele."""
    params = modele["parametres"]
    if not cls.ports:
        modele["ports"] = [{"type": "DC"}]
        # tenir la tension du noeud (Vdc), y injecter une puissance (P) ou la
        # consommer (charge) : ce que dit le fichier de l'equipement
        lf = _load_flow_fichier(cls.__name__)
        if isinstance(lf, str):
            modele["load_flow"] = lf
        return
    if "Cdc_pu" not in params and cls.__name__ in _CDC_NATIFS:
        from g2egrid.reseau.tables import CDC_DEFAUT

        params["Cdc_pu"] = float(CDC_DEFAUT[_CDC_NATIFS[cls.__name__]])
    continu = {"nom": "to", "type": "DC"}
    if "Cdc_pu" in params:
        continu["capacite"] = "Cdc_pu"
    modele["ports"] = [{"nom": "from", "type": "AC"}, continu]
    modele["load_flow"] = {"type": "convertisseur", "modes": list(cls.modes_dc)}


def equations_depuis_element(
    classe_ou_nom: Any,
    parametres: dict[str, float] | None = None,
    f0: float = 50.0,
    nom: str | None = None,
) -> dict:
    """Le modele a equations d'une classe NATIVE (``"GFL1"`` ou la classe),
    ``parametres`` donnes (les defauts sinon) ; ``f0`` : la frequence du
    reseau (Hz) pour les reglages automatiques du constructeur. Voir
    :func:`equations_depuis_instance`."""
    from g2egrid.elements.natifs import instance_native

    return equations_depuis_instance(
        instance_native(classe_ou_nom, parametres, f0), nom=nom
    )


# ------------------------------------------------------ modifications
def _valider(modele: dict):
    """Compile le modele pour le verifier : un modele de ``T_Blocs``
    (:func:`compiler_equations`) ou un modele de SURCHARGE, qui se lit avec
    les noms de sa classe native (:mod:`g2egrid.elements.surcharge`)."""
    if isinstance(modele, dict) and isinstance(modele.get("surcharge"), dict):
        from g2egrid.elements.surcharge import compiler_surcharge

        return compiler_surcharge(modele)
    return compiler_equations(modele)


def _copie(modele: dict) -> dict:
    if not est_modele_equations(modele):
        raise SchemaInvalide('un modele a equations porte "genre": "equations"')
    return copy.deepcopy(modele)


def _trouver(modele: dict, variable: str, genre: str | None = None):
    """``(liste, entree, cle_expression, genre)`` de l'equation ``variable`` :
    etats, algebriques, puis sorties (``genre`` leve l'ambiguite d'un nom
    comme ``theta``, a la fois etat et sortie)."""
    cherches = (genre,) if genre else ("etat", "algebrique", "sortie")
    for g in cherches:
        if g == "etat":
            for e in modele.get("etats") or []:
                if e["nom"] == variable:
                    return e, "derivee", "etat"
        elif g == "algebrique":
            for a in modele.get("algebriques") or []:
                if a["nom"] == variable:
                    return a, ("residu" if a.get("implicite") else "expr"), g
        elif g == "sortie":
            if variable in (modele.get("sorties") or {}):
                return modele["sorties"], variable, g
        else:
            raise SchemaInvalide(
                f"genre {g!r} : 'etat', 'algebrique' ou 'sortie' attendu"
            )
    raise SchemaInvalide(
        f"le modele {modele.get('nom')!r} n'a pas d'equation pour {variable!r}"
    )


def modifier_equation_modele(
    modele: dict, variable: str, expression: str, genre: str | None = None
) -> dict:
    """Une COPIE du modele ou l'equation de ``variable`` est ``expression``
    (la derivee d'un etat, l'expression d'une algebrique, une sortie). Le
    modele modifie est compile avant d'etre rendu : un nom inconnu, une
    syntaxe refusee, une boucle... leve :class:`SchemaInvalide`."""
    m = _copie(modele)
    entree, cle, _g = _trouver(m, variable, genre)
    entree[cle] = expression
    _valider(m)
    return m


def ajouter_equation_modele(
    modele: dict,
    genre: str,
    variable: str,
    expression: str,
    depart: float | None = None,
) -> dict:
    """Une COPIE du modele avec une equation de plus : ``genre`` ``"etat"``
    (``d<variable>/dt = expression``), ``"algebrique"`` (``variable =
    expression``) ou ``"implicite"`` (``0 = expression``, ``variable`` en
    etant l'inconnue). ``depart`` : la valeur d'ou part le Newton de
    l'initialisation pour cette variable (0 sinon)."""
    m = _copie(modele)
    if genre not in ("etat", "algebrique", "implicite"):
        raise SchemaInvalide(
            f"genre {genre!r} : 'etat', 'algebrique' ou 'implicite' attendu"
        )
    if not isinstance(variable, str) or not _nom_ok(variable):
        raise SchemaInvalide(f"nom de variable {variable!r} invalide")
    pris = {e["nom"] for e in m.get("etats") or []}
    pris |= {a["nom"] for a in m.get("algebriques") or []}
    pris |= {c["nom"] if isinstance(c, dict) else c for c in m.get("consignes") or []}
    pris |= set(m.get("parametres") or {})
    if variable in pris:
        raise SchemaInvalide(f"le nom {variable!r} est deja pris dans le modele")
    if genre == "etat":
        entree: dict[str, Any] = {"nom": variable, "derivee": expression}
        m.setdefault("etats", []).append(entree)
    elif genre == "algebrique":
        entree = {"nom": variable, "expr": expression}
        m.setdefault("algebriques", []).append(entree)
    else:
        entree = {"nom": variable, "residu": expression, "implicite": True}
        m.setdefault("algebriques", []).append(entree)
    if depart is not None:
        entree["depart"] = float(depart)
    _valider(m)
    return m


def _references(modele: dict, variable: str) -> list[str]:
    """Les equations du modele qui emploient ``variable``."""
    import re

    motif = re.compile(rf"(?<![A-Za-z0-9_]){re.escape(variable)}(?![A-Za-z0-9_])")
    out = []
    for ligne in lignes_modele(modele):
        if ligne["variable"] == variable and ligne["genre"] != "sortie":
            continue
        if motif.search(ligne["expression"]):
            out.append(f"{ligne['genre']} {ligne['variable']}")
    return out


def supprimer_equation_modele(modele: dict, variable: str) -> dict:
    """Une COPIE du modele sans l'equation de l'etat ou de la variable
    algebrique ``variable``, qui ne doit plus etre employee ailleurs (sinon
    :class:`SchemaInvalide` dit par qui). Un etat natif d'une sortie ne se
    retire pas : modifier l'equation qui l'emploie d'abord."""
    m = _copie(modele)
    for cle in ("etats", "algebriques"):
        liste = m.get(cle) or []
        for k, e in enumerate(liste):
            if e["nom"] == variable:
                m[cle] = liste[:k] + liste[k + 1 :]
                emplois = _references(m, variable)
                if emplois:
                    raise SchemaInvalide(
                        f"{variable!r} est encore employe par : "
                        f"{', '.join(emplois)} (modifier d'abord ces equations)"
                    )
                _valider(m)
                return m
    raise SchemaInvalide(
        f"le modele {modele.get('nom')!r} n'a ni etat ni variable algebrique "
        f"{variable!r}"
    )


def modifier_parametre_modele(modele: dict, nom: str, valeur: float) -> dict:
    """Une COPIE du modele ou le parametre ``nom`` vaut ``valeur``."""
    m = _copie(modele)
    if nom not in (m.get("parametres") or {}):
        raise SchemaInvalide(f"le modele {m.get('nom')!r} n'a pas de parametre {nom!r}")
    try:
        m["parametres"][nom] = float(valeur)
    except (TypeError, ValueError):
        raise SchemaInvalide(
            f"parametre {nom!r} : {valeur!r} n'est pas un nombre"
        ) from None
    _valider(m)
    return m
