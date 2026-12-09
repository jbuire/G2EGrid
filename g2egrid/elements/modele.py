"""Le MOTEUR des equipements decrits en JSON : d'un modele a equations a une
classe d'element du reseau.

Un equipement est un fichier JSON (``g2egrid/equipements/``, voir
``docs/guide/equipements_json.md``) : ses parametres, ses consignes, ses etats
et leurs derivees, ses variables algebriques, le courant qu'il injecte a
chacun de ses ports, son comportement au load flow. :func:`compiler` le lit
(:mod:`g2egrid.elements.modele_json`) et rend une :class:`Compilation` -- les
equations symboliques sur les noms du moteur -- ; :func:`classe_element` en
fait une classe :class:`~g2egrid.noyau.element.Element`, mise en cache par
empreinte : deux elements du meme modele partagent la meme compilation.

LES EXPRESSIONS sont du texte lu par un analyseur SUR (:func:`_expr`) :
arithmetique et fonctions usuelles, noms connus seulement, exposants bornes ;
rien d'autre n'est jamais evalue.

PARAMETRES RESERVES -- ``wb`` (pulsation de base du reseau, rad/s) et ``kS``
(``Sn/Sb``, rapport de la puissance de l'element a la base du reseau) sont
fournis par l'assembleur : ``wb`` depuis la frequence du reseau, ``kS`` depuis
la colonne ``Sn_VA`` de ``T_Blocs``. Un modele s'en sert sans les declarer.

INITIALISATION -- un Newton amorti sur ``f = 0``, ``g = 0`` et, pour un port
alternatif qui tient une puissance, ``i = i_lf`` : ses deux consignes CALEES
sont les reglages qui lui font produire (ou consommer) ce que le load flow lui
donne. Les angles de repere partent de celui de la tension du bus, ce qui
place une PLL sur la bonne branche.
"""

from __future__ import annotations

import ast
import hashlib
import json
import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import sympy as sp
from sympy.parsing.sympy_parser import (
    convert_xor,
    parse_expr,
    standard_transformations,
)

from g2egrid.noyau.element import Element, InitContext

__all__ = [
    "PARAMS_RESERVES",
    "Compilation",
    "SchemaInvalide",
    "classe_element",
    "compiler",
    "lire_parametres",
]


class SchemaInvalide(ValueError):
    """Un modele qu'on ne sait pas compiler, avec la raison."""


#: les sorties de SERVICE d'un element decrit en JSON, et le nom que le moteur
#: leur connait : un element qui ecrit son angle et sa vitesse peut porter le
#: repere du reseau (bus slack) et compte parmi les formeurs (centre d'inertie)
SORTIES_SERVICE = {"theta": "theta_out", "w": "w"}
#: ordre maximal d'une ``fonction_transfert``
ORDRE_MAX = 20
#: parametres fournis par l'assembleur (valeur par defaut hors reseau)
PARAMS_RESERVES: dict[str, float] = {"wb": 2 * math.pi * 50.0, "kS": 1.0}
#: constante de temps par defaut du filtre de mesure de tension d'une sortie
#: en puissance (parametre ``tau_mes`` du modele), en s
TAU_MESURE = 2e-3
#: fonctions admises dans les expressions
_FONCTIONS = {
    "sin": sp.sin,
    "cos": sp.cos,
    "tan": sp.tan,
    "exp": sp.exp,
    "log": sp.log,
    "sqrt": sp.sqrt,
    "atan2": sp.atan2,
    "tanh": sp.tanh,
    "Abs": sp.Abs,
    "pi": sp.pi,
}


_GLOBALS = {
    "Symbol": sp.Symbol,
    "Integer": sp.Integer,
    "Float": sp.Float,
    "Rational": sp.Rational,
} | _FONCTIONS
_TRANSFORMATIONS = standard_transformations + (convert_xor,)


#: fonctions appelables dans une expression, par leur nom d'ecriture ; les
#: noms ``abs``, ``min`` et ``max`` (minuscules) s'ajoutent a :data:`_FONCTIONS`
_APPELS = {**_FONCTIONS, "abs": sp.Abs, "min": sp.Min, "max": sp.Max}
_CONSTANTES = {"pi"}
#: longueur maximale d'une expression, et profondeur de son arbre
_EXPR_MAX = 1000
_PROFONDEUR_MAX = 40
#: plus grand exposant constant admis (``x**1000000`` ou ``9**9**9`` figeraient
#: SymPy a calculer un entier gigantesque)
_EXPOSANT_MAX = 64.0
_OPERATEURS = (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow, ast.USub, ast.UAdd)


def _valeur_constante(n: ast.AST) -> float | None:
    """La valeur d'un sous-arbre sans symbole (en flottant, jamais en entier
    exact), ou ``None`` s'il en contient un."""
    if isinstance(n, ast.Constant):
        return float(n.value)
    if isinstance(n, ast.UnaryOp):
        v = _valeur_constante(n.operand)
        return None if v is None else (-v if isinstance(n.op, ast.USub) else v)
    if isinstance(n, ast.BinOp):
        a, b = _valeur_constante(n.left), _valeur_constante(n.right)
        if a is None or b is None:
            return None
        try:
            if isinstance(n.op, ast.Add):
                return a + b
            if isinstance(n.op, ast.Sub):
                return a - b
            if isinstance(n.op, ast.Mult):
                return a * b
            if isinstance(n.op, ast.Div):
                return a / b
            return float(a**b) if abs(b) <= _EXPOSANT_MAX else float("inf")
        except (ArithmeticError, ValueError):
            return float("inf")
    return None


def _verifier_expression(
    texte: str, noms: set[str], longueur_max: int = _EXPR_MAX
) -> None:
    """Refuse toute expression qui ne soit pas de l'ARITHMETIQUE sur des noms.

    ``parse_expr`` de SymPy ``eval`` le texte : ``__import__('os').system(..)``
    s'executait. On lit donc d'abord le texte avec :mod:`ast` (qui n'execute
    rien), et on n'admet que des nombres, les noms de ``noms`` et les
    constantes de :data:`_CONSTANTES`, ``+ - * / **`` et l'appel direct des
    fonctions de :data:`_APPELS`. Attributs, indices, lambdas, comprehensions,
    chaines, mots-cles d'appel : tout le reste est refuse avec la raison.
    """
    if len(texte) > longueur_max:
        raise SchemaInvalide(f"expression trop longue ({len(texte)} > {longueur_max})")
    try:
        arbre = ast.parse(texte.strip(), mode="eval")
    except (SyntaxError, ValueError, RecursionError, MemoryError) as err:
        raise SchemaInvalide(f"{texte!r} illisible") from err

    def visiter(n: ast.AST, profondeur: int) -> None:
        if profondeur > _PROFONDEUR_MAX:
            raise SchemaInvalide(f"{texte!r} trop imbriquee")
        profondeur += 1
        if isinstance(n, ast.Expression):
            visiter(n.body, profondeur)
        elif isinstance(n, ast.Constant):
            if isinstance(n.value, bool) or not isinstance(n.value, (int, float)):
                raise SchemaInvalide(f"{texte!r} : seuls les nombres sont admis")
            if isinstance(n.value, int) and abs(n.value) > 10**18:
                raise SchemaInvalide(f"{texte!r} : entier trop grand")
            if isinstance(n.value, float) and not math.isfinite(n.value):
                # 1e999 se lit comme l'infini
                raise SchemaInvalide(f"{texte!r} : nombre hors de portee")
        elif isinstance(n, ast.Name):
            if n.id not in noms and n.id not in _CONSTANTES:
                raise SchemaInvalide(f"{texte!r} emploie {[n.id]}, inconnus")
        elif isinstance(n, ast.UnaryOp) and isinstance(n.op, _OPERATEURS):
            visiter(n.operand, profondeur)
        elif isinstance(n, ast.BinOp) and isinstance(n.op, _OPERATEURS):
            if isinstance(n.op, ast.Pow):
                e = _valeur_constante(n.right)
                if e is not None and abs(e) > _EXPOSANT_MAX:
                    raise SchemaInvalide(
                        f"{texte!r} : exposant constant {e:g} trop grand "
                        f"(au plus {_EXPOSANT_MAX:g})"
                    )
            visiter(n.left, profondeur)
            visiter(n.right, profondeur)
        elif isinstance(n, ast.Call):
            if not isinstance(n.func, ast.Name) or n.func.id not in _APPELS:
                raise SchemaInvalide(
                    f"{texte!r} : appel refuse, les fonctions admises sont "
                    f"{sorted(_APPELS)}"
                )
            if n.keywords or any(isinstance(a, ast.Starred) for a in n.args):
                raise SchemaInvalide(f"{texte!r} : arguments nommes ou etoiles refuses")
            for a in n.args:
                visiter(a, profondeur)
        else:
            raise SchemaInvalide(
                f"{texte!r} : {type(n).__name__} refuse (arithmetique sur les "
                "noms du schema seulement : + - * / ** et fonctions usuelles)"
            )

    visiter(arbre, 0)


def _expr(texte: str, noms: set[str], longueur_max: int = _EXPR_MAX) -> sp.Expr:
    """``texte`` lu en expression sympy : les identifiants qui ne sont pas des
    fonctions de :data:`_FONCTIONS` deviennent des SYMBOLES (et jamais une
    fonction homonyme de sympy, comme ``beta`` ou ``gamma``) ; ceux qui ne
    sont pas dans ``noms`` font lever :class:`SchemaInvalide`.

    Le texte est d'abord verifie par :func:`_verifier_expression` : SymPy ne
    voit jamais autre chose que de l'arithmetique sur des noms connus."""
    _verifier_expression(
        texte.replace("^", "**"), noms, longueur_max
    )  # ``convert_xor``
    try:
        e = parse_expr(
            texte,
            local_dict={n: sp.Symbol(n) for n in noms},
            global_dict=_GLOBALS | _APPELS,
            transformations=_TRANSFORMATIONS,
        )
    except (sp.SympifyError, SyntaxError, TypeError, NameError) as err:
        raise SchemaInvalide(f"{texte!r} illisible") from err
    libres = {str(x) for x in e.free_symbols} - noms
    if libres:
        raise SchemaInvalide(f"{texte!r} emploie {sorted(libres)}, inconnus")
    return e


def _nom_ok(nom: str) -> bool:
    return nom.isidentifier() and not nom.startswith("_")


@dataclass
class Compilation:
    """Le modele compile : noms des variables et equations symboliques.

    Les equations sont ecrites sur des SYMBOLES de meme nom que les variables
    de l'element ; :meth:`equations` les reecrit sur l'espace de noms du
    moteur (``s``), et :meth:`latex` les rend lisibles."""

    nom: str
    parametres: dict[str, float]
    etats: list[str]
    algebriques: list[str]
    consignes: list[str]
    #: d(etat)/dt, residus algebriques, et (id, iq) injectes
    f: list[sp.Expr]
    g: list[sp.Expr]
    h: list[sp.Expr]
    #: pour l'affichage : (genre, variable, membre de droite) de chaque bloc
    lignes: list[tuple[str, str, sp.Expr]] = field(default_factory=list)
    #: les variables qui portent un angle de repere (entree theta d'un park) :
    #: l'initialisation les fait partir de l'angle de la tension du bus
    angles: list[str] = field(default_factory=list)
    #: les parametres reserves que le modele emploie (fournis par l'assembleur)
    reserves: list[str] = field(default_factory=list)
    #: sorties de service (``theta_out``, ``w``), apres les deux courants
    services: list[str] = field(default_factory=list)
    #: les consignes CALEES par l'initialisation (exactement deux), et la
    #: valeur des autres (``calee: false``), entrees de service fixees
    calees: list[str] = field(default_factory=list)
    valeurs: dict[str, sp.Expr] = field(default_factory=dict)
    empreinte: str = ""
    #: valeurs de depart du Newton d'initialisation, par variable (``depart``
    #: d'un etat ou d'une variable algebrique d'un modele a equations)
    departs: dict[str, float] = field(default_factory=dict)
    #: LES PORTS (modele a equations, cle ``ports``) : le port alternatif
    #: ``t`` (aucun pour un equipement purement continu), les ports continus ;
    #: les modes de load flow d'un convertisseur (un port de chaque genre) ;
    #: la capacite que l'equipement apporte a chacun de ses noeuds continus,
    #: expression de ses parametres (pu, base de l'equipement)
    ports: tuple[str, ...] = ("t",)
    ports_dc: tuple[str, ...] = ()
    modes_dc: tuple[str, ...] = ()
    capacites_dc: dict[str, sp.Expr] = field(default_factory=dict)
    #: le comportement au load flow (:mod:`g2egrid.elements.raccordement`) :
    #: ``{"type": ...}`` et ses expressions (P, Q d'une charge ; R, X, n d'une
    #: branche) sur les parametres
    comportement: dict[str, Any] = field(default_factory=lambda: {"type": "PQ"})
    #: les ports tels que le JSON les declare (noms, genres, suffixes)
    ports_json: tuple = ()

    def entrees_port(self) -> list[str]:
        """Les entrees que le reseau donne a l'element, noms du moteur :
        ``vd_<p>``, ``vq_<p>`` de chaque port alternatif, ``v_<p>`` de chaque
        port continu, puis ``w_ref`` et ``theta_g``."""
        out = [n for p in self.ports for n in (f"vd_{p}", f"vq_{p}")]
        return out + [f"v_{p}" for p in self.ports_dc] + ["w_ref", "theta_g"]

    def symboles(self) -> dict[str, sp.Symbol]:
        noms = (
            list(self.parametres)
            + self.etats
            + self.algebriques
            + self.consignes
            + self.entrees_port()
        )
        return {n: sp.Symbol(n) for n in noms}

    def equations(self, s):
        """``(f, g, h)`` sur l'espace de noms ``s`` du moteur."""
        sub = {sym: getattr(s, n) for n, sym in self.symboles().items()}
        return (
            [e.xreplace(sub) for e in self.f],
            [e.xreplace(sub) for e in self.g],
            [e.xreplace(sub) for e in self.h],
        )

    def latex(self) -> list[dict[str, str]]:
        """Les equations du modele, une par ligne, en LaTeX et en texte."""
        out = []
        for genre, var, expr in self.lignes:
            if genre == "implicite":  # 0 = residu(u, y), y = var
                out.append(
                    dict(
                        genre="algebrique",
                        latex=f"0 = {sp.latex(expr)}",
                        texte=f"0 = {sp.sstr(expr)}  (resolue pour {var})",
                    )
                )
                continue
            gauche = (
                rf"\dot{{{sp.latex(sp.Symbol(var))}}}"
                if genre == "etat"
                else sp.latex(sp.Symbol(var))
            )
            texte = f"d{var}/dt" if genre == "etat" else var
            out.append(
                dict(
                    genre=genre,
                    latex=f"{gauche} = {sp.latex(expr)}",
                    texte=f"{texte} = {sp.sstr(expr)}",
                )
            )
        return out


def lire_parametres(parametres: Any) -> dict[str, float]:
    """``{nom: valeur}`` des parametres d'un modele : chaque valeur est un
    nombre FINI (ni booleen, ni NaN, ni infini -- que ``json.loads`` accepte
    pourtant). Leve :class:`SchemaInvalide` en nommant le parametre."""
    if parametres is None:
        return {}
    if not isinstance(parametres, dict):
        raise SchemaInvalide("parametres est un objet {nom: valeur}")
    out: dict[str, float] = {}
    for k, v in parametres.items():
        try:
            if isinstance(v, bool):
                raise ValueError  # noqa: TRY004 -- refuse comme un texte
            x = float(v)  # un nombre ecrit en texte ("0.05") reste admis
        except (TypeError, ValueError):
            raise SchemaInvalide(
                f"parametre {k!r} : {v!r} n'est pas un nombre"
            ) from None
        if not math.isfinite(x):
            raise SchemaInvalide(f"parametre {k!r} : la valeur doit etre finie ({v!r})")
        out[str(k)] = x
    return out


def compiler(modele: dict) -> Compilation:
    """Compile un modele a equations (``"genre": "equations"``) ; leve
    :class:`SchemaInvalide` avec la raison."""
    from g2egrid.elements.modele_json import compiler_equations

    return compiler_equations(modele)


def _conclure(
    origine: dict,
    nom: str,
    params: dict[str, float],
    etats: list[str],
    algebs: list[str],
    consignes: list[str],
    noncalees: dict[str, sp.Expr],
    f: list[sp.Expr],
    g: list[sp.Expr],
    lignes: list[tuple[str, str, sp.Expr]],
    sortie: dict[str, sp.Expr],
    tension: tuple[sp.Symbol, sp.Symbol],
    angles: list[str],
    departs: dict[str, float] | None = None,
    *,
    ports: tuple[str, ...] = ("t",),
    ports_dc: tuple[str, ...] = (),
    courants_ac: dict[str, tuple[sp.Expr, sp.Expr]] | None = None,
    courants_dc: dict[str, sp.Expr] | None = None,
    modes_dc: tuple[str, ...] = (),
    capacites_dc: dict[str, sp.Expr] | None = None,
    ports_json: tuple = (),
    comportement: dict[str, Any] | None = None,
) -> Compilation:
    """La fin de la compilation d'un modele : les sorties vers le reseau (courant injecte, ou puissance -- et alors les
    deux etats de la tension mesuree), les sorties de service, les consignes
    calees, les parametres reserves. ``sortie`` : signal -> expression, sur
    les symboles du moteur (``vd_t``...) ; ``tension`` : ``(vd_t, vq_t)``.

    ``ports`` : les ports alternatifs, noms du moteur (``("t",)`` pour un
    seul) ; ``courants_ac`` : le courant injecte a chacun quand ils sont deux
    ou qu'il y a aussi un port continu (sinon ``sortie`` porte id, iq ou P,
    Q) ; ``courants_dc`` : celui de chaque port continu de ``ports_dc``. Les
    courants se rangent alternatifs d'abord, puis continus, avant les sorties
    de service (l'ordre des sorties d'un element natif). ``comportement`` :
    le comportement au load flow (lu dans ``origine`` a defaut)."""
    from g2egrid.elements import raccordement

    vd, vq = tension
    if comportement is None:
        un_port = (raccordement.Port("t", "AC", "t", ""),)
        comportement = raccordement.lire_load_flow(
            origine, ports_json or un_port, {"theta", "w"} <= set(sortie)
        )
    comportement = _comportement(comportement, params)
    # le courant injecte
    if courants_ac:
        h = [e for pt in ports for e in courants_ac[pt]]
    elif not ports:
        h = []
    elif {"id", "iq"} <= set(sortie) and not ({"P", "Q"} & set(sortie)):
        h = [sortie["id"], sortie["iq"]]
    elif {"P", "Q"} <= set(sortie) and not ({"id", "iq"} & set(sortie)):
        # Le courant se tire de la tension MESUREE, filtree au premier ordre
        # (constante ``tau_mes``) comme dans un vrai convertisseur : calculee
        # sur la tension instantanee du bus, une injection a puissance
        # constante a une conductance incrementale negative qui deferait la
        # moindre resonance du reseau.
        P, Q = sortie["P"], sortie["Q"]
        params.setdefault("tau_mes", TAU_MESURE)
        tm = sp.Symbol("tau_mes")
        vdm, vqm = sp.Symbol("vd_mes"), sp.Symbol("vq_mes")
        for xm, v in ((vdm, vd), (vqm, vq)):
            etats.append(str(xm))
            f.append((v - xm) / tm)
            lignes.append(("etat", str(xm), f[-1]))
        V2 = vdm**2 + vqm**2
        h = [(P * vdm + Q * vqm) / V2, (P * vqm - Q * vdm) / V2]
    else:
        raise SchemaInvalide(
            "il faut deux sorties vers le reseau : id et iq (courant injecte), "
            "ou P et Q (puissance injectee)"
        )
    if courants_ac:
        for pt in ports:
            lignes.append(("algebrique", f"id_{pt}", courants_ac[pt][0]))
            lignes.append(("algebrique", f"iq_{pt}", courants_ac[pt][1]))
    elif ports:
        lignes.append(("algebrique", "i_d", h[0]))
        lignes.append(("algebrique", "i_q", h[1]))
    for pt in ports_dc:
        h.append((courants_dc or {})[pt])
        lignes.append(("algebrique", f"i_{pt}", h[-1]))
    services = []
    for s_, nom_moteur in SORTIES_SERVICE.items():
        if s_ in sortie:
            h.append(sortie[s_])
            services.append(nom_moteur)
            lignes.append(("algebrique", nom_moteur, sortie[s_]))
    calees = [n for n in consignes if n not in noncalees]
    attendu = raccordement.consignes_calees(comportement, bool(ports))
    if attendu == 0 and calees:
        quoi = (
            "une branche n'en a aucune -- le load flow la voit par son impedance serie"
            if comportement["type"] == "branche"
            else "un equipement purement continu n'en a aucune -- le load flow "
            "continu lit le courant que rend son modele a la tension de son noeud"
        )
        raise SchemaInvalide(
            f"{len(calees)} consigne(s) calee(s) ({', '.join(calees)}) : {quoi} ; "
            "chaque consigne porte calee = false et une valeur"
        )
    if attendu == 2 and len(calees) != 2:
        raise SchemaInvalide(
            f"{len(calees)} consigne(s) calee(s) : il en faut exactement deux, que "
            "l'initialisation cale sur la puissance active et reactive du load flow "
            "(une consigne qui ne doit pas l'etre porte calee = false et une valeur)"
        )
    # les parametres reserves employes rejoignent les parametres, avec leur
    # valeur hors reseau ; l'assembleur les remplace
    libres = set().union(
        *(e.free_symbols for e in f + g + h),
        *(e.free_symbols for e in noncalees.values()),
        *(e.free_symbols for e in (capacites_dc or {}).values()),
        *(v.free_symbols for v in comportement.values() if isinstance(v, sp.Basic)),
    )
    reserves = [k for k in PARAMS_RESERVES if sp.Symbol(k) in libres]
    for k in reserves:
        params[k] = PARAMS_RESERVES[k]
    _refuser_division_par_zero(params, lignes, noncalees)
    empreinte = hashlib.sha1(
        json.dumps(origine, sort_keys=True, default=str).encode()
    ).hexdigest()[:10]
    return Compilation(
        nom=nom,
        parametres=params,
        etats=etats,
        algebriques=algebs,
        consignes=consignes,
        f=f,
        g=g,
        h=h,
        lignes=lignes,
        angles=list(dict.fromkeys(angles)),
        reserves=reserves,
        services=services,
        calees=calees,
        valeurs=noncalees,
        empreinte=empreinte,
        departs=dict(departs or {}),
        ports=tuple(ports),
        ports_dc=tuple(ports_dc),
        modes_dc=tuple(modes_dc),
        capacites_dc=dict(capacites_dc or {}),
        comportement=comportement,
        ports_json=tuple(ports_json),
    )


def _comportement(spec: dict[str, Any], params: dict[str, float]) -> dict[str, Any]:
    """Le comportement au load flow, ses expressions (P, Q d'une charge ; R,
    X, n d'une branche) lues sur les parametres et les reserves (kS, wb)."""
    out = dict(spec)
    admis = set(params) | set(PARAMS_RESERVES)
    for k in ("P", "Q", "R", "X", "n"):
        if k not in spec or isinstance(spec[k], sp.Basic):
            continue
        v = spec[k]
        if isinstance(v, bool) or not isinstance(v, (int, float, str)):
            raise SchemaInvalide(f"load_flow {k} : un nombre ou une expression")
        texte = repr(float(v)) if isinstance(v, (int, float)) else v
        try:
            out[k] = _expr(texte, admis)
        except SchemaInvalide as err:
            raise SchemaInvalide(f"load_flow {k} : {err}") from None
    return out


_NON_FINIS = (sp.zoo, sp.oo, -sp.oo, sp.nan)


def _refuser_division_par_zero(
    params: dict[str, float],
    lignes: list[tuple[str, str, sp.Expr]],
    valeurs: dict[str, sp.Expr],
) -> None:
    """Refuse un parametre NUL au denominateur d'une equation (``L = 0`` dans
    ``wb*(...)/L``). Le modele compilait, puis le load flow echouait sur un
    residu infini, avec un diagnostic qui envoyait chercher du cote des
    consignes. Seuls les parametres nuls sont substitues : le controle ne
    coute rien a un modele qui n'en cite aucun."""
    nuls = {sp.Symbol(k): sp.Integer(0) for k, v in params.items() if v == 0}
    if not nuls:
        return
    equations = [(var, e) for _genre, var, e in lignes]
    equations += [(f"la consigne {k}", e) for k, e in valeurs.items()]
    for var, e in equations:
        communs = [s for s in nuls if s in e.free_symbols]
        if not communs:
            continue
        if not e.xreplace({s: nuls[s] for s in communs}).has(*_NON_FINIS):
            continue
        seuls = [s for s in communs if e.xreplace({s: nuls[s]}).has(*_NON_FINIS)]
        noms = ", ".join(sorted(str(s) for s in (seuls or communs)))
        raise SchemaInvalide(
            f"equation de {var} : division par zero, le parametre {noms} vaut 0 "
            "(lui donner une valeur non nulle, ou retirer le terme)"
        )


_CLASSES: dict[str, type] = {}


def _newton(F, J, z, p, u, cible) -> tuple[float, np.ndarray]:
    """Newton amorti (moindres carres, recherche lineaire sur la norme du
    residu) sur ``F(z) = cible`` : (residu max, z)."""

    def residu(z):
        r = np.asarray(F(z, p, u), dtype=float).ravel() - cible
        return r, (float(np.linalg.norm(r)) if r.size else 0.0)

    r, n = residu(z)
    for _ in range(100):
        if not np.isfinite(n) or n < 1e-13:
            break
        try:
            Jz = np.asarray(J(z, p, u), dtype=float)
            dz = np.linalg.lstsq(Jz, -r, rcond=None)[0]
        except (np.linalg.LinAlgError, ValueError):
            break
        pas = 1.0
        while pas > 1e-6:
            r2, n2 = residu(z + pas * dz)
            if np.isfinite(n2) and n2 < n:
                break
            pas /= 2
        else:
            break
        z, r, n = z + pas * dz, r2, n2
    m = float(np.abs(r).max()) if r.size else 0.0
    return (m if np.isfinite(m) else np.inf), z


def classe_element(modele: dict) -> type:
    """La classe :class:`~g2egrid.noyau.element.Element` decrite par
    ``modele`` (mise en cache par empreinte : deux elements du meme modele
    partagent la meme compilation).

    INITIALISATION -- un Newton amorti sur ``f = 0``, ``g = 0`` et ``i = i_lf``
    dont les inconnues sont les etats, les algebriques et les deux consignes
    CALEES ; les autres consignes sont fixees a leur ``valeur``. Quand le
    modele porte une ``amorce`` (un modele ecrit depuis une classe native),
    l'``initialize`` de la classe native sert d'abord de point de depart :
    ses valeurs, reportees par la ``correspondance`` sur les variables du
    modele, puis completees (chaque variable explicite est recalculee de ses
    entrees), donnent un depart a quelques ulp de la solution. Si l'amorce
    echoue (modele trop modifie, classe native absente), le depart d'avant
    reprend la main."""
    c = compiler(modele)
    cle = f"{c.nom}_{c.empreinte}"
    if cle in _CLASSES:
        return _CLASSES[cle]
    amorce = modele.get("amorce") or None

    noms = c.etats + c.algebriques + c.consignes
    non_calees = list(c.valeurs)
    inconnues_noms = c.etats + c.algebriques + c.calees
    sym = c.symboles()
    residus = c.f + c.g
    # le port alternatif qui cale ses deux consignes sur le load flow (un seul
    # port alternatif, ou celui d'un convertisseur) ; une branche ou un
    # equipement purement continu n'a rien a caler
    cale = len(c.calees) == 2
    port_ac = c.ports[0] if c.ports else None
    # les entrees du reseau : tensions des ports alternatifs, puis continus,
    # puis w_ref et theta_g -- l'ordre de ``u`` dans ``initialize``
    entrees = [sp.Symbol(n) for n in c.entrees_port()]
    inconnues = [sym[n] for n in inconnues_noms]
    pars = [sym[n] for n in c.parametres]
    cibles = residus + (c.h[:2] if cale else [])
    F = sp.lambdify(
        [inconnues, pars, entrees + [sym[n] for n in non_calees]],
        cibles,
        "numpy",
    )
    J = sp.lambdify(
        [inconnues, pars, entrees + [sym[n] for n in non_calees]],
        sp.Matrix(cibles).jacobian(inconnues) if inconnues else sp.zeros(0, 0),
        "numpy",
    )
    valeurs_nc = [sp.lambdify(pars, c.valeurs[n], "numpy") for n in non_calees]
    # pour completer un point de depart (celui de l'amorce, ou les etats et
    # les consignes d'un depart generique) : chaque sortie de bloc explicite
    # (variable = membre de droite) est recalculee de ses entrees
    explicites = [
        (var, rhs)
        for genre, var, rhs in c.lignes
        if genre == "algebrique" and var in set(c.algebriques)
    ]
    Frhs = (
        sp.lambdify(
            [[sym[n] for n in noms], pars, entrees],
            [r for _v, r in explicites],
            "numpy",
        )
        if explicites
        else None
    )

    def amorcer(self, ctx: InitContext) -> tuple[dict[str, float], dict[str, float]]:
        """``(connus, consignes recalees)`` depuis l'initialisation native, ou
        ``({}, {})`` si elle n'est pas possible. Les parametres que
        l'initialisation native recalcule (``amorce["recales"]``) sont reportes
        sur l'element, tant qu'ils valent encore leur valeur de depart."""
        from g2egrid.elements.natifs import initialisation_native

        # Un parametre que l'amorce a deja recale (Kpdc, R et X d'une charge...)
        # redevient LIBRE a l'initialisation suivante, comme dans le natif qui
        # le recalcule a chaque point de fonctionnement : sans cela, un second
        # initialize (continuation, nouveau load flow) gardait la valeur du
        # premier point. Un parametre change par l'utilisateur depuis reste a
        # sa valeur.
        miens = self.__dict__.setdefault("_recales_amorce", {})
        pd = dict(self.pdict)
        for nom, depart in (amorce.get("recales") or {}).items():
            if nom in miens and nom in pd and pd[nom] == miens[nom]:
                pd[nom] = float(depart)
        try:
            init, pnat = initialisation_native(amorce, pd, ctx)
        except Exception:  # noqa: BLE001 - l'amorce n'est qu'un point de depart
            return {}, {}
        recalees: dict[str, float] = {}
        for nom, depart in (amorce.get("recales") or {}).items():
            if nom in c.valeurs:
                fixe = float(
                    valeurs_nc[non_calees.index(nom)](
                        *[self.pdict[k] for k in c.parametres]
                    )
                )
                if fixe == float(depart) and nom in init:
                    recalees[nom] = float(init[nom])
            elif nom in pd and pd[nom] == float(depart):
                v = pnat.get(nom, init.get(nom))
                if v is not None and np.isfinite(v):
                    self.set_param(nom, float(v))
                    miens[nom] = float(v)
        connus = {
            n: float(init[nat])
            for n, nat in (amorce.get("correspondance") or {}).items()
            if nat in init and n in noms
        }
        return connus, recalees

    def completer(connus, p, u, fixes) -> np.ndarray | None:
        """Le point de depart de l'amorce : ``connus`` plus les sorties de
        blocs recalculees, dans l'ordre de ``inconnues_noms``."""
        z = {n: 0.0 for n in noms} | dict(connus) | dict(zip(non_calees, fixes))
        a_calculer = [k for k, (var, _r) in enumerate(explicites) if var not in connus]
        if Frhs is not None and a_calculer:
            tout = np.array([z[n] for n in noms], dtype=float)
            idx = [noms.index(explicites[k][0]) for k in a_calculer]
            with np.errstate(all="ignore"):
                for _ in range(500):
                    r = np.asarray(Frhs(tout, p, u), dtype=float).ravel()
                    nouveau = r[a_calculer]
                    nouveau = np.where(np.isfinite(nouveau), nouveau, 0.0)
                    ecart = np.abs(nouveau - tout[idx]).max()
                    tout[idx] = nouveau
                    if ecart < 1e-15:
                        break
            z = dict(zip(noms, tout))
        depart = np.array([z[n] for n in inconnues_noms], dtype=float)
        return depart if np.all(np.isfinite(depart)) else None

    def initialize(self, ctx: InitContext) -> dict[str, float]:
        V = complex(ctx.v[port_ac]) if port_ac else 0j
        cible = np.zeros(len(cibles))
        if cale:
            S = complex(ctx.s.get(port_ac, 0j))
            i0 = np.conj(S / V) if abs(V) > 1e-12 else 0j
            cible[-2:] = (i0.real, i0.imag)
        connus_nat, recalees = amorcer(self, ctx) if amorce else ({}, {})
        p = [self.pdict[k] for k in c.parametres]
        fixes = [
            recalees.get(n, float(fn(*p))) for n, fn in zip(non_calees, valeurs_nc)
        ]
        u = []
        for pt in c.ports:
            vp = complex(ctx.v[pt])
            u += [vp.real, vp.imag]
        u += [float(np.real(ctx.v[pt])) for pt in c.ports_dc]
        u += [ctx.w, ctx.theta_g]
        if not inconnues_noms:  # rien a resoudre (une resistance continue...)
            return dict(zip(non_calees, fixes))
        connus = {"vd_mes": V.real, "vq_mes": V.imag} if port_ac else {}
        connus |= c.departs
        if port_ac:
            connus |= {a: float(np.angle(V)) + ctx.theta_g for a in c.angles}
        departs = []
        if connus_nat:
            z0 = completer(connus_nat, p, u, fixes)
            if z0 is not None:
                departs.append(z0)
        explicites_noms = {v for v, _r in explicites}
        for depart in (0.0, 1.0, 0.1, -1.0):
            brut = {n: connus.get(n, depart) for n in inconnues_noms}
            # les variables explicites recalculees des etats et des consignes
            # de ce depart : un modele dont une expression n'est pas definie
            # en zero (0/0) part ainsi d'un point coherent
            if Frhs is not None:
                z0 = completer(
                    {
                        n: v
                        for n, v in brut.items()
                        if n not in explicites_noms or n in connus
                    },
                    p,
                    u,
                    fixes,
                )
                if z0 is not None:
                    departs.append(z0)
            departs.append(np.array([brut[n] for n in inconnues_noms], dtype=float))
        meilleur = None
        with np.errstate(all="ignore"):
            for z in departs:
                n = _newton(F, J, z, p, u + fixes, cible)
                if meilleur is None or n[0] < meilleur[0]:
                    meilleur = n
                if n[0] < 1e-9:
                    break
        if meilleur[0] > 1e-6:
            if not cale:
                raise RuntimeError(
                    f"{self.name}: le modele {c.nom} n'a pas d'equilibre aux "
                    f"tensions de ses ports (residu {meilleur[0]:.2e})"
                )
            raise RuntimeError(
                f"{self.name}: le modele {c.nom} n'atteint pas le point du load flow "
                f"(residu {meilleur[0]:.2e}) : verifier que ses deux consignes "
                "commandent bien P et Q"
            )
        out = {n: float(v) for n, v in zip(inconnues_noms, meilleur[1])}
        return out | dict(zip(non_calees, fixes))

    attrs = dict(
        model_name=f"Modele_{cle}",
        bloque=False,
        ports=tuple(c.ports),
        ports_dc=tuple(c.ports_dc),
        modes_dc=tuple(c.modes_dc) if c.ports and c.ports_dc else (),
        params=tuple(c.parametres),
        states=tuple(c.etats),
        algebs=tuple(c.algebriques),
        svc_inputs=tuple(c.consignes),
        svc_outputs=tuple(c.services),
        compilation=c,
        equations=staticmethod(c.equations),
        initialize=initialize,
        __doc__=f"Element decrit par le modele a equations {c.nom!r}.",
    )
    # un element passif suit la pulsation du repere (voir Network.repere) :
    # celui de sa classe native, sinon une branche ou une charge
    attrs["passif"] = c.comportement["type"] in ("branche", "charge")
    if amorce:
        from g2egrid.elements.natifs import classe_native

        natif = classe_native(amorce.get("classe"))
        attrs["passif"] = bool(getattr(natif, "passif", False))
    attrs |= _methodes_load_flow(c, pars)
    classe = type(f"Modele_{c.nom}", (Element,), attrs)
    _CLASSES[cle] = classe
    return classe


def _methodes_load_flow(c: Compilation, pars: list) -> dict[str, Any]:
    """Ce que le load flow lit de l'element, selon son comportement : la
    puissance programmee d'une charge (``scheduled_injection``, qui la
    distingue d'un generateur pose au meme bus), l'impedance serie d'une
    branche alternative (``serie_ybus``, au Y-bus) ou la conductance d'une
    branche continue (``conductance_dc``)."""
    lf = c.comportement
    out: dict[str, Any] = {"comportement": lf["type"]}

    def fonction(k):
        f = sp.lambdify(pars, lf[k], "math")
        return lambda el: float(f(*[el.pdict[n] for n in c.parametres]))

    if lf["type"] == "charge" and c.ports:
        fP, fQ = fonction("P"), fonction("Q")
        out["scheduled_injection"] = lambda self: -complex(fP(self), fQ(self))
    if lf["type"] == "branche" and len(c.ports) == 2:
        fR, fX, fn = fonction("R"), fonction("X"), fonction("n")
        out["serie_ybus"] = lambda self: (fR(self), fX(self), fn(self))
    if lf["type"] == "branche" and len(c.ports_dc) == 2:
        fR = fonction("R")
        out["conductance_dc"] = lambda self: 1.0 / fR(self)
    return out
