"""Le CHARGEUR des equipements : chaque classe d'equipement du paquet est lue
dans son fichier JSON, ``g2egrid/equipements/<Classe>.json``.

Un fichier = un equipement. Il dit tout ce que disait la classe Python
d'avant, et le chargeur n'y ajoute rien de propre a un equipement :

* ``classe`` -- le constructeur (ses bus, ses arguments, ses options et leur
  valeur par defaut, ce qui devient attribut de l'objet), la classe dont il
  herite (``isinstance``), la famille (formeur, suiveur...), les limiteurs,
  les attributs de classe ;
* ``parametres`` -- les valeurs par defaut des reglages, que les arguments du
  constructeur surchargent ;
* ``reglages`` -- les reglages automatiques (gains des correcteurs depuis les
  temps de reponse...), calcules dans l'ordre, et les refus du constructeur ;
* ``parametres_modele`` -- les parametres du modele compile, dans l'ordre ;
* ``ports``, ``consignes``, ``etats``, ``algebriques``, ``definitions``,
  ``sorties`` -- les equations, sur les noms du moteur (``vd_t``, ``vq_t``,
  ``w_ref``, ``theta_g``, ``v_dc``...) ; une definition est un signal nomme,
  remplace par son expression partout ou il est employe ;
* ``initialisation`` -- le point d'equilibre, formule apres formule, depuis
  le load flow (``V_t``, ``S_t``, ``w0``, ``theta_g``), avec ses recalages de
  parametres et ses refus ;
* ``gardes`` -- les modes discrets (butees) et leurs gardes ;
* ``injection_programmee``, ``injection_programmee_dc``, ``admittance_ybus``,
  ``caler_dc``, ``proprietes`` -- ce que le load flow lit de l'equipement.

Une section absente est prise dans le fichier de la classe parente
(``classe.herite``) : une ligne et un transformateur sont une branche.

LES EXPRESSIONS sont du texte lu par un analyseur SUR. Les equations le sont
par SymPy sur un arbre syntaxique verifie : arithmetique, fonctions usuelles,
``Min``, ``Max``, ``Eq`` et ``si(c1, v1, ..., defaut)`` pour un choix par
morceaux. Les formules numeriques (constructeur, initialisation, gardes) le
sont par un interprete qui ne connait que l'arithmetique reelle et complexe,
les comparaisons, ``a if c else b``, les fonctions listees ici, ``aucun(x)``
(``x`` est-il absent ?) et ``donne(nom)`` (le parametre a-t-il ete donne au
constructeur ?). Rien d'autre n'est jamais evalue.

Le guide du format : ``docs/guide/equipements_json.md``.
"""

from __future__ import annotations

import ast
import contextlib
import inspect
import json
import math
import operator
import os
import pathlib
import re
from collections.abc import Callable
from typing import Any

import numpy as np
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr, standard_transformations

from g2egrid.elements.limiteurs import (
    HYSTERESIS,
    LimiteurCourant,
    LimiteurCourantTension,
)
from g2egrid.elements.modele import SchemaInvalide
from g2egrid.noyau.element import Element, InitContext

__all__ = [
    "EquipementInvalide",
    "classe_depuis_json",
    "classes",
    "dossier",
    "fichier",
    "json_classe",
]


class EquipementInvalide(SchemaInvalide):
    """Un fichier d'equipement qu'on ne sait pas lire, avec la raison."""


# ===================================================================== dossier
#: le dossier des equipements, s'il est impose (essais) ; ``None`` : celui des
#: donnees du depot
DOSSIER: pathlib.Path | None = None


def dossier() -> pathlib.Path:
    """Le dossier des equipements : ``equipements/`` a la racine des donnees,
    le ``g2egrid/`` du depot ou celui que designe ``G2EGRID_DONNEES`` (comme
    :data:`g2egrid.reseau.catalogue.RACINE`, sans l'importer : les classes
    d'equipement se chargent avant le reseau)."""
    if DOSSIER is not None:
        return DOSSIER
    racine = (
        os.environ.get("G2EGRID_DONNEES") or pathlib.Path(__file__).resolve().parents[2]
    )
    return pathlib.Path(racine) / "equipements"


def fichier(nom: str) -> pathlib.Path:
    """Le fichier de l'equipement ``nom``."""
    return dossier() / f"{nom}.json"


# ============================================================ familles
class _GFLBase(LimiteurCourantTension, Element):
    """Famille des convertisseurs suiveurs de reseau (GFL) : filtre LCL, PLL,
    boucle de courant, limitation de courant et saturation de tension."""


class _GFMBase(LimiteurCourantTension, Element):
    """Famille des convertisseurs formeurs de reseau (GFM) : filtre LCL,
    boucles de tension et de courant, synchronisation propre."""


class _GFMDCBase(_GFMBase):
    """Famille des formeurs a PORT continu : le condensateur est dans le bus."""


class _CurrentSourceLoad(Element):
    """Famille des charges a courant impose (courant ou puissance constants)."""


#: les familles qu'un fichier peut nommer (``classe.famille``)
FAMILLES: dict[str, type] = {
    "gfl": _GFLBase,
    "gfm": _GFMBase,
    "gfm_dc": _GFMDCBase,
    "charge_courant": _CurrentSourceLoad,
}
#: les limiteurs generiques qu'un fichier peut nommer (``classe.limiteurs``)
LIMITEURS: dict[str, type] = {
    "courant": LimiteurCourant,
    "courant_tension": LimiteurCourantTension,
}


# ============================================================== symbolique
def _si(*args):
    """``si(c1, v1, c2, v2, ..., defaut)`` : la valeur du premier ``ci`` vrai,
    ``defaut`` sinon -- un ``Piecewise``."""
    if len(args) < 3 or len(args) % 2 == 0:
        raise EquipementInvalide(
            "si(c1, v1, ..., defaut) : des paires (condition, valeur) puis la "
            "valeur par defaut"
        )
    paires = [(args[k + 1], args[k]) for k in range(0, len(args) - 1, 2)]
    return sp.Piecewise(*paires, (args[-1], True))


#: fonctions admises dans les equations
FONCTIONS_SYMBOLIQUES: dict[str, Any] = {
    "sin": sp.sin,
    "cos": sp.cos,
    "tan": sp.tan,
    "exp": sp.exp,
    "log": sp.log,
    "sqrt": sp.sqrt,
    "atan2": sp.atan2,
    "tanh": sp.tanh,
    "Abs": sp.Abs,
    "Min": sp.Min,
    "Max": sp.Max,
    "Eq": sp.Eq,
    "si": _si,
}
_CONSTANTES_SYMBOLIQUES = {"pi": sp.pi}
_GLOBAL_SYMBOLIQUE = {
    "__builtins__": {},
    "Integer": sp.Integer,
    "Float": sp.Float,
    "Rational": sp.Rational,
    "Symbol": sp.Symbol,
    **FONCTIONS_SYMBOLIQUES,
    **_CONSTANTES_SYMBOLIQUES,
}
_NOEUDS_SYMBOLIQUES = (
    ast.Expression,
    ast.BinOp,
    ast.UnaryOp,
    ast.Call,
    ast.Name,
    ast.Load,
    ast.Constant,
    ast.Compare,
    ast.Add,
    ast.Sub,
    ast.Mult,
    ast.Div,
    ast.Pow,
    ast.USub,
    ast.UAdd,
    ast.Lt,
    ast.LtE,
    ast.Gt,
    ast.GtE,
)
#: plus grand exposant constant admis
_EXPOSANT_MAX = 64.0
#: longueur maximale d'une expression
LONGUEUR_MAX = 4000


def _constante(n: ast.AST) -> float | None:
    if isinstance(n, ast.Constant) and isinstance(n.value, (int, float)):
        return float(n.value)
    if isinstance(n, ast.UnaryOp) and isinstance(n.op, (ast.USub, ast.UAdd)):
        v = _constante(n.operand)
        return None if v is None else (-v if isinstance(n.op, ast.USub) else v)
    return None


def _arbre(texte: Any, contexte: str) -> ast.Expression:
    if isinstance(texte, bool) or texte is None:
        raise EquipementInvalide(f"{contexte} : expression manquante")
    if isinstance(texte, (int, float)):
        texte = repr(texte)
    if not isinstance(texte, str) or not texte.strip():
        raise EquipementInvalide(f"{contexte} : une expression est un texte non vide")
    if len(texte) > LONGUEUR_MAX:
        raise EquipementInvalide(
            f"{contexte} : expression trop longue ({len(texte)} > {LONGUEUR_MAX})"
        )
    try:
        return ast.parse(texte.strip(), mode="eval")
    except SyntaxError as err:
        raise EquipementInvalide(f"{contexte} : {texte!r} illisible") from err


def _verifier_symbolique(arbre: ast.Expression, noms: set[str], contexte: str) -> None:
    for n in ast.walk(arbre):
        if not isinstance(n, _NOEUDS_SYMBOLIQUES):
            raise EquipementInvalide(
                f"{contexte} : {type(n).__name__} refuse dans une equation"
            )
        if isinstance(n, ast.Constant) and (
            isinstance(n.value, bool) or not isinstance(n.value, (int, float))
        ):
            raise EquipementInvalide(f"{contexte} : seuls les nombres sont admis")
        if isinstance(n, ast.Call):
            if (
                not isinstance(n.func, ast.Name)
                or n.func.id not in FONCTIONS_SYMBOLIQUES
            ):
                raise EquipementInvalide(f"{contexte} : fonction refusee")
            if n.keywords:
                raise EquipementInvalide(f"{contexte} : arguments nommes refuses")
        if isinstance(n, ast.Name) and not (
            n.id in noms
            or n.id in FONCTIONS_SYMBOLIQUES
            or n.id in _CONSTANTES_SYMBOLIQUES
        ):
            raise EquipementInvalide(f"{contexte} : nom inconnu {n.id!r}")
        if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Pow):
            e = _constante(n.right)
            if e is not None and abs(e) > _EXPOSANT_MAX:
                raise EquipementInvalide(f"{contexte} : exposant trop grand")


def _symbolique(texte: Any, env: dict[str, Any], contexte: str) -> sp.Expr:
    """L'expression ``texte`` construite sur les objets SymPy de ``env``,
    operateur par operateur, comme l'aurait fait du code Python."""
    arbre = _arbre(texte, contexte)
    _verifier_symbolique(arbre, set(env), contexte)
    texte = texte if isinstance(texte, str) else repr(texte)
    try:
        e = parse_expr(
            texte.strip(),
            local_dict=env,
            global_dict=dict(_GLOBAL_SYMBOLIQUE),
            transformations=standard_transformations,
        )
    except (TypeError, ValueError, AttributeError, SyntaxError) as err:
        raise EquipementInvalide(f"{contexte} : {texte!r} : {err}") from None
    return sp.sympify(e)


# =============================================================== numerique
def _choix(*args):  # pragma: no cover - remplace par la forme speciale
    raise AssertionError


#: fonctions admises dans les formules numeriques
FONCTIONS_NUMERIQUES: dict[str, Callable] = {
    "abs": abs,
    "conj": np.conj,
    "real": np.real,
    "imag": np.imag,
    "angle": np.angle,
    "exp": np.exp,
    "sqrt": np.sqrt,
    "cos": np.cos,
    "sin": np.sin,
    "tan": np.tan,
    "tanh": np.tanh,
    "arccos": np.arccos,
    "arcsin": np.arcsin,
    "arctan": np.arctan,
    "atan2": np.arctan2,
    "hypot": np.hypot,
    "log": np.log,
    "clip": np.clip,
    "sign": np.sign,
    "min": min,
    "max": max,
    "complex": complex,
    "float": float,
    "int": int,
}
#: formes speciales : leurs arguments ne sont pas tous evalues
_SPECIALES = ("si", "aucun", "donne", "derivee_libre")
_CONSTANTES_NUMERIQUES = {"pi": np.pi, "HYSTERESIS": HYSTERESIS}
_NOEUDS_NUMERIQUES = _NOEUDS_SYMBOLIQUES + (
    ast.BoolOp,
    ast.And,
    ast.Or,
    ast.Not,
    ast.IfExp,
    ast.Eq,
    ast.NotEq,
)
_BINAIRES = {
    ast.Add: operator.add,
    ast.Sub: operator.sub,
    ast.Mult: operator.mul,
    ast.Div: operator.truediv,
    ast.Pow: operator.pow,
}
_COMPARAISONS = {
    ast.Lt: operator.lt,
    ast.LtE: operator.le,
    ast.Gt: operator.gt,
    ast.GtE: operator.ge,
    ast.Eq: operator.eq,
    ast.NotEq: operator.ne,
}


class Formule:
    """Une formule numerique : lue et verifiee une fois, evaluee a la demande
    sur un environnement ``{nom: valeur}``."""

    __slots__ = ("arbre", "contexte", "texte")

    def __init__(self, texte: Any, contexte: str):
        self.contexte = contexte
        self.arbre = _arbre(texte, contexte)
        self.texte = texte if isinstance(texte, str) else repr(texte)
        for n in ast.walk(self.arbre):
            if not isinstance(n, _NOEUDS_NUMERIQUES):
                raise EquipementInvalide(
                    f"{contexte} : {type(n).__name__} refuse dans une formule"
                )
            if isinstance(n, ast.Constant) and not (
                n.value is None or isinstance(n.value, (int, float, complex, str, bool))
            ):
                raise EquipementInvalide(f"{contexte} : constante refusee")
            if isinstance(n, ast.Call):
                if not isinstance(n.func, ast.Name) or not (
                    n.func.id in FONCTIONS_NUMERIQUES or n.func.id in _SPECIALES
                ):
                    raise EquipementInvalide(f"{contexte} : fonction refusee")
                if n.keywords:
                    raise EquipementInvalide(f"{contexte} : arguments nommes refuses")
            if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Pow):
                e = _constante(n.right)
                if e is not None and abs(e) > _EXPOSANT_MAX:
                    raise EquipementInvalide(f"{contexte} : exposant trop grand")

    def __call__(self, env: dict[str, Any]) -> Any:
        try:
            return _evaluer(self.arbre.body, env, self.contexte)
        except EquipementInvalide:
            raise
        except KeyError as err:
            raise EquipementInvalide(f"{self.contexte} : nom inconnu {err}") from None

    def __repr__(self) -> str:
        return f"Formule({self.texte!r})"


def _evaluer(n: ast.AST, env: dict[str, Any], contexte: str) -> Any:
    if isinstance(n, ast.Constant):
        return n.value
    if isinstance(n, ast.Name):
        if n.id in env:
            return env[n.id]
        if n.id in _CONSTANTES_NUMERIQUES:
            return _CONSTANTES_NUMERIQUES[n.id]
        raise EquipementInvalide(f"{contexte} : nom inconnu {n.id!r}")
    if isinstance(n, ast.BinOp):
        return _BINAIRES[type(n.op)](
            _evaluer(n.left, env, contexte), _evaluer(n.right, env, contexte)
        )
    if isinstance(n, ast.UnaryOp):
        v = _evaluer(n.operand, env, contexte)
        if isinstance(n.op, ast.USub):
            return -v
        if isinstance(n.op, ast.UAdd):
            return +v
        return not v
    if isinstance(n, ast.Compare):
        gauche = _evaluer(n.left, env, contexte)
        for op, droite_n in zip(n.ops, n.comparators):
            droite = _evaluer(droite_n, env, contexte)
            if not _COMPARAISONS[type(op)](gauche, droite):
                return False
            gauche = droite
        return True
    if isinstance(n, ast.BoolOp):
        if isinstance(n.op, ast.And):
            v = True
            for x in n.values:
                v = _evaluer(x, env, contexte)
                if not v:
                    return v
            return v
        v = False
        for x in n.values:
            v = _evaluer(x, env, contexte)
            if v:
                return v
        return v
    if isinstance(n, ast.IfExp):
        if _evaluer(n.test, env, contexte):
            return _evaluer(n.body, env, contexte)
        return _evaluer(n.orelse, env, contexte)
    if isinstance(n, ast.Call):
        nom = n.func.id
        if nom == "si":
            args = n.args
            if len(args) < 3 or len(args) % 2 == 0:
                raise EquipementInvalide(
                    f"{contexte} : si(c1, v1, ..., defaut) attend des paires puis "
                    "un defaut"
                )
            for k in range(0, len(args) - 1, 2):
                if _evaluer(args[k], env, contexte):
                    return _evaluer(args[k + 1], env, contexte)
            return _evaluer(args[-1], env, contexte)
        if nom == "aucun":
            if len(n.args) != 1:
                raise EquipementInvalide(f"{contexte} : aucun(x) attend un argument")
            a = n.args[0]
            if isinstance(a, ast.Name) and a.id not in env:
                return True
            return _evaluer(a, env, contexte) is None
        if nom == "donne":
            if len(n.args) != 1 or not isinstance(n.args[0], ast.Name):
                raise EquipementInvalide(
                    f"{contexte} : donne(nom) attend le nom d'un parametre"
                )
            return n.args[0].id in env.get("__donnes__", ())
        if nom == "derivee_libre":
            if len(n.args) != 1 or not isinstance(n.args[0], ast.Name):
                raise EquipementInvalide(
                    f"{contexte} : derivee_libre(etat) attend le nom d'un etat"
                )
            garde = env.get("__garde__")
            if garde is None:
                raise EquipementInvalide(
                    f"{contexte} : derivee_libre ne s'emploie que dans une garde"
                )
            return garde(n.args[0].id)
        args = [_evaluer(a, env, contexte) for a in n.args]
        return FONCTIONS_NUMERIQUES[nom](*args)
    raise EquipementInvalide(
        f"{contexte} : {type(n).__name__} refuse"
    )  # pragma: no cover


_PLACE = re.compile(r"\{([^{}]*)\}")
_PLACE_OK = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*(![rsa])?(:[^{}]*)?$")


def _message(gabarit: Any, contexte: str) -> str:
    if not isinstance(gabarit, str) or not gabarit:
        raise EquipementInvalide(f"{contexte} : un message d'erreur est un texte")
    for m in _PLACE.finditer(gabarit):
        if not _PLACE_OK.match(m.group(1)):
            raise EquipementInvalide(
                f"{contexte} : {{{m.group(1)}}} : un message ne cite que des noms"
            )
    return gabarit


def _ecrire(gabarit: str, env: dict[str, Any]) -> str:
    return gabarit.format_map({k: v for k, v in env.items() if not k.startswith("__")})


# ================================================================== etapes
class _Etape:
    """Un pas d'une suite de formules : une affectation (``nom``), un
    recalage de parametre (``recale``) ou un refus (``erreur``), chacun sous
    une condition facultative (``si``)."""

    __slots__ = ("condition", "erreur", "formule", "nom", "recale", "si_absent")

    def __init__(self, brut: Any, contexte: str):
        if not isinstance(brut, dict):
            raise EquipementInvalide(f"{contexte} : chaque pas est un objet")
        self.condition = (
            Formule(brut["si"], f"{contexte}, si") if "si" in brut else None
        )
        self.si_absent = bool(brut.get("si_absent", False))
        self.erreur = self.recale = self.nom = self.formule = None
        if "erreur" in brut:
            self.erreur = _message(brut["erreur"], contexte)
            return
        nom = brut.get("recale", brut.get("nom"))
        if not isinstance(nom, str) or not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", nom):
            raise EquipementInvalide(f"{contexte} : un pas nomme ce qu'il calcule")
        if "recale" in brut:
            self.recale = nom
        else:
            self.nom = nom
        if "expr" not in brut:
            raise EquipementInvalide(f"{contexte} : {nom} sans expr")
        self.formule = Formule(brut["expr"], f"{contexte}, {nom}")


def _etapes(liste: Any, contexte: str) -> list[_Etape]:
    if liste is None:
        return []
    if not isinstance(liste, list):
        raise EquipementInvalide(f"{contexte} est une liste de pas")
    return [_Etape(x, f"{contexte}[{k}]") for k, x in enumerate(liste)]


def _derouler(etapes: list[_Etape], env: dict[str, Any], recaler=None) -> None:
    """Joue les pas dans ``env`` ; ``recaler(nom, valeur)`` pose un parametre."""
    for e in etapes:
        if e.si_absent and (e.nom or e.recale) in env:
            continue
        if e.condition is not None and not e.condition(env):
            continue
        if e.erreur is not None:
            raise ValueError(_ecrire(e.erreur, env))
        v = e.formule(env)
        if e.recale is not None:
            if recaler is None:
                raise EquipementInvalide(f"recalage de {e.recale} hors initialisation")
            recaler(e.recale, v)
            env[e.recale] = float(v)
        else:
            env[e.nom] = v


# ============================================================ lecture json
#: les sections propres a un fichier, que sa classe fille ne recoit pas : son
#: nom, son titre, sa description, sa fiche (elle decrit SES equations et ses
#: reglages) et son calage (les consignes calees sur le load flow : une fille
#: peut en avoir d'autres) ; une fille qui garde ceux de sa mere les recopie
_SECTIONS_PROPRES = (
    "nom",
    "titre",
    "description",
    "description_en",
    "fiche",
    "calage",
)


def _noms(liste: Any, contexte: str) -> tuple[str, ...]:
    if liste is None:
        return ()
    if not isinstance(liste, list):
        raise EquipementInvalide(f"{contexte} est une liste")
    out = []
    for x in liste:
        nom = x.get("nom") if isinstance(x, dict) else x
        if not isinstance(nom, str) or not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", nom):
            raise EquipementInvalide(f"{contexte} : nom {nom!r} invalide")
        out.append(nom)
    return tuple(out)


def _fusion(parent: dict, enfant: dict) -> dict:
    """Le fichier ``enfant`` complete par les sections de son parent."""
    out = {k: v for k, v in parent.items() if k not in _SECTIONS_PROPRES}
    for k, v in enfant.items():
        if k == "classe" and isinstance(v, dict):
            base = dict(parent.get("classe") or {})
            base.pop("herite", None)
            base.pop("attributs_classe", None)
            out[k] = {**base, **v}
        elif k == "descriptions" and isinstance(v, dict):
            # les noms herites gardent leur description, l'enfant decrit les siens
            out[k] = {**(parent.get("descriptions") or {}), **v}
        else:
            out[k] = v
    return out


def _valeur_json(v: Any) -> Any:
    """Une liste JSON devient un tuple (attribut de classe immuable)."""
    if isinstance(v, list):
        return tuple(_valeur_json(x) for x in v)
    return v


# ======================================================= formes sans si
#: leve par :func:`formes_sans_si` : les definitions qui donnent une forme
#: ``sans_si`` la prennent
_SANS_SI = [False]


@contextlib.contextmanager
def formes_sans_si():
    """Les equations des classes ecrites SANS ``si`` : une definition qui
    donne une forme ``sans_si`` (la meme fonction ecrite avec ``Min`` et
    ``Max``) la prend le temps du bloc. Le format des modeles a equations
    n'a pas de condition ; l'export d'un element en modele a equations
    (:mod:`g2egrid.elements.natifs`) lit ses equations ainsi."""
    avant = _SANS_SI[0]
    _SANS_SI[0] = True
    try:
        yield
    finally:
        _SANS_SI[0] = avant


# ================================================================ classes
_CLASSES: dict[str, type] = {}
_JSON: dict[str, dict] = {}


def json_classe(nom: str) -> dict:
    """Le fichier de l'equipement ``nom``, complete par les sections de sa
    classe parente (``classe.herite``) ; mis en cache. Un GABARIT (une ligne
    d'arbre a deplier) se lit ainsi sans devenir une classe."""
    if nom not in _JSON:
        brut = _lire(nom)
        herite = brut["classe"].get("herite")
        _JSON[nom] = _fusion(json_classe(herite), brut) if herite else brut
    return _JSON[nom]


def _lire(nom: str) -> dict:
    p = fichier(nom)
    try:
        brut = json.loads(p.read_text(encoding="utf-8"))
    except FileNotFoundError:
        raise EquipementInvalide(f"equipement {nom!r} : pas de fichier {p}") from None
    except json.JSONDecodeError as err:
        raise EquipementInvalide(
            f"{p.name} : JSON invalide, ligne {err.lineno} colonne {err.colno} "
            f"({err.msg})"
        ) from None
    if not isinstance(brut, dict) or not isinstance(brut.get("classe"), dict):
        raise EquipementInvalide(f"{p.name} : pas de section classe")
    return brut


def classe_depuis_json(nom: str, modele: dict | None = None) -> type:
    """La classe d'element de l'equipement ``nom`` (son fichier, ou
    ``modele`` s'il est donne), mise en cache par nom."""
    if modele is None and nom in _CLASSES:
        return _CLASSES[nom]
    if modele is None:
        spec = json_classe(nom)
    else:
        herite = (modele.get("classe") or {}).get("herite")
        spec = _fusion(json_classe(herite), modele) if herite else modele
    if spec["classe"].get("gabarit"):
        raise EquipementInvalide(
            f"{nom} est un gabarit ({spec['classe']['gabarit']}) : il se deplie, il "
            "ne fait pas une classe a lui seul"
        )
    herite = spec["classe"].get("herite")
    parent = classe_depuis_json(herite) if herite else None
    cls = _fabriquer(nom, spec, parent)
    if modele is None:
        _CLASSES[nom] = cls
    return cls


def _fabriquer(nom: str, spec: dict, parent: type | None) -> type:
    c = spec.get("classe") or {}
    ctx = f"{nom}.json"
    # ---------------------------------------------------------- les noms
    ports_brut = spec.get("ports") or [{"nom": "t", "type": "AC"}]
    if not isinstance(ports_brut, list):
        raise EquipementInvalide(f"{ctx} : ports est une liste")
    ports_ac, ports_dc = [], []
    for x in ports_brut:
        typ = str((x or {}).get("type", "")).upper()
        nom_p = (x or {}).get("nom")
        if typ not in ("AC", "DC") or not isinstance(nom_p, str):
            raise EquipementInvalide(f"{ctx} : port {x!r} (nom, type AC ou DC)")
        (ports_ac if typ == "AC" else ports_dc).append(nom_p)
    params = _noms(spec.get("parametres_modele"), f"{ctx} : parametres_modele")
    etats = _noms(spec.get("etats"), f"{ctx} : etats")
    algebs = _noms(spec.get("algebriques"), f"{ctx} : algebriques")
    consignes = _noms(spec.get("consignes"), f"{ctx} : consignes")
    sorties = _noms(spec.get("sorties"), f"{ctx} : sorties")
    definitions = _noms(spec.get("definitions"), f"{ctx} : definitions")
    n_port = 2 * len(ports_ac) + len(ports_dc)
    svc_outputs = sorties[n_port:]

    # ------------------------------------------------------- la classe
    bases: list[type] = []
    if parent is not None:
        bases.append(parent)
    else:
        famille = c.get("famille")
        limiteurs = c.get("limiteurs")
        if famille is not None:
            if famille not in FAMILLES:
                raise EquipementInvalide(f"{ctx} : famille {famille!r} inconnue")
            bases.append(FAMILLES[famille])
        elif limiteurs is not None:
            if limiteurs not in LIMITEURS:
                raise EquipementInvalide(f"{ctx} : limiteurs {limiteurs!r} inconnus")
            bases.extend([LIMITEURS[limiteurs], Element])
        else:
            bases.append(Element)
    attributs_classe = {
        k: _valeur_json(v) for k, v in (c.get("attributs_classe") or {}).items()
    }
    modes = attributs_classe.pop("modes", None)
    if modes is None:
        modes = tuple(g["mode"] for g in spec.get("gardes") or [])
        for b in bases:
            if issubclass(b, LimiteurCourant):
                modes = tuple(b.modes) + tuple(m for m in modes if m not in b.modes)
                break
    espace: dict[str, Any] = {
        "__doc__": spec.get("description") or spec.get("titre") or nom,
        "__module__": __name__,
        "ports": tuple(ports_ac),
        "ports_dc": tuple(ports_dc),
        "params": params,
        "states": etats,
        "algebs": algebs,
        "svc_inputs": consignes,
        "svc_outputs": svc_outputs,
        "modes": tuple(modes),
        "_json_equipement": spec,
    }
    if parent is None:
        # le nom du modele compile : celui de la classe, sauf s'il est partage
        # (Line et Transformer compilent celui de Branch) ; un enfant garde
        # celui de son parent s'il ne le change pas
        espace["model_name"] = None
    espace.update(attributs_classe)

    # ----------------------------------------------------- equations
    textes_def = [
        (d["nom"], d.get("expr"), d.get("sans_si"))
        for d in spec.get("definitions") or []
    ]
    textes_f = [e.get("derivee") for e in spec.get("etats") or []]
    textes_g = [
        a.get("residu") if "residu" in a else ("explicite", a["nom"], a.get("expr"))
        for a in spec.get("algebriques") or []
    ]
    textes_h = [o.get("expr") for o in spec.get("sorties") or []]
    entrees = (
        *consignes,
        "w_ref",
        "theta_g",
        *(f"{v}_{p}" for p in ports_ac for v in ("vd", "vq")),
        *(f"v_{p}" for p in ports_dc),
    )
    doubles = sorted(
        {
            n
            for n in (*params, *etats, *algebs, *entrees, *definitions)
            if (*params, *etats, *algebs, *entrees, *definitions).count(n) > 1
        }
    )
    if doubles:
        raise EquipementInvalide(f"{ctx} : nom(s) en double : {', '.join(doubles)}")

    def equations(s, _d=tuple(textes_def), _f=tuple(textes_f), _g=tuple(textes_g),
                  _h=tuple(textes_h), _ctx=ctx):  # fmt: skip
        env = {k: v for k, v in vars(s).items()}
        for n, texte, sans_si in _d:
            if sans_si is not None and _SANS_SI[0]:
                texte = sans_si
            env[n] = _symbolique(texte, env, f"{_ctx}, definition {n}")
        f = [_symbolique(t, env, f"{_ctx}, d/dt") for t in _f]
        g = [
            env[t[1]] - _symbolique(t[2], env, f"{_ctx}, {t[1]}")
            if isinstance(t, tuple)
            else _symbolique(t, env, f"{_ctx}, residu")
            for t in _g
        ]
        h = [_symbolique(t, env, f"{_ctx}, sortie") for t in _h]
        return f, g, h

    espace["equations"] = staticmethod(equations)

    # ----------------------------------------------------- constructeur
    const = c.get("constructeur") or {}
    bus_noms = _noms(const.get("bus") or ["bus"], f"{ctx} : constructeur.bus")
    arguments = _noms(const.get("arguments"), f"{ctx} : constructeur.arguments")
    options = dict(const.get("options") or {})
    accepte_params = bool(const.get("params", False))
    choix = {k: tuple(v) for k, v in (const.get("choix") or {}).items()}
    positionnels = (*bus_noms, *arguments, *options)
    defauts = dict(spec.get("parametres") or {})
    reglages = _etapes(spec.get("reglages"), f"{ctx} : reglages")
    attributs = {
        k: Formule(v, f"{ctx} : attribut {k}")
        for k, v in (c.get("attributs") or {}).items()
    }
    conserves = _noms(c.get("conserve"), f"{ctx} : conserve")
    lus = _noms(c.get("attributs_lus"), f"{ctx} : attributs_lus")
    nom_classe = nom

    def __init__(self, name, *args, **kwargs):
        if len(args) > len(positionnels):
            raise TypeError(
                f"{nom_classe}() : {len(args)} arguments positionnels pour "
                f"{len(positionnels)} au plus"
            )
        valeurs = dict(zip(positionnels, args))
        donnes: dict[str, Any] = {}
        for k, v in kwargs.items():
            if k in positionnels:
                if k in valeurs:
                    raise TypeError(f"{nom_classe}() : {k} donne deux fois")
                valeurs[k] = v
            elif accepte_params:
                donnes[k] = v
            else:
                raise TypeError(f"{nom_classe}() : argument inattendu {k!r}")
        manque = [k for k in (*bus_noms, *arguments) if k not in valeurs]
        if manque:
            raise TypeError(f"{nom_classe}() : argument(s) manquant(s) {manque}")
        for k, v in options.items():
            valeurs.setdefault(k, v)
        for k, permis in choix.items():
            if valeurs.get(k) not in permis:
                raise ValueError(
                    f"{k}={valeurs.get(k)!r} inconnu (attendu : {', '.join(permis)})"
                )
        env: dict[str, Any] = dict(defauts)
        env.update({k: v for k, v in valeurs.items() if k not in bus_noms})
        env.update(donnes)
        env["nom"] = name
        env["__donnes__"] = frozenset(donnes)
        _derouler(reglages, env)
        buses = [int(valeurs[b]) for b in bus_noms]
        manquants = [k for k in params if env.get(k) is None]
        if manquants:
            raise ValueError(f"{name}: parametre(s) manquant(s) {manquants}")
        Element.__init__(
            self, name, buses[0] if len(buses) == 1 else buses,
            **{k: env[k] for k in params},
        )  # fmt: skip
        self._reglage = {k: v for k, v in env.items() if not k.startswith("__")}
        self._donnes = env["__donnes__"]
        for k, f in attributs.items():
            setattr(self, k, f(env))
        if conserves:
            self.tuning = {k: env[k] for k in conserves}

    # la signature que les outils lisent (inspect.signature) : celle des
    # classes d'avant, bus, arguments, options et leurs defauts
    P_ = inspect.Parameter
    signature = [
        P_("self", P_.POSITIONAL_OR_KEYWORD),
        P_("name", P_.POSITIONAL_OR_KEYWORD),
    ]
    signature += [P_(b, P_.POSITIONAL_OR_KEYWORD) for b in (*bus_noms, *arguments)]
    signature += [
        P_(k, P_.POSITIONAL_OR_KEYWORD, default=v) for k, v in options.items()
    ]
    if accepte_params:
        signature.append(P_("params", P_.VAR_KEYWORD))
    __init__.__signature__ = inspect.Signature(signature)
    __init__.__doc__ = f"{nom_classe}({', '.join(('name', *positionnels))}"
    __init__.__doc__ += ", **params)" if accepte_params else ")"
    espace["__init__"] = __init__

    # --------------------------------------------------- initialisation
    init_etapes = _etapes(spec.get("initialisation"), f"{ctx} : initialisation")
    resultats = (*etats, *algebs, *consignes)
    obligatoires = (*etats, *algebs)
    ports_tous = (*ports_ac, *ports_dc)

    def _env_instance(self) -> dict[str, Any]:
        env = dict(getattr(self, "_reglage", {}))
        for k in attributs:
            env[k] = getattr(self, k, None)
        for k in lus:
            v = getattr(self, k, None)
            if isinstance(v, dict):
                for kk, vv in v.items():
                    env[f"{k}_{kk}"] = vv
            env[k] = v
        env.update(self.pdict)
        env["nom"] = self.name
        env["bus"] = self.buses[0] if self.buses else None
        env["__donnes__"] = getattr(self, "_donnes", frozenset())
        return env

    espace["_env_instance"] = _env_instance

    if "initialisation" in spec:

        def initialize(self, ctx: InitContext) -> dict[str, float]:
            env = self._env_instance()
            for p in ports_tous:
                env[f"V_{p}"] = ctx.v[p]
                env[f"S_{p}"] = ctx.s.get(p, 0j)
            env["w0"] = ctx.w
            env["theta_g"] = ctx.theta_g
            env["f0"] = ctx.f0
            _derouler(init_etapes, env, self.set_param)
            manque = [n for n in obligatoires if n not in env]
            if manque:
                raise ValueError(
                    f"{self.name}: l'initialisation ne donne pas {', '.join(manque)}"
                )
            return {n: env[n] for n in resultats if n in env}

        espace["initialize"] = initialize

    # ----------------------------------------------------------- gardes
    gardes_brut = spec.get("gardes")
    if gardes_brut:
        gardes_lues = []
        for k, g in enumerate(gardes_brut):
            cg = f"{ctx} : gardes[{k}]"
            mode = g.get("mode")
            if mode not in params:
                raise EquipementInvalide(f"{cg} : mode {mode!r} n'est pas un parametre")
            cas = {}
            for etat_mode in ("libre", "actif"):
                cas[etat_mode] = [
                    (
                        Formule(x["g"], f"{cg}.{etat_mode}.g"),
                        Formule(x["apres"], f"{cg}.{etat_mode}.apres"),
                        Formule(x["sens"], f"{cg}.{etat_mode}.sens"),
                    )
                    for x in g.get(etat_mode) or []
                ]
            gardes_lues.append((mode, cas))
        # les gardes des limiteurs generiques (convertisseurs), s'il y en a ;
        # celles d'une classe parente decrite en JSON sont deja dans ce fichier
        base_gardes = None
        for b in bases:
            for m in b.__mro__:
                if m in (LimiteurCourantTension, LimiteurCourant):
                    base_gardes = m.gardes
                    break
            if base_gardes is not None:
                break

        def gardes(self, cm, x, z, u, p, _lues=tuple(gardes_lues), _base=base_gardes):
            out = list(_base(self, cm, x, z, u, p)) if _base is not None else []
            env: dict[str, Any] = dict(zip(self.params, (float(v) for v in p)))
            env.update(zip(self.input_names(), (float(v) for v in u)))
            env.update(zip(self.algebs, (float(v) for v in z)))
            env.update(zip(self.states, (float(v) for v in x)))
            for mode, cas in _lues:
                j = self.params.index(mode)

                def libre(etat, _j=j):
                    q = np.array(p, dtype=float)
                    q[_j] = 0.0
                    return cm.f(x, z, u, q)[self.states.index(etat)]

                env["__garde__"] = libre
                for fg, fa, fs in cas["libre" if p[j] == 0.0 else "actif"]:
                    out.append((mode, fg(env), fa(env), int(fs(env))))
            return out

        espace["gardes"] = gardes

    # ------------------------------------------------- load flow, ybus
    def _methode(cle: str, nom_methode: str):
        texte = spec.get(cle)
        if texte is None:
            return
        f = Formule(texte, f"{ctx} : {cle}")

        def methode(self, _f=f):
            return _f(self._env_instance())

        espace[nom_methode] = methode

    _methode("injection_programmee", "scheduled_injection")
    _methode("injection_programmee_dc", "scheduled_injection_dc")
    _methode("admittance_ybus", "admittance_ybus")

    cal = _etapes(spec.get("caler_dc"), f"{ctx} : caler_dc")
    if cal:

        def caler_dc(self, v: float, p: float, _cal=tuple(cal)) -> None:
            env = self._env_instance()
            env["v"], env["p"] = v, p
            _derouler(list(_cal), env, self.set_param)

        espace["caler_dc"] = caler_dc

    for k, texte in (spec.get("proprietes") or {}).items():
        f = Formule(texte, f"{ctx} : propriete {k}")
        espace[k] = property(lambda self, _f=f: _f(self._env_instance()))

    cls = type(nom, tuple(bases), espace)
    _SPECS[nom] = spec
    return cls


#: le modele (complete par l'heritage, ou deplie) de chaque classe fabriquee
_SPECS: dict[str, dict] = {}


def modele_de(nom: str) -> dict | None:
    """Le modele JSON de la classe d'equipement ``nom`` (une classe du
    dossier ou une machine a ligne d'arbre deja fabriquee), ``None`` pour une
    classe qui n'en vient pas (noeuds, repere)."""
    return _SPECS.get(nom)


def descriptions_de(nom: str) -> dict[str, tuple[str, str]]:
    """``{nom: (francais, anglais)}`` des descriptions que le fichier de
    l'equipement ``nom`` donne a ses noms (vide hors chargeur)."""
    spec = _SPECS.get(nom)
    if spec is None:
        return {}
    out = {}
    for k, v in (spec.get("descriptions") or {}).items():
        if isinstance(v, dict) and isinstance(v.get("fr"), str):
            out[k] = (v["fr"], v.get("en") or v["fr"])
        elif isinstance(v, str):
            out[k] = (v, v)
    return out


def classe_depuis_spec(nom: str, spec: dict, parent: type | None = None) -> type:
    """Une classe d'element depuis un modele DEJA complet (par exemple un
    gabarit deplie, :mod:`g2egrid.elements.lignes_arbre`), sans cache."""
    return _fabriquer(nom, spec, parent)


# ================================================================ registre
def classes() -> dict[str, type]:
    """Toutes les classes du dossier des equipements (les fichiers qui ont une
    section ``classe``), par nom, parents d'abord."""
    for p in sorted(dossier().glob("*.json")):
        try:
            brut = json.loads(p.read_text(encoding="utf-8"))
        except json.JSONDecodeError as err:
            raise EquipementInvalide(
                f"{p.name} : JSON invalide, ligne {err.lineno} ({err.msg})"
            ) from None
        if (
            isinstance(brut, dict)
            and isinstance(brut.get("classe"), dict)
            and not brut["classe"].get("gabarit")
        ):
            classe_depuis_json(p.stem)
    return dict(_CLASSES)


def parametres_par_defaut(nom: str) -> dict[str, Any]:
    """Les valeurs par defaut des reglages de l'equipement ``nom``
    (``parametres`` de son fichier)."""
    return dict(json_classe(nom).get("parametres") or {})


def option_par_defaut(nom: str, option: str) -> Any:
    """La valeur par defaut d'une option du constructeur de ``nom``."""
    return ((json_classe(nom).get("classe") or {}).get("constructeur") or {}).get(
        "options", {}
    )[option]


def _nan_si_nul(v):  # pragma: no cover - utilitaire de debogage
    return math.nan if v is None else v
