"""Les classes NATIVES d'equipement, lues pour en ecrire le modele a
equations (:func:`g2egrid.elements.modele_json.equations_depuis_instance`) et
amorcer son initialisation.

* :func:`calage` : les consignes que chaque classe cale sur le load flow
  (section ``calage`` de son fichier) ;
* :func:`instance_native` : une instance hors reseau, parametres donnes ;
* :func:`initialisation_native` : l'initialisation de la classe native dans le
  contexte d'un modele a equations (son ``amorce``) ;
* :func:`_equations` : ses equations symboliques, drapeaux de mode a 0 (le
  fonctionnement libre).
"""

from __future__ import annotations

import copy
import inspect
import math
import re
from contextlib import contextmanager
from typing import Any

import numpy as np
import sympy as sp

from g2egrid.elements import chargeur
from g2egrid.elements.modele import SchemaInvalide

__all__ = [
    "calage",
    "classe_native",
    "consignes_natives",
    "initialisation_native",
    "instance_native",
]

#: pulsation de base par defaut (50 Hz) des natifs construits hors reseau
_WB = 2 * math.pi * 50.0
#: les sorties de service natives qui font un formeur : l'angle et la vitesse
_SERVICE_ANGLE = ("theta_out",)
_SERVICE_VITESSE = ("Omega", "omega", "w")


def calage(nom: str) -> tuple[tuple[str, ...], dict[str, tuple[float, bool]]] | None:
    """Les consignes que la classe ``nom`` cale sur le load flow, lues dans la
    section ``calage`` de son fichier (``g2egrid/equipements/<nom>.json``) :
    ``(calees, non calees)`` ; les non calees sont ``{nom: (valeur,
    recalee)}`` -- ``fixees`` (``recalee`` faux) gardent leur valeur,
    ``recalees`` prennent celle de l'initialisation de la classe (voir
    ``amorce["recales"]``). ``None`` : le fichier n'en dit rien (ou la classe
    n'a pas de fichier a elle) ; les deux premieres entrees de service sont
    alors calees, les autres fixees a 0.

    Deux consignes calees exactement, choisies pour que l'initialisation
    reussisse ET que le spectre soit celui de la classe :

    * GFL1 (p_ref, q_ref) : les deux commandent P et Q.
    * GFL2 : ``q_ref`` et ``idc_ref`` (le courant continu que la source doit
      fournir, qui boucle le bilan de puissance) ; ``vdc_ref`` est un reglage
      (il ne fait que decaler l'integrateur de la boucle de tension).
    * GFM1/GFM2 : ``p_ref`` et ``ve_ref`` ; la dynamique ne voit que la somme
      ``ve_ref + nq.q_ref`` (la f.e.m. de consigne), donc ``q_ref`` est fixee
      a 0.
    * GFMdVOC : ``p_ref`` et ``q_ref`` ; ``ve_ref`` est la tension de
      reference de l'oscillateur, DONT DEPEND la dynamique
      (``p_ref/ve_ref^2``) : elle prend la valeur de la classe (recalee).
    * GFMMatching : ``p_ref`` (qui fixe l'idc de la source) et ``ve_ref`` ;
      ``q_ref`` a 0 comme pour le statisme ; ``vdc_ref`` (la frequence est
      ``w.vdc/vdc_ref``) prend la valeur de la classe.
    * IB : ``E_ref`` et ``delta_ref`` (la f.e.m. complexe) ; ``w_set``, la
      frequence imposee (celle du reseau a l'equilibre), prend celle de la
      classe.
    * machine synchrone (p_ref, v_ref), charge R-L (dp, dq).
    * convertisseurs a port continu (modele a equations seulement, comme
      :mod:`g2egrid.elements.surcharge`) : un formeur (GFM3DC, GFM4DC, onduleur
      VF) cale ``p_ref`` et ``ve_ref``, une station (GFL2DC, MMC) cale
      ``vdc_ref`` et ``q_ref``.
    * equipements purement continus : AUCUNE consigne calee (le load flow
      continu lit leur courant a la tension de leur noeud) ; leurs consignes
      prennent la valeur de l'initialisation de la classe (recalees).
    """
    from g2egrid.elements import chargeur

    try:
        c = chargeur.json_classe(str(nom)).get("calage")
    except chargeur.EquipementInvalide:
        return None
    if not isinstance(c, dict):
        return None
    calees = tuple(str(n) for n in c.get("calees") or ())
    autres = {str(n): (float(v), False) for n, v in (c.get("fixees") or {}).items()}
    autres |= {str(n): (float(v), True) for n, v in (c.get("recalees") or {}).items()}
    return calees, autres


# ------------------------------------------------------------ classes natives
def classe_native(nom: Any) -> type | None:
    """La classe native de ce nom (ou la classe elle-meme), ``None`` si elle
    n'existe pas dans :mod:`g2egrid.elements`."""
    from g2egrid import elements
    from g2egrid.noyau.element import Element

    if isinstance(nom, type):
        return nom if issubclass(nom, Element) else None
    cls = getattr(elements, str(nom), None)
    return cls if isinstance(cls, type) and issubclass(cls, Element) else None


def _pq(ctx) -> dict[str, float]:
    """``P``, ``Q`` consommes que le constructeur d'une charge demande : lus
    sur le contexte d'initialisation (injection = -consommation), ou une
    valeur d'essai."""
    if ctx is None:
        return {"P": 0.5, "Q": 0.2}
    S = complex(ctx.s.get("t", 0j))
    return {"P": -S.real, "Q": -S.imag}


#: arguments de constructeur des equipements continus que leurs parametres
#: portent sous un autre nom (``P`` -> ``P0``), et la valeur d'essai quand le
#: parametre manque (une classe ecrite avec ses defauts)
_ARGUMENTS_NATIFS: dict[str, dict[str, tuple[str, float]]] = {
    "ChargeDC_P": {"P": ("P0", 0.1)},
    "ConvertisseurDCDC": {"P": ("P0", 0.1)},
    "ChargeDC_R": {"R": ("R", 10.0)},
    # les branches : leur impedance serie (pu de la base du reseau)
    "Line": {"R": ("R", 0.01), "X": ("X", 0.1)},
    "Transformer": {"R": ("R", 0.005), "X": ("X", 0.1)},
    "LineDC": {"R": ("R", 0.01), "X": ("X", 0.02)},
}
#: les classes qui ne sont pas des EQUIPEMENTS, et pourquoi
_PAS_EQUIPEMENT = {
    "DefautDC": "un defaut n'existe qu'en simulation, pose et retire par une manoeuvre",
    "Branch": "c'est la classe commune des lignes et des transformateurs : "
    "Line ou Transformer",
}

#: arguments de constructeur que ni les parametres ni les bases ne fournissent
_EXTRAS_NATIFS = {
    "RLLoad": _pq,
    "ZLoad": _pq,
    "ILoad": _pq,
    "PLoad": _pq,
    "ChargeACPref": _pq,
}


def _construire_natif(cls: type, params: dict, kS: float, wb: float, ctx=None):
    """Une instance de ``cls`` (hors reseau) : ``Sn = kS``, ``Sb = 1`` (le
    rapport ``kS`` est tout ce qui compte), la pulsation ``wb``, ces
    ``params``, et ce que le constructeur demande en plus pour les charges."""
    sig = inspect.signature(cls.__init__)
    kw: dict[str, Any] = {}
    extras = _EXTRAS_NATIFS.get(cls.__name__)
    donnes = dict(extras(ctx)) if extras else {}
    arguments = {
        n: params.get(source, essai)
        for n, (source, essai) in _ARGUMENTS_NATIFS.get(cls.__name__, {}).items()
    }
    variadique = False
    for n, prm in sig.parameters.items():
        if n in ("self", "name", "bus", "buses"):
            continue
        if prm.kind is inspect.Parameter.VAR_KEYWORD:
            variadique = True
        elif n == "Sn":
            kw["Sn"] = kS
        elif n == "Sb":
            kw["Sb"] = 1.0
        elif n == "wb":
            kw["wb"] = wb
        elif n in donnes:
            kw[n] = donnes[n]
        elif n in params:
            kw[n] = params[n]
        elif n in arguments:
            kw[n] = arguments[n]
    if variadique:
        for k, v in params.items():
            if k not in kw and k not in ("kS", "wb"):
                kw[k] = v
    # un bus par port, alternatifs d'abord (un convertisseur : bus, bus_dc)
    bus = range(1, 1 + len(cls.ports) + len(cls.ports_dc))
    try:
        return cls("_", *bus, **kw)
    except TypeError as err:
        raise SchemaInvalide(
            f"{cls.__name__} : parametre obligatoire manquant ou invalide ({err})"
        ) from None


def initialisation_native(amorce: dict, pdict: dict, ctx) -> tuple[dict, dict]:
    """``(initialisation, parametres)`` de la classe native de ``amorce``,
    construite avec les parametres ``pdict`` du modele a blocs et initialisee
    dans le MEME contexte. Les parametres ``recales`` encore a leur valeur de
    depart ne sont pas donnes au constructeur : il les regle lui-meme.
    Leve une exception si la classe native n'existe pas ou refuse le point."""
    cls = classe_native(amorce.get("classe"))
    if cls is None:
        raise ValueError(f"classe native {amorce.get('classe')!r} inconnue")
    ctx = _ports_natifs(ctx, cls)
    recales = amorce.get("recales") or {}
    params = {
        k: v
        for k, v in pdict.items()
        if k in cls.params and not (k in recales and v == recales[k])
    }
    el = _construire_natif(
        cls, params, float(pdict.get("kS", 1.0)), float(pdict.get("wb", _WB)), ctx
    )
    init = el.initialize(ctx)
    return init, el.pdict


def _ports_natifs(ctx, cls: type):
    """Le contexte ``ctx`` d'un element decrit en JSON, ses ports renommes
    comme ceux de la classe native ``cls`` (``from``/``to`` d'un
    convertisseur -> ``t``/``dc``, ``t`` d'un equipement continu -> ``dc``...),
    dans l'ordre : alternatifs d'abord, puis continus."""
    import dataclasses

    natifs = list(cls.ports) + list(cls.ports_dc)
    noms = list(ctx.v)
    if noms == natifs or len(noms) != len(natifs):
        return ctx
    ren = dict(zip(noms, natifs))
    return dataclasses.replace(
        ctx,
        v={ren[k]: v for k, v in ctx.v.items()},
        s={ren.get(k, k): v for k, v in ctx.s.items()},
    )


# -------------------------------------------------------- equations natives
def _equations(cls: type, pdict: dict[str, float]):
    """``(f, g, h, symboles)`` de la classe, drapeaux de mode a 0.

    Les symboles portent les noms natifs ; ``symboles`` les donne par nom."""
    from types import SimpleNamespace

    ns = SimpleNamespace()
    symboles: dict[str, sp.Symbol] = {}
    for grp in (cls.params, cls.states, cls.algebs, cls.input_names()):
        for n in grp:
            symboles[n] = sp.Symbol(n, real=True)
            setattr(ns, n, symboles[n])
    kRv = pdict.get("kRv")
    # le depassement lisse de l'impedance virtuelle de limitation, ecrit avec
    # ``si`` dans le fichier, s'exporte avec ``Min`` et ``Max`` (sa forme
    # ``sans_si`` : meme valeur, meme derivee) ; les blocs ne savent pas
    # dessiner un ``Piecewise``
    ctx = chargeur.formes_sans_si() if kRv else _nul()
    with ctx:
        f, g, h = cls.equations(ns)
    libre = {
        symboles[n]: sp.Integer(0)
        for n in cls.params
        if n.startswith("mode_") or n in getattr(cls, "modes", ())
    }
    if "kRv" in symboles and not kRv:
        libre[symboles["kRv"]] = sp.Integer(0)
    return (
        [sp.sympify(e).xreplace(libre) for e in f],
        [sp.sympify(e).xreplace(libre) for e in g],
        [sp.sympify(e).xreplace(libre) for e in h],
        symboles,
    )


@contextmanager
def _nul():
    yield


def _identifiant(nom: str) -> str:
    """Un identifiant de bloc valide (lettres, chiffres, ``_``, sans ``__``)."""
    s = re.sub(r"[^0-9a-zA-Z_]", "_", str(nom))
    while "__" in s:
        s = s.replace("__", "_")
    s = s.strip("_")
    return s if s and not s[0].isdigit() else f"v_{s}"


_TENSIONS_SONDE = (
    complex(1.0, 0.0),
    complex(0.97 * math.cos(0.1), 0.97 * math.sin(0.1)),
)


def _sonder_recales(el, wb: float) -> dict[str, float]:
    """Les parametres que l'``initialize`` natif RECALCULE : ``{nom: valeur
    de depart}``. Observes sur des copies de l'element initialisees en deux
    points d'essai (:data:`_TENSIONS_SONDE`, angle de repere non nul) : est
    recale ce que l'un ou l'autre change."""
    from g2egrid.noyau.element import InitContext

    avant = dict(el.pdict)
    out: dict[str, float] = {}
    for k, v in enumerate(_TENSIONS_SONDE):
        essai = copy.deepcopy(el)
        tensions: dict[str, Any] = {pt: v for pt in el.ports}
        tensions |= {pt: (1.0, 0.98)[k] for pt in el.ports_dc}
        ctx = InitContext(
            v=tensions,
            s={pt: complex(0.6, 0.1) for pt in el.ports},
            w=1.0,
            f0=wb / (2 * math.pi),
            theta_g=0.3,
        )
        try:
            essai.initialize(ctx)
        except Exception:  # noqa: BLE001, S112 - une sonde qui echoue ne recale rien
            continue
        for k, x in essai.pdict.items():
            if np.isfinite(x) and np.isfinite(avant[k]) and x != avant[k]:
                out.setdefault(k, float(avant[k]))
    return out


def _resoudre(g: sp.Expr, z: sp.Symbol) -> sp.Expr | None:
    """``z`` tire de ``g = 0`` quand ``g`` est lineaire en ``z`` (coefficient
    non nul), ``None`` sinon."""
    a = sp.diff(g, z)
    if a == 0 or a.has(z):
        return None
    return -g.xreplace({z: sp.Integer(0)}) / a


def instance_native(
    classe_ou_nom: Any,
    parametres: dict[str, float] | None = None,
    f0: float = 50.0,
):
    """Une instance de la classe native (hors reseau), ``parametres`` donnes :
    ``kS = 1``, pulsation de base ``2 pi f0`` (voir :func:`_controler_classe`
    pour les classes admises)."""
    cls = classe_native(classe_ou_nom)
    if cls is None:
        raise SchemaInvalide(f"classe native {classe_ou_nom!r} inconnue")
    _controler_classe(cls)
    parametres = dict(parametres or {})
    connus = set(cls.params) | set(inspect.signature(cls.__init__).parameters)
    for k, v in parametres.items():
        if k not in connus:
            raise SchemaInvalide(f"{cls.__name__} : parametre {k!r} inconnu")
        if (
            isinstance(v, bool)
            or not isinstance(v, (int, float))
            or not math.isfinite(v)
        ):
            raise SchemaInvalide(
                f"{cls.__name__} : parametre {k} = {v!r} (un nombre fini est attendu)"
            )
    el = _construire_natif(cls, parametres, 1.0, 2 * math.pi * float(f0))
    # Un parametre DONNE prime sur le reglage automatique du constructeur :
    # le GFM natif recalcule KpVL, KiVL, KpCL, KiCL depuis wb, et des gains
    # lus sur un element d'un reseau a 60 Hz seraient sinon remplaces par
    # ceux de f0 (14 % d'ecart de spectre sur wscc9_gfm).
    for k, v in (parametres or {}).items():
        if k in el.pdict and k not in ("kS", "wb"):
            el.set_param(k, float(v))
    return el


def _controler_classe(cls: type) -> None:
    """Refuse une classe que le modele a equations ne sait pas porter, avec
    la raison : il faut un port alternatif ``t``, un port continu, un de
    chaque, ou deux ports de meme genre (une branche)."""
    if cls.__name__ in _PAS_EQUIPEMENT:
        raise SchemaInvalide(
            f"{cls.__name__} n'est pas un equipement : {_PAS_EQUIPEMENT[cls.__name__]}"
        )
    ac, dc = tuple(cls.ports), tuple(cls.ports_dc)
    branche = (ac == ("f", "t") and not dc) or (not ac and dc == ("f", "t"))
    if not ((ac == ("t",) and len(dc) <= 1) or (not ac and len(dc) == 1) or branche):
        raise SchemaInvalide(
            f"{cls.__name__} a {len(ac)} port(s) alternatif(s) "
            f"({', '.join(ac) or 'aucun'}) et {len(dc)} port(s) continu(s) "
            f"({', '.join(dc) or 'aucun'}) : un equipement a un port "
            "alternatif t, un port continu, un de chaque, ou deux ports de "
            "meme genre (f, t : une branche)"
        )
    if ac == ("t",) and calage(cls.__name__) is None and len(cls.svc_inputs) < 2:
        raise SchemaInvalide(
            f"{cls.__name__} a {len(cls.svc_inputs)} entree(s) de service "
            f"({', '.join(cls.svc_inputs) or 'aucune'}) : son port "
            "alternatif se cale au load flow par deux consignes (P et Q)"
        )


def consignes_natives(
    nom_classe: str, entrees_svc: list[str], reduit: bool = False
) -> tuple[tuple[str, ...], dict[str, tuple[float, bool]]]:
    """``(calees, fixes)`` des entrees de service d'une classe native : voir
    :func:`calage` (les deux premieres sont calees pour une classe qui n'en
    dit rien ou une variante ``reduire``)."""
    calees, fixes = calage(nom_classe) or (
        tuple(entrees_svc[:2]),
        {n: (0.0, False) for n in entrees_svc[2:]},
    )
    if (
        reduit
        or any(n not in entrees_svc for n in calees)
        or any(n not in entrees_svc for n in fixes)
    ):
        calees, fixes = (
            tuple(entrees_svc[:2]),
            {n: (0.0, False) for n in entrees_svc[2:]},
        )
    return tuple(calees), dict(fixes)


def _apparier(g: list[sp.Expr], z: list[sp.Symbol]) -> list[int]:
    """Pour chaque variable algebrique ``k``, l'indice de l'equation qui la
    definit : ``g[k]`` quand elle la contient (le cas des classes de la
    bibliotheque), un appariement structurel sinon."""
    n = len(z)
    if all(g[k].has(z[k]) for k in range(n)):
        return list(range(n))
    from scipy.optimize import linear_sum_assignment

    cout = np.array(
        [[0.0 if g[i].has(z[j]) else 1e6 for j in range(n)] for i in range(n)]
    )
    _lignes, colonnes = linear_sum_assignment(cout.T)
    return [int(i) for i in colonnes]
