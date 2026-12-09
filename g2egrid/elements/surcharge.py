"""La SURCHARGE D'EQUATIONS : les equations dynamiques d'un equipement natif
remplacees SUR PLACE par un modele a equations (FR-052, etendu a tous les
equipements).

Un equipement a un seul port alternatif se modifie en passant dans
``T_Blocs`` (voir :mod:`g2egrid.reseau.equations_reseau`). Les autres ne le
peuvent pas : leur ligne de table porte ce que ``T_Blocs`` ne sait pas dire
-- le bus continu et le mode de conduite (``T_VSCs``) d'un convertisseur
raccorde a un reseau continu (``GFM3DC``, ``GFM4DC``, ``GFL2DC``, ``MMC``),
le noeud continu d'un convertisseur DC/DC ou d'une charge continue,
l'admittance du Y-bus d'une reactance shunt. Ils restent donc a leur place,
et seules leurs EQUATIONS changent : ``Tables.EQUATIONS_PAR_ELEMENT`` donne,
par nom d'element, le modele a equations qui remplace celles de sa classe, et
l'assembleur l'applique (:func:`appliquer_equations_par_element`).

LE MODELE -- celui de :mod:`g2egrid.elements.modele_json`, avec en plus
``"surcharge": {"classe": ...}``, la classe native surchargee ::

    {"genre": "equations", "nom": "GFM3DC_GFM5",
     "surcharge": {"classe": "GFM3DC"},
     "parametres": {"KpCL": 0.4, ...},
     "consignes": [{"nom": "p_ref"}, {"nom": "q_ref"}, {"nom": "ve_ref"}],
     "etats": [{"nom": "theta", "derivee": "wb*(omega - w)"}, ...],
     "algebriques": [{"nom": "omega", "expr": "mp*(p_ref - pm) + w"}, ...],
     "sorties": {"id": "...", "iq": "...", "i_dc": "...",
                 "theta": "theta", "w": "omega"}}

LES NOMS -- ceux de la classe native (etats, variables algebriques,
consignes, parametres), les signaux nommes de sa fiche (``v_gd``, ``p_e``,
``isd_ref``...), et les entrees du reseau : ``vd``, ``vq``, ``V`` pour le
port alternatif ``t``, ``v_<p>`` pour un port continu ``p`` (``v_dc``), ``w``
(vitesse du repere) et ``theta_g``. LES SORTIES -- le courant injecte a
chaque port (``id``, ``iq``, ``i_<p>``) et, pour un formeur, son angle
``theta`` et sa vitesse ``w`` ; les autres sorties de service (puissances,
tensions mesurees) restent celles du modele natif.

CE QUI EST GARDE -- la ligne de table, donc le load flow (le load flow
continu lit le courant que rend le modele surcharge), les parametres de
l'element (``PARAMS_PAR_ELEMENT`` compris : les valeurs ecrites dans le modele
ne sont que montrees), les etats et variables algebriques natifs : leur
equation se change, ils ne se retirent pas. On peut en ajouter.

L'INITIALISATION -- celle de la classe native, puis un Newton sur
``f = 0``, ``g = 0`` et le courant alternatif du load flow, qui recale les
deux consignes que la classe cale sur le load flow (``p_ref`` et ``ve_ref``
d'un formeur, ``vdc_ref`` et ``q_ref`` d'une station...). Un modele inchange
rend exactement l'equilibre, et donc le spectre, natifs. Un element continu
sans port alternatif n'a rien a recaler : le load flow continu lit le courant
de son modele.

UNE LIMITE -- comme tout modele a equations, la surcharge decrit le
fonctionnement LIBRE de l'element : limitations, saturations et blocage du
convertisseur (``bloque``) ne sont pas repris, et la simulation temporelle n'a
plus de gardes pour lui.
"""

from __future__ import annotations

import copy
import hashlib
import json
import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import sympy as sp

from g2egrid.elements.modele import _APPELS, _CONSTANTES, SchemaInvalide, _nom_ok

__all__ = [
    "CompilationSurcharge",
    "appliquer_equations_par_element",
    "classe_surchargee",
    "compiler_surcharge",
    "entrees_surcharge",
    "est_surcharge",
    "lire_equations_par_element",
    "modele_surcharge",
    "surchargeable",
    "surcharger",
]

#: les sorties de service d'un formeur que le modele peut donner lui-meme
_SERVICE_ANGLE = ("theta_out",)
_SERVICE_VITESSE = ("Omega", "omega", "w")
#: residu au-dessous duquel le point natif EST l'equilibre du modele (rien a
#: recaler), et residu maximal admis apres le Newton
_EXACT = 1e-10
_TOLERANCE = 1e-8


def est_surcharge(modele: Any) -> bool:
    """Vrai pour un modele de surcharge (``"surcharge": {"classe": ...}``)."""
    return isinstance(modele, dict) and isinstance(modele.get("surcharge"), dict)


def surchargeable(cls: type) -> str | None:
    """Pourquoi la classe ne se surcharge pas, ``None`` si elle se surcharge :
    un noeud (aucun port) ou une branche (deux ports) ne sont pas des
    equipements ; un port alternatif autre que ``t`` n'existe pas chez eux."""
    if not cls.ports and not cls.ports_dc:
        return f"{cls.__name__} est un noeud du reseau"
    if len(cls.ports) > 1 or len(cls.ports_dc) > 1:
        return f"{cls.__name__} est une branche a deux ports"
    if cls.ports and tuple(cls.ports) != ("t",):
        return f"{cls.__name__} a un port alternatif {cls.ports[0]!r} (attendu : t)"
    return None


def _classe_native(nom: Any) -> type:
    from g2egrid.elements.natifs import classe_native

    cls = classe_native(nom)
    if cls is None:
        raise SchemaInvalide(f"classe native {nom!r} inconnue")
    return cls


def classe_du_modele(modele: dict) -> type:
    """La classe native que ``modele`` surcharge."""
    s = modele.get("surcharge")
    if not isinstance(s, dict) or not s.get("classe"):
        raise SchemaInvalide(
            'un modele de surcharge porte "surcharge": {"classe": <classe native>}'
        )
    cls = _classe_native(str(s["classe"]))
    raison = surchargeable(cls)
    if raison:
        raise SchemaInvalide(f"{raison} : ses equations ne se surchargent pas")
    return cls


def entrees_surcharge(cls: type) -> list[str]:
    """Les entrees du reseau qu'une expression du modele peut nommer."""
    out = []
    if "t" in cls.ports:
        out += ["vd", "vq", "V"]
    out += ["w", "theta_g"]
    out += [f"v_{p}" for p in cls.ports_dc]
    return out


def sorties_de_port(cls: type) -> list[str]:
    """Les sorties de port du modele, dans l'ordre de ``h`` de la classe."""
    out = ["id", "iq"] if "t" in cls.ports else []
    return out + [f"i_{p}" for p in cls.ports_dc]


def services_du_modele(cls: type) -> dict[str, str]:
    """``{sortie du modele: sortie de service native}`` : l'angle ``theta`` et
    la vitesse ``w`` d'un formeur (les deux, ou aucune)."""
    angle = next((s for s in cls.svc_outputs if s in _SERVICE_ANGLE), None)
    vitesse = next((s for s in cls.svc_outputs if s in _SERVICE_VITESSE), None)
    if angle is None or vitesse is None:
        return {}
    return {"theta": angle, "w": vitesse}


# ----------------------------------------------------------- compilation
@dataclass
class CompilationSurcharge:
    """Un modele de surcharge lu et verifie, sur les symboles du moteur
    (``vd_t``, ``vq_t``, ``w_ref``, ``theta_g``, ``v_<p>``)."""

    nom: str
    classe: type
    parametres: dict[str, float]
    etats: list[str]
    algebriques: list[str]
    consignes: list[str]
    f: list[sp.Expr]
    g: list[sp.Expr]
    #: les sorties du modele, dans l'ordre de ``sorties``
    h: list[sp.Expr]
    sorties: list[str]
    #: variable algebrique explicite -> son expression
    explicites: dict[str, sp.Expr]
    departs: dict[str, float] = field(default_factory=dict)
    #: pour la comparaison avec une :class:`~g2egrid.elements.modele.Compilation`
    valeurs: dict[str, sp.Expr] = field(default_factory=dict)


def compiler_surcharge(modele: dict) -> CompilationSurcharge:
    """Lit et verifie un modele de surcharge ; leve :class:`SchemaInvalide`
    avec la raison (et le nom de l'equation en cause)."""
    from g2egrid.elements.modele_json import (
        _lire,
        est_modele_equations,
        verifier_forme_equations,
    )

    if not est_modele_equations(modele):
        raise SchemaInvalide('un modele a equations porte "genre": "equations"')
    verifier_forme_equations(modele)
    cls = classe_du_modele(modele)
    nom = str(modele.get("nom") or cls.__name__)
    if not _nom_ok(nom):
        raise SchemaInvalide(
            f"nom de modele {nom!r} : lettres, chiffres et _ seulement"
        )
    params = list(cls.params)
    valeurs = {}
    for k, v in (modele.get("parametres") or {}).items():
        if k not in params:
            raise SchemaInvalide(
                f"parametre {k!r} : {cls.__name__} ne l'a pas (un element modifie "
                "sur place garde les parametres de sa classe)"
            )
        try:
            valeurs[k] = float(v)
        except (TypeError, ValueError):
            raise SchemaInvalide(
                f"parametre {k!r} : {v!r} n'est pas un nombre"
            ) from None
    consignes = list(cls.svc_inputs)
    lues = modele.get("consignes")
    if lues is not None:
        noms_c = [c if isinstance(c, str) else c.get("nom") for c in lues]
        if sorted(map(str, noms_c)) != sorted(consignes):
            raise SchemaInvalide(
                f"consignes {noms_c} : un element modifie sur place garde celles "
                f"de sa classe ({', '.join(consignes) or 'aucune'})"
            )
    entrees = entrees_surcharge(cls)
    interdits = set(entrees) | set(_APPELS) | _CONSTANTES | {"vd_t", "vq_t", "w_ref"}

    def nom_variable(n: Any, role: str) -> str:
        n = str(n)
        if not _nom_ok(n):
            raise SchemaInvalide(f"{role} {n!r} : nom invalide (lettres, chiffres, _)")
        if n in interdits:
            raise SchemaInvalide(
                f"{role} {n!r} : nom reserve (entrees du reseau "
                f"{', '.join(entrees)}, fonctions)"
            )
        if n in params:
            raise SchemaInvalide(f"{role} {n!r} : c'est un parametre de {cls.__name__}")
        if n in consignes:
            raise SchemaInvalide(f"{role} {n!r} : c'est une consigne de {cls.__name__}")
        return n

    etats = [nom_variable(e.get("nom"), "etat") for e in modele.get("etats") or []]
    algebs = [
        nom_variable(a.get("nom"), "variable algebrique")
        for a in modele.get("algebriques") or []
    ]
    tous = etats + algebs
    doubles = sorted({n for n in tous if tous.count(n) > 1})
    if doubles:
        raise SchemaInvalide(f"nom(s) en double : {', '.join(doubles)}")
    for n in cls.states:
        if n not in etats:
            raise SchemaInvalide(
                f"l'etat natif {n!r} de {cls.__name__} ne se retire pas d'un element "
                "modifie sur place : changer son equation (d" + n + "/dt = 0 par "
                "exemple) ou revenir au modele natif"
            )
    for n in cls.algebs:
        if n not in algebs:
            raise SchemaInvalide(
                f"la variable algebrique native {n!r} de {cls.__name__} ne se retire "
                "pas d'un element modifie sur place : changer son equation"
            )
    noms = set(tous) | set(consignes) | set(params) | set(entrees)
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

    f: list[sp.Expr] = []
    for n, e in zip(etats, modele.get("etats") or []):
        f.append(_lire(e.get("derivee"), noms, f"d{n}/dt"))
        depart(e, n)
    g: list[sp.Expr] = []
    explicites: dict[str, sp.Expr] = {}
    for n, a in zip(algebs, modele.get("algebriques") or []):
        if a.get("implicite"):
            g.append(_lire(a.get("residu"), noms, f"0 = residu de {n}"))
        else:
            if a.get("expr") is None:
                raise SchemaInvalide(
                    f"{n} : une variable algebrique porte une expression (expr) "
                    'ou un residu (residu, "implicite": true)'
                )
            r = _lire(a.get("expr"), noms, n)
            explicites[n] = r
            g.append(sp.Symbol(n) - r)
        depart(a, n)
    sorties_txt = dict(modele.get("sorties") or {})
    ports = sorties_de_port(cls)
    services = services_du_modele(cls)
    admises = ports + list(services)
    inconnues = sorted(set(sorties_txt) - set(admises))
    if inconnues:
        raise SchemaInvalide(
            f"sortie(s) {inconnues} inconnue(s) pour {cls.__name__} (attendu : "
            f"{', '.join(admises)})"
        )
    manquantes = [k for k in ports if k not in sorties_txt]
    if manquantes:
        raise SchemaInvalide(
            f"sortie(s) {manquantes} manquante(s) : le courant injecte a chaque port "
            f"de {cls.__name__} ({', '.join(ports)})"
        )
    sorties = [k for k in admises if k in sorties_txt]
    h = [_lire(sorties_txt[k], noms, f"sortie {k}") for k in sorties]
    return CompilationSurcharge(
        nom=nom,
        classe=cls,
        parametres=valeurs,
        etats=etats,
        algebriques=algebs,
        consignes=consignes,
        f=f,
        g=g,
        h=h,
        sorties=sorties,
        explicites=explicites,
        departs=departs,
    )


# ---------------------------------------------------------- la classe
_CLASSES: dict[str, type] = {}


def empreinte(modele: dict) -> str:
    """Ce qui fait la classe : les equations, pas les valeurs montrees des
    parametres ni le nom (deux elements aux memes equations partagent la meme
    classe, donc la meme compilation)."""
    utile = {k: v for k, v in modele.items() if k not in ("parametres", "nom")}
    brut = json.dumps(utile, sort_keys=True, default=str).encode()
    return hashlib.sha1(brut).hexdigest()[:12]


def _substituer(
    explicites: dict[str, sp.Expr], natives: set[str]
) -> tuple[dict[sp.Symbol, sp.Expr], list[str]]:
    """Les variables algebriques explicites QUI NE SONT PAS natives (les
    signaux nommes de la fiche, celles qu'on ajoute) sont remplacees par leur
    expression : la classe garde la taille du modele natif. Rend
    ``(substitution, gardees)`` -- ``gardees`` : celles d'une boucle
    algebrique, qui restent des variables."""
    candidats = {n: e for n, e in explicites.items() if n not in natives}
    resolues: dict[str, sp.Expr] = {}
    gardees: set[str] = set()

    def resoudre(n: str, pile: tuple[str, ...]) -> sp.Expr | None:
        if n in resolues:
            return resolues[n]
        if n in gardees or n in pile:
            return None
        e = candidats[n]
        sub = {}
        for s in e.free_symbols:
            if s.name in candidats:
                v = resoudre(s.name, (*pile, n))
                if v is not None:
                    sub[s] = v
        e = e.xreplace(sub) if sub else e
        if any(s.name == n for s in e.free_symbols):
            gardees.add(n)
            return None
        resolues[n] = e
        return e

    for n in candidats:
        if resoudre(n, ()) is None:
            gardees.add(n)
    # une variable gardee ne se substitue pas : ce qui l'emploie la garde
    subst = {sp.Symbol(n): e for n, e in resolues.items() if n not in gardees}
    for _ in range(len(subst) + 1):
        avant = subst
        subst = {k: v.xreplace(avant) for k, v in avant.items()}
        if subst == avant:
            break
    return subst, [n for n in explicites if n in gardees]


def classe_surchargee(modele: dict) -> type:
    """La sous-classe de la classe native dont les equations sont celles de
    ``modele`` (mise en cache par empreinte). Elle garde le NOM de la classe
    native (la fiche, les descriptions, ``isinstance`` la reconnaissent), ses
    parametres, ses consignes, ses ports ; son modele compile porte un nom
    propre. Un modele deja vu (meme classe, memes equations) ne se recompile
    pas : l'assemblage d'un reseau ou dix stations partagent les memes
    equations ne les lit qu'une fois."""
    natif = classe_du_modele(modele)
    cle = f"{natif.__module__}.{natif.__qualname__}:{empreinte(modele)}"
    if cle in _CLASSES:
        return _CLASSES[cle]
    c = compiler_surcharge(modele)
    subst, _gardees = _substituer(c.explicites, set(natif.algebs))
    substituees = {s.name for s in subst}
    ajouts_etats = [n for n in c.etats if n not in natif.states]
    etats = list(natif.states) + ajouts_etats
    algebs_modele = [
        n for n in c.algebriques if n in natif.algebs or n not in substituees
    ]
    ajouts_algebs = [n for n in algebs_modele if n not in natif.algebs]
    algebs = list(natif.algebs) + ajouts_algebs
    f_nom = {n: e.xreplace(subst) for n, e in zip(c.etats, c.f)}
    g_nom = {n: e.xreplace(subst) for n, e in zip(c.algebriques, c.g)}
    f = [f_nom[n] for n in etats]
    g = [g_nom[n] for n in algebs]
    h_nom = {k: e.xreplace(subst) for k, e in zip(c.sorties, c.h)}
    ports = sorties_de_port(natif)
    h_ports = [h_nom[k] for k in ports]
    services = {
        natif_svc: h_nom[k]
        for k, natif_svc in services_du_modele(natif).items()
        if k in h_nom
    }
    besoin_natif = any(s not in services for s in natif.svc_outputs)
    n_port = natif.n_port_signaux()
    noms_libres = sorted(
        {s.name for e in (*f, *g, *h_ports, *services.values()) for s in e.free_symbols}
    )
    equations_natives = natif.equations

    def equations(s):
        sub = {sp.Symbol(n): getattr(s, n) for n in noms_libres}
        ff = [e.xreplace(sub) for e in f]
        gg = [e.xreplace(sub) for e in g]
        hh = [e.xreplace(sub) for e in h_ports]
        h_nat = equations_natives(s)[2] if besoin_natif else None
        for k, nom_s in enumerate(natif.svc_outputs):
            if nom_s in services:
                hh.append(services[nom_s].xreplace(sub))
            else:
                hh.append(h_nat[n_port + k])
        return ff, gg, hh

    calees = _calees(natif)
    departs = {n: v for n, v in c.departs.items() if n in ajouts_etats + ajouts_algebs}

    def initialize(self, ctx):
        init = natif.initialize(self, ctx)
        return _caler(self, _CLASSES[cle], natif, calees, departs, init, ctx)

    def gardes(self, cm, x, z, u, p):
        return []

    cls = type(
        natif.__name__,
        (natif,),
        {
            "__doc__": natif.__doc__,
            "__module__": natif.__module__,
            "model_name": f"{natif.model_name or natif.__name__}[equations:{cle[-12:]}]",
            "states": tuple(etats),
            "algebs": tuple(algebs),
            "equations": staticmethod(equations),
            "initialize": initialize,
            "gardes": gardes,
            "modes": (),
            "_classe_native": natif,
            "_modele_surcharge": copy.deepcopy(modele),
            "_ajouts": tuple(ajouts_etats + ajouts_algebs),
            "_calees": calees,
        },
    )
    _CLASSES[cle] = cls
    return cls


def _calees(natif: type) -> tuple[str, ...]:
    """Les consignes que l'initialisation recale (au plus deux, celles d'un
    element a port alternatif : le courant du load flow en donne deux)."""
    if "t" not in natif.ports:
        return ()
    from g2egrid.elements.natifs import calage

    # celles que le fichier de l'equipement declare (section ``calage``), les
    # deux premieres entrees de service sinon
    voulues = (calage(natif.__name__) or (tuple(natif.svc_inputs[:2]), {}))[0]
    return tuple(n for n in voulues if n in natif.svc_inputs)[:2]


def _caler(el, cls: type, natif: type, calees, departs, init: dict, ctx) -> dict:
    """L'equilibre du modele surcharge, a partir de celui de la classe native :
    ``f = 0``, ``g = 0`` et, pour un element a port alternatif, le courant
    injecte du load flow ; inconnues : etats, variables algebriques et les
    consignes ``calees``. Rien ne bouge si le point natif l'est deja."""
    for n in cls._ajouts:
        init.setdefault(n, float(departs.get(n, 0.0)))
    cm = cls.compiled()
    p = np.array([float(el.pdict[k]) for k in cls.params])
    u = el.build_u0(init, ctx)
    x = np.array([float(init[n]) for n in cls.states])
    z = np.array([float(init[n]) for n in cls.algebs])
    ic = [cls.svc_inputs.index(n) for n in calees]
    nx, nz = len(x), len(z)
    cible = None
    if "t" in natif.ports:
        S, V = ctx.s.get("t"), ctx.v.get("t")
        if S is not None and V is not None and abs(complex(V)) > 1e-12:
            i = (complex(S) / complex(V)).conjugate()
            cible = np.array([i.real, i.imag])
        else:  # pas de puissance attribuee : le courant du point natif
            cmn = natif.compiled()
            xn = np.array([float(init[n]) for n in natif.states])
            zn = np.array([float(init[n]) for n in natif.algebs])
            cible = np.asarray(cmn.h(xn, zn, u, p), dtype=float)[:2]

    def morceaux(w):
        uu = u.copy()
        uu[ic] = w[nx + nz :]
        return w[:nx], w[nx : nx + nz], uu

    def F(w):
        xx, zz, uu = morceaux(w)
        r = [cm.f(xx, zz, uu, p), cm.g(xx, zz, uu, p)]
        if cible is not None:
            r.append(cm.h(xx, zz, uu, p)[:2] - cible)
        return np.concatenate(r)

    def J(w):
        xx, zz, uu = morceaux(w)
        lignes = [
            np.hstack(
                (
                    cm.fx(xx, zz, uu, p),
                    cm.fz(xx, zz, uu, p),
                    cm.fu(xx, zz, uu, p)[:, ic],
                )
            ),
            np.hstack(
                (
                    cm.gx(xx, zz, uu, p),
                    cm.gz(xx, zz, uu, p),
                    cm.gu(xx, zz, uu, p)[:, ic],
                )
            ),
        ]
        if cible is not None:
            lignes.append(
                np.hstack(
                    (
                        cm.hx(xx, zz, uu, p)[:2],
                        cm.hz(xx, zz, uu, p)[:2],
                        cm.hu(xx, zz, uu, p)[:2, ic],
                    )
                )
            )
        return np.vstack(lignes)

    w = np.concatenate((x, z, u[ic]))
    r = F(w)
    n = float(np.max(np.abs(r))) if r.size else 0.0
    if not np.isfinite(n) or n > _EXACT:
        for _ in range(60):
            if np.isfinite(n) and n < 1e-13:
                break
            try:
                dw = np.linalg.lstsq(J(w), -r, rcond=None)[0]
            except (np.linalg.LinAlgError, ValueError):
                break
            pas = 1.0
            while pas > 1e-6:
                r2 = F(w + pas * dw)
                n2 = float(np.max(np.abs(r2))) if r2.size else 0.0
                if np.isfinite(n2) and n2 < n:
                    break
                pas /= 2
            else:
                break
            w, r, n = w + pas * dw, r2, n2
        if not np.isfinite(n) or n > _TOLERANCE:
            quoi = (
                f" et le courant du load flow (consignes recalees : "
                f"{', '.join(calees) or 'aucune'})"
                if cible is not None
                else ""
            )
            raise RuntimeError(
                f"{el.name} : les equations modifiees n'ont pas d'equilibre au point "
                f"du load flow (residu {n:.1e} sur f = 0, g = 0{quoi}). Revoir la "
                "modification, ou donner un depart aux variables ajoutees"
            )
    xx, zz, uu = morceaux(w)
    for k, nom in enumerate(cls.states):
        init[nom] = float(xx[k])
    for k, nom in enumerate(cls.algebs):
        init[nom] = float(zz[k])
    for k, nom in zip(ic, calees):
        init[nom] = float(uu[k])
    return init


# ------------------------------------------------------- un element
def surcharger(el, modele: dict) -> None:
    """``el`` (un element natif deja construit) prend les equations de
    ``modele`` : il change de classe, garde ses parametres et ses bus. Leve
    :class:`SchemaInvalide` si le modele est faux ou n'est pas celui de sa
    classe."""
    natif = getattr(type(el), "_classe_native", type(el))
    voulu = (modele.get("surcharge") or {}).get("classe")
    if voulu != natif.__name__:
        raise SchemaInvalide(
            f"{el.name} est un {natif.__name__}, le modele surcharge un {voulu}"
        )
    if hasattr(type(el), "_classe_complete"):
        raise SchemaInvalide(
            f"{el.name} a deja des dynamiques simplifiees : surcharger ses "
            "equations d'abord"
        )
    el.__class__ = classe_surchargee(modele)
    el.x0 = el.z0 = el.u0 = None


def appliquer_equations_par_element(net, surcharges: dict[str, dict]) -> None:
    """Applique a chaque element ses equations surchargees
    (``Tables.EQUATIONS_PAR_ELEMENT``), apres sa construction et ses
    parametres propres, avant les simplifications. Un element absent (ouvert
    par un disjoncteur, retire) est ignore ; un element d'une autre classe
    que celle du modele (son type a change) aussi, et ``net.surcharges_ignorees``
    le dit. Un modele faux leve ``ValueError`` avec la raison."""
    if not hasattr(net, "surcharges_ignorees"):
        net.surcharges_ignorees = []
    if not surcharges:
        return
    par_nom = {el.name: el for el in net.all_elements}
    for nom, modele in surcharges.items():
        el = par_nom.get(str(nom))
        if el is None:
            continue
        natif = getattr(type(el), "_classe_native", type(el))
        voulu = (
            (modele.get("surcharge") or {}).get("classe")
            if isinstance(modele, dict)
            else None
        )
        if voulu != natif.__name__:
            net.surcharges_ignorees.append(
                (
                    str(nom),
                    "equations",
                    (
                        f"equations ecrites pour un {voulu}, l'element est un "
                        f"{natif.__name__}"
                    ),
                )
            )
            continue
        try:
            surcharger(el, modele)
        except SchemaInvalide as err:
            raise ValueError(f"EQUATIONS_PAR_ELEMENT[{nom!r}] : {err}") from None


def lire_equations_par_element(valeur: Any) -> dict[str, dict]:
    """``EQUATIONS_PAR_ELEMENT`` lu d'un fichier ou d'une requete : un objet
    ``{element: modele de surcharge}`` (la forme seulement ; les equations se
    verifient a l'assemblage)."""
    if valeur is None:
        return {}
    if not isinstance(valeur, dict):
        # ValueError comme toute donnee de reseau refusee : le transport en
        # fait une 422 avec ce message
        raise ValueError(  # noqa: TRY004
            "EQUATIONS_PAR_ELEMENT est un objet {element: modele}"
        )
    out: dict[str, dict] = {}
    for nom, modele in valeur.items():
        if not est_surcharge(modele) or modele.get("genre") != "equations":
            raise ValueError(
                f"EQUATIONS_PAR_ELEMENT[{nom!r}] : un modele a equations "
                '("genre": "equations") qui porte "surcharge": {"classe": ...}'
            )
        out[str(nom)] = copy.deepcopy(modele)
    return out


# ------------------------------------------------------ le modele natif
def modele_surcharge(el) -> dict:
    """Le modele de surcharge d'un element natif deja construit : ses
    equations ecrites comme sa fiche quand il en a une (signaux nommes,
    rangees par sous-systeme), developpees sinon."""
    from g2egrid.elements.modele_json import equations_depuis_instance

    return equations_depuis_instance(el, surcharge=True)
