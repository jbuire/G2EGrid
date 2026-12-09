"""Les resultats d'un point de fonctionnement : topologie, load flow, modes, detail d'un mode, signaux, equations, fiches.

Partie de :mod:`g2egrid_api.analyse` (ancien ``analyse.py``, decoupe le 2026-10-28)."""

from __future__ import annotations

import numpy as np

from g2egrid.analyse import modal
from g2egrid.analyse.sensibilites import sensibilites as sensibilites_parametriques
from g2egrid.reseau import disjoncteurs as disj
from g2egrid.reseau.flux import flux_branches
from g2egrid.reseau.network import Network
from g2egrid.reseau.tables import Tables
from g2egrid.temporel import (
    GENRES_MANOEUVRE,
    Evenement,
    Manoeuvre,
    ModeleNonLineaire,
    Trajectoire,
)
from g2egrid.temporel import mesures as mesures_physiques

from ._commun import EQUIPEMENTS, JAUGE, Assemble
from .assemblage import construire
from .catalogue_api import _positions


# --------------------------------------------------------------- resultats
def topologie(t: Tables, positions: dict | None = None) -> dict:
    """Bus, branches et equipements, pour le schema."""
    pos = positions or _positions(t)
    equip: dict[int, list[dict]] = {}
    for fam, spec in EQUIPEMENTS.items():
        for r in getattr(t, spec["table"]):
            b = int(r[1])
            equip.setdefault(b, []).append(
                {
                    "famille": fam,
                    "id": r[0],
                    "couleur": spec["couleur"],
                    "ligne": list(r),
                }
            )
    bus = []
    for r in t.Y_DER:
        b = int(r[0])
        bus.append(
            {
                "id": b,
                "type": int(r[1]),
                "Un": float(r[2]),
                "V": float(r[3]),
                "Pg": float(r[5]),
                "Pl": float(r[7]),
                "Ql": float(r[8]),
                "equipements": equip.get(b, []),
                "x": pos.get(str(b), pos.get(b, (0.5, 0.5)))[0],
                "y": pos.get(str(b), pos.get(b, (0.5, 0.5)))[1],
            }
        )
    branches = []
    for nom, genre in (
        ("T_Lines_SI", "ligne"),
        ("T_Lines_pu", "ligne"),
        ("T_Transfos", "transfo"),
    ):
        for r in getattr(t, nom):
            branches.append(
                {
                    "table": nom,
                    "genre": genre,
                    "id": r[0],
                    "de": int(r[1]),
                    "vers": int(r[2]),
                    "ligne": list(r),
                }
            )
    return {
        "bus": bus,
        "branches": branches,
        "positions": {str(k): list(v) for k, v in pos.items()},
    }


def loadflow(t: Tables) -> dict:
    a = construire(t)
    lf, net = a.lf, a.net
    idx = net._bus_index()
    ydr = {int(r[0]): r for r in t.Y_DER}
    bus = []
    for b, i in sorted(idx.items()):
        r = ydr.get(int(b))
        bus.append(
            {
                "id": b,
                "type": int(r[1]) if r is not None else 3,
                "V": float(abs(lf.V[i])),
                "angle": float(np.degrees(np.angle(lf.V[i]))),
                "P": float(lf.S[i].real),
                "Q": float(lf.S[i].imag),
                # la charge du bus, pour que l'onglet puisse rendre la
                # PRODUCTION (P net + charge) et non la seule injection nette
                "Pl": float(r[7]) / t.Sb if r is not None else 0.0,
                "Ql": float(r[8]) / t.Sb if r is not None else 0.0,
            }
        )
    # les transits, pour les dessiner sur le schema : ce qu'on lit d'abord sur
    # un plan de reseau, ce n'est pas une tension, c'est ce qui passe ou
    transits = [
        {
            "nom": tr.nom,
            "de": tr.de,
            "vers": tr.vers,
            "P_de": tr.P_de,
            "Q_de": tr.Q_de,
            "P_vers": tr.P_vers,
            "Q_vers": tr.Q_vers,
            "pertes": tr.pertes,
        }
        for tr in flux_branches(net, lf)
    ]
    return {
        "branches": transits,
        "converge": bool(lf.converged),
        "iterations": int(lf.iterations),
        "mismatch": float(lf.mismatch),
        "bus": bus,
        # les noeuds continus : le point de fonctionnement d'un statisme Vdc-P
        # se lit sur sa caracteristique (inspecteur de l'atelier)
        "bus_dc": [
            {"id": int(b), "V": float(v)}
            for b, v in zip(sorted(net.bus_specs_dc), getattr(lf, "Vdc", []))
        ],
        "pertes_P": float(lf.S.real.sum()),
        "pertes_Q": float(lf.S.imag.sum()),
    }


def _domaines_modes(net, ss):
    """Le DOMAINE de chaque mode (alternatif, continu, couple), des qu'il y a
    un reseau continu : c'est la premiere question qu'on pose a un mode d'un
    reseau AC/DC (:mod:`g2egrid.scenarios.domaines`). Rend ``(champs, bilan)`` :
    ``champs(indice)`` donne les champs a ajouter au mode d'indice ``indice``
    (vide sans continu), ``bilan`` le nombre de modes par domaine."""
    if not net.bus_specs_dc:
        return (lambda _k: {}), None
    from g2egrid.scenarios import domaines

    classes = domaines.classer_modes(net, ss)
    dom = {m.indice: m for m in classes}

    def champs(k):
        d = dom.get(int(k))
        if d is None:
            return {}
        return {
            "domaine": d.domaine,
            "part_dc": 100.0 * d.part_dc,
            "inter_iles": d.inter_iles,
            "iles": [{"nom": n, "part": 100.0 * x} for n, x in d.iles[:3] if x >= 0.01],
        }

    return champs, domaines.bilan(classes)


def modes(t: Tables, f_max: float | None = None, n_etats: int = 3) -> dict:
    """Les modes, et la marge de stabilite lue sur les modes PHYSIQUES.

    LE MODE DE JAUGE N'EST PAS UN MODE, et il fausse justement le nombre
    qu'on lit en premier. Un reseau dont la reference d'angle n'est tenue
    par aucun bus infini porte un zero exact, rendu a 1e-12 pres par
    l'algebre ; il y en a un par ile dans ce cas, et un reseau a liaison
    continue en compte plusieurs -- trois sur ``hvdc2t``, cinq sur
    ``mtdc3t``. Prendre le maximum de ``Re`` sur tout le spectre affichait
    donc "max Re = +0,00e+00" sur des reseaux dont la marge reelle est
    -14,2 et -0,880 : impossible d'y distinguer un reseau juste stable d'un
    reseau confortable.

    Les modes de jauge sont donc ecartes du classement et de la marge, mais
    leur nombre est RENDU plutot que taire : il compte, puisqu'il dit
    combien d'iles flottent sans reference absolue.
    """
    a = construire(t)
    ss = a.etat_stationnaire()
    liste = [
        m
        for m in modal.modes(ss, f_max=f_max, n_etats=n_etats)
        if abs(m.valeur) > JAUGE
    ]
    lam = ss.eig()
    physiques = lam[np.abs(lam) > JAUGE]
    domaine, bilan_dom = _domaines_modes(a.net, ss)

    return {
        "domaines": bilan_dom,
        "n_etats": len(ss.states),
        "etats": list(ss.states),
        "max_re": float(physiques.real.max()) if physiques.size else 0.0,
        "jauge": int((np.abs(lam) <= JAUGE).sum()),
        "stable": bool(physiques.size and physiques.real.max() < 0),
        "modes": [
            {
                "indice": m.indice,
                "re": m.valeur.real,
                "im": m.valeur.imag,
                "f": m.f,
                "zeta": m.zeta,
                "etats": [{"nom": n, "part": p} for n, p in m.etats],
                **domaine(m.indice),
            }
            for m in liste
        ],
    }


def impact_continu(t: Tables, n: int = 12) -> dict:
    """Ce que la dynamique du reseau continu fait aux modes : le reseau
    compare a son double ou le continu est rigide (tensions figees, cables
    instantanes ; :func:`g2egrid.scenarios.domaines.impact_continu`). Rend les ``n``
    modes retrouves les plus deplaces, et les modes retires (ceux du continu
    lui-meme), perdus et nouveaux."""
    from g2egrid.scenarios import domaines

    c = domaines.impact_continu(t)

    def ligne(m):
        return {
            "f": m.f,
            "zeta": m.zeta,
            "re": float(m.lam.real) if m.lam is not None else None,
            "f_rigide": m.f_reduit,
            "zeta_rigide": m.zeta_reduit,
            "re_rigide": float(m.lam_reduit.real) if m.lam_reduit is not None else None,
            "ecart": m.ecart,
            "dzeta": m.dzeta,
            "part_dc": 100.0 * m.part_retiree,
            "elements": [{"nom": e, "part": 100.0 * x} for e, x in m.elements[:3]],
        }

    deplaces = sorted(
        (m for m in c.retrouves if m.ecart is not None and m.f < 1000),
        key=lambda m: -m.ecart,
    )
    return {
        "resume": c.resume(),
        "n_etats": c.n_etats,
        "n_etats_rigide": c.n_etats_reduit,
        "max_re": c.max_re,
        "max_re_rigide": c.max_re_reduit,
        "deplaces": [ligne(m) for m in deplaces[:n]],
        "retires": [ligne(m) for m in sorted(c.retires, key=lambda m: -m.lam.real)[:n]],
        "perdus": [ligne(m) for m in c.perdus[:n]],
        "nouveaux": len(c.nouveaux),
    }


def detail_mode(
    t: Tables,
    indice: int,
    n_etats: int = 8,
    n_sensibilites: int = 8,
    n_parametres: int = 10,
) -> dict:
    """La forme modale et les sensibilites d'UN mode, designe par son indice.

    La table des modes dit QUI oscille ; elle ne dit ni comment les etats se
    placent les uns par rapport aux autres, ni quel coefficient du modele
    commande l'amortissement. C'est pourtant la que se joue la lecture d'un
    mode : deux vitesses rotor en phase, c'est un mode local ou tout le
    groupe bouge ensemble ; a 180 degres, c'est un mode inter-machines. Et
    la sensibilite designe l'equation ou agir -- un statisme, un gain de
    boucle -- au lieu de laisser tatonner.

    ``indice`` est celui que rend :func:`modes`, c'est-a-dire le rang dans le
    spectre rendu par ``ss.eig()``, pas le rang dans la table affichee (qui
    est triee par amortissement et filtree en frequence).

    ``parametres`` va un cran plus loin que ``sensibilites`` : non plus le
    coefficient de ``A`` mais le PARAMETRE d'equipement qui deplace le mode
    (:mod:`g2egrid.analyse.sensibilites`), normalise -- l'effet d'une variation de
    100 % du parametre, point de fonctionnement fixe.
    """
    a = construire(t)
    ss = a.etat_stationnaire()
    lam = ss.eig()
    if not 0 <= indice < len(lam):
        raise ValueError(
            f"mode {indice} hors du spectre : l'indice va de 0 a {len(lam) - 1} "
            f"({len(lam)} modes)"
        )
    v = complex(lam[indice])
    return {
        "indice": int(indice),
        "re": v.real,
        "im": v.imag,
        "f": float(modal.frequence(np.array([v]))[0]),
        "zeta": float(modal.amortissement(np.array([v]))[0]),
        "forme": [
            {"nom": nom, "module": mod, "phase": ph}
            for nom, mod, ph in modal.forme_modale(ss, indice, n=n_etats)
        ],
        "sensibilites": [
            {"ligne": i, "colonne": j, "valeur": v_}
            for i, j, v_ in modal.sensibilite_top(ss, indice, n=n_sensibilites)
        ],
        "projection": _projection(a.net, ss, v),
        **_sensibilites_parametres(a, v, n_parametres),
    }


def _projection(net: Network, ss, valeur: complex) -> dict:
    """Le mode vu sur le schema : par bus, la participation cumulee des
    elements qui y sont raccordes (le bus lui-meme compris) et le phaseur --
    module relatif, phase -- de leur etat le plus participant ; par branche,
    sa participation. Les phases sont relatives a l'etat le plus participant
    de tout le mode, comme la forme modale."""
    lam, Vr, p = modal.spectre(ss)
    k = int(np.argmin(np.abs(lam - valeur)))
    v, pk = Vr[:, k], p[k]
    v = v / v[int(np.argmax(pk))]
    rang = {nom: i for i, nom in enumerate(ss.states)}
    par_el: dict[str, list[int]] = {}
    for nom, i in rang.items():
        par_el.setdefault(nom.split(".", 1)[0], []).append(i)
    bus: dict[int, dict] = {}
    branches = []
    vmax = float(np.abs(v).max()) or 1.0
    for el_ in net.all_elements:
        idx = par_el.get(el_.name)
        if not idx:
            continue
        part = float(pk[idx].sum())
        lies = [int(b) for b in (getattr(el_, "buses", None) or [el_.bus])]
        if len(lies) >= 2 and len(set(lies)) >= 2 and not getattr(el_, "ports_dc", ()):
            branches.append(
                {"element": el_.name, "de": lies[0], "vers": lies[1], "part": part}
            )
            continue
        b = lies[0]
        i = max(idx, key=lambda j: pk[j])
        d = bus.setdefault(
            b, {"part": 0.0, "pmax": -1.0, "module": 0.0, "phase": 0.0, "etat": ""}
        )
        d["part"] += part
        if pk[i] > d["pmax"]:
            d.update(
                pmax=float(pk[i]),
                module=float(abs(v[i]) / vmax),
                phase=float(np.degrees(np.angle(v[i]))),
                etat=ss.states[i],
            )
    for d in bus.values():
        d.pop("pmax")
    return {"bus": {str(b): d for b, d in bus.items()}, "branches": branches}


def _sensibilites_parametres(a: Assemble, lam: complex, n: int) -> dict:
    """Les ``n`` parametres qui deplacent le plus le mode ``lam``.

    Le mode est designe par sa VALEUR, pas par son indice : le calcul refait le
    modele d'etat, et rien ne garantit que ``eig`` y range le spectre dans le
    meme ordre au dernier bit pres. Un reseau reduit en indice (noeuds ideaux)
    n'a pas de sensibilite analytique : on le dit plutot que de lancer des
    differences finies sur tout le reseau depuis une requete interactive.
    """
    if n <= 0:
        return {"parametres": []}
    try:
        sens = sensibilites_parametriques(a.net, lam)
    except NotImplementedError as err:
        return {"parametres": [], "parametres_erreur": str(err)}
    return {
        "parametres": [
            {
                "element": s.element,
                "parametre": s.parametre,
                "valeur": s.valeur,
                "re": s.normalisee.real,
                "im": s.normalisee.imag,
                "df": s.df,
                "dzeta": s.dzeta,
            }
            for s in sens[:n]
        ]
    }


def signaux(t: Tables) -> dict:
    """Ce que l'onglet Temporel peut perturber et tracer : les entrees (les
    consignes), les mesures physiques, leurs unites (pu et SI) et la valeur
    des consignes au point de fonctionnement."""
    a = construire(t)
    ss = a.etat_stationnaire()
    mesures = noms_mesures(t)
    try:
        m = a.non_lineaire()
        u0 = dict(zip(m.entrees, (float(v) for v in m.uext0())))
    except Exception:  # noqa: BLE001 -- sans modele non lineaire, pas de valeur
        u0 = {}
    return {
        "entrees": list(ss.inputs),
        "etats": list(ss.states),
        "sorties": list(ss.outputs),
        "mesures": mesures,
        "manoeuvres": manoeuvrables(a.net),
        "consignes0": {k: v for k, v in u0.items() if np.isfinite(v)},
        "unites": unites_signaux(t, a.net, [*ss.inputs, *mesures]),
    }


def _base_bus(t: Tables) -> tuple[dict[int, float], dict[int, float]]:
    """Tension de base (V) de chaque bus alternatif et de chaque noeud continu."""
    ac = {int(r[0]): float(r[2]) for r in t.Y_DER}
    dc = {int(r[0]): float(r[2]) for r in t.T_BusDC}
    return ac, dc


def unites_signaux(t: Tables, net: Network, noms: list[str]) -> dict[str, dict]:
    """L'unite de chaque signal de l'onglet Temporel, en pu et en SI :
    ``{nom: {"pu": [unite, facteur], "si": [unite, facteur]}}`` -- la valeur
    affichee est la valeur calculee multipliee par le facteur. Une tension se
    rapporte a la base de SON bus, une puissance a la base du reseau (mesure)
    ou de l'equipement (consigne), une frequence a f0."""
    import re

    ac, dc = _base_bus(t)
    f0, Sb = float(t.f0), float(t.Sb)
    par_nom = {e.name: e for e in net.all_elements}
    out: dict[str, dict] = {}
    pu = lambda u="pu": [u, 1.0]
    for nom in noms:
        m = re.match(r"^(V|Vdc|angle|f|fm)_bus(\d+)$", nom)
        if m:
            g, b = m.group(1), int(m.group(2))
            if g == "V":
                out[nom] = {"pu": pu(), "si": ["kV", ac.get(b, 0.0) / 1e3 or 1.0]}
            elif g == "Vdc":
                out[nom] = {"pu": pu(), "si": ["kV", dc.get(b, 0.0) / 1e3 or 1.0]}
            elif g == "angle":
                out[nom] = {"pu": ["deg", 1.0], "si": ["deg", 1.0]}
            else:
                out[nom] = {"pu": ["pu", 1.0 / f0], "si": ["Hz", 1.0]}
            continue
        if nom.startswith(("P_", "Q_")):
            out[nom] = {"pu": pu(), "si": ["MW" if nom[0] == "P" else "Mvar", Sb / 1e6]}
            continue
        if "." in nom:
            el_nom, entree = nom.split(".", 1)
            el = par_nom.get(el_nom)
            Sn = float(getattr(el, "Sn", 0.0) or 0.0) or Sb
            bus = (getattr(el, "buses", None) or [None])[0]
            Un = ac.get(int(bus), 0.0) if bus is not None else 0.0
            if entree in ("p_ref", "P_ref", "dp", "p_set"):
                base = Sb if entree == "dp" else Sn
                out[nom] = {"pu": pu(), "si": ["MW", base / 1e6]}
            elif entree in ("q_ref", "Q_ref", "dq", "q_set"):
                base = Sb if entree == "dq" else Sn
                out[nom] = {"pu": pu(), "si": ["Mvar", base / 1e6]}
            elif entree in ("v_ref", "ve_ref", "E_ref", "V_ref") and Un:
                out[nom] = {"pu": pu(), "si": ["kV", Un / 1e3]}
            elif entree in ("w_set", "w_ref"):
                out[nom] = {"pu": pu(), "si": ["Hz", f0]}
            elif entree in ("delta_ref", "theta_g"):
                out[nom] = {"pu": ["rad", 1.0], "si": ["deg", 180.0 / np.pi]}
            else:
                out[nom] = {"pu": pu(), "si": pu()}
            continue
        if nom in ("w_ref",):
            out[nom] = {"pu": pu(), "si": ["Hz", f0]}
        elif nom in ("theta_g",):
            out[nom] = {"pu": ["rad", 1.0], "si": ["deg", 180.0 / np.pi]}
        else:
            out[nom] = {"pu": pu(), "si": pu()}
    return out


def _reponse_decalee(
    A: np.ndarray, B: np.ndarray, temps: np.ndarray, t0: float, u: np.ndarray
) -> np.ndarray:
    """``x(t)`` de ``dx = A.x + B.u`` pour un echelon ``u`` pose a ``t0``,
    ``x = 0`` avant -- exactement (bloqueur d'ordre zero), quel que soit
    ``t0`` par rapport a la grille ``temps`` (a pas constant).

    :func:`g2egrid.multi_niveau.separation.reponse_indicielle` veut une
    grille a pas constant partant de 0 : lui donner ``max(temps - t0, 0)``,
    dont les premiers pas sont nuls, rendait une reponse identiquement nulle
    des que l'echelon ne tombait pas a ``t = 0``."""
    from scipy.linalg import expm

    n, m = B.shape
    x = np.zeros((len(temps), n))
    apres = np.flatnonzero(temps >= t0)
    if not len(apres):
        return x
    M = np.zeros((n + m, n + m))
    M[:n, :n], M[:n, n:] = A, B

    def pas(h: float):
        E = expm(M * h)
        return E[:n, :n], E[:n, n:] @ u

    _Ad0, Bd0 = pas(float(temps[apres[0]] - t0))
    x[apres[0]] = Bd0  # depuis x = 0 a t0
    if len(apres) > 1:
        Ad, Bd = pas(float(temps[apres[1]] - temps[apres[0]]))
        for k in range(1, len(apres)):
            x[apres[k]] = Ad @ x[apres[k - 1]] + Bd
    return x


def _mesures_lineaires(
    a: Assemble,
    ss,
    temps: np.ndarray,
    evs: list,
    xl: np.ndarray,
    quoi: list[str],
    eps: float = 1e-2,
) -> dict[str, list[float]]:
    """Les mesures du modele LINEARISE le long de sa reponse ``xl`` (ecarts
    des etats, dans l'ordre de ``ss.states``) : ``m0 + dM.(dx, du)``, la
    derivee de chaque mesure dans la direction de la reponse, par difference
    centree (pas relatif ``eps``) -- les variables algebriques re-resolues de
    part et d'autre, la consigne du scenario comprise. Une mesure lineaire
    est donc exactement celle du modele linearise, aux ``eps**2`` pres."""
    from dataclasses import replace as remplacer

    m = a.non_lineaire()
    if m.ideaux:
        raise ValueError(
            "le reseau a des noeuds ideaux, dont les tensions ne se re-resolvent "
            "pas a etat fige"
        )
    if list(ss.states) != list(m.etats):
        raise ValueError("le modele d'etat n'a pas les etats du modele non lineaire")
    x0 = m.c.x0()
    m0 = _mesures_equilibre(m)
    inconnues = [q for q in quoi if q not in m0]
    if inconnues:
        raise KeyError(f"mesure(s) inconnue(s) : {', '.join(inconnues)}")

    def mesurer(signe: float) -> dict[str, np.ndarray]:
        evs_s = [
            remplacer(e, amplitude=signe * eps * e.amplitude)
            for e in evs
            if isinstance(e, Evenement)
        ]
        uext = m.scenario(*evs_s)
        tr = Trajectoire(t=temps, x=x0[None, :] + signe * eps * xl, etats=list(m.etats))
        return mesures_physiques(m, tr, uext_fn=uext, quoi=list(quoi))

    plus, moins = mesurer(+1.0), mesurer(-1.0)
    return {
        q: _sans_nan(float(np.ravel(m0[q])[0]) + (plus[q] - moins[q]) / (2.0 * eps))
        for q in quoi
    }


def manoeuvrables(net: Network) -> dict:
    """Ce qu'une :class:`~g2egrid.temporel.Manoeuvre` peut viser dans ce reseau.

    Les noms sont ceux du modele ASSEMBLE : ce sont eux que la simulation
    connait. ``bus`` : les noeuds qui ont une tension d'etat, les seuls ou un
    saut de phase a un sens.
    """
    from g2egrid.elements import (
        IB,
        Branch,
        ILoad,
        LineDC,
        PLoad,
        ReactanceShunt,
        RLLoad,
        ZLoad,
    )

    elements = []
    for el in net.elements:
        if isinstance(el, Branch):
            genre = "branche"
        elif isinstance(el, LineDC):
            genre = "cable_dc"
        elif "mode_lim" in el.params:
            genre = "convertisseur"
        elif isinstance(el, (RLLoad, ZLoad, ILoad, PLoad)):
            genre = "charge"
        elif isinstance(el, ReactanceShunt):
            genre = "shunt"
        elif (
            "theta_out" in el.svc_outputs
            or "theta_pll_out" in el.svc_outputs
            or isinstance(el, IB)
        ):
            genre = "unite"
        else:
            continue
        elements.append({"nom": el.name, "genre": genre})
    elements += [
        {"nom": n, "genre": "shunt"} for n in getattr(net, "condensateurs", {})
    ]
    bus = [b for b, e in sorted(net.buses.items()) if "vd" in e.states]
    return {
        "elements": elements,
        "bus": bus,
        "bus_dc": sorted(int(b) for b in getattr(net, "bus_specs_dc", {})),
        "genres": list(GENRES_MANOEUVRE),
    }


def reglage_boucles(
    famille: str, reglages: dict | None = None, f0: float = 50.0
) -> dict:
    """Les boucles d'un GFM ou d'un GFL : intention (tau, zeta) et gains.

    Voir :mod:`g2egrid.reseau.reglage`. ``reglages`` : les reglages EFFECTIFS de
    l'unite (famille puis bus), tels que l'assembleur les passera.
    """
    from g2egrid.reseau import reglage

    propres = {k: v for k, v in (reglages or {}).items() if isinstance(v, (int, float))}
    return {"boucles": reglage.boucles(famille, propres, f0)}


def machine_standard(
    valeurs: dict, f0: float = 50.0, sens: str = "vers_standard"
) -> dict:
    """Donnees constructeur <-> parametres du modele de Park d'une machine.

    ``sens="vers_standard"`` : ``valeurs`` porte les parametres du modele
    (defauts completes) et l'on rend la fiche (Xd, X'd, T'd0...) ;
    ``sens="depuis_standard"`` : l'inverse, pour PARAMS_PAR_BUS.
    """
    from g2egrid.elements import SM_DEFAULT
    from g2egrid.reseau import reglage

    if sens == "vers_standard":
        p = {**SM_DEFAULT, **{k: v for k, v in valeurs.items() if k in SM_DEFAULT}}
        return {"standard": reglage.standard_depuis_machine(p, f0)}
    if sens == "depuis_standard":
        return {"parametres": reglage.machine_depuis_standard(valeurs, f0)}
    raise ValueError(f"sens {sens!r} : 'vers_standard' ou 'depuis_standard'")


def equations_modele(nom: str | None = None) -> dict:
    """Les equations d'un modele, ecrites par SymPy (:mod:`g2egrid.elements.equations`).

    Sans ``nom`` : la liste des modeles documentables.
    """
    from g2egrid.elements import equations as eq

    if nom is None:
        return {"modeles": list(eq.classes())}
    return eq.equations(nom)


def court_circuit(
    t: Tables,
    gfm: str = "tension",
    gfl: str = "aucun",
    charges: bool = False,
    dynamique: bool = False,
    f: float = 1.0,
    machine: str = "soustransitoire",
) -> dict:
    """La puissance de court-circuit et le SCR de chaque noeud alternatif
    (:func:`g2egrid.analyse.court_circuit.puissance_court_circuit`) ; ``machine`` :
    ``"soustransitoire"`` (x''d et facteurs CEI 60909, defaut) ou
    ``"transitoire"`` (x'd, ancien calcul)."""
    from g2egrid.analyse.court_circuit import puissance_court_circuit

    return puissance_court_circuit(
        t,
        gfm=gfm,
        gfl=gfl,
        charges=charges,
        dynamique=dynamique,
        f=f,
        machine=machine,
    ).vers_json()


def _nom_element(t: Tables, table: str, index: int) -> list[str]:
    """Les noms que l'assembleur donne a l'element de ``table[index]`` :
    :func:`g2egrid.reseau.noms.noms_element`."""
    from g2egrid.reseau.noms import noms_element

    return noms_element(t, table, index)


def disjoncteurs(t: Tables) -> dict:
    """L'etat des disjoncteurs : ce qu'on peut ouvrir, et ce que l'ouverture
    de ceux qui le sont a fait (iles, bus hors tension, nouveau slack)."""
    rap = disj.en_service(t)[1] if t.OUVERTS else disj.Rapport()
    return {
        "ouvrables": disj.ouvrables(t),
        "ouverts": [[a, int(b)] for a, b in t.OUVERTS],
        "hors_tension": rap.hors_tension,
        "iles": rap.iles,
        "messages": rap.messages,
    }


def noms_mesures(t: Tables) -> list[str]:
    """Les mesures physiques disponibles sur ce reseau.

    On les obtient en mesurant le point de fonctionnement lui-meme, sur une
    trajectoire d'UN point : le catalogue des mesures depend du reseau
    assemble (un bus de plus, quatre mesures de plus), et le deduire d'une
    liste ecrite a la main dans l'interface serait un doublon qui derive.
    Le cout est d'une resolution algebrique, et le modele est deja en cache.
    """
    a = construire(t)
    m = a.non_lineaire()
    return sorted(_mesures_equilibre(m))


def _mesures_equilibre(m: ModeleNonLineaire) -> dict:
    """Les mesures au point de fonctionnement, sans integrer. Les variables
    algebriques sont celles de l'equilibre : un modele a noeuds ideaux ne
    se relit pas en re-resolvant a ``x`` fige."""
    c = m.c
    tr = Trajectoire(
        t=np.array([0.0]),
        x=c.x0()[None, :],
        etats=list(c.state_names),
        algebriques=[(c.z0(), c.u0())],
    )
    return mesures_physiques(m, tr)


#: Les etats qu'on regarde en premier, par ordre de preference : la vitesse
#: d'un rotor, la frequence d'un grid-forming, la puissance filtree, la PLL
#: d'un grid-following. Prendre les premiers etats venus donnerait les
#: tensions des bus, qui viennent en tete de l'assemblage et ne disent rien
#: d'un transitoire electromecanique.
_PREFERES = (".Dwr", ".Dw", ".w", ".pm", ".theta_pll", ".theta", ".vd")


def _etats_par_defaut(etats: list[str], n: int = 4) -> list[str]:
    out: list[str] = []
    for suffixe in _PREFERES:
        for e in etats:
            if e.endswith(suffixe) and e not in out:
                out.append(e)
                if len(out) >= n:
                    return out
    return out or list(etats[:n])


def _evenements(brut: list[dict] | None, entree: str, amplitude: float, t0: float):
    """Les evenements du scenario, ou l'echelon unique a defaut.

    L'interface a commence par un echelon et garde ce cas simple ; un
    scenario a plusieurs evenements n'est que sa generalisation, et les deux
    doivent aboutir au meme objet pour ne pas faire deux chemins de code.
    """
    if not brut:
        return [Evenement(t0, entree, amplitude)]
    out = []
    for e in brut:
        genre = str(e.get("genre", "echelon"))
        if genre in GENRES_MANOEUVRE:
            out.append(
                Manoeuvre(
                    instant=float(e["instant"]),
                    genre=genre,
                    cible=str(e["cible"]),
                    dp=float(e.get("dp", 0.0)),
                    dq=float(e.get("dq", 0.0)),
                    angle=float(e.get("angle", 0.0)),
                    R=float(e["R"]) if e.get("R") is not None else None,
                    X=float(e["X"]) if e.get("X") is not None else None,
                )
            )
            continue
        out.append(
            Evenement(
                instant=float(e["instant"]),
                entree=str(e["entree"]),
                amplitude=float(e["amplitude"]),
                genre=genre,
                duree=float(e.get("duree", 0.0)),
            )
        )
    return out


def _sans_nan(v) -> list:
    """Une serie en JSON : un ``NaN`` (grandeur d'un element retire par une
    manoeuvre) devient ``null``, que JSON sait dire et qu'un trace sait sauter."""
    return [
        None if not np.isfinite(x) else float(x) for x in np.asarray(v, dtype=float)
    ]


def temporel(
    t: Tables,
    entree: str,
    amplitude: float = 0.01,
    duree: float = 1.0,
    t0: float = 0.0,
    n: int = 401,
    etats: list[str] | None = None,
    voie: str = "les_deux",
    evenements: list[dict] | None = None,
    mesures: list[str] | None = None,
    methode: str = "auto",
    pas: float | None = None,
    limiteurs: bool = True,
    protections_dc: bool = False,
    consignes: list[str] | None = None,
) -> dict:
    """La reponse a un scenario, par l'une des deux voies ou les deux.

    ``voie`` vaut ``lineaire``, ``non_lineaire`` ou ``les_deux``. Dans ce
    dernier cas on rend aussi l'ecart maximal entre les deux, rapporte a
    l'amplitude de la reponse : c'est la mesure de la non-linearite du point
    de fonctionnement, et le controle croise des deux chemins de code.

    ``evenements`` decrit un scenario a plusieurs perturbations ; a defaut
    c'est l'echelon unique ``(entree, amplitude, t0)``. Une MANOEUVRE
    (ouverture, charge, saut de phase, defaut, elimination) y figure avec son
    ``genre`` et sa ``cible`` (cf. :class:`g2egrid.temporel.Manoeuvre`).

    ``methode`` choisit l'integrateur de la voie non lineaire : ``Radau``
    (pas adaptatif, pour la validation fine), ``BDF2`` (pas fixe ``pas``,
    DAE monolithique : defauts et manoeuvres), ou ``auto`` -- BDF2 des que le
    scenario contient une manoeuvre, Radau sinon. ``limiteurs`` active les
    limitations de courant et les butees d'excitation ; leurs basculements
    sont rendus dans ``basculements``. ``protections_dc`` arme le plan de
    protection type du reseau continu (:func:`g2egrid.temporel.protections_dc`)
    ; ses declenchements sont rendus dans ``declenchements``.

    ``mesures`` demande des grandeurs PHYSIQUES (module de tension,
    frequence, transits) en plus des etats bruts. Elles ne sont rendues que
    sur la voie NON LINEAIRE : elles se reconstruisent a partir des
    ``(x, z, u, y)`` re-resolus le long de la trajectoire, ce que la reponse
    lineaire -- une exponentielle de matrice sur les etats -- ne fournit pas.

    Sur la voie LINEAIRE, les mesures sont celles du modele linearise :
    ``mesures_lineaires``, la derivee de chaque mesure le long de la reponse
    lineaire des etats (difference centree, consigne comprise), ajoutee a sa
    valeur d'equilibre (:func:`_mesures_lineaires`). Un reseau a noeuds
    ideaux ne les a pas : ses variables algebriques ne se re-resolvent pas a
    etat fige (``avertissements`` le dit).

    ``consignes`` : les entrees dont on veut la valeur (equilibre + ecart du
    scenario) a chaque instant, rendues dans ``consignes``.

    LA VOIE LINEAIRE NE SUIT QU'UN ECHELON. Sa reponse est calculee en forme
    close ; un scenario a plusieurs evenements, ou une rampe, sortirait de ce
    cadre. Quand le scenario n'est pas un echelon unique, la voie lineaire
    est donc silencieusement omise plutot que rendue fausse, et le champ
    ``voies`` du resultat dit ce qui a reellement ete calcule.
    """
    consignes_voulues = list(consignes or [])  # ``consignes`` sert plus bas
    if not (np.isfinite(duree) and duree > 0):
        raise ValueError(f"duree = {duree} : la duree simulee doit etre > 0 (secondes)")
    if int(n) < 2:
        raise ValueError(f"n = {n} : il faut au moins 2 instants de calcul")
    if pas is not None and not (np.isfinite(pas) and pas > 0):
        raise ValueError(f"pas = {pas} : le pas de temps doit etre > 0 (secondes)")
    a = construire(t)
    ss = a.etat_stationnaire()
    evs = _evenements(evenements, entree, amplitude, t0)
    for e in evs:
        if isinstance(e, Evenement) and e.entree not in ss.inputs:
            raise ValueError(f"entree inconnue : {e.entree}")
    consignes = [e for e in evs if isinstance(e, Evenement)]
    echelon_simple = (
        len(evs) == 1
        and consignes
        and evs[0].genre == "echelon"
        and evs[0].instant >= 0.0
    )
    if voie in ("lineaire", "les_deux") and not echelon_simple:
        voie = "non_lineaire"
    if consignes:
        entree, amplitude = consignes[0].entree, consignes[0].amplitude
    t0 = evs[0].instant
    etats = etats or _etats_par_defaut(ss.states)
    manquants = [e for e in etats if e not in ss.states]
    if manquants:
        raise ValueError(f"etat(s) inconnu(s) : {', '.join(manquants)}")
    idx = [ss.states.index(e) for e in etats]
    temps = np.linspace(0.0, duree, int(n))

    series: dict[str, dict[str, list[float]]] = {e: {} for e in etats}
    avertissements: list[str] = []
    lineaires: dict[str, list[float]] = {}
    if voie in ("lineaire", "les_deux"):
        u = np.zeros(len(ss.inputs))
        u[ss.iu(entree)] = amplitude
        xl = _reponse_decalee(ss.A, ss.B, temps, t0, u)
        for e, i in zip(etats, idx):
            series[e]["lineaire"] = xl[:, i].tolist()
        if mesures:
            try:
                lineaires = _mesures_lineaires(a, ss, temps, evs, xl, mesures)
            except (ValueError, KeyError) as err:
                avertissements.append(
                    f"mesures du modele lineaire indisponibles : {err}"
                )
    releves: dict[str, list[float]] = {}
    basculements: list[dict] = []
    declenchements: list[dict] = []
    if voie in ("non_lineaire", "les_deux"):
        m = a.non_lineaire()
        uext_fn = m.scenario(*evs)
        if methode == "auto":
            # BDF2 pour une manoeuvre ou une protection, et toujours pour un
            # reseau a noeuds ideaux (indice 2, que Radau n'integre pas)
            methode = (
                "BDF2"
                if protections_dc
                or m.ideaux
                or any(isinstance(e, Manoeuvre) for e in evs)
                else "Radau"
            )
        plan = None
        if protections_dc:
            from g2egrid.temporel import protections_dc as plan_dc

            if not a.net.bus_specs_dc:
                raise ValueError("protections DC : le reseau n'a pas de reseau continu")
            plan = plan_dc(a.net)
        if methode not in ("Radau", "BDF2"):
            raise ValueError(
                f"integrateur {methode!r} inconnu ('auto', 'Radau', 'BDF2')"
            )
        tr = m.simuler(
            (0.0, duree),
            uext_fn=uext_fn,
            t_eval=temps,
            methode=methode,
            pas=pas,
            limiteurs=limiteurs,
            protections=plan,
        )
        declenchements = [
            {
                "t": float(t_),
                "protection": nom_,
                "manoeuvres": [{"genre": g_, "cible": c_} for g_, c_ in mans_],
            }
            for t_, nom_, mans_ in tr.declenchements
        ]
        basculements = [
            {"t": float(t_), "element": el_, "drapeau": d_, "valeur": float(v_)}
            for t_, el_, d_, v_ in tr.basculements
        ]
        # les premieres colonnes sont celles du modele de depart, dans son
        # ordre ; une manoeuvre peut en AJOUTER (repere) et en vider (NaN)
        x0 = m.c.x0()
        xn = tr.x[:, : len(x0)] - x0
        for e, i in zip(etats, idx):
            series[e]["non_lineaire"] = _sans_nan(xn[:, i])
        if mesures:
            dispo = _mesures_equilibre(m)
            inconnues = [q for q in mesures if q not in dispo]
            if inconnues:
                raise ValueError(f"mesure(s) inconnue(s) : {', '.join(inconnues)}")
            vals = mesures_physiques(m, tr, uext_fn=uext_fn, quoi=mesures)
            releves = {k: _sans_nan(v) for k, v in vals.items()}

    ecart = None
    if voie == "les_deux":
        num = max(
            float(
                np.abs(
                    np.array(series[e]["non_lineaire"])
                    - np.array(series[e]["lineaire"])
                ).max()
            )
            for e in etats
        )
        den = max(float(np.abs(np.array(series[e]["lineaire"])).max()) for e in etats)
        ecart = {"absolu": num, "relatif": num / den if den > 1e-15 else float("nan")}
    valeurs_consignes: dict[str, list[float]] = {}
    if consignes_voulues:
        m_c = a.non_lineaire()
        inconnues = [c for c in consignes_voulues if c not in m_c.entrees]
        if inconnues:
            raise ValueError(f"consigne(s) inconnue(s) : {', '.join(inconnues)}")
        uext = m_c.scenario(*[e for e in evs if isinstance(e, Evenement)])
        u_t = np.array([uext(float(ti)) for ti in temps])
        for c in consignes_voulues:
            valeurs_consignes[c] = _sans_nan(u_t[:, m_c.entrees.index(c)])
    return {
        "t": temps.tolist(),
        "series": series,
        "ecart": ecart,
        "entree": entree,
        "mesures_lineaires": lineaires,
        "consignes": valeurs_consignes,
        "avertissements": avertissements,
        "voies": (["lineaire", "non_lineaire"] if voie == "les_deux" else [voie]),
        "mesures": releves,
        "integrateur": methode if voie != "lineaire" else None,
        "basculements": basculements,
        "declenchements": declenchements,
        "evenements": [
            {
                "instant": e.instant,
                "entree": e.entree,
                "amplitude": e.amplitude,
                "genre": e.genre,
                "duree": e.duree,
            }
            if isinstance(e, Evenement)
            else {
                "instant": e.instant,
                "genre": e.genre,
                "cible": e.cible,
                "dp": e.dp,
                "dq": e.dq,
                "angle": e.angle,
                "R": e.R,
                "X": e.X,
            }
            for e in evs
        ],
    }
