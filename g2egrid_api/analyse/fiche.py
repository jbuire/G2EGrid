"""La FICHE d'un element du reseau, sans HTTP.

La fiche montre le POINT DE FONCTIONNEMENT de l'element (ce que le load flow
lui donne : la tension de son bus, la puissance qu'il y echange, et, pour une
charge R-L, l'impedance qui consomme cette puissance -- les consignes qui le
fixent se saisissent dans l'interface, sur les memes lignes de tables que
l'onglet Point de fonctionnement), ses EQUATIONS (lues par l'interface sur
``/api/equations/element``), ses PARAMETRES (valeur, valeur par defaut,
quelques mots de description, et s'ils se modifient ou pourquoi pas) et les
SYMBOLES de ses equations (etats, variables algebriques, entrees, consignes,
sorties), decrits de meme.

Les symboles sont ceux des equations affichees : le modele a equations d'un
equipement (:func:`g2egrid.reseau.equations_reseau.modele_element`), ou, pour
un element qui ne se modifie pas (noeud, branche),
ses equations a lire (:func:`g2egrid.reseau.equations_reseau._lignes_lisibles` :
la fiche d'un convertisseur, les equations compilees sinon).
Les descriptions viennent de :mod:`g2egrid.elements.descriptions`, en francais
et en anglais : la fiche rend aussi ``traductions`` (francais -> anglais), que
l'interface charge dans sa couche de langue.

OU S'ECRIT UN PARAMETRE MODIFIE (``cible``) :

* ``"bus"`` -- un reglage de famille d'une machine ou d'un convertisseur
  (``SM_DEFAULT``, ``GFM_DEFAULT``...) s'ecrit dans ``PARAMS_PAR_BUS``, comme
  dans les proprietes : le constructeur le recoit, et les gains qu'il en
  deduit (placement de poles) le suivent ;
* ``"element"`` -- tout autre parametre (un gain, la reactance d'une ligne,
  la resistance d'un bus infini...) s'ecrit dans ``PARAMS_PAR_ELEMENT`` : il
  s'applique apres la construction et l'emporte sur le reste ;
* ``"ligne"`` -- la PUISSANCE NOMINALE (``Sn``, ``Pn`` d'un DC/DC) s'ecrit sur
  la ligne de la table, dans sa colonne (``colonne`` : ``Sn_VA``, ``Pn_W``),
  la ou l'assembleur la lit : c'est la base de puissance des grandeurs en pu
  de l'equipement (``kS = Sn/Sb``), qui change d'echelle avec elle. ``unite``
  et ``echelle`` disent comment l'afficher (MVA ou MW, 1e6) ;
* ``None`` -- il ne se modifie pas, et ``pourquoi`` dit pourquoi : fourni
  par le reseau, recale au point de fonctionnement, drapeau d'evenement,
  puissance programmee du load flow, capacite d'un noeud.

« Charger les parametres par defaut » retire ce que ``reinitialiser`` nomme :
les parametres propres de l'element et les reglages numeriques de son bus
(les choix de modele, de loi, de commande et les dynamiques restent).
``defaut`` est la valeur qu'aurait alors le parametre.
"""

from __future__ import annotations

import math
import re
from typing import Any

from g2egrid.elements import descriptions, fiches, surcharge
from g2egrid.elements.modele import SchemaInvalide
from g2egrid.reseau import equations_reseau as er
from g2egrid.reseau.noms import ligne_portee, noms_element
from g2egrid.reseau.tables import PARAMS_RESEAU, TABLES, Tables, assembler

__all__ = ["CLES_NON_PARAMETRES", "fiche_element"]

#: les drapeaux d'un modele : ils basculent sur un evenement (limitation,
#: blocage, sous-tension, butee) et valent 0 au point de fonctionnement
DRAPEAUX = frozenset(
    {"mode_lim", "mode_vsat", "mode_bt", "mode_e2", "mode_fuel", "bloque"}
)
#: recales a l'initialisation de l'element, sur le load flow : une valeur
#: ecrite serait ecrasee (la detection dynamique attrape les autres cas, le
#: ``Kpdc`` regle au point de fonctionnement par exemple)
RECALES = frozenset({"theta_g0", "V0", "cphi0", "sphi0", "kv", "tphi"})
RECALES_PAR_CLASSE = {"RLLoad": frozenset({"R", "X"}), "ZLoad": frozenset({"R", "X"})}
NOEUDS = frozenset({"Bus", "IdealBus", "ResistiveBus", "BusDC"})
#: les tables dont les reglages de bus (``PARAMS_PAR_BUS``) font des parametres
_TABLES_REGLEES = re.compile(r"^T_(SMs|GFM\d+s|GFL\d+s|Blocs)$")
_TABLES_FAMILLE = re.compile(r"^T_(SMs|GFM\d+s|GFL\d+s)$")
#: les cles de ``PARAMS_PAR_BUS`` qui ne sont pas des parametres : choix de
#: modele, de loi de commande, statismes du load flow, dynamiques retenues
CLES_NON_PARAMETRES = frozenset(
    {"dynamiques", "modele", "loi", "arbre", "statisme_qv", "kdroop"}
)

#: pourquoi un parametre ne se modifie pas : (francais, anglais)
POURQUOI = {
    "reseau": (
        "fourni par le reseau (base de frequence, de puissance ou de tension)",
        "provided by the network (frequency, power or voltage base)",
    ),
    "recale": (
        (
            "recale au point de fonctionnement a l'initialisation : une valeur "
            "ecrite serait ecrasee"
        ),
        (
            "set at the operating point during initialisation: a written value "
            "would be overwritten"
        ),
    ),
    "drapeau": (
        (
            "drapeau d'evenement (limitation, blocage, butee) : 0 au point de "
            "fonctionnement"
        ),
        "event flag (limiting, blocking, limit): 0 at the operating point",
    ),
    "programme": (
        (
            "puissance programmee du load flow : elle se regle sur la ligne de "
            "la table (Proprietes)"
        ),
        "scheduled load flow power: it is set on the table row (Properties)",
    ),
    "noeud": (
        (
            "parametre du noeud, deduit des lignes, des condensateurs et du "
            "traitement des noeuds"
        ),
        "node parameter, derived from the lines, the capacitors and the node treatment",
    ),
    "sn": (
        "rapport Sn/Sb : il suit la puissance nominale Sn, qui se modifie ci-dessus",
        "ratio Sn/Sb: it follows the rated power Sn, which is edited above",
    ),
}

#: la colonne de PUISSANCE NOMINALE des tables qui en ont une (``Sn_VA``,
#: ``Pn_W`` d'un DC/DC) ; ``Sb_VA`` d'une ligne en pu n'en est pas une : c'est
#: la base de ses donnees
COLONNES_PUISSANCE: dict[str, str] = {
    table: col
    for table, cols in TABLES.items()
    for col in cols
    if col in ("Sn_VA", "Pn_W")
}
#: ce qu'est la puissance nominale : (francais, anglais)
DESCRIPTION_PUISSANCE = {
    "Sn_VA": (
        (
            "puissance nominale de l'equipement : la base de puissance de ses "
            "grandeurs en pu (kS = Sn/Sb). Elle s'ecrit sur sa ligne de table, "
            "et l'equipement change d'echelle avec elle"
        ),
        (
            "rated power of the equipment: the power base of its per-unit "
            "quantities (kS = Sn/Sb). It is written on its table row, and the "
            "equipment scales with it"
        ),
    ),
    "Pn_W": (
        (
            "puissance nominale du convertisseur DC/DC : elle fixe le statisme "
            "d'une batterie (Kv = 20.Pn/Sb) et n'agit pas sur un PV, qui tient "
            "sa puissance. Elle s'ecrit sur sa ligne de table"
        ),
        (
            "rated power of the DC/DC converter: it sets the droop of a battery "
            "(Kv = 20.Pn/Sb) and has no effect on a PV unit, which holds its "
            "power. It is written on its table row"
        ),
    ),
}

#: le genre d'un symbole : (francais, anglais)
GENRES = {
    "etat": ("etat", "state"),
    "algebrique": ("algebrique", "algebraic"),
    "entree": ("entree", "input"),
    "consigne": ("consigne", "setpoint"),
    "sortie": ("sortie", "output"),
}

_NOM = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")
#: ce que le reseau donne a un modele a equations (``modele_json``)
_ENTREES_EQUATIONS = ("vd", "vq", "V", "w", "theta_g")


def _nombre(v: Any) -> bool:
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def _ligne_valide(t: Tables, table: str, index: int) -> None:
    if table not in TABLES:
        raise ValueError(
            f"table inconnue : {table!r} (tables connues : {', '.join(TABLES)})"
        )
    n = len(getattr(t, table))
    if not isinstance(index, int) or not 0 <= index < n:
        raise ValueError(
            f"{table} n'a pas de ligne d'indice {index} : "
            + (f"l'indice va de 0 a {n - 1}" if n else "la table est vide")
        )


def _bus_de_ligne(t: Tables, table: str, index: int) -> int | None:
    r = getattr(t, table)[index]
    if table in ("Y_DER", "T_BusDC"):
        return int(r[0])
    try:
        return int(r[1])
    except (IndexError, TypeError, ValueError):
        return None


def _puissance_nominale(t: Tables, table: str, index: int) -> tuple[str, float] | None:
    """``(colonne, valeur)`` de la puissance nominale de ``table[index]``, ou
    ``None`` pour une table qui n'en a pas. Un element de ``T_Blocs`` sans
    colonne ``Sn_VA`` a ``kS = 1`` : sa puissance est celle du reseau."""
    col = COLONNES_PUISSANCE.get(table)
    if col is None:
        return None
    ligne = getattr(t, table)[index]
    j = TABLES[table].index(col)
    v = ligne[j] if len(ligne) > j else None
    if not _nombre(v) or float(v) <= 0:
        v = t.Sb
    return col, float(v)


def _reinitialiser(t: Tables, nom: str, table: str, index: int) -> dict:
    """Ce que « Charger les parametres par defaut » retire."""
    bus = _bus_de_ligne(t, table, index)
    cles_bus: list[str] = []
    if _TABLES_REGLEES.match(table) and bus is not None:
        pb = t.PARAMS_PAR_BUS.get(int(bus), {})
        cles_bus = sorted(
            k for k, v in pb.items() if k not in CLES_NON_PARAMETRES and _nombre(v)
        )
    return {
        "element": nom,
        "bus": bus if cles_bus else None,
        "cles_bus": cles_bus,
        "propres": sorted(t.PARAMS_PAR_ELEMENT.get(nom, {})),
    }


def _sans_reglages_propres(t: Tables, reinit: dict) -> Tables:
    """Les tables apres « Charger les parametres par defaut »."""
    out = t.copie()
    out.PARAMS_PAR_ELEMENT = {
        k: dict(v) for k, v in out.PARAMS_PAR_ELEMENT.items() if k != reinit["element"]
    }
    if reinit["cles_bus"]:
        b = int(reinit["bus"])
        reste = {
            k: v
            for k, v in out.PARAMS_PAR_BUS.get(b, {}).items()
            if k not in reinit["cles_bus"]
        }
        pb = dict(out.PARAMS_PAR_BUS)
        if reste:
            pb[b] = reste
        else:
            pb.pop(b, None)
        out.PARAMS_PAR_BUS = pb
    return out


def _cles_famille(table: str, el) -> frozenset[str]:
    """Les reglages de famille que le constructeur de l'element recoit."""
    if not _TABLES_FAMILLE.match(table):
        return frozenset()
    from g2egrid_api.analyse.reglages_defaut import defauts

    reg = defauts()["reglages"]
    nom = type(el).__name__
    if nom.startswith("MMC"):
        fam = reg["MMC"]
    elif table == "T_SMs":
        fam = reg["SM"]
    elif table.startswith("T_GFM"):
        fam = reg["GFM"]
    else:
        fam = reg["GFL"]
    return frozenset(k for k, v in fam.items() if _nombre(v))


def _proche(a: float, b: float) -> bool:
    return math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-14)


def _classe_descriptions(t: Tables, table: str, index: int, el) -> str:
    """La classe dont on prend les descriptions : celle de l'element, ou,
    pour un element de ``T_Blocs``, celle de l'equipement natif d'ou vient
    son modele."""
    if table != "T_Blocs":
        return type(el).__name__
    brut = t.MODELES_BLOCS.get(t.T_Blocs[index][2]) or {}
    amorce = brut.get("amorce") if isinstance(brut, dict) else None
    return str((amorce or {}).get("classe") or type(el).__name__)


def _descriptions_propres(t: Tables, table: str, index: int) -> dict:
    """Les descriptions qu'un equipement decrit en JSON (une ligne de
    ``T_Blocs``, son modele dans ``MODELES_BLOCS``) donne a ses noms : elles
    passent avant celles de la bibliotheque (:func:`g2egrid.elements.
    descriptions.du_modele`). Une description mal formee n'en donne aucune
    (la bibliotheque l'a deja signalee)."""
    if table != "T_Blocs":
        return {}
    try:
        return descriptions.du_modele(t.MODELES_BLOCS.get(t.T_Blocs[index][2]) or {})
    except ValueError:
        return {}


# ------------------------------------------------------------------ symboles
def _symboles_modele(m: dict) -> list[tuple[str, str]]:
    """``(nom, genre)`` des symboles d'un modele a equations, dans l'ordre
    d'affichage : etats, algebriques, entrees du reseau citees, consignes,
    sorties."""
    exprs: list[str] = []
    for e in m.get("etats") or []:
        exprs.append(str(e.get("derivee", "")))
    for a in m.get("algebriques") or []:
        exprs.append(str(a.get("expr", a.get("residu", ""))))
    exprs += [str(v) for v in (m.get("sorties") or {}).values()]
    cites = set(_NOM.findall(" ".join(exprs)))
    entrees = _ENTREES_EQUATIONS
    if surcharge.est_surcharge(m):
        # modifie sur place : ses entrees, tension continue ``v_dc`` comprise
        entrees = tuple(surcharge.entrees_surcharge(surcharge.classe_du_modele(m)))
    out = [(e["nom"], "etat") for e in m.get("etats") or []]
    out += [(a["nom"], "algebrique") for a in m.get("algebriques") or []]
    out += [(n, "entree") for n in entrees if n in cites]
    for c in m.get("consignes") or []:
        out.append((c if isinstance(c, str) else c["nom"], "consigne"))
    out += [(k, "sortie") for k in m.get("sorties") or {}]
    return out


def _symboles_compiles(el) -> list[tuple[str, str]]:
    """``(nom, genre)`` des symboles des equations compilees d'une classe
    (celles qu'affiche un element qui ne se modifie pas)."""
    cls = type(el)
    lignes = er._lignes_lisibles(el, sorties_noeud=True)
    cites = set(_NOM.findall(" ".join(li["expression"] for li in lignes)))
    spec = cls.compiled().spec
    consignes = set(getattr(cls, "svc_inputs", ()) or ())
    # les etats et les variables algebriques dans l'ordre des equations
    # (celui de la fiche pour un convertisseur : par sous-systeme)
    out = [(li["variable"], "etat") for li in lignes if li["genre"] == "etat"]
    out += [
        (li["variable"], "algebrique") for li in lignes if li["genre"] == "algebrique"
    ]
    out += [
        (n, "consigne" if n in consignes else "entree")
        for n in spec.inputs
        if n in cites
    ]
    out += [(li["variable"], "sortie") for li in lignes if li["genre"] == "sortie"]
    return out


def _symboles(t: Tables, table: str, index: int, el) -> tuple[list, dict]:
    """Les symboles des equations que montre la fiche, et la correspondance
    nom affiche -> etat de l'element (pour la valeur a l'equilibre)."""
    try:
        m = er.modele_element(t, (table, index))
    except SchemaInvalide:
        return _symboles_compiles(el), {}
    corr = dict(((m.get("amorce") or {}).get("correspondance")) or {})
    return _symboles_modele(m), corr


def _note_condensateur(t: Tables, table: str, index: int) -> tuple[str, str] | None:
    """``(francais, anglais)`` : la fiche d'un condensateur shunt est celle de
    son noeud -- sa capacite s'y ajoute, il n'a pas d'equation propre."""
    r = getattr(t, table)[index]
    if table == "T_Shunts" and float(r[2]) >= 0:
        nom, b, B = f"Csh{int(r[0])}_{int(r[1])}", int(r[1]), float(r[2])
        fr = (
            f"{nom} est un condensateur shunt : il n'a pas d'equation propre, "
            f"sa susceptance (B = {B:g} pu, dans ses proprietes) s'ajoute a la "
            f"capacite du noeud bus{b}. Voici la fiche de ce noeud."
        )
        en = (
            f"{nom} is a shunt capacitor: it has no equation of its own, its "
            f"susceptance (B = {B:g} pu, in its properties) adds to the "
            f"capacitance of node bus{b}. Here is the sheet of this node."
        )
        return fr, en
    if table == "T_ShuntsDC":
        n, b, C = int(r[0]), int(r[1]), float(r[2])
        fr = (
            f"Condensateur continu {n} : il n'a pas d'equation propre, sa "
            f"capacite (C = {C:g} pu, dans ses proprietes) s'ajoute a celle du "
            f"noeud continu bus{b}. Voici la fiche de ce noeud."
        )
        en = (
            f"DC capacitor {n}: it has no equation of its own, its capacitance "
            f"(C = {C:g} pu, in its properties) adds to that of DC node bus{b}. "
            "Here is the sheet of this node."
        )
        return fr, en
    return None


# --------------------------------------------------------------------- fiche
def _charge_du_bus(t: Tables, bus: int) -> complex:
    """La consommation du bus ``bus`` (W, var) : sa charge R-L de ``Y_DER`` et
    ses charges speciales de ``T_Loads``."""
    s = 0j
    for r in t.Y_DER:
        if int(r[0]) == bus:
            s += complex(float(r[7]), float(r[8]))
    for r in t.T_Loads:
        if int(r[1]) == bus:
            s += complex(float(r[2]), float(r[3]))
    return s


#: les tables d'une SOURCE : sa puissance est la production de son bus
_SOURCES = re.compile(r"^T_(SMs|GFM\d+s|GFL\d+s|IBs)$")


def _puissance(t: Tables, table: str, index: int, el, s_bus: complex, bus: int):
    """``(S, sens)`` de l'element au load flow (VA, var) : une source produit
    ce que son bus produit (``s_bus``, l'injection nette en pu, plus sa
    charge) ; une charge R-L, une charge speciale ou un modele de charge
    consomme ce que sa ligne ou ses parametres demandent, que le load flow
    tient exactement. ``(None, None)`` pour un element qui n'est ni l'un ni
    l'autre (un noeud, une reactance shunt)."""
    Sb = float(t.Sb)
    if table == "Y_DER" and type(el).__name__ == "RLLoad":
        r = t.Y_DER[index]
        return complex(float(r[7]), float(r[8])), "consommee"
    if table == "T_Loads":
        r = t.T_Loads[index]
        return complex(float(r[2]), float(r[3])), "consommee"
    if table == "T_Blocs":
        comp = getattr(getattr(type(el), "compilation", None), "comportement", None)
        if (comp or {}).get("type") == "charge":
            import sympy as sp

            env = {sp.Symbol(k): float(v) for k, v in el.pdict.items() if _nombre(v)}
            P, Q = (float(sp.sympify(comp[k]).xreplace(env)) for k in ("P", "Q"))
            return complex(P, Q) * Sb, "consommee"
        return s_bus * Sb + _charge_du_bus(t, bus), "produite"
    if _SOURCES.match(table):
        return s_bus * Sb + _charge_du_bus(t, bus), "produite"
    return None, None


def _point(t: Tables, table: str, index: int, el, net, lf, initialise: bool) -> dict:
    """Ce que le load flow donne a l'element ::

        {"bus": 5, "converge": True, "V": 1.01, "angle": -3.2,
         "P": 12.0, "Q": 3.1, "sens": "produite" | "consommee",
         "V_dc": 0.99,                       # un element a port continu
         "impedance": {"R": .., "X": .., "R_ohm": .., "X_ohm": .., "L_mH": ..,
                       "Un_kV": ..}}         # une charge R-L

    ``V`` (pu) et ``angle`` (degres) : la tension de son bus alternatif ;
    ``P``, ``Q`` (MW, Mvar) : la puissance que l'element y produit (une
    source : la production du bus, sa charge rajoutee a l'injection nette)
    ou y consomme (une charge : ce que sa ligne demande, que le load flow tient
    exactement). Une charge R-L (``RLLoad``) a de plus l'impedance qui consomme
    cette puissance a la tension du load flow -- ``R + jX = |V|^2/conj(S)``,
    en pu de la base du reseau et en ohms, et l'inductance ``L = X/(2.pi.f0)``
    -- : sa classe la recale a l'initialisation, on la lit sur l'element. Sans
    load flow converge, seules les cles ``bus`` et ``converge`` sont la."""
    bus = None
    ports = tuple(getattr(type(el), "ports", ()) or ())
    buses = [int(b) for b in getattr(el, "buses", ()) or ()]
    if ports == ("t",) and buses:
        bus = buses[0]
    out: dict[str, Any] = {
        "bus": bus,
        "converge": bool(lf is not None and lf.converged),
    }
    if not out["converge"]:
        return out
    Sb = float(t.Sb)
    if bus is not None:
        idx = net._bus_index()
        if bus in idx:
            v = complex(lf.V[idx[bus]])
            out["V"] = abs(v)
            out["angle"] = math.degrees(math.atan2(v.imag, v.real))
            s, sens = _puissance(t, table, index, el, complex(lf.S[idx[bus]]), bus)
            if s is not None:
                out["sens"] = sens
                out["P"], out["Q"] = s.real / 1e6, s.imag / 1e6
    noeuds_dc = sorted(getattr(net, "bus_specs_dc", {}) or {})
    vdc = getattr(lf, "Vdc", None)
    vdc = [] if vdc is None else [float(x) for x in vdc]
    ports_dc = tuple(getattr(type(el), "ports_dc", ()) or ())
    if ports_dc and len(vdc) == len(noeuds_dc):
        b_dc = buses[len(ports)] if len(buses) > len(ports) else None
        if b_dc in noeuds_dc:
            out["V_dc"] = float(vdc[noeuds_dc.index(b_dc)])
    if type(el).__name__ == "RLLoad" and initialise and bus is not None:
        R, X = float(el.pdict["R"]), float(el.pdict["X"])
        Un = next((float(r[2]) for r in t.Y_DER if int(r[0]) == bus), 0.0)
        zb = Un**2 / Sb if Un > 0 else float("nan")
        out["impedance"] = {
            "R": R,
            "X": X,
            "R_ohm": R * zb,
            "X_ohm": X * zb,
            "L_mH": X * zb / float(net.wb) * 1e3,
            "Un_kV": Un / 1e3,
        }
    return out


def fiche_element(t: Tables, table: str, index: int) -> dict:
    """La fiche de l'element de ``table[index]`` ::

        {"element": {nom, classe, modele, bus, Sn, table, index,
                     bus_reglages},
         "etats": [...], "equilibre": {etat: x0},
         "parametres": [{nom, mathml, valeur, defaut, propre, modifie,
                         cible, pourquoi, description}],
         "symboles": [{nom, mathml, genre, description, x0?}],
         "reinitialiser": {element, bus, cles_bus, propres},
         "traductions": {francais: anglais},
         "note": ...}   # un condensateur shunt : la fiche est celle du noeud

    La ligne d'un VSC (``T_VSCs``) donne la fiche de son convertisseur, celle
    d'un condensateur shunt (``T_Shunts`` a B >= 0, ``T_ShuntsDC``) celle de
    son noeud, avec ``note`` qui le dit (voir
    :func:`g2egrid.reseau.noms.ligne_portee`).

    Leve ``ValueError`` (une 422) pour une ligne qui n'existe pas ou qui ne
    porte aucun element dynamique."""
    _ligne_valide(t, table, index)
    net = assembler(t)
    par_nom = {e.name: e for e in net.all_elements}
    # la ligne d'un VSC designe son convertisseur ; un condensateur shunt n'a
    # pas d'equation propre : sa fiche est celle de son noeud, et le dit
    note = _note_condensateur(t, table, index)
    table, index, nom_porte = ligne_portee(t, table, index)
    noms = [nom_porte] if nom_porte else noms_element(t, table, index)
    if table == "Y_DER" and not nom_porte:
        r = t.Y_DER[index]
        if not (float(r[7]) or float(r[8])):
            noms = noms[1:]  # un bus sans charge : son noeud
    el = next((par_nom[n] for n in noms if n in par_nom), None)
    if el is None:
        raise ValueError(f"{table}[{index}] : aucun element dynamique a decrire")
    classe = type(el).__name__
    classe_d = _classe_descriptions(t, table, index, el)
    propres_d = _descriptions_propres(t, table, index)
    construits = {k: float(v) for k, v in el.pdict.items() if _nombre(v)}
    equilibre: dict[str, float] = {}
    initialise = False
    lf = None
    try:
        lf = net.run_loadflow()
        net.solve_equilibrium()
        equilibre = {n: float(v) for n, v in zip(el.states, el.x0)}
        initialise = True
    except Exception:  # noqa: BLE001 -- la fiche reste utile sans equilibre
        equilibre = {}
    reinit = _reinitialiser(t, el.name, table, index)
    if reinit["propres"] or reinit["cles_bus"]:
        try:
            net_def = assembler(_sans_reglages_propres(t, reinit))
            el_def = next(e for e in net_def.all_elements if e.name == el.name)
            defauts = {k: float(v) for k, v in el_def.pdict.items() if _nombre(v)}
        except Exception:  # noqa: BLE001 -- sans defaut calculable, la valeur
            defauts = dict(construits)
    else:
        defauts = dict(construits)
    propres = t.PARAMS_PAR_ELEMENT.get(el.name, {})
    cles_bus = set(reinit["cles_bus"])
    famille = _cles_famille(table, el)
    ligne = getattr(t, table)[index]
    # un GFM ou un GFL a transformateur integre (colonnes R2/L2 de sa ligne) :
    # la ligne l'emporte sur les reglages de bus, R2_pu et L2_pu s'ecrivent
    # donc sur l'element lui-meme
    integres = (
        {"R2_pu", "L2_pu"}
        if table.startswith(("T_GFM", "T_GFL")) and len(ligne) > 4
        else set()
    )
    recales = RECALES | RECALES_PAR_CLASSE.get(classe, frozenset())
    traductions: dict[str, str] = {}
    if note:
        traductions[note[0]] = note[1]

    def traduire(d: tuple[str, str] | None) -> str:
        if d is None:
            return ""
        traductions[d[0]] = d[1]
        return d[0]

    parametres = []
    # la puissance nominale d'abord : elle donne l'echelle de tout le reste
    puissance = _puissance_nominale(t, table, index)
    if puissance:
        col, sn = puissance
        dcdc = col == "Pn_W"
        parametres.append(
            {
                "nom": "Pn" if dcdc else "Sn",
                "mathml": fiches.mathml_symbole("P_n" if dcdc else "S_n"),
                "valeur": sn,
                "defaut": sn,
                "propre": False,
                "modifie": False,
                "cible": "ligne",
                "colonne": col,
                "unite": "MW" if dcdc else "MVA",
                "echelle": 1e6,
                "pourquoi": "",
                "description": traduire(DESCRIPTION_PUISSANCE[col]),
            }
        )
    for k in el.params:
        v = el.pdict.get(k)
        if not _nombre(v):
            continue
        valeur = float(v)
        if k == "kS" and puissance and puissance[0] == "Sn_VA":
            raison = "sn"
        elif k in PARAMS_RESEAU:
            raison = "reseau"
        elif k in DRAPEAUX:
            raison = "drapeau"
        elif classe in NOEUDS:
            raison = "noeud"
        elif k in recales or (initialise and not _proche(valeur, construits[k])):
            raison = "recale"
        elif k in ("P0", "Q0") and hasattr(el, "P"):
            raison = "programme"
        else:
            raison = None
        defaut = defauts.get(k, construits.get(k, valeur))
        propre = k in propres or k in cles_bus
        if raison is not None:
            cible = None
        elif k in famille and k not in integres:
            cible = "bus"
        else:
            cible = "element"
        parametres.append(
            {
                "nom": k,
                "mathml": fiches.mathml_symbole(k),
                "valeur": valeur,
                "defaut": defaut,
                "propre": propre,
                "modifie": propre or not _proche(valeur, defaut),
                "cible": cible,
                "pourquoi": traduire(POURQUOI[raison]) if raison else "",
                "description": traduire(
                    propres_d.get(k) or descriptions.decrire(classe_d, k, "parametre")
                ),
            }
        )

    liste, corr = _symboles(t, table, index, el)
    symboles = []
    # un meme nom peut etre entree ET sortie (``w`` : la pulsation du repere
    # en entree, la vitesse donnee au repere en sortie) : un symbole par genre
    vus: set[tuple[str, str]] = set()
    for n, genre in liste:
        if (n, genre) in vus:
            continue
        vus.add((n, genre))
        s = {
            "nom": n,
            "mathml": fiches.mathml_symbole(n),
            "genre": traduire(GENRES[genre]),
            "description": traduire(
                propres_d.get(n) or descriptions.decrire(classe_d, n, genre)
            ),
        }
        x = equilibre.get(corr.get(n, n)) if genre == "etat" else None
        if x is not None:
            s["x0"] = x
        symboles.append(s)

    bus = [int(b) for b in getattr(el, "buses", ()) or ()]
    return {
        "element": {
            "nom": el.name,
            "classe": classe,
            # un element aux equations modifiees sur place : sa classe (le nom
            # de son modele compile porte une empreinte, sans interet ici)
            "modele": classe
            if hasattr(type(el), "_modele_surcharge")
            else (type(el).model_name or classe),
            "bus": bus,
            "Sn": getattr(el, "Sn", None)
            or (puissance[1] if puissance and puissance[0] == "Sn_VA" else None),
            "table": table,
            "index": index,
            # le bus dont PARAMS_PAR_BUS regle l'element (cible "bus")
            "bus_reglages": _bus_de_ligne(t, table, index)
            if _TABLES_REGLEES.match(table)
            else None,
        },
        "etats": list(el.states),
        "equilibre": equilibre,
        "point": _point(t, table, index, el, net, lf, initialise),
        "parametres": parametres,
        "symboles": symboles,
        "reinitialiser": reinit,
        "traductions": traductions,
        # un condensateur shunt : pourquoi c'est la fiche de son noeud
        **({"note": note[0]} if note else {}),
    }
