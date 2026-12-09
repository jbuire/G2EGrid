"""Export des tables vers un fichier reseau MATLAB.

POURQUOI UN EXPORT ALTERNATIF. La version MATLAB de G2ELIN lit un reseau par
``buildFromMatrices`` : treize matrices, puis des tables optionnelles par
couples nom/valeur. Les fichiers de
``matlab/G2Elin_V2/reseaux_test/reseaux_classiques/`` (``WSCC.m`` est le
modele) sont exactement cela : des donnees, puis un boilerplate. Ce module
refait ce fichier a partir d'un :class:`~g2egrid.reseau.tables.Tables`, ce qui
permet de rejouer cote MATLAB un reseau dessine ou calcule cote Python.

LES OPTIONS DE ``buildFromMatrices``. Les shunts (``'T_Shunts'`` : condensateur
du noeud ou reactance), les charges a courant ou a puissance constants
(``'T_LoadsSpeciales'``, ``core/complements`` de G2Elin V2) et le reseau
continu (``'T_BusDC'``, ``'T_LinesDC'``, ``'T_ShuntsDC'``, ``'T_VSCs'``,
``'T_DCDC'``, ``'T_LoadsDC'``, ``core/continu``) passent en options
(:data:`OPTIONS_MATLAB`) ; un reseau qui n'en a pas garde l'appel a treize
arguments. Un cable continu est ecrit en conducteur EQUIVALENT
(:func:`~g2egrid.reseau.tables.cable_dc` : ``Config`` et ``Circuits`` appliques).

CE QUI NE PASSE PAS LA FRONTIERE, ET POURQUOI ON LE DIT. ``buildFromMatrices``
ne connait ni les reglages fins des machines, ni les elements a modele
(``T_Blocs``). Plutot que de les perdre en silence, on rend un avertissement
par omission : le fichier reste executable, et le lecteur sait ce qu'il lui
manque.

CE QUE G2ELIN V2 NE PORTE PAS DU CONTINU EST UN REFUS, PAS UN AVERTISSEMENT :
les modes de station hors :data:`MODES_VSC_MATLAB` (``Vtheta``, ``droop``,
``droopI``), une station sur le bus de reference, les MMC, le statisme Q-V des
stations. Un reseau a liaison continue ampute de sa commande n'est pas une
approximation du reseau : c'est un autre reseau, qui converge et qui ment.

``T_Loads`` N'EST PAS LA MEME TABLE DE PART ET D'AUTRE. Cote MATLAB elle porte
les charges DYNAMIQUES ``[id, busID, P_W, Q_var]``, celles que Python fabrique
a partir des colonnes ``Pl_W``/``Ql_var`` de ``Y_DER`` ; la table ``T_Loads``
de Python, elle, ne contient que les charges SPECIALES (I et P), qui sont
``T_LoadsSpeciales`` cote MATLAB. ``WSCC.m`` montre la premiere
correspondance : ses trois charges figurent a la fois dans ``Y_DER`` et dans
``T_Loads``.
"""

from __future__ import annotations

import json
import re

import numpy as np

from g2egrid.elements.bus import NOEUDS_DEFAUT, R_CAUSALITE
from g2egrid.reseau.tables import (
    CLASSES_MMC,
    TABLES,
    TYPES_DCDC,
    Tables,
    cable_dc,
)

__all__ = ["appel_construction", "donnees_matlab", "options_matlab", "vers_matlab"]

#: Les tables passees a ``buildFromMatrices``, DANS SON ORDRE D'ARGUMENTS.
ORDRE_MATLAB = (
    "Y_DER",
    "T_Lines_SI",
    "T_Lines_pu",
    "T_Transfos",
    "T_IBs",
    "T_SMs",
    "T_GFM1s",
    "T_GFM2s",
    "T_GFM3s",
    "T_GFM4s",
    "T_GFL1s",
    "T_GFL2s",
    "T_Loads",
)

#: Les tables continues (``core/continu`` de G2Elin V2).
CONTINU = ("T_BusDC", "T_LinesDC", "T_ShuntsDC", "T_VSCs", "T_DCDC", "T_LoadsDC")

#: Les modes de station que G2Elin V2 porte : les autres refusent l'export.
MODES_VSC_MATLAB = ("PQ", "VdcQ", "PV", "VdcV")

#: Les tables optionnelles de ``buildFromMatrices``, dans l'ordre ou le
#: fichier les ecrit et les passe : table g2egrid -> (nom MATLAB, entete,
#: tableau de cellules -- une colonne de texte).
OPTIONS_MATLAB: dict[str, tuple[str, str, bool]] = {
    "T_Shunts": (
        "T_Shunts",
        "[ID, BusID, B_pu]   B > 0 : condensateur du noeud, B < 0 : reactance shunt",
        False,
    ),
    "T_Loads": (
        "T_LoadsSpeciales",
        (
            "{ID, BusID, P_W, Q_var, Type}   charges a courant (I) ou a "
            "puissance (P) constants"
        ),
        True,
    ),
    "T_BusDC": (
        "T_BusDC",
        "[BusID, Type, Un_V, V_pu, Pinj_W]   Type 1 : tension imposee, 2 : libre",
        False,
    ),
    "T_LinesDC": (
        "T_LinesDC",
        "[ID, From, To, Length_km, R_ohm_km, L_mH_km, C_uF_km]   conducteur equivalent",
        False,
    ),
    "T_ShuntsDC": ("T_ShuntsDC", "[ID, BusID, C_pu]", False),
    "T_VSCs": ("T_VSCs", "{ID, BusAC, BusDC, Mode}", True),
    "T_DCDC": ("T_DCDC", "{ID, BusDC, Pn_W, Type, P_W}   Type batterie ou pv", True),
    "T_LoadsDC": ("T_LoadsDC", "{ID, BusDC, P_W, Type}   Type P ou R", True),
}

#: Le nombre de colonnes que ``buildFromMatrices`` lit. Au-dela, ce sont les
#: colonnes optionnelles Rt/Xt (machines) ou R2/L2 (convertisseurs), qui cote
#: MATLAB se reglent dans l'objet apres construction.
COLONNES_MATLAB = {nom: len(TABLES[nom]) for nom in ORDRE_MATLAB}
COLONNES_MATLAB["T_Loads"] = 4  # [id, busID, P_W, Q_var], sans la colonne Type


def _nom_fonction(nom: str) -> str:
    """Un identifiant MATLAB tire du nom du reseau."""
    ident = re.sub(r"[^0-9A-Za-z_]", "_", nom).strip("_") or "reseau"
    return ident if ident[0].isalpha() else f"N{ident}"


def _nombre(v) -> str:
    """Un nombre, ecrit sans perte et sans notation inutile. Une chaine est
    un litteral MATLAB sur une ligne, apostrophes doublees : elle ne peut pas
    ajouter de code au fichier."""
    if isinstance(v, str):
        texte = " ".join(v.split()).replace("'", "''")
        return f"'{texte}'"
    f = float(v)
    if f.is_integer() and abs(f) < 1e15:
        return str(int(f))
    return repr(f)


def _matrice(
    nom: str, entete: str, lignes: list[list[str]], indent: str = "    "
) -> list[str]:
    """Une affectation de matrice MATLAB, colonnes alignees comme ``WSCC.m``."""
    out = [f"{indent}% {nom} : {entete}"]
    if not lignes:
        out.append(f"{indent}{nom} = [];")
        return out
    larg = [max(len(r[c]) for r in lignes) for c in range(len(lignes[0]))]
    out.append(f"{indent}{nom} = [")
    for r in lignes:
        cells = "  ".join(v.rjust(larg[c]) for c, v in enumerate(r))
        out.append(f"{indent}    {cells} ;")
    out.append(f"{indent}];")
    return out


def _cellules(
    nom: str, entete: str, lignes: list[list[str]], indent: str = "    "
) -> list[str]:
    """Une affectation de tableau de cellules MATLAB (une ligne par entree),
    pour les tables a colonne de texte."""
    out = [f"{indent}% {nom} : {entete}"]
    larg = [max(len(r[c]) for r in lignes) for c in range(len(lignes[0]))]
    out.append(f"{indent}{nom} = {{")
    for r in lignes:
        cells = ", ".join(v.rjust(larg[c]) for c, v in enumerate(r))
        out.append(f"{indent}    {cells} ;")
    out.append(f"{indent}}};")
    return out


def _tronquer(nom: str, rows, avertissements: list[str]) -> list[list[str]]:
    """Les lignes d'une table, ramenees aux colonnes que MATLAB lit."""
    n = COLONNES_MATLAB[nom]
    trop = [r for r in rows if len(r) > n]
    if trop:
        avertissements.append(
            f"{nom} : {len(trop)} ligne(s) ont des colonnes optionnelles "
            f"(au-dela de {n}) que buildFromMatrices ne lit pas ; elles sont "
            "omises. Cote MATLAB, ces reglages se posent sur l'objet apres "
            "construction."
        )
    return [[_nombre(v) for v in r[:n]] for r in rows]


def _refuser_continu(t: Tables) -> None:
    """Leve ``ValueError`` si la partie continue a ce que G2Elin V2 ne porte
    pas : voir le module."""
    if not any(getattr(t, nom) for nom in CONTINU):
        return
    manques: list[str] = []
    modes = sorted({str(r[3]) for r in t.T_VSCs} - set(MODES_VSC_MATLAB))
    if modes:
        manques.append(
            f"mode(s) de station {', '.join(modes)} (G2Elin V2 porte "
            f"{', '.join(MODES_VSC_MATLAB)})"
        )
    references = {int(r[0]) for r in t.Y_DER if int(r[1]) == 1}
    sur_reference = sorted(
        {int(r[1]) for r in t.T_VSCs if str(r[3]) in MODES_VSC_MATLAB} & references
    )
    if sur_reference:
        manques.append(
            "station sur le bus de reference (bus "
            f"{', '.join(map(str, sur_reference))} : mode Vtheta)"
        )
    mmc, qv = [], []
    for r in t.T_VSCs:
        b = int(r[1])
        for table, famille in (
            ("T_GFL2s", t.GFL_PARAMS),
            ("T_GFM3s", t.GFM_PARAMS),
            ("T_GFM4s", t.GFM_PARAMS),
        ):
            if not any(int(ligne[1]) == b for ligne in getattr(t, table)):
                continue
            reg = dict(famille) | dict(t.PARAMS_PAR_BUS.get(b, {}))
            modele = str(reg.get("modele", "vsc") or "vsc").lower()
            if table == "T_GFL2s" and modele in CLASSES_MMC:
                mmc.append(b)
            if reg.get("statisme_qv"):
                qv.append(b)
    if mmc:
        manques.append(f"MMC (bus {', '.join(map(str, sorted(mmc)))})")
    if qv:
        manques.append(
            f"statisme Q-V de station (bus {', '.join(map(str, sorted(qv)))})"
        )
    if manques:
        raise ValueError(
            f"{t.nom} : partie continue que G2Elin V2 ne porte pas encore -- "
            + " ; ".join(manques)
            + ". L'exporter sans eux ne donnerait pas une approximation du "
            "reseau mais un autre reseau. Export refuse."
        )


def _jeton(table: str, ident, v, permis: tuple[str, ...], casse) -> str:
    """Une colonne de texte, normalisee comme l'assembleur la lit ; un jeton
    inconnu leve ``ValueError`` (il ne passerait ni en Python ni en MATLAB)."""
    jeton = casse(str(v).strip())
    if jeton not in permis:
        raise ValueError(
            f"{table}, ligne {ident} : type {v!r} inconnu ({', '.join(permis)})"
        )
    return jeton


def _lignes_option(t: Tables, nom: str) -> list[list[str]]:
    """Les lignes d'une table optionnelle, au format que MATLAB lit."""
    rows = getattr(t, nom)
    if nom == "T_LinesDC":
        rows = [cable_dc(r) for r in rows]
    elif nom == "T_Loads":
        rows = [(*r[:4], _jeton(nom, r[0], r[4], ("I", "P"), str.upper)) for r in rows]
    elif nom == "T_DCDC":
        rows = [
            (*r[:3], _jeton(nom, r[0], r[3], TYPES_DCDC, str.lower), r[4]) for r in rows
        ]
    elif nom == "T_LoadsDC":
        rows = [(*r[:3], _jeton(nom, r[0], r[3], ("P", "R"), str.upper)) for r in rows]
    elif nom == "T_VSCs":
        rows = [(*r[:3], str(r[3])) for r in rows]
    n = len(TABLES[nom])
    return [[_nombre(v) for v in r[:n]] for r in rows]


def options_matlab(t: Tables) -> list[str]:
    """Les noms MATLAB des tables optionnelles que le reseau remplit, dans
    l'ordre de :data:`OPTIONS_MATLAB`."""
    return [m for nom, (m, _e, _c) in OPTIONS_MATLAB.items() if getattr(t, nom)]


def appel_construction(t: Tables, indent: str = "    ") -> list[str]:
    """L'appel a ``buildFromMatrices`` : les treize tables, puis les options
    que le reseau remplit, par couples nom/valeur."""
    opts = options_matlab(t)
    fin = ", ..." if opts else ");"
    L = [
        f"{indent}net.buildFromMatrices(Y_DER, T_Lines_SI, T_Lines_pu, T_Transfos, ...",
        (
            f"{indent}    T_IBs, T_SMs, T_GFM1s, T_GFM2s, T_GFM3s, T_GFM4s, T_GFL1s, "
            f"T_GFL2s, T_Loads{fin}"
        ),
    ]
    for k in range(0, len(opts), 2):
        paires = ", ".join(f"'{m}', {m}" for m in opts[k : k + 2])
        L.append(f"{indent}    {paires}{', ...' if k + 2 < len(opts) else ');'}")
    return L


def donnees_matlab(t: Tables, av: list[str], indent: str = "    ") -> list[str]:
    """Les treize tables de ``buildFromMatrices``, puis ses tables
    optionnelles (shunts, charges speciales, reseau continu), en affectations
    MATLAB. Ajoute a ``av`` un avertissement par omission. C'est la section
    DONNEES du fichier reseau (:func:`vers_matlab`) comme du script
    (:func:`g2egrid.formats.script_matlab.script_matlab`)."""
    # Les charges dynamiques MATLAB : les colonnes Pl/Ql de Y_DER.
    consommateurs = [r for r in t.Y_DER if r[7] or r[8]]
    charges = [
        [_nombre(k), _nombre(int(r[0])), _nombre(r[7]), _nombre(r[8])]
        for k, r in enumerate(consommateurs, start=1)
    ]
    L: list[str] = []
    for nom in ORDRE_MATLAB:
        L.append("")
        if nom == "T_Loads":
            L.extend(
                _matrice(
                    "T_Loads",
                    "[id, busID, P_W, Q_var]   (charges dynamiques : "
                    "colonnes Pl_W/Ql_var de Y_DER)",
                    charges,
                    indent,
                )
            )
            continue
        L.extend(
            _matrice(
                nom,
                "[" + ", ".join(TABLES[nom]) + "]",
                _tronquer(nom, getattr(t, nom), av),
                indent,
            )
        )

    # --- les options de buildFromMatrices : complements et reseau continu ---
    for nom, (m, entete, cellules) in OPTIONS_MATLAB.items():
        if not getattr(t, nom):
            continue
        L.append("")
        ecrire = _cellules if cellules else _matrice
        L.extend(ecrire(m, entete, _lignes_option(t, nom), indent))

    if t.T_Blocs:
        av.append(
            f"T_Blocs : {len(t.T_Blocs)} equipement(s) decrit(s) en JSON, sans "
            "equivalent dans buildFromMatrices : omis."
        )
    return L


def vers_matlab(t: Tables) -> tuple[str, list[str]]:
    """Le source d'un fichier reseau MATLAB, et ce qu'il n'a pas pu emporter.

    Rend ``(source, avertissements)``. ``source`` est un ``.m`` complet, au
    format de ``matlab/G2Elin_V2/reseaux_test/reseaux_classiques/WSCC.m``, pret
    a etre appele ; ``avertissements`` est la liste, en clair, de ce que
    ``buildFromMatrices`` ne sait pas prendre et qui n'est donc present dans le
    fichier qu'en commentaire.

    Leve ``ValueError`` si la partie continue a ce que G2Elin V2 ne porte
    pas : voir le module.
    """
    _refuser_continu(t)
    av: list[str] = []
    fn = _nom_fonction(t.nom)

    L = [
        f"function net = {fn}()",
        f"%{fn.upper()}  Reseau exporte de g2egrid.",
        "%",
        "%  Genere par g2egrid.formats.export.vers_matlab a partir des tables du reseau",
        (
            f'%  "{" ".join(str(t.nom).split())}". Seule la section DONNEES change '
            "d'un reseau a l'autre ;"
        ),
        "%  le reste est le boilerplate de buildFromMatrices.",
        "%",
        f"%  Base systeme : {t.Sb / 1e6:g} MVA, {t.f0:g} Hz.",
        "%",
        "%  USAGE :",
        f"%    net = {fn}();",
        "%    net.displayLoadFlow();                   % tableau load flow",
        "%    [Sys, ev, LM] = net.buildGlobalModel();  % modele petit-signal",
        "",
        "    %% ===================== PARAMETRES =====================",
        f"    Parameters.fb = {_nombre(t.f0)};        % frequence reseau (Hz)",
        f"    Parameters.Sb = {_nombre(t.Sb)};     % puissance de base systeme (VA)",
        "",
        "    %% ===================== DONNEES =====================",
    ]
    L += donnees_matlab(t, av)

    for nom_reglage in ("SM_PARAMS", "GFM_PARAMS", "GFL_PARAMS"):
        d = getattr(t, nom_reglage)
        if d:
            av.append(
                f"{nom_reglage} : {len(d)} reglage(s) de famille omis "
                f"({', '.join(sorted(d))}). Le fichier produit utilise les "
                "valeurs par defaut des classes MATLAB."
            )
    if t.PARAMS_PAR_BUS:
        av.append(
            f"PARAMS_PAR_BUS : reglages de {len(t.PARAMS_PAR_BUS)} bus omis. "
            "buildFromMatrices ne sait pas regler un equipement seul."
        )
    if t.PARAMS_PAR_ELEMENT:
        av.append(
            f"PARAMS_PAR_ELEMENT : parametres propres de {len(t.PARAMS_PAR_ELEMENT)} "
            "element(s) omis. buildFromMatrices ne sait pas regler un element seul."
        )
    if t.EQUATIONS_PAR_ELEMENT:
        av.append(
            "EQUATIONS_PAR_ELEMENT : equations modifiees de "
            f"{len(t.EQUATIONS_PAR_ELEMENT)} element(s) "
            f"({', '.join(sorted(t.EQUATIONS_PAR_ELEMENT))}) sans equivalent "
            "MATLAB : le fichier garde leurs equations natives."
        )

    L += [
        "",
        "    %% ===================== CONSTRUCTION (boilerplate) ==================",
        "    net = Network(Parameters.fb, Parameters.Sb);",
        *appel_construction(t, indent="    "),
        "",
        "    [R_Nodes, conv] = net.Load_flow(Y_DER, false);",
        "    if ~conv",
        f"        warning('{fn}:loadFlow', 'Load flow non converge.');",
        "    end",
        "end",
    ]
    return "\n".join(L) + "\n", av


def exporter(t: Tables) -> str:
    """Les tables, au format de la cellule de donnees des notebooks.

    Ce qui est dessine dans le constructeur redevient ainsi un reseau de
    test : meme format, meme ordre de colonnes, directement collable dans
    ``g2egrid/reseaux_test/``.
    """

    def val(v) -> str:
        if isinstance(v, str):
            # repr(), pas f"'{v}'" : une chaine avec une apostrophe ou un saut
            # de ligne ajoutait du code au script que l'on va executer
            return repr(v)
        if isinstance(v, (int, np.integer)) or (
            isinstance(v, float) and v.is_integer() and abs(v) < 1e6
        ):
            return str(int(v))
        return f"{v:.6g}"

    lignes = [
        f"NOM_RESEAU = {json.dumps(str(t.nom), ensure_ascii=False)}",
        "F_ZOOM = 5.0",
        "",
        f"f0 = {t.f0:g}",
        f"Sb = {t.Sb:g}",
        "",
        "# BusType : 1 = slack, 2 = PV, 3 = PQ",
    ]
    # le traitement des noeuds sans capacite, quand ce n'est pas le defaut :
    # les reseaux de parite MATLAB gardent la resistance de Node.m
    if t.R_NOEUDS != R_CAUSALITE:
        lignes[5:5] = [f"R_NOEUDS = {t.R_NOEUDS:g}"]
    if t.NOEUDS != NOEUDS_DEFAUT:
        lignes[5:5] = [f'NOEUDS = "{t.NOEUDS}"']
    for nom, colonnes in TABLES.items():
        rows = getattr(t, nom)
        lignes.append("")
        lignes.append(f"# {nom} : [{', '.join(colonnes)}]")
        if not rows:
            lignes.append(f"{nom} = []")
            continue
        lignes.append(f"{nom} = [")
        for r in rows:
            lignes.append("    (" + ", ".join(val(v) for v in r) + "),")
        lignes.append("]")
    for nom, d in (
        ("SM_PARAMS", t.SM_PARAMS),
        ("GFM_PARAMS", t.GFM_PARAMS),
        ("GFL_PARAMS", t.GFL_PARAMS),
    ):
        lignes.append("")
        lignes.append(f"{nom} = {dict(d)!r}")
    if t.PARAMS_PAR_BUS:
        lignes.append("")
        lignes.append(f"PARAMS_PAR_BUS = {dict(t.PARAMS_PAR_BUS)!r}")
    if t.PARAMS_PAR_ELEMENT:
        lignes.append("")
        lignes.append(f"PARAMS_PAR_ELEMENT = {dict(t.PARAMS_PAR_ELEMENT)!r}")
    if t.EQUATIONS_PAR_ELEMENT:
        # les equations modifiees sur place, par element (un dict JSON ecrit
        # en Python : True/False, chaines et nombres finis seulement)
        lignes.append("")
        lignes.append(f"EQUATIONS_PAR_ELEMENT = {dict(t.EQUATIONS_PAR_ELEMENT)!r}")
    if t.MODELES_BLOCS:
        # les modeles des lignes de T_Blocs : sans eux, la cellule ne
        # s'assemble pas (T_Blocs citerait un modele absent)
        lignes.append("")
        lignes.append(f"MODELES_BLOCS = {dict(t.MODELES_BLOCS)!r}")
    return "\n".join(lignes) + "\n"
