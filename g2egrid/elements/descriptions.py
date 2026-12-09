"""Les descriptions courtes des parametres et des symboles des modeles.

La fiche d'un equipement (atelier) montre, a cote de chaque parametre et de
chaque symbole de ses equations, quelques mots qui disent ce qu'il est. Ils
sont ecrits ici, en francais et en anglais (``(francais, anglais)``), et nulle
part ailleurs.

Un meme nom n'a pas toujours le meme sens : ``R`` est la resistance d'une
branche, celle d'un bus infini ou la resistance equivalente d'une charge ;
``w`` est, en ENTREE d'un modele a equations, la pulsation du repere du
reseau, et en SORTIE la vitesse d'un formeur. Une description se cherche donc
dans cet ordre (:func:`decrire`) :

1. la CLASSE (``"RLLoad"``), pour le genre demande puis tous genres ;
2. sa FAMILLE (:func:`famille` : ``"SM"``, ``"GFM"``, ``"branche"``...) ;
3. les noms du MODELE A EQUATIONS (entrees ``vd``, ``vq``, ``V``, ``w``...),
   pour le genre demande ;
4. les descriptions GENERALES.

``tests/test_descriptions.py`` verifie que chaque parametre et chaque symbole
de chaque classe de la bibliotheque a sa description, dans les deux langues.

UN EQUIPEMENT DECRIT EN JSON (un modele de la bibliotheque, ``T_Blocs``)
porte les descriptions de ses propres noms (:func:`du_modele`) : elles passent
avant tout le reste. Les noms que le reseau lui donne (``vd``, ``vq``, ``w``,
``wb``, ``kS``, sorties ``id``, ``iq``...) gardent les descriptions communes.
"""

from __future__ import annotations

__all__ = [
    "decrire",
    "description",
    "du_modele",
    "famille",
]

D = tuple[str, str]

# ------------------------------------------------------------------ general
GENERAL: dict[str, D] = {
    # --- fournis par le reseau
    "wb": (
        "pulsation de base du reseau, 2.pi.f0 [rad/s]",
        "base angular frequency of the network, 2.pi.f0 [rad/s]",
    ),
    "kS": (
        "rapport des puissances Sn/Sb : base de l'equipement vers base du reseau",
        "power ratio Sn/Sb: from equipment base to network base",
    ),
    "kVdc": (
        "rapport des bases de tension continue (noeud / convertisseur)",
        "ratio of DC voltage bases (node / converter)",
    ),
    "w_ref": (
        "pulsation du repere dq global [pu]",
        "angular frequency of the global dq frame [pu]",
    ),
    "theta_g": (
        "angle de l'element de reference du repere global [rad]",
        "angle of the reference element of the global frame [rad]",
    ),
    "theta_g0": (
        "angle de reference a l'equilibre, recale au load flow [rad]",
        "reference angle at equilibrium, set by the load flow [rad]",
    ),
    # --- tensions et courants de port
    "vd_t": (
        "tension du bus, axe D du repere global [pu]",
        "bus voltage, D axis of the global frame [pu]",
    ),
    "vq_t": (
        "tension du bus, axe Q du repere global [pu]",
        "bus voltage, Q axis of the global frame [pu]",
    ),
    "vd_f": (
        "tension du bus de depart (cote f), axe D [pu]",
        "sending-end bus voltage (side f), D axis [pu]",
    ),
    "vq_f": (
        "tension du bus de depart (cote f), axe Q [pu]",
        "sending-end bus voltage (side f), Q axis [pu]",
    ),
    "id_t": (
        "courant injecte au bus (cote t), axe D, pu base reseau",
        "current injected into the bus (side t), D axis, pu network base",
    ),
    "iq_t": (
        "courant injecte au bus (cote t), axe Q, pu base reseau",
        "current injected into the bus (side t), Q axis, pu network base",
    ),
    "id_f": (
        "courant injecte au bus de depart (cote f), axe D, pu base reseau",
        "current injected into the sending-end bus (side f), D axis, pu network base",
    ),
    "iq_f": (
        "courant injecte au bus de depart (cote f), axe Q, pu base reseau",
        "current injected into the sending-end bus (side f), Q axis, pu network base",
    ),
    "p_f": (
        "puissance active qui part du bus f [pu]",
        "active power leaving bus f [pu]",
    ),
    "q_f": (
        "puissance reactive qui part du bus f [pu]",
        "reactive power leaving bus f [pu]",
    ),
    "v_t": (
        "tension du noeud continu (cote t) [pu]",
        "DC node voltage (side t) [pu]",
    ),
    "v_f": (
        "tension du noeud continu de depart (cote f) [pu]",
        "sending-end DC node voltage (side f) [pu]",
    ),
    "i_t": (
        "courant injecte au noeud continu (cote t) [pu]",
        "current injected into the DC node (side t) [pu]",
    ),
    "i_f": (
        "courant injecte au noeud continu de depart (cote f) [pu]",
        "current injected into the sending-end DC node (side f) [pu]",
    ),
    "v_dc": (
        "tension du noeud continu raccorde [pu]",
        "voltage of the connected DC node [pu]",
    ),
    "i_dc": (
        "courant injecte au noeud continu [pu]",
        "current injected into the DC node [pu]",
    ),
    # --- mesures et sorties de service
    "P": (
        "puissance active injectee (pu base equipement)",
        "injected active power (pu equipment base)",
    ),
    "Q": (
        "puissance reactive injectee (pu base equipement)",
        "injected reactive power (pu equipment base)",
    ),
    "p": ("puissance active (mesure) [pu]", "active power (measurement) [pu]"),
    "q": ("puissance reactive (mesure) [pu]", "reactive power (measurement) [pu]"),
    "Vt": (
        "module de la tension aux bornes [pu]",
        "terminal voltage magnitude [pu]",
    ),
    "theta_out": (
        "angle de l'element, donne au repere [rad]",
        "angle of the element, given to the frame [rad]",
    ),
    "omega": ("pulsation de l'element [pu]", "angular frequency of the element [pu]"),
    "theta": (
        "angle de l'element dans le repere global [rad]",
        "angle of the element in the global frame [rad]",
    ),
    "vdc_out": (
        "tension continue (mesure) [pu]",
        "DC voltage (measurement) [pu]",
    ),
    "w_pll_out": (
        "pulsation estimee par la PLL (mesure) [pu]",
        "angular frequency estimated by the PLL (measurement) [pu]",
    ),
    "theta_pll_out": (
        "angle de la PLL (mesure) [rad]",
        "PLL angle (measurement) [rad]",
    ),
    "W_out": (
        "energie stockee dans les sous-modules (mesure) [s]",
        "energy stored in the submodules (measurement) [s]",
    ),
    "dp": (
        "echelon de puissance active demande [pu]",
        "requested active power step [pu]",
    ),
    "dq": (
        "echelon de puissance reactive demande [pu]",
        "requested reactive power step [pu]",
    ),
    # --- limiteurs et drapeaux
    "Imax": (
        "courant maximal (limitation), pu de l'equipement",
        "maximum current (limiting), pu of the equipment",
    ),
    "Taw": (
        "constante de temps du retro-calcul anti-emballement [s]",
        "anti-windup back-calculation time constant [s]",
    ),
    "mode_lim": (
        "drapeau de limitation de courant (0 en petit signal)",
        "current limiting flag (0 in small signal)",
    ),
    "Mmax": (
        "indice de modulation maximal (0 : sans saturation)",
        "maximum modulation index (0: no saturation)",
    ),
    "Taw_v": (
        "constante de temps du retro-calcul de la saturation de tension [s]",
        "back-calculation time constant of the voltage saturation [s]",
    ),
    "mode_vsat": (
        "drapeau de saturation de tension (0 en petit signal)",
        "voltage saturation flag (0 in small signal)",
    ),
    "bloque": (
        "drapeau : convertisseur bloque (0 en service)",
        "flag: converter blocked (0 in service)",
    ),
    "mode_bt": (
        "drapeau de sous-tension : la charge devient une impedance (0 en petit signal)",
        "undervoltage flag: the load becomes an impedance (0 in small signal)",
    ),
    "mode_e2": (
        "drapeau de butee de l'amplificateur de l'AVR (0 en petit signal)",
        "AVR amplifier limit flag (0 in small signal)",
    ),
    "mode_fuel": (
        "drapeau de butee de carburant (0 en petit signal)",
        "fuel limit flag (0 in small signal)",
    ),
    "eps_v": (
        "lissage de la conduction (rayon du raccord) [pu]",
        "conduction smoothing (corner radius) [pu]",
    ),
}

# ------------------------------------------- noms du modele a equations
#: les noms qu'un modele a equations (:mod:`g2egrid.elements.modele_json`)
#: donne aux entrees et aux sorties du reseau, par ``(genre, nom)``
EQUATIONS: dict[tuple[str, str], D] = {
    ("entree", "vd"): (
        "tension du bus, axe D du repere global [pu]",
        "bus voltage, D axis of the global frame [pu]",
    ),
    ("entree", "vq"): (
        "tension du bus, axe Q du repere global [pu]",
        "bus voltage, Q axis of the global frame [pu]",
    ),
    ("entree", "V"): ("module de la tension du bus [pu]", "bus voltage magnitude [pu]"),
    ("entree", "w"): (
        "pulsation du repere du reseau [pu]",
        "angular frequency of the network frame [pu]",
    ),
    ("entree", "theta_g"): GENERAL["theta_g"],
    ("sortie", "id"): (
        "courant injecte au reseau, axe D, pu base reseau",
        "current injected into the network, D axis, pu network base",
    ),
    ("sortie", "iq"): (
        "courant injecte au reseau, axe Q, pu base reseau",
        "current injected into the network, Q axis, pu network base",
    ),
    ("sortie", "theta"): (
        "angle de l'element, donne au repere [rad]",
        "angle of the element, given to the frame [rad]",
    ),
    ("sortie", "w"): (
        "vitesse de l'element, donnee au repere [pu]",
        "speed of the element, given to the frame [pu]",
    ),
    ("sortie", "P"): (
        "puissance active injectee au reseau [pu]",
        "active power injected into the network [pu]",
    ),
    ("sortie", "Q"): (
        "puissance reactive injectee au reseau [pu]",
        "reactive power injected into the network [pu]",
    ),
}

# ------------------------------------------------------------------ noeuds
_NOEUD: dict[str, D] = {
    "C": (
        "capacite du noeud : demi-charge des lignes et condensateurs [pu]",
        "node capacitance: half line charging and capacitors [pu]",
    ),
    "R": (
        "resistance de causalite du noeud [pu]",
        "causality resistance of the node [pu]",
    ),
    "vd": ("tension du noeud, axe D [pu]", "node voltage, D axis [pu]"),
    "vq": ("tension du noeud, axe Q [pu]", "node voltage, Q axis [pu]"),
    "isum_d": (
        "somme des courants injectes au noeud, axe D [pu]",
        "sum of the currents injected into the node, D axis [pu]",
    ),
    "isum_q": (
        "somme des courants injectes au noeud, axe Q [pu]",
        "sum of the currents injected into the node, Q axis [pu]",
    ),
    "vd_o": (
        "tension du noeud (sortie), axe D [pu]",
        "node voltage (output), D axis [pu]",
    ),
    "vq_o": (
        "tension du noeud (sortie), axe Q [pu]",
        "node voltage (output), Q axis [pu]",
    ),
    "vmag": ("module de la tension du noeud [pu]", "node voltage magnitude [pu]"),
    "v": ("tension du noeud continu [pu]", "DC node voltage [pu]"),
    "isum": (
        "somme des courants injectes au noeud continu [pu]",
        "sum of the currents injected into the DC node [pu]",
    ),
    "v_o": ("tension du noeud continu (sortie) [pu]", "DC node voltage (output) [pu]"),
}

# ---------------------------------------------------------- par classe
#: les classes du reseau ecrites en Python (les equipements decrivent leurs
#: noms dans leur fichier JSON, :func:`g2egrid.elements.chargeur.descriptions_de`)
PAR_CLASSE: dict[str, dict[str, D]] = {
    "Repere": {
        "theta": ("angle du repere [rad]", "frame angle [rad]"),
        "w_in": (
            "vitesse suivie par le repere [pu]",
            "speed followed by the frame [pu]",
        ),
        "w": ("pulsation du repere [pu]", "angular frequency of the frame [pu]"),
    },
}

#: famille -> descriptions
PAR_FAMILLE: dict[str, dict[str, D]] = {
    "noeud": _NOEUD,
}


def famille(classe: str) -> str | None:
    """La famille de descriptions d'une classe : ``"SM"``, ``"groupe"``,
    ``"convertisseur"``, ``"branche"``, ``"noeud"``, ``"charge"`` ou
    ``None``."""
    if classe.startswith("SynchronousMachine"):
        return "SM"
    if classe == "GroupeElectrogene":
        return "groupe"
    if classe.startswith(("GFM", "GFL", "MMC")) or classe in ("OnduleurVF",):
        return "convertisseur"
    if classe in ("Line", "Branch", "Transformer"):
        return "branche"
    if classe in ("Bus", "IdealBus", "ResistiveBus", "BusDC"):
        return "noeud"
    if classe in ("RLLoad", "PLoad", "ILoad", "ZLoad", "ChargeACPref"):
        return "charge"
    return None


def decrire(classe: str | None, nom: str, genre: str | None = None) -> D | None:
    """``(francais, anglais)`` du symbole ``nom`` d'un modele de la classe
    ``classe`` (``genre`` : ``"parametre"``, ``"etat"``, ``"algebrique"``,
    ``"entree"``, ``"consigne"``, ``"sortie"``), ou ``None``.

    Un EQUIPEMENT decrit ses noms dans son fichier JSON
    (:func:`g2egrid.elements.chargeur.descriptions_de`) ; les classes du reseau
    ecrites en Python (noeuds, repere) ont les leurs ici."""
    if classe and nom in PAR_CLASSE.get(classe, {}):
        return PAR_CLASSE[classe][nom]
    if genre == "entree" and nom in ("vd", "vq", "w", "theta_g"):
        # ce que le reseau donne a un modele a equations : la tension du bus
        # dans le repere global, la pulsation du repere -- pas la tension ni
        # la vitesse propres de l'element, qui portent parfois le meme nom
        return EQUATIONS[(genre, nom)]
    if classe:
        from g2egrid.elements import chargeur

        propres = chargeur.descriptions_de(classe)
        if nom in propres:
            return propres[nom]
    fam = famille(classe) if classe else None
    if fam and nom in PAR_FAMILLE.get(fam, {}):
        return PAR_FAMILLE[fam][nom]
    if genre in ("entree", "sortie") and (genre, nom) in EQUATIONS:
        return EQUATIONS[(genre, nom)]
    return GENERAL.get(nom)


def description(
    classe: str | None, nom: str, genre: str | None = None, langue: str = "fr"
) -> str:
    """La description dans la langue demandee (``"fr"`` ou ``"en"``), ou une
    chaine vide."""
    d = decrire(classe, nom, genre)
    if d is None:
        return ""
    return d[1] if langue == "en" else d[0]


# ------------------------------------------------- equipement decrit en JSON
def _texte(v, ou: str) -> D:
    """``(francais, anglais)`` d'une description de modele : un texte (le
    meme dans les deux langues) ou ``{"fr": ..., "en": ...}``."""
    if isinstance(v, str) and v.strip():
        return v.strip(), v.strip()
    if isinstance(v, dict) and isinstance(v.get("fr"), str) and v["fr"].strip():
        en = v.get("en")
        if en is not None and not (isinstance(en, str) and en.strip()):
            raise ValueError(f"{ou} : la description anglaise ('en') est un texte")
        return v["fr"].strip(), (en or v["fr"]).strip()
    raise ValueError(
        f"{ou} : une description est un texte, ou {{'fr': ..., 'en': ...}} "
        f"(recu : {v!r})"
    )


def du_modele(modele) -> dict[str, D]:
    """Les descriptions qu'un modele de la bibliotheque (equipement decrit en
    JSON) donne a ses noms : ``{nom: (fr,
    en)}``.

    Deux facons de les ecrire, au choix :

    * ``"descriptions": {"Tf": "constante du filtre [s]", "P_ref": {"fr":
      ..., "en": ...}}``, pour tout nom (parametre, etat, variable
      algebrique, consigne, sortie) ;
    * ``"description"`` (et ``"description_en"``) dans l'entree d'un etat,
      d'une variable algebrique ou d'une consigne.

    L'entree passe avant ``descriptions`` ; sans anglais, le francais sert
    aux deux langues. Une description mal formee leve ``ValueError`` (le
    message dit ou)."""
    out: dict[str, D] = {}
    if not isinstance(modele, dict):
        return out
    table = modele.get("descriptions")
    if table is not None:
        if not isinstance(table, dict):
            raise ValueError("descriptions est un objet {nom: description}")
        for nom, v in table.items():
            out[str(nom)] = _texte(v, f"descriptions.{nom}")
    for cle in ("etats", "algebriques", "consignes"):
        for x in modele.get(cle) or []:
            if not isinstance(x, dict) or "description" not in x:
                continue
            nom = str(x.get("nom"))
            fr = _texte(x["description"], f"{cle}.{nom}.description")[0]
            en = x.get("description_en")
            if en is not None and not (isinstance(en, str) and en.strip()):
                raise ValueError(f"{cle}.{nom}.description_en est un texte")
            out[nom] = (fr, (en or fr).strip())
    return out
