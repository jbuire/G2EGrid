"""Le catalogue d'equipements, sans HTTP : la bibliotheque des modeles JSON
(lire, enregistrer, retirer) et la creation d'un equipement.

Ces fonctions ne connaissent ni FastAPI ni les codes d'erreur : elles levent
:class:`~g2egrid.elements.modele.SchemaInvalide` (une ``ValueError``) avec un
message en francais, que le transport rend en 422.

LA BIBLIOTHEQUE D'EQUIPEMENTS : UN FICHIER JSON PAR EQUIPEMENT. Un
equipement s'y decrit en equations (``"genre": "equations"`` : etats et leurs
derivees, variables algebriques, consignes, parametres, sorties, et les
descriptions de ces noms) ; le guide
``docs/guide/equipements_json.md`` en donne le format. Deux dossiers, lus a
chaque appel -- un fichier depose apparait au catalogue a la lecture suivante :

* ``g2egrid/equipements/`` (:func:`dossier_equipements`, a cote du catalogue de
  reseaux, suivi par git) : les equipements LIVRES, ecrits a la main ou
  verses la par qui veut les partager ;
* ``modeles/`` sous le dossier des sauvegardes du catalogue
  (:func:`dossier_bibliotheque`, hors git) : ceux que l'atelier ENREGISTRE.
  Un modele enregistre masque l'equipement livre du meme nom (il en est la
  version modifiee) ; l'atelier ne retire que les siens.

Le nom du fichier est le nom de l'equipement, valide comme celui d'un reseau
(lettres, chiffres, ``_``, ``-``, 64 caracteres au plus, pas de chemin). Un
fichier illisible ou mal forme n'est pas tu : la liste le donne avec son
erreur.
"""

from __future__ import annotations

import copy
import datetime
import json
import os
import pathlib
import tempfile
from typing import Any

from g2egrid.elements import descriptions, modele, modele_json
from g2egrid.elements.modele import SchemaInvalide
from g2egrid.reseau import catalogue


# ------------------------------------------------------------ bibliotheque
def dossier_bibliotheque() -> pathlib.Path:
    """Le dossier des modeles que l'atelier enregistre, calcule a l'appel (il
    suit un catalogue redirige)."""
    return catalogue.dossier_sauvegardes() / "modeles"


def dossier_equipements() -> pathlib.Path:
    """Le dossier des equipements livres : ``equipements/`` a cote du
    catalogue de reseaux (``g2egrid/equipements/``), calcule a l'appel."""
    return catalogue.DOSSIER_RESEAUX.parent / "equipements"


#: les deux sources de la bibliotheque, dans l'ordre ou un nom se cherche :
#: un modele enregistre dans l'atelier masque l'equipement livre du meme nom
SOURCES = ("bibliotheque", "livre")


def _dossiers() -> list[tuple[str, pathlib.Path]]:
    return [("bibliotheque", dossier_bibliotheque()), ("livre", dossier_equipements())]


def _trouver(nom: str) -> tuple[str, pathlib.Path] | None:
    """``(source, chemin)`` du fichier de l'equipement ``nom``, ou ``None``."""
    nom = _nom_modele(nom)
    for source, d in _dossiers():
        p = d / f"{nom}.json"
        if p.is_file():
            return source, p
    return None


def _verifier_modele(schema) -> None:
    """La FORME d'un modele a equations, et celle de ses descriptions : leve
    :class:`SchemaInvalide` avec la raison (un fichier mal forme ne doit pas
    entrer : il casserait a l'ouverture)."""
    if not modele_json.est_modele_equations(schema):
        raise SchemaInvalide(
            "ce n'est pas un modele d'equipement : un modele a equations "
            '("genre": "equations") est attendu'
        )
    modele_json.verifier_forme_equations(schema)
    try:
        descriptions.du_modele(schema)
    except ValueError as err:
        raise SchemaInvalide(str(err)) from None


def _brut(p: pathlib.Path) -> Any:
    """Le contenu JSON du fichier ``p`` (``SchemaInvalide`` avec la ligne
    d'une erreur de JSON)."""
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except json.JSONDecodeError as err:
        raise SchemaInvalide(
            f"{p.name} : JSON invalide, ligne {err.lineno} colonne {err.colno} "
            f"({err.msg})"
        ) from None
    except (OSError, UnicodeDecodeError) as err:
        raise SchemaInvalide(f"{p.name} : illisible ({err})") from None


def _est_equipement(brut: Any) -> bool:
    """Un fichier d'EQUIPEMENT du paquet (une classe : ``"genre":
    "equipement"``, lu par :mod:`g2egrid.elements.chargeur`)."""
    return isinstance(brut, dict) and brut.get("genre") == "equipement"


def _hors_catalogue(brut: Any) -> bool:
    """Un fichier du dossier qui n'est pas un equipement du catalogue : les
    donnees des lignes d'arbre, un gabarit, une classe commune ou un defaut
    (``"catalogue": false``)."""
    if not isinstance(brut, dict):
        return False
    if brut.get("genre") == "lignes_arbre":
        return True
    return (
        _est_equipement(brut) and (brut.get("classe") or {}).get("catalogue") is False
    )


#: les modeles a equations des equipements du paquet, deja calcules : par
#: fichier, date et taille
_EXPORTS: dict[tuple, dict] = {}


def _modele_equipement(p: pathlib.Path, brut: dict) -> dict:
    """Le modele a equations (format de ``T_Blocs``) de l'equipement du
    paquet decrit par ``p`` : ses equations avec ses parametres par defaut et
    sa consommation s'il est une charge, ecrits pour 50 Hz -- ce que le
    catalogue pose sur un reseau et ouvre pour le modifier."""
    nom = p.name[: -len(".json")]
    if _hors_catalogue(brut):
        raise SchemaInvalide(
            f"{p.name} n'est pas un equipement du catalogue : "
            + str((brut.get("classe") or {}).get("hors_catalogue") or "classe interne")
        )
    st = p.stat()
    cle = (str(p), st.st_mtime_ns, st.st_size)
    if cle not in _EXPORTS:
        schema = modele_json.charge_native(
            modele_json.equations_depuis_element(nom, None, f0=50.0)
        )
        schema["titre"] = str(brut.get("titre") or nom)
        schema["descriptions"] = _descriptions_export(nom, schema)
        schema["description"] = (
            str(brut.get("description") or "").rstrip()
            + f" Modele a equations de l'equipement {nom} "
            f"(equipements/{nom}.json), avec ses parametres par defaut : "
            "fonctionnement libre (ses limitations et saturations ne sont pas "
            "reprises), gains regles pour 50 Hz."
        ).strip()
        _EXPORTS[cle] = schema
    return copy.deepcopy(_EXPORTS[cle])


#: le genre de chaque cle d'un modele a equations, pour decrire ses noms
_GENRES_EXPORT = (
    ("parametres", "parametre"),
    ("etats", "etat"),
    ("algebriques", "algebrique"),
    ("consignes", "consigne"),
)


def _descriptions_export(nom: str, schema: dict) -> dict:
    """``{nom: {"fr", "en"}}`` des noms du modele a equations exporte de
    l'equipement ``nom`` : ceux que son fichier decrit, et les noms communs
    (:func:`g2egrid.elements.descriptions.decrire`)."""
    textes = {}
    for cle, genre in _GENRES_EXPORT:
        v = schema.get(cle) or {}
        noms = (
            list(v)
            if isinstance(v, dict)
            else [x if isinstance(x, str) else str(x["nom"]) for x in v]
        )
        for n in noms:
            d = descriptions.decrire(nom, n, genre)
            if d is not None:
                textes[n] = {"fr": d[0], "en": d[1]}
    return textes


def _lire_fichier(p: pathlib.Path) -> dict:
    """Le modele du fichier ``p``, forme verifiee (``SchemaInvalide`` sinon,
    avec la ligne d'une erreur de JSON). Un equipement du paquet rend son
    modele a equations."""
    schema = _brut(p)
    if _est_equipement(schema):
        return _modele_equipement(p, schema)
    _verifier_modele(schema)
    return schema


def _nom_modele(nom) -> str:
    try:
        return catalogue._verifier_nom(nom)
    except ValueError:
        raise SchemaInvalide(
            f"nom de modele invalide : {nom!r} (lettres, chiffres, _ et - ; 64 "
            "caracteres au plus, sans chemin)"
        ) from None


def _chemin(nom: str) -> pathlib.Path:
    return dossier_bibliotheque() / f"{_nom_modele(nom)}.json"


#: taille maximale d'un modele range (octets de son JSON) : un GFM natif en
#: equations en fait 20 000 ; au-dela, ce n'est plus un modele ecrit a la main
TAILLE_MODELE_MAX = 2_000_000


class ModeleAbsent(FileNotFoundError):
    """Un modele qui n'est pas dans la bibliotheque (le transport en fait une 404)."""


def bibliotheque_liste() -> list[dict]:
    """``[{nom, titre, modifie, source, erreur?}]``, par nom : ``titre`` est
    le titre du schema (son nom a defaut), ``modifie`` la date de derniere
    modification (ISO UTC, a la seconde), ``source`` ``"livre"``
    (``g2egrid/equipements/``) ou ``"bibliotheque"`` (enregistre par
    l'atelier). Un fichier illisible ou mal forme (JSON casse, forme fausse,
    nom de fichier invalide) est liste avec ``erreur`` : c'est celui qu'on
    cherche quand un equipement n'apparait pas, et le taire le rendrait
    invisible sans le rendre valide."""
    vus: dict[str, dict] = {}
    for source, d in _dossiers():
        if not d.is_dir():
            continue
        for p in sorted(d.glob("*.json")):
            nom = p.name[: -len(".json")]
            if nom in vus:
                continue  # masque par le modele enregistre du meme nom
            m = {
                "nom": nom,
                "titre": nom,
                "modifie": datetime.datetime.fromtimestamp(
                    p.stat().st_mtime, tz=datetime.timezone.utc
                )
                .replace(microsecond=0)
                .isoformat(),
                "source": source,
            }
            try:
                _nom_modele(nom)
                brut = _brut(p)
                if _hors_catalogue(brut):
                    continue
                if not _est_equipement(brut):
                    _verifier_modele(brut)
                m["titre"] = str(brut.get("titre") or nom)
            except SchemaInvalide as err:
                m["erreur"] = str(err)
            vus[nom] = m
    return [vus[k] for k in sorted(vus)]


def bibliotheque_lire(nom: str) -> dict:
    """``{"schema": ...}`` du modele ``nom``, enregistre ou livre (la liste dit
    lequel) : son nom est celui du fichier, quoi qu'en dise le fichier."""
    trouve = _trouver(nom)
    if trouve is None:
        raise ModeleAbsent(f"modele {nom!r} absent de la bibliotheque")
    schema = _lire_fichier(trouve[1])
    schema["nom"] = _nom_modele(nom)
    return {"schema": schema}


def bibliotheque_enregistrer(schema: dict) -> dict:
    """Range ``schema`` sous son ``nom`` (remplace le modele du meme nom) :
    ``{"nom": ...}``. Le schema n'a pas a compiler (un brouillon se range),
    mais il doit avoir un nom valide et la forme d'un modele a equations. Il
    va dans la bibliotheque de l'atelier, jamais dans
    ``g2egrid/equipements/``."""
    _verifier_modele(schema)
    nom = _nom_modele(schema.get("nom"))
    d = dossier_bibliotheque()
    d.mkdir(parents=True, exist_ok=True)
    try:
        # NaN et inf ne sont pas du JSON : le fichier ne se relirait pas ailleurs
        texte = json.dumps(
            schema, ensure_ascii=False, indent=1, sort_keys=False, allow_nan=False
        )
    except ValueError:
        raise SchemaInvalide(
            "le schema contient une valeur non finie (NaN ou infini)"
        ) from None
    if len(texte.encode("utf-8")) > TAILLE_MODELE_MAX:
        raise SchemaInvalide(
            f"modele trop gros pour la bibliotheque ({len(texte) // 1000} ko, "
            f"au plus {TAILLE_MODELE_MAX // 1000} ko)"
        )
    # ecriture atomique : un lecteur ne voit jamais un fichier a moitie ecrit
    fd, tmp = tempfile.mkstemp(dir=d, suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as f:
            f.write(texte)
        os.replace(tmp, d / f"{nom}.json")
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)
    return {"nom": nom}


def bibliotheque_supprimer(nom: str) -> dict:
    """Retire le modele ``nom`` de la bibliotheque de l'atelier : ``{"nom":
    ...}``. Un equipement livre (``g2egrid/equipements/``) ne se retire pas
    d'ici : il se retire de son dossier ; s'il etait masque par un modele
    enregistre du meme nom, il reapparait."""
    p = _chemin(nom)
    if not p.is_file():
        livre = dossier_equipements() / f"{_nom_modele(nom)}.json"
        if livre.is_file():
            raise SchemaInvalide(
                f"{nom} est un equipement livre (equipements/{nom}.json) : il se "
                "retire de ce dossier, pas depuis l'atelier"
            )
        raise ModeleAbsent(f"modele {nom!r} absent de la bibliotheque")
    p.unlink()
    return {"nom": nom}


# ------------------------------------------------- catalogue d'equipements
#: l'ordre de la liste « A partir de » de l'onglet Catalogue ; les classes
#: elles-memes, et leur titre, sont celles des fichiers d'equipement du paquet
#: (``g2egrid/equipements/``) qui ne sont pas hors catalogue
_ORDRE_NATIFS = (
    "SynchronousMachine",
    "SynchronousMachineTR",
    "GFM1",
    "GFM2",
    "GFM3",
    "GFM4",
    "GFMdVOC",
    "GFMMatching",
    "GFL1",
    "GFL2",
    "IB",
    "RLLoad",
    "PLoad",
    "ILoad",
    "GroupeElectrogene",
    "ChargeACPref",
    "GFM3DC",
    "GFM4DC",
    "GFL2DC",
    "MMC",
    "MMCEnergie",
    "OnduleurVF",
    "SourceDC",
    "ChargeDC_P",
    "ChargeDC_R",
    "ConvertisseurDCDC",
    "BatterieDCDC",
    "Line",
    "Transformer",
    "LineDC",
)


def natifs_catalogue() -> dict[str, str]:
    """``{classe: titre}`` des equipements du paquet d'ou un equipement du
    catalogue peut partir, dans l'ordre de la liste de l'atelier."""
    from g2egrid.elements import chargeur

    trouves = {}
    for nom in chargeur.classes():
        j = chargeur.json_classe(nom)
        if (j.get("classe") or {}).get("catalogue") is False:
            continue
        trouves[nom] = str(j.get("titre") or nom)
    rang = {n: k for k, n in enumerate(_ORDRE_NATIFS)}
    return dict(
        sorted(trouves.items(), key=lambda kv: (rang.get(kv[0], len(rang)), kv[0]))
    )


NATIFS_CATALOGUE = natifs_catalogue()


def _resume_equipement(nom: str, brut: dict) -> dict:
    """La forme d'un equipement du paquet, lue dans son fichier (complete par
    celui de sa classe parente : une ligne tient ses ports de ``Branch``) et
    dans sa classe, sans calculer son modele a equations."""
    from g2egrid.elements import chargeur

    cls = chargeur.classe_depuis_json(nom)
    spec = chargeur.json_classe(nom)
    ports = [str(x.get("type")).upper() for x in spec.get("ports") or [{"type": "AC"}]]
    lf = spec.get("load_flow")
    typ = lf.get("type") if isinstance(lf, dict) else lf
    formeur = "theta_out" in cls.svc_outputs
    if typ is None:
        typ = {
            "AC": "PV" if formeur else "PQ",
            "DC": "P",
            "AC+DC": "convertisseur",
        }.get("+".join(ports), "branche")
    return {
        "genre": "equations",
        "origine": nom,
        "formeur": formeur,
        "etats": len(cls.states),
        "ports": ports,
        "load_flow": typ,
        "modes_dc": list(cls.modes_dc) if ports == ["AC", "DC"] else [],
        "description": str(brut.get("description") or ""),
    }


def _resume_modele(schema: dict) -> dict:
    """La forme d'un modele du catalogue : ``genre`` (``equations``),
    ``origine`` (la classe native d'ou il vient, s'il en vient), ``formeur``
    (il donne son angle au repere), ``etats``, ``ports`` (le genre de chacun
    de ses ports, ``from`` puis ``to`` : ``["AC"]``, ``["DC"]``,
    ``["AC", "AC"]``, ``["DC", "DC"]`` ou ``["AC", "DC"]``), ``load_flow``
    (son comportement au load flow : ``slack``, ``PV``, ``PQ``, ``charge``,
    ``Vdc``, ``P``, ``branche`` ou ``convertisseur``) et ``modes_dc`` (un
    convertisseur : les modes de load flow qu'il sait tenir)."""
    from g2egrid.elements import raccordement

    amorce = schema.get("amorce") if isinstance(schema.get("amorce"), dict) else {}
    formeur = {"theta", "w"} <= set(schema.get("sorties") or {})
    ports = modele_json.lire_ports(schema)
    modes: list[str] = []
    if raccordement.forme(ports) == "AC+DC":
        modes = list(modele.compiler(schema).modes_dc)
    comportement = raccordement.lire_load_flow(schema, ports, formeur)
    return {
        "genre": "equations",
        "origine": amorce.get("classe"),
        "formeur": bool(formeur),
        "etats": len(schema.get("etats") or []),
        "ports": [pt.genre for pt in ports],
        "load_flow": comportement["type"],
        "modes_dc": modes,
        "description": str(schema.get("description") or ""),
    }


def catalogue_equipements() -> dict:
    """``{"modeles": [...], "natifs": [...]}`` : les equipements du catalogue
    (la bibliotheque de modeles, partagee entre les reseaux) avec leur forme
    et leur ``source``, et les modeles natifs d'ou en creer un. Un fichier
    illisible y est, avec son ``erreur``."""
    modeles = []
    for m in bibliotheque_liste():
        try:
            if "erreur" in m:
                raise SchemaInvalide(m["erreur"])
            trouve = _trouver(m["nom"])
            brut = _brut(trouve[1]) if trouve is not None else None
            if _est_equipement(brut):
                modeles.append(m | _resume_equipement(m["nom"], brut))
                continue
            schema = bibliotheque_lire(m["nom"])["schema"]
            modeles.append(m | _resume_modele(schema))
        except (OSError, ValueError, SchemaInvalide):
            modeles.append(
                m
                | {
                    "genre": None,
                    "origine": None,
                    "formeur": False,
                    "etats": None,
                    "ports": [],
                    "load_flow": None,
                    "modes_dc": [],
                    "description": "",
                }
            )
    return {
        "modeles": modeles,
        "natifs": [{"classe": k, "titre": v} for k, v in natifs_catalogue().items()],
    }


def catalogue_creer(nom: str, classe: str | None = None, f0: float = 50.0) -> dict:
    """Cree l'equipement ``nom`` dans le catalogue : le modele a equations de
    la classe native ``classe`` (ses parametres par defaut, la frequence
    ``f0``) ; sans classe, la source P-Q d'exemple (``source_pq.json``), a
    completer. Un nom deja pris est refuse : on ne remplace pas un equipement
    en le creant. Rend ``{"nom", "schema"}``."""
    nom = _nom_modele(nom)
    if _trouver(nom) is not None:
        raise SchemaInvalide(f"l'equipement {nom!r} existe deja dans le catalogue")
    if classe:
        natifs = natifs_catalogue()
        if classe not in natifs:
            raise SchemaInvalide(f"modele natif {classe!r} : un de {', '.join(natifs)}")
        # une charge du catalogue porte sa consommation (comportement charge)
        schema = modele_json.charge_native(
            modele_json.equations_depuis_element(classe, None, f0=float(f0))
        )
        schema["titre"] = f"{natifs[classe]} ({nom})"
    else:
        exemple = dossier_equipements() / "source_pq.json"
        schema = json.loads(exemple.read_text(encoding="utf-8"))
        schema["titre"] = nom
    schema["nom"] = nom
    bibliotheque_enregistrer(schema)
    return {"nom": nom, "schema": schema}
