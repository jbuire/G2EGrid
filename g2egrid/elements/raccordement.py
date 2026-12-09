"""Le RACCORDEMENT d'un equipement decrit en JSON : ses ports et son
comportement au load flow.

LES PORTS -- ``"ports"`` : un ou deux ports, chacun alternatif (``"AC"``) ou
continu (``"DC"``). Sans la cle, un port alternatif. Le reseau donne a chaque
port sa tension, l'equipement rend le courant qu'il y INJECTE (positif quand
il fournit du courant au reseau) ::

    un port alternatif     entrees vd, vq, V          sorties id, iq
    un port continu        entree  vdc                sortie  idc
    deux ports             les memes noms, suffixes _from et _to :
                           vd_from, vq_from, V_from, id_from, iq_from,
                           vdc_to, idc_to...

Deux ports s'appellent ``from`` et ``to`` (dans cet ordre s'ils ne sont pas
nommes) : deux ports alternatifs ou deux ports continus (une branche), ou un
port alternatif ``from`` et un port continu ``to`` (un convertisseur). Un port
continu peut porter ``"capacite"`` : la capacite (pu de l'equipement, un
nombre ou une expression de ses parametres) qu'il apporte a son noeud.

LE COMPORTEMENT AU LOAD FLOW -- ``"load_flow"`` dit ce que l'equipement tient
au point de fonctionnement, donc le type de son bus et ce que le load flow
sait de lui :

* un port alternatif : ``"slack"`` (il tient le module et l'angle de la
  tension : une machine synchrone, ``"sg"``), ``"PV"`` (puissance active et
  tension : un formeur de reseau, ``"gfm"``), ``"PQ"`` (puissances active et
  reactive : un suiveur de reseau, ``"gfl"``), ou
  ``{"type": "charge", "P": ..., "Q": ...}`` : une charge, posee sur le bus
  qu'elle alimente, dont la consommation (pu de la base du RESEAU,
  ``kS*P0`` pour une puissance ``P0`` donnee en pu de l'equipement) rejoint
  celle du bus. Ses deux consignes calees le sont sur cette puissance ;
* un port continu : ``"Vdc"`` (il tient la tension de son noeud), ``"P"``
  (il y injecte une puissance) ou ``"charge"`` ; le load flow continu lit son
  courant a la tension du noeud, aucune consigne n'est calee ;
* deux ports de meme genre : ``{"type": "branche", "R": ..., "X": ...,
  "n": ...}`` -- le load flow voit la branche par son impedance serie
  (pu de la base du RESEAU) et son rapport ``n`` (alternatif) ou par sa
  resistance (continu) ; ses equations dynamiques doivent avoir ce regime
  permanent ; aucune consigne n'est calee ;
* un convertisseur : ``{"type": "convertisseur", "modes": [...]}``, les
  modes de load flow qu'il sait tenir (``g2egrid.noyau.loadflow.MODES_VSC``) ;
  ses deux consignes calees le sont sur son cote alternatif.

Sans ``load_flow`` : ``PV`` pour un formeur (sorties ``theta`` et ``w``),
``PQ`` sinon ; ``P`` pour un port continu ; ``branche`` (``R``, ``X``) pour deux
ports de meme genre ; ``convertisseur`` pour un port de chaque.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Any

__all__ = [
    "COMPORTEMENTS",
    "PRESETS",
    "TYPES_PORT",
    "Port",
    "consignes_calees",
    "forme",
    "lire_load_flow",
    "lire_ports",
]

#: les deux genres de port
TYPES_PORT = ("AC", "DC")
#: les noms des deux ports d'un equipement qui en a deux
ROLES = ("from", "to")
#: les comportements types, par forme de raccordement
COMPORTEMENTS = {
    "AC": ("slack", "PV", "PQ", "charge"),
    "DC": ("Vdc", "P", "charge"),
    "AC+AC": ("branche",),
    "DC+DC": ("branche",),
    "AC+DC": ("convertisseur",),
}
#: les comportements types des familles d'equipement
PRESETS = {"sg": "slack", "gfm": "PV", "gfl": "PQ"}
#: les comportements dont le port alternatif cale DEUX consignes sur le load flow
_CALES = ("slack", "PV", "PQ", "charge", "convertisseur")
_NOM = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")


def _invalide(message: str):
    from g2egrid.elements.modele import SchemaInvalide

    return SchemaInvalide(message)


@dataclass(frozen=True)
class Port:
    """Un port : son ``nom`` dans le JSON, son ``genre`` (AC ou DC), son nom
    dans le moteur (``t`` pour un seul port, ``from``/``to`` pour deux) et le
    ``suffixe`` de ses signaux (vide pour un seul port)."""

    nom: str
    genre: str
    moteur: str
    suffixe: str
    capacite: Any = None

    @property
    def alternatif(self) -> bool:
        return self.genre == "AC"

    def entrees(self) -> tuple[str, ...]:
        """Les noms que les expressions emploient pour sa tension."""
        s = self.suffixe
        return (f"vd{s}", f"vq{s}", f"V{s}") if self.alternatif else (f"vdc{s}",)

    def sorties(self) -> tuple[str, ...]:
        """Les sorties qu'il demande : le courant injecte."""
        s = self.suffixe
        return (f"id{s}", f"iq{s}") if self.alternatif else (f"idc{s}",)

    def tension_moteur(self) -> tuple[str, ...]:
        """Ses entrees dans le moteur (``vd_t``, ``vq_t`` ; ``v_t``)."""
        m = self.moteur
        return (f"vd_{m}", f"vq_{m}") if self.alternatif else (f"v_{m}",)

    def vers_moteur(self) -> dict:
        """Nom des expressions -> symbole (ou expression) du moteur."""
        import sympy as sp

        s, m = self.suffixe, self.moteur
        if self.alternatif:
            vd, vq = sp.Symbol(f"vd_{m}"), sp.Symbol(f"vq_{m}")
            return {
                sp.Symbol(f"vd{s}"): vd,
                sp.Symbol(f"vq{s}"): vq,
                sp.Symbol(f"V{s}"): sp.sqrt(vd**2 + vq**2),
            }
        return {sp.Symbol(f"vdc{s}"): sp.Symbol(f"v_{m}")}

    def vers_json(self) -> dict[str, str]:
        """Nom du moteur -> nom des expressions (pour ecrire un modele)."""
        s, m = self.suffixe, self.moteur
        if self.alternatif:
            return {f"vd_{m}": f"vd{s}", f"vq_{m}": f"vq{s}"}
        return {f"v_{m}": f"vdc{s}"}


def lire_ports(modele: dict) -> tuple[Port, ...]:
    """Les ports que le modele declare (cle ``ports``) ; sans elle, un port
    alternatif. Leve ``SchemaInvalide`` avec la raison."""
    brut = modele.get("ports")
    if brut is None:
        return (Port("t", "AC", "t", ""),)
    if not isinstance(brut, list) or not 1 <= len(brut) <= 2:
        raise _invalide(
            'ports est une liste d\'un ou deux ports [{"nom": ..., "type": "AC" '
            'ou "DC"}]'
        )
    lus = []
    for k, x in enumerate(brut):
        if not isinstance(x, dict):
            raise _invalide(f"ports : chaque port est {{nom, type}} (recu : {x!r})")
        typ = str(x.get("type", "")).upper()
        if typ not in TYPES_PORT:
            raise _invalide(
                f"port {x.get('nom', k + 1)} : type {x.get('type')!r} inconnu "
                "(AC ou DC)"
            )
        nom = x.get("nom")
        if nom is not None and (not isinstance(nom, str) or not _NOM.match(nom)):
            raise _invalide(f"port {nom!r} : nom invalide (lettres, chiffres, _)")
        lus.append((nom, typ, x.get("capacite")))
    if len(lus) == 1:
        nom, typ, cap = lus[0]
        return (Port(nom or "t", typ, "t", "", cap),)
    noms = [n if n is not None else ROLES[k] for k, (n, _t, _c) in enumerate(lus)]
    if sorted(noms) != sorted(ROLES):
        raise _invalide(f"deux ports s'appellent from et to (recu : {', '.join(noms)})")
    par_role = {n: (t, c) for n, (_n, t, c) in zip(noms, lus)}
    ports = tuple(Port(r, par_role[r][0], r, f"_{r}", par_role[r][1]) for r in ROLES)
    if ports[0].genre == "DC" and ports[1].genre == "AC":
        raise _invalide(
            "un convertisseur a son port alternatif en from et son port continu en to"
        )
    return ports


def forme(ports: tuple[Port, ...]) -> str:
    """``AC``, ``DC``, ``AC+AC``, ``DC+DC`` ou ``AC+DC``."""
    return "+".join(p.genre for p in ports)


def lire_load_flow(
    modele: dict, ports: tuple[Port, ...], formeur: bool = False
) -> dict[str, Any]:
    """Le comportement au load flow, normalise : ``{"type": ...}`` et, selon
    lui, les expressions (texte) ``P``, ``Q`` d'une charge, ``R``, ``X``, ``n``
    d'une branche, ou les ``modes`` d'un convertisseur. Leve
    ``SchemaInvalide`` si le comportement ne va pas avec les ports."""
    f = forme(ports)
    brut = modele.get("load_flow")
    if brut is None:
        brut = {
            "AC": "PV" if formeur else "PQ",
            "DC": "P",
            "AC+AC": {"type": "branche", "R": "R", "X": "X"},
            "DC+DC": {"type": "branche", "R": "R"},
            "AC+DC": {"type": "convertisseur"},
        }[f]
    spec = {"type": brut} if isinstance(brut, str) else brut
    if not isinstance(spec, dict) or not isinstance(spec.get("type"), str):
        raise _invalide(
            'load_flow est un nom ("slack", "PV", "PQ"...) ou un objet {"type": ...}'
        )
    spec = dict(spec)
    typ = spec["type"]
    typ = PRESETS.get(typ.lower(), typ)
    connus = {c.lower(): c for c in COMPORTEMENTS[f]}
    if typ.lower() not in connus:
        raise _invalide(
            f"load_flow {spec['type']!r} : un equipement {f} est "
            + ", ".join(COMPORTEMENTS[f])
            + (" (ou sg, gfm, gfl)" if f == "AC" else "")
        )
    spec["type"] = typ = connus[typ.lower()]
    if typ == "slack" and not formeur:
        raise _invalide(
            "load_flow slack : l'equipement tient l'angle du reseau, il lui faut "
            "les sorties theta et w (un formeur)"
        )
    if typ == "charge" and f == "AC":
        manque = [k for k in ("P", "Q") if spec.get(k) is None]
        if manque:
            raise _invalide(
                "load_flow charge : P et Q, la consommation en pu de la base du "
                "reseau (kS*P0 pour une puissance P0 en pu de l'equipement)"
            )
    if typ == "branche":
        attendus = ("R", "X") if f == "AC+AC" else ("R",)
        manque = [k for k in attendus if spec.get(k) is None]
        if manque:
            raise _invalide(
                f"load_flow branche : {', '.join(attendus)} (pu de la base du "
                "reseau), l'impedance serie que voit le load flow"
            )
        if f == "AC+AC":
            spec.setdefault("n", 1)
    if typ == "convertisseur":
        modes = spec.get("modes", modele.get("modes_dc"))
        if modes is not None:
            spec["modes"] = modes
    return spec


def consignes_calees(spec: dict[str, Any], alternatif: bool = True) -> int:
    """Le nombre de consignes que l'initialisation cale sur le load flow :
    deux pour un port alternatif qui tient (ou consomme) une puissance, aucune
    pour une branche ou un equipement purement continu (``alternatif`` : il a
    un port alternatif)."""
    return 2 if alternatif and spec["type"] in _CALES else 0
