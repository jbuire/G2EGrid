"""Bibliotheque d'equipements.

CHAQUE EQUIPEMENT EST UN FICHIER JSON de ``g2egrid/equipements/`` (machines
synchrones, groupe electrogene, formeurs et suiveurs de reseau, MMC, bus
infini, charges, elements continus, centre de donnees, lignes, transformateurs,
cables, defauts) : ses equations, ses parametres et leurs valeurs par defaut,
ses reglages automatiques, son initialisation et ses butees. Le chargeur
(:mod:`g2egrid.elements.chargeur`) en fait les classes ci-dessous, sous leur
nom ; les turbo-alternateurs a ligne d'arbre multi-masses se deplient d'un
gabarit (:mod:`g2egrid.elements.lignes_arbre`). Le guide du format :
``docs/guide/equipements_json.md``.

Restent ecrits en Python les elements du RESEAU lui-meme, qui ne sont pas des
equipements : les noeuds (:mod:`g2egrid.elements.bus`) et le repere
(:mod:`g2egrid.elements.repere`), ainsi que les mecanismes communs (limiteurs,
moteur des modeles JSON, fiches, descriptions).
"""

from g2egrid.elements import chargeur as _chargeur
from g2egrid.elements.bus import Bus, BusDC, IdealBus, ResistiveBus

# les familles (``isinstance``), reexportees : g2egrid.elements._GFMBase...
from g2egrid.elements.chargeur import (
    _CurrentSourceLoad,  # noqa: F401
    _GFLBase,  # noqa: F401
    _GFMBase,  # noqa: F401
    _GFMDCBase,  # noqa: F401
)
from g2egrid.elements.repere import Repere

_c = _chargeur.classe_depuis_json

# ------------------------------------------------------------- les classes
Branch = _c("Branch")
Line = _c("Line")
Transformer = _c("Transformer")
LineDC = _c("LineDC")
IB = _c("IB")
SourceDC = _c("SourceDC")
ConvertisseurDCDC = _c("ConvertisseurDCDC")
SynchronousMachine = _c("SynchronousMachine")
SynchronousMachineTR = _c("SynchronousMachineTR")
GroupeElectrogene = _c("GroupeElectrogene")
GFL1 = _c("GFL1")
GFL2 = _c("GFL2")
GFL2DC = _c("GFL2DC")
GFM1 = _c("GFM1")
GFM2 = _c("GFM2")
GFM3 = _c("GFM3")
GFM4 = _c("GFM4")
GFMdVOC = _c("GFMdVOC")
GFMMatching = _c("GFMMatching")
GFM3DC = _c("GFM3DC")
GFM4DC = _c("GFM4DC")
OnduleurVF = _c("OnduleurVF")
MMC = _c("MMC")
MMCEnergie = _c("MMCEnergie")
RedresseurDiode = _c("RedresseurDiode")
BatterieDCDC = _c("BatterieDCDC")
RLLoad = _c("RLLoad")
ZLoad = _c("ZLoad")
ReactanceShunt = _c("ReactanceShunt")
PLoad = _c("PLoad")
ILoad = _c("ILoad")
ChargeACPref = _c("ChargeACPref")
ChargeDC_P = _c("ChargeDC_P")
ChargeDC_R = _c("ChargeDC_R")
Defaut = _c("Defaut")
DefautDC = _c("DefautDC")

# ------------------------------------- les valeurs par defaut, lues des JSON
_defauts = _chargeur.parametres_par_defaut
#: reglages par defaut des GFL (GFL1.m)
GFL_DEFAULT = _defauts("GFL1")
#: ce que GFL2 ajoute (cote continu, boucle de tension continue)
GFL2_DEFAULT = {k: v for k, v in _defauts("GFL2").items() if k not in GFL_DEFAULT}
#: le condensateur qu'une station GFL2DC apporte a son noeud continu
CDC_STATION_GFL2 = _defauts("GFL2DC")["Cdc_pu"]
#: reglages par defaut des GFM (GFM1.m, GFM2.m)
GFM_DEFAULT = _defauts("GFM1")
#: ce que les GFM a bus continu ajoutent (GFM3.m, GFM4.m)
GFM_DC_DEFAULT = {k: v for k, v in _defauts("GFM3").items() if k not in GFM_DEFAULT}
#: machine synchrone (SM.m, jeu de Kundur)
SM_DEFAULT = _defauts("SynchronousMachine")
KUNDUR = dict(SM_DEFAULT)
#: groupe electrogene de ~2,5 MVA (ordres de grandeur)
GROUPE_DEFAULT = _defauts("GroupeElectrogene")
#: bus infini (table T_IBs des reseaux MATLAB)
IB_DEFAULT = {k: _chargeur.option_par_defaut("IB", k) for k in ("R", "X")}
#: MMC, en pu de la station
MMC_DEFAULT = _defauts("MMC")
#: rapport X/R d'une reactance shunt dont la table ne donne que B
RAPPORT_XR_REACTANCE = _chargeur.option_par_defaut("ReactanceShunt", "XR")
#: loi de synchronisation -> classe, selon que le bus continu est ideal ou
#: dynamique (reglage ``loi`` des tables ; absent : statisme)
LOIS_GFM = {
    (_chargeur.json_classe(cls.__name__)["classe"]["loi"], bool(cls.has_dc)): cls
    for cls in (GFMdVOC, GFMMatching)
}

# ---------------------------------------- les lignes d'arbre multi-masses
from g2egrid.elements.lignes_arbre import (
    ARBRE_AM600,
    ARBRE_FBM,
    ARBRE_NUCLEAIRE_EPRI,
    LIGNES_ARBRE,
    TAU_TORSION,
    LigneArbre,
    classe_multi_masses,
    ligne_a_l_echelle,
    ligne_depuis_physique,
    ligne_deux_masses,
    turbo_alternateur,
    turbo_alternateur_nomme,
)

# Alias historiques du portage Python.
GFM = GFM1
GFL = GFL1
SM = SynchronousMachine
GenericLoad = RLLoad
VoltageSource = IB

# l'ordre historique : celui de la page docs/equations_modeles.md
__all__ = [
    "ARBRE_AM600",
    "ARBRE_FBM",
    "ARBRE_NUCLEAIRE_EPRI",
    "LIGNES_ARBRE",
    "TAU_TORSION",
    "LigneArbre",
    "classe_multi_masses",
    "ligne_a_l_echelle",
    "ligne_depuis_physique",
    "ligne_deux_masses",
    "turbo_alternateur",
    "turbo_alternateur_nomme",
    "BatterieDCDC",
    "ChargeACPref",
    "GROUPE_DEFAULT",
    "GroupeElectrogene",
    "OnduleurVF",
    "RedresseurDiode",
    "Branch",
    "Line",
    "Transformer",
    "Bus",
    "BusDC",
    "ResistiveBus",
    "IdealBus",
    "LineDC",
    "SourceDC",
    "ConvertisseurDCDC",
    "ChargeDC_R",
    "ChargeDC_P",
    "GFM3DC",
    "GFM4DC",
    "GFMdVOC",
    "GFMMatching",
    "LOIS_GFM",
    "GFL2DC",
    "MMC",
    "MMC_DEFAULT",
    "MMCEnergie",
    "RLLoad",
    "ZLoad",
    "ReactanceShunt",
    "Defaut",
    "DefautDC",
    "Repere",
    "ILoad",
    "PLoad",
    "GenericLoad",
    "IB",
    "VoltageSource",
    "IB_DEFAULT",
    "SynchronousMachine",
    "SynchronousMachineTR",
    "SM",
    "SM_DEFAULT",
    "KUNDUR",
    "GFM1",
    "GFM2",
    "GFM3",
    "GFM4",
    "GFM",
    "GFM_DEFAULT",
    "GFM_DC_DEFAULT",
    "GFL1",
    "GFL2",
    "GFL",
    "GFL_DEFAULT",
    "GFL2_DEFAULT",
    "CDC_STATION_GFL2",
    "RAPPORT_XR_REACTANCE",
]
