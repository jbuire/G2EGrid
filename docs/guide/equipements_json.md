# Décrire un équipement en JSON

**Un fichier JSON = un équipement.** On y écrit ses variables, leur nom, leur
description et ses équations ; déposé dans le bon dossier, il apparaît dans le
catalogue d'équipements de l'atelier (onglet *Catalogue*, et palette de
l'onglet *Réseau*), d'où il se pose sur un bus comme les autres.

Deux genres de fichiers :

- un **modèle à équations** (`"genre": "equations"`, sections suivantes) : ce
  qu'on écrit à la main, ce que l'atelier crée et enregistre, et qui se pose
  par `T_Blocs` ;
- une **classe d'équipement du paquet** (`"genre": "equipement"`,
  [section dédiée](#les-classes-du-paquet)) : machines
  synchrones, formeurs et suiveurs, MMC, charges, branches, éléments continus,
  défauts. Il n'y a **aucun équipement écrit en Python** : le chargeur
  (`g2egrid/elements/chargeur.py`) fait de chaque fichier la classe que
  `g2egrid.elements` exporte sous son nom, et le catalogue en tire le modèle à
  équations.

## Où mettre le fichier

| Dossier | Ce qu'on y trouve |
|---|---|
| `g2egrid/equipements/` | les équipements **livrés**, suivis par git : les classes du paquet (un fichier par classe, au nom de la classe, voir plus bas), les exemples en équations, et ceux qu'on écrit à la main ou qu'on partage |
| `g2egrid/reseaux/sauvegardes/modeles/` | la bibliothèque de l'**atelier** : ce que *Créer* et *Enregistrer dans la bibliothèque* y rangent (hors git) |

Le nom du fichier est le nom de l'équipement (`source_pq.json` donne
l'équipement `source_pq`) : lettres, chiffres, `_` et `-`, 64 caractères au
plus. Les deux dossiers sont relus à chaque ouverture de l'onglet *Catalogue* :
un fichier déposé y apparaît, marqué *livré* s'il vient de
`g2egrid/equipements/`. Un modèle enregistré par l'atelier sous le même nom
masque l'équipement livré (c'est sa version modifiée) ; le retirer du
catalogue rend l'équipement livré, qui ne se retire, lui, que de son dossier.

**Un fichier illisible n'est pas tu** : JSON cassé, forme fausse, description
mal écrite ou nom de fichier invalide, il est listé avec son erreur (« JSON
invalide, ligne 5 colonne 1 ») et ne se pose pas tant qu'elle n'est pas
corrigée.

## Le format

Un modèle à équations (`"genre": "equations"`) s'écrit ainsi :

| Clé | Contenu |
|---|---|
| `titre`, `description` | ce que le catalogue en affiche |
| `ports` | facultatif : un ou deux ports `[{nom, type, capacite?}]`, chacun **alternatif** (`"AC"`) ou **continu** (`"DC"`) ; sans cette clé, un port alternatif (voir [Les ports](#les-ports)) |
| `load_flow` | facultatif : ce que l'équipement tient au point de fonctionnement -- `"slack"`, `"PV"`, `"PQ"`, une charge, une branche... (voir [Le comportement au load flow](#le-comportement-au-load-flow)) |
| `parametres` | `{nom: valeur}` : les constantes du modèle (en pu de l'équipement, en secondes...) |
| `consignes` | `[{nom, calee, valeur?, depart?, description?}]` : une consigne **calée** (`"calee": true`) est recalculée au point de fonctionnement du load flow (en partant de `depart`, 0 sinon) ; les autres valent `valeur` |
| `etats` | `[{nom, derivee, depart?, description?}]` : chaque état et sa dérivée, `dx/dt = derivee` ; `depart` : d'où part l'initialisation |
| `algebriques` | `[{nom, expr, depart?, description?}]` (ou `residu` : `0 = residu`) : les variables algébriques |
| `sorties` | le courant **injecté** à chaque port, en pu de la base du réseau : `id`, `iq` pour un port alternatif, `idc` pour un port continu, suffixés `_from` et `_to` pour deux ports ; un formeur donne aussi `theta` et `w`, l'angle et la pulsation de son repère |
| `descriptions` | `{nom: texte}` ou `{nom: {"fr": ..., "en": ...}}` : la description de n'importe quel nom |
| `amorce` | facultatif : `{classe, correspondance, recales}`, la classe native dont l'initialisation donne le point d'équilibre (les équipements natifs l'ont) ; `recales` nomme les paramètres que cette initialisation recalcule (`V0`, `R`, `X`...) |
| `modes_dc` | facultatif, ancien nom des `modes` du `load_flow` d'un convertisseur |

Les expressions sont du texte (`"((P_ref*vd + Q_ref*vq)/(vd**2 + vq**2) - i_d)/Tf"`),
lues par un analyseur sûr : arithmétique et fonctions
usuelles (`sin`, `cos`, `sqrt`, `exp`, `atan2`...), rien d'autre n'est jamais
évalué. Le réseau fournit à l'équipement :

| Nom | Ce que c'est |
|---|---|
| `vd`, `vq` | la tension de son bus alternatif, axes D et Q du repère global [pu] |
| `V` | son module [pu] |
| `vdc` | la tension du nœud continu de son port continu [pu] |
| `vd_from`, `vq_from`, `V_from`, `vdc_to`... | les mêmes, pour un équipement à deux ports (`from` et `to`) |
| `w` | la pulsation du repère du réseau [pu] |
| `theta_g` | l'angle de l'élément de référence du repère global [rad] |
| `wb` | la pulsation de base, `2.pi.f0` [rad/s] |
| `kS` | le rapport `Sn/Sb` de la puissance nominale de l'équipement à celle du réseau |

Les grandeurs internes sont en pu de l'équipement ; `kS` ramène son courant à
la base du réseau (`"id": "i_d*kS"`). La puissance nominale `Sn` se donne en
posant l'équipement (colonne `Sn_VA` de sa ligne de `T_Blocs`) et se modifie
dans sa fiche.

## Les ports

`"ports"` dit comment l'équipement se raccorde : **un** port, alternatif ou
continu, ou **deux**, `from` et `to` -- deux de même genre (une **branche**)
ou un de chaque (un **convertisseur**, son port alternatif en `from`).

```json
"ports": [{"nom": "from", "type": "AC"}, {"nom": "to", "type": "DC", "capacite": "Cdc_pu"}]
```

Le réseau donne à chaque port sa tension ; l'équipement rend le courant qu'il
y **injecte** (positif quand il fournit du courant au réseau) :

| Forme | Entrées | Sorties | Consignes calées | Où il se pose (`T_Blocs`) |
|---|---|---|---|---|
| `AC` (le défaut) | `vd`, `vq`, `V` | `id`, `iq` (ou `P`, `Q`) | deux | `BusID` : un bus de `Y_DER` |
| `DC` | `vdc` | `idc` | aucune | `BusID` : un nœud de `T_BusDC` |
| `AC+AC` (branche) | `vd_from`, `vq_from`, `vd_to`, `vq_to` | `id_from`, `iq_from`, `id_to`, `iq_to` | aucune | `BusID` (port from) et `BusTo` (port to), deux bus de `Y_DER` |
| `DC+DC` (branche) | `vdc_from`, `vdc_to` | `idc_from`, `idc_to` | aucune | `BusID` et `BusTo`, deux nœuds de `T_BusDC` |
| `AC+DC` (convertisseur) | `vd_from`, `vq_from`, `vdc_to` | `id_from`, `iq_from`, `idc_to` | deux | `BusID` : son bus alternatif ; son nœud continu par une ligne de `T_VSCs` (`BusAC`, `BusDC`, `Mode`) ou par `BusTo` |

`BusTo` est une colonne **facultative** de `T_Blocs`, après `Sn_VA` : une
ligne à un port ne la porte pas.

- Un équipement **purement continu** ou une **branche** n'a pas de consigne
  calée : le load flow lit le courant que rend son modèle aux tensions de ses
  nœuds, ou voit la branche par son impédance série. Ses consignes portent
  `"calee": false` et une valeur.
- Un **convertisseur** se raccorde comme une station native (`GFM3DC`,
  `GFL2DC`...) : sa ligne de `T_VSCs` dit son nœud continu et son mode, qui
  doit être un de ceux de son `load_flow` (par défaut ceux de la classe de son
  amorce, sinon `PV` pour un formeur et `PQ` pour un suiveur). Raccordé par
  `BusTo`, sans ligne de `T_VSCs`, il tient le mode par défaut du réseau.
- Un port continu peut porter `"capacite"` (un nombre ou une expression de
  ses paramètres) : la capacité, en pu de la base de l'équipement, qu'il
  apporte à son nœud continu, comme le condensateur d'une station native ou
  la demi-capacité d'un câble.

Une charge continue à puissance constante, écrite à la main et posée sur le
nœud continu 10 de la liaison `hvdc2t` :

```python
from g2egrid.catalogue import charger
from g2egrid.reseau.tables import assembler

charge_dc = {
    "genre": "equations",
    "titre": "Charge continue a puissance constante",
    "ports": [{"type": "DC"}],
    "parametres": {"P": 0.1, "Tf": 0.01},
    "etats": [{"nom": "i", "derivee": "(P/vdc - i)/Tf"}],
    "sorties": {"idc": "-i"},
}
t = charger("hvdc2t").copie()
t.MODELES_BLOCS = {"charge_dc": charge_dc}
t.T_Blocs = [(1, 10, "charge_dc", 10e6)]  # BusID : le noeud continu 10
net = assembler(t)
assert net.run_loadflow().converged
print(net.v_dc)  # la tension des deux noeuds continus
```

Une branche relie deux bus : une ligne R-L dont le courant, de `from` vers
`to`, est un état. Elle double ici la ligne 3-4 de `hvdc2t`, de `BusID` (3) à
`BusTo` (4) ; son `load_flow` donne au Y-bus son impédance série, celle de son
régime permanent :

```python
ligne = {
    "genre": "equations",
    "titre": "Ligne R-L",
    "ports": [{"nom": "from", "type": "AC"}, {"nom": "to", "type": "AC"}],
    "load_flow": {"type": "branche", "R": "R", "X": "X"},
    "parametres": {"R": 0.01, "X": 0.1},
    "etats": [
        {"nom": "i_d", "derivee": "wb/X*(vd_from - vd_to - R*i_d) + wb*w*i_q"},
        {"nom": "i_q", "derivee": "wb/X*(vq_from - vq_to - R*i_q) - wb*w*i_d"},
    ],
    "sorties": {"id_from": "-i_d", "iq_from": "-i_q", "id_to": "i_d", "iq_to": "i_q"},
}
t = charger("hvdc2t").copie()
t.MODELES_BLOCS = {"ligne": ligne}
t.T_Blocs = [(1, 3, "ligne", None, 4)]  # [ID, BusID, Modele, Sn_VA, BusTo]
net = assembler(t)
assert net.run_loadflow().converged
```

Un convertisseur se pose de même dans `T_Blocs`, sur son bus alternatif ; la
ligne de `T_VSCs` de ce bus le raccorde. Ici la station native du bus 2 de
`hvdc2t` laisse sa place à son modèle livré, `GFM3DC.json` :

```python
from g2egrid_api.analyse import bibliotheque as be

gfm = be.bibliotheque_lire("GFM3DC")["schema"]
t = charger("hvdc2t").copie()
t.T_GFM3s = []  # la station native du bus 2...
t.MODELES_BLOCS = {"GFM3DC": gfm}
t.T_Blocs = [(1, 2, "GFM3DC", 200e6)]  # ... remplacee par son modele
net = assembler(t)
assert net.run_loadflow().converged
```

Dans l'atelier, *Poser sur le réseau* suit les ports : un équipement continu
se pose en cliquant un bus **continu** ; une branche en cliquant ses deux bus,
celui de son port `from` puis celui de son port `to` ; un convertisseur, en
cliquant un bus alternatif, et son bus continu est posé avec lui, raccordé
par `T_VSCs` dans un mode que son modèle sait tenir. Le catalogue montre les
ports de chaque équipement (colonne *Ports*) et son comportement (colonne
*Load flow*).

## Le comportement au load flow

`"load_flow"` dit ce que l'équipement tient au point de fonctionnement, donc
le type de son bus et ce que le load flow sait de lui :

| Forme | Comportements | Ce que le load flow en fait |
|---|---|---|
| `AC` | `"slack"`, `"PV"`, `"PQ"` | il tient le module et l'angle de la tension (une machine synchrone), la puissance active et la tension (un formeur), ou les deux puissances (un suiveur) : il prend la puissance que le load flow donne à son bus, et ses deux consignes calées la lui font produire |
| `AC` | `{"type": "charge", "P": ..., "Q": ...}` | une **charge** : posée sur le bus qu'elle alimente, sa consommation (pu de la base du **réseau** : `kS*P0` pour une puissance `P0` en pu de l'équipement) rejoint celle du bus ; ses deux consignes sont calées sur cette consommation |
| `DC` | `"Vdc"`, `"P"`, `"charge"` | il tient la tension de son nœud, y injecte une puissance, ou la consomme (le load flow continu lit son courant à la tension du nœud) |
| `AC+AC`, `DC+DC` | `{"type": "branche", "R": ..., "X": ..., "n": ...}` | la branche vue par son impédance série (pu de la base du réseau) et son rapport `n` (1 par défaut) ; une branche continue par sa résistance `R` seule. Ses équations dynamiques doivent avoir ce régime permanent |
| `AC+DC` | `{"type": "convertisseur", "modes": [...]}` | les modes de load flow qu'il sait tenir (`PV`, `VdcV`, `PQ`, `VdcQ`, `droop`...) |

Les familles d'équipements ont leur raccourci : **`"sg"`** (machine
synchrone) vaut `"slack"`, **`"gfm"`** (formeur) `"PV"`, **`"gfl"`** (suiveur)
`"PQ"`. Sans la clé : `PV` pour un formeur (sorties `theta` et `w`), `PQ`
sinon ; `P` pour un port continu ; `branche` (paramètres `R` et `X`) pour deux
ports de même genre ; `convertisseur` pour un port de chaque. Un `slack` doit
être un formeur : il donne son angle au repère.

**C'est un comportement PAR DÉFAUT**, pas une contrainte : celui que prend
l'équipement quand on le pose, et qu'on change ensuite dans son point de
fonctionnement. Il vaut pour les modèles à équations comme pour les classes du
paquet (`SynchronousMachine.json` : `"slack"`, `GFM1.json` : `"PV"`,
`GFL1.json` : `"PQ"`...). Dans l'atelier, le bus que l'équipement crée en se
posant prend le type de son comportement : un `slack` tient celui de son île,
sauf si une machine synchrone ou un bus infini le tient déjà (pris à un
formeur, l'ancien slack devient un nœud PV) ; un `PV` est un nœud PV (le slack
de son île s'il n'y en a pas encore), un `PQ` un nœud PQ. Sa fiche
(double-clic, section *Point de fonctionnement*) rappelle ce comportement par
défaut, laisse changer le type de son bus et ses consignes, et sait revenir au
défaut. Une charge se pose directement sur le bus cliqué, sans bus ni
transformateur à elle.

Les classes du paquet ont le comportement de leur famille (clé `load_flow` de leur fichier) : machines
synchrones, groupe électrogène et bus infini `slack`, formeurs `PV`, suiveurs
`PQ`, charges `charge` (leur consommation `P0`, `Q0`), lignes, transformateur
et câble `branche`, convertisseurs `convertisseur` ; côté continu, source et
batterie `Vdc`, DC/DC `P`, charges continues `charge`. *Créer* (onglet
*Catalogue*) donne la même forme. Une charge native **remplacée dans un
réseau** par son modèle (onglet *Équations*, {doc}`equations_modifiables`)
garde, elle, la convention de ce remplacement : sa puissance passe en
génération négative à son bus, et son modèle prend celle du load flow.

## Les charges

Trois charges à un port alternatif sont livrées, écrites à la main :

| Fichier | Modèle | Calées sur le load flow |
|---|---|---|
| `charge_rl.json` | **R-L** : résistance et inductance série, courant d'état ; impédance constante en petit signal | `R`, `X` (pu de la charge) |
| `charge_p_constante.json` | **puissance constante** : courant `conj(S/V)` filtré au premier ordre (`Tf`) | `p_ch`, `q_ch` (égales à `P0`, `Q0`) |
| `charge_datacenter.json` | **centre de données**, en quatre parties (ci-dessous) | `P_it`, `q_ref` |

Chacune consomme `P0`, `Q0` (pu de sa puissance nominale `Sn`) au load flow,
et `kS*P0` en pu du réseau. Le **centre de données** est vu du réseau comme :

1. un **redresseur actif** (PFC) : filtre R-L (`R_f`, `L_f`), PLL (`Kp_pll`,
   `Ki_pll`), boucle de courant dans le repère de la PLL réglée au premier
   ordre (`tau_i` : gains `L_f/(wb.tau_i)` et `R_f/tau_i`), courant réactif de
   consigne `q_ref` ;
2. un **bus continu** : condensateur `C_dc`, tension régulée à `Vdc_ref` par un
   PI (pulsation propre `w_v`, amortissement `zeta_v`) qui donne la consigne de
   courant actif ;
3. la **charge informatique** : les alimentations des serveurs tirent la
   puissance constante `P_it` du bus continu ;
4. le **refroidissement** : des moteurs asynchrones (fraction `k_f` de `Sn`,
   schéma équivalent en régime permanent, inertie `H_f`) entraînant
   ventilateurs et pompes (couple `T0` en carré de la vitesse).

Avec ses réglages par défaut, le redresseur travaille à facteur de puissance
unitaire (`Q0 = 0,13` est le réactif des moteurs, qui glissent de 1,4 %, loin
de leur couple maximal à 6,4 %), et les serveurs tirent ce qui reste de `P0`,
pertes du filtre déduites. Posé au bout d'une ligne, il est stable du réseau
fort (SCR 40) au réseau faible (SCR 2). Sur le bus 5 de `wscc9` :

```python
import numpy as np

dc = be.bibliotheque_lire("charge_datacenter")["schema"]
t = charger("wscc9").copie()
t.MODELES_BLOCS = {"datacenter": dc}
t.T_Blocs = [(1, 5, "datacenter", 50e6)]  # 50 MVA : 40 MW et 6,5 Mvar de plus
net = assembler(t)
assert net.run_loadflow().converged
net.solve_equilibrium()
el = next(e for e in net.all_elements if e.name == "Blocs1_5")
print(dict(zip(el.svc_inputs, el.u0[:2])))  # P_it et q_ref calees
assert np.linalg.eigvals(net.build_state_space().A).real.max() < 1e-6
```

## Un exemple complet

`g2egrid/equipements/source_pq.json`, une source qui injecte ses consignes P et
Q par un courant filtré au premier ordre :

```json
{
 "genre": "equations",
 "titre": "Source P-Q a courant filtre",
 "description": "Injecte P et Q par un courant filtre au premier ordre.",
 "parametres": {"Tf": 0.02},
 "consignes": [
  {"nom": "P_ref", "calee": true,
   "description": "consigne de puissance active [pu, base Sn]",
   "description_en": "active power setpoint [pu, base Sn]"},
  {"nom": "Q_ref", "calee": true,
   "description": "consigne de puissance reactive [pu, base Sn]",
   "description_en": "reactive power setpoint [pu, base Sn]"}
 ],
 "etats": [
  {"nom": "i_d", "derivee": "((P_ref*vd + Q_ref*vq)/(vd**2 + vq**2) - i_d)/Tf",
   "description": "courant injecte, axe D [pu, base Sn]"},
  {"nom": "i_q", "derivee": "((P_ref*vq - Q_ref*vd)/(vd**2 + vq**2) - i_q)/Tf",
   "description": "courant injecte, axe Q [pu, base Sn]"}
 ],
 "sorties": {"id": "i_d*kS", "iq": "i_q*kS"},
 "descriptions": {"Tf": {"fr": "constante de temps du courant [s]",
                         "en": "current time constant [s]"}}
}
```

Posé sur un bus, il prend la puissance que le load flow y programme : `P_ref`
et `Q_ref` sont calées pour que son équilibre la donne. `source_tension.json`,
dans le même dossier, est un **formeur** : une force électromotrice à fréquence
fixe derrière une impédance, qui donne `theta` et `w` à son repère.

## Les descriptions

Chaque nom propre à l'équipement (paramètre, état, variable algébrique,
consigne) peut porter quelques mots, en français et en anglais : dans son
entrée (`"description"`, `"description_en"`) ou dans `descriptions`. La fiche
de l'équipement posé (double-clic sur le schéma) les montre à côté de ses
paramètres et des symboles de ses équations ; sans anglais, le français sert
aux deux langues. Les noms que donne le réseau (`vd`, `w`, `kS`, `id`...)
gardent leurs descriptions communes.

## En code

Le catalogue se lit comme l'atelier le lit :

```python
from g2egrid_api.analyse import bibliotheque as be

modeles = {m["nom"]: m for m in be.catalogue_equipements()["modeles"]}
assert modeles["source_pq"]["source"] == "livre"
assert modeles["source_tension"]["formeur"]
source = be.bibliotheque_lire("source_pq")["schema"]
print(source["titre"], [e["nom"] for e in source["etats"]])
```

Et l'équipement se pose dans `T_Blocs`, son modèle dans `MODELES_BLOCS` :

```python
from g2egrid.catalogue import charger
from g2egrid.reseau.tables import assembler

t = charger("wscc9").copie()
# le bus 5 produit 30 MW : la source les injecte
t.Y_DER = [(*r[:5], 30e6, *r[6:]) if r[0] == 5 else r for r in t.Y_DER]
t.MODELES_BLOCS = {"source_pq": source}
t.T_Blocs = [(1, 5, "source_pq", 50e6)]  # [ID, BusID, Modele, Sn_VA]
net = assembler(t)
assert net.run_loadflow().converged
net.solve_equilibrium()
el = next(e for e in net.all_elements if e.name == "Blocs1_5")
print(dict(zip(el.states, el.x0)))  # i_d = P/(Sn.V) environ
```

`tests/test_equipements_json.py` vérifie chaque équipement livré : il se lit
sans erreur, décrit tous ses noms dans les deux langues, se compile, se pose
sur un réseau et s'y équilibre ; les exemples écrits à la main y sont stables,
et le modèle à équations de chaque classe du paquet y a le load flow et les
valeurs propres de la classe (section suivante).

## Les classes du paquet

Chaque classe d'équipement est **un fichier**, `g2egrid/equipements/<Classe>.json`
(`"genre": "equipement"`), et rien d'autre : ses équations, ses paramètres et
leurs valeurs par défaut, ses réglages automatiques, son initialisation, ses
butées, sa fiche et les descriptions de ses noms. Le chargeur
(`g2egrid/elements/chargeur.py`) en fait la classe Python ; `g2egrid.elements`
l'exporte sous son nom (`from g2egrid.elements import GFM1`), et le réseau, les
tables MATLAB, le load flow et la simulation la manipulent comme toute
classe. Modifier un équipement, c'est modifier son fichier ; en ajouter un,
c'est écrire un fichier (`chargeur.classe_depuis_json("MonEquipement")`).

| Fichier | Équipement |
|---|---|
| `SynchronousMachine.json`, `SynchronousMachineTR.json` | machine synchrone (régulateur de tension et PSS compris), avec ou sans son transformateur |
| `GroupeElectrogene.json` | groupe électrogène diesel (alternateur, moteur, arbre) |
| `GFM1.json`, `GFM2.json`, `GFM3.json`, `GFM4.json` | formeurs de réseau : statisme du 1er ou du 2e ordre, bus continu |
| `GFMdVOC.json`, `GFMMatching.json` | formeurs à oscillateur virtuel (dVOC) et à appariement (*matching*) |
| `GFL1.json`, `GFL2.json` | suiveurs de réseau : commande P et Q, commande Vdc et Q |
| `IB.json` | bus infini (source derrière une impédance) |
| `RLLoad.json`, `PLoad.json`, `ILoad.json` | charges R-L, à puissance constante, à courant constant |
| `ChargeACPref.json` | charge alternative pilotée en puissance (la charge informatique d'un centre de données) |
| `GFM3DC.json`, `GFM4DC.json` | formeurs à port continu (AC + DC), statisme du 1er ou du 2e ordre |
| `GFL2DC.json` | suiveur à port continu (AC + DC), commande Vdc et Q |
| `MMC.json`, `MMCEnergie.json` | MMC, modèle moyen, énergie libre ou régulée (AC + DC) |
| `OnduleurVF.json` | onduleur à tension et fréquence constantes du centre de données (AC + DC) |
| `SourceDC.json` | source continue, f.e.m. derrière R-L (DC) |
| `ChargeDC_P.json`, `ChargeDC_R.json` | charges continues à puissance constante et résistive (DC) |
| `ConvertisseurDCDC.json`, `BatterieDCDC.json` | DC/DC d'une batterie ou d'un PV, batterie et son DC/DC (DC) |
| `Line.json`, `Transformer.json` | ligne R-L et transformateur à rapport de prise (AC + AC, branches) |
| `LineDC.json` | câble continu R-L (DC + DC, branche) |
| `Branch.json` | la classe commune des lignes et des transformateurs (hors catalogue) |
| `ZLoad.json`, `ReactanceShunt.json`, `RedresseurDiode.json` | charge à impédance constante, réactance shunt, pont de diodes (hors catalogue : leur port alternatif n'a pas deux consignes à caler) |
| `Defaut.json`, `DefautDC.json` | courts-circuits alternatif et continu (hors catalogue : ils n'existent qu'en simulation) |
| `TurboAlternateur.json`, `lignes_arbre.json` | le gabarit des turbo-alternateurs à ligne d'arbre multi-masses et les lignes d'arbre de la littérature (voir plus bas) |

Restent écrits en Python les éléments du **réseau** lui-même, qui ne sont pas
des équipements : les nœuds (`Bus`, `BusDC`, `ResistiveBus`, `IdealBus`) et le
repère ; et les mécanismes communs : le chargeur, les limiteurs de courant et
de tension des convertisseurs (`g2egrid/elements/limiteurs.py`), la lecture
des fiches et des descriptions.

### Les sections d'un fichier de classe

| Clé | Contenu |
|---|---|
| `titre`, `description` | ce que le catalogue en affiche ; la description est aussi la documentation de la classe |
| `classe` | le constructeur et la place de la classe (tableau suivant) |
| `parametres` | `{nom: valeur}` : les valeurs par défaut des réglages ; un argument du constructeur les remplace |
| `reglages` | les réglages automatiques, calculés dans l'ordre à la construction : `{"nom", "expr", "si"?}` (`"si_absent": true` : seulement si le nom n'a pas été donné), et les refus `{"erreur": "...", "si": ...}` |
| `parametres_modele` | les paramètres du modèle compilé, dans l'ordre |
| `ports` | `[{nom, type}]` : les ports, sur les noms du moteur (`t` pour un port alternatif, `dc` pour le port continu d'un convertisseur, `f` et `t` pour une branche) |
| `consignes` | les entrées de service (`p_ref`, `q_ref`, `ve_ref`...), dans l'ordre |
| `calage` | les consignes que l'export en modèle à équations cale sur le load flow : `{"calees": [...], "fixees": {nom: valeur}, "recalees": {nom: départ}}` ; sans cette clé, les deux premières consignes sont calées, les autres fixées à 0 |
| `etats` | `[{nom, derivee}]` : `dx/dt = derivee` |
| `algebriques` | `[{nom, expr}]` (`nom = expr`) ou `[{nom, residu}]` (`0 = residu`) |
| `definitions` | `[{nom, expr, sans_si?}]` : des signaux nommés, remplacés par leur expression partout où ils sont employés ; `sans_si` : la même fonction écrite sans `si` (avec `Min` et `Max`), que prend l'export en modèle à équations, dont le format n'a pas de condition |
| `sorties` | `[{nom, expr}]` : les courants injectés de chaque port (`id_t`, `iq_t`, `i_dc`...) puis les sorties de service, dans l'ordre |
| `initialisation` | le point d'équilibre, étape par étape (voir plus bas) |
| `gardes` | les modes discrets (butées) et leurs gardes |
| `injection_programmee`, `injection_programmee_dc`, `admittance_ybus`, `caler_dc`, `proprietes` | ce que le load flow lit de l'équipement : sa puissance programmée (alternative, continue), son admittance au Y-bus, le calage de son point continu, des propriétés calculées |
| `load_flow` | son comportement **par défaut** au load flow, comme pour un modèle à équations (`"slack"`, `"PV"`, `"PQ"`, une charge, une branche, un convertisseur) : le type que prend son bus quand on le pose, qui se change dans son point de fonctionnement ; le catalogue et l'export le lisent |
| `fiche` | la fiche d'équations lisible du convertisseur (voir plus bas) |
| `descriptions` | `{nom: {"fr": ..., "en": ...}}` : la description de chacun de ses noms |

La section `classe` :

| Clé | Contenu |
|---|---|
| `constructeur` | `{"bus": [...], "arguments": [...], "options": {nom: défaut}, "params": true, "choix": {option: [valeurs]}}` : `GFM1("g", 2, Sn=50e6, Sb=100e6, wb=...)` ; `params` : il accepte en plus n'importe quel réglage nommé ; `choix` : les valeurs admises d'une option |
| `attributs` | `{nom: formule}` : les attributs de l'objet, calculés à la construction |
| `attributs_classe` | `{nom: valeur}` : les attributs de la classe (`passif`, `model_name`...) |
| `conserve` | les réglages gardés dans `self.tuning` |
| `famille` | `"gfm"`, `"gfm_dc"`, `"gfl"` ou `"charge_courant"` : la famille de la classe (le réseau la reconnaît par `isinstance`) |
| `limiteurs` | `"courant"` ou `"courant_tension"` : les butées génériques des convertisseurs (limitation de courant, saturation de tension) |
| `herite` | la classe parente : toute section absente du fichier est prise dans le sien (`Line` et `Transformer` héritent de `Branch`) ; le titre, la description, la fiche et le calage, propres à chaque fichier, ne s'héritent pas |
| `catalogue` | `false` : la classe n'entre pas au catalogue (`hors_catalogue` dit pourquoi) |
| `gabarit` | le fichier n'est pas une classe mais un modèle à déplier (voir plus bas) |
| `loi` | la loi de synchronisation d'un formeur (`"dvoc"`, `"matching"`), que lit le réglage `loi` des tables |

**Les expressions** sont du texte. Les équations (`etats`, `algebriques`,
`definitions`, `sorties`, `fiche`) sont construites par SymPy sur un arbre
syntaxique vérifié : arithmétique, fonctions usuelles, `Min`, `Max`, `Eq` et
`si(c1, v1, c2, v2, ..., défaut)` pour un choix par morceaux ; elles lisent
les noms du modèle et ceux que le réseau fournit, sur les noms du moteur
(`vd_t`, `vq_t` pour le port `t`, `v_dc` pour un port continu, `w_ref`,
`theta_g`). Les formules numériques (`reglages`, `attributs`,
`initialisation`, `gardes`...) sont lues par un interprète qui ne connaît que
l'arithmétique réelle et complexe, les comparaisons, `a if c else b`, des
fonctions listées (`abs`, `conj`, `real`, `imag`, `angle`, `sqrt`, `hypot`,
`clip`...), `aucun(x)` (`x` est-il absent ?) et `donne(nom)` (le réglage
a-t-il été donné au constructeur ?). Rien d'autre n'est jamais évalué :
`__import__('os')` est refusé avec un message.

**L'initialisation** part du load flow : la tension `V_<port>` et la
puissance injectée `S_<port>` de chaque port (complexes, repère global),
`w0`, `theta_g`, les paramètres et les réglages. Chaque étape est
`{"nom", "expr"}` (une valeur de travail, un état, une variable algébrique ou
une consigne), `{"recale": nom, "expr"}` (un paramètre recalculé au point de
fonctionnement : `V0`, `R`...) ou `{"erreur": "...", "si": ...}` (un refus,
dont le message peut citer `{nom}`, `{bus}` ou une valeur, `{x:g}`) ; une
étape peut porter `"si"`. À la fin, chaque état, variable algébrique et
consigne doit avoir sa valeur.

**Les gardes** décrivent un mode discret (un paramètre `mode_...`, 0 en
fonctionnement libre) : `{"mode": "mode_bt", "libre": [...], "actif": [...]}`,
chaque garde `{"g": ..., "apres": ..., "sens": ...}` -- le mode passe à
`apres` quand `g` franchit 0 dans le sens `sens`. `derivee_libre(etat)` donne
la dérivée d'un état en fonctionnement libre (le retour d'une butée).

**La fiche** (`fiche`) écrit les équations d'un convertisseur comme on le
dessine : par sous-système, dans l'ordre (repère, synchronisation, boucles
externes, boucle de courant, filtre, bus continu, raccordement), avec ses
signaux intermédiaires nommés. Chaque bloc a un `titre`, un `texte` et des
`lignes` : `{"signal": "isd_ref", "expr": ...}` (un signal intermédiaire, que
les lignes suivantes lisent par son nom), `{"algebrique": "md", "expr": ...}`,
`{"etat": "isd", "derivee": ...}` ou `{"sortie": "id_t", "expr": ...}`. Elle
décrit le fonctionnement libre (limitation, saturation et impédance virtuelle
de limitation inactives) et elle **ne peut pas dériver du modèle** :
`g2egrid.elements.fiches.verifier` substitue chaque signal par sa définition et
compare chaque ligne au modèle compilé, l'écart doit être exactement nul
(`tests/test_fiches.py`). C'est elle que montrent l'onglet *Équations* et la
fiche d'un élément ; une classe sans fiche montre ses équations compilées.

**Les turbo-alternateurs à ligne d'arbre multi-masses** ne sont pas un
fichier chacun : `TurboAlternateur.json` est un **gabarit** (une machine
synchrone dont l'arbre se déplie masse par masse : une masse, un tronçon
élastique, l'alternateur), et `lignes_arbre.json` donne les lignes d'arbre de
la littérature (FBM, nucléaire EPRI, AM600 : inerties, raideurs,
amortissements, en pu ou en grandeurs physiques). `g2egrid.elements.lignes_arbre`
déplie le gabarit pour une ligne d'arbre (`turbo_alternateur`,
`turbo_alternateur_nomme`) : la classe obtenue a les équations de la machine
synchrone et celles de chaque masse.

**Rien n'a bougé en passant du Python au JSON** :
`tests/test_equipements_reference.py` compare chaque classe, construite de
plusieurs façons (et ses refus), initialisée sur deux points de
fonctionnement et évaluée en des points tirés au hasard (équations `f`, `g`,
`h` et gardes), aux nombres que rendaient les classes Python d'origine
(`tests/donnees/equipements_reference.json`, à 1e-12 près).

### Du catalogue au modèle à équations

Le catalogue propose les classes qui y entrent (pas `"catalogue": false`) ;
la liste *À partir de* de l'onglet *Catalogue* est la leur, sous le titre de
leur fichier. Choisir une classe, c'est prendre son **modèle à équations**,
que le catalogue calcule à la lecture
(`g2egrid.elements.modele_json.equations_depuis_element`) : ses équations avec
ses paramètres par défaut, les descriptions de ses noms, son comportement au
load flow, et son `amorce` (la classe, dont l'initialisation donne le point
d'équilibre). Posé sur un réseau, il a le même load flow (à 1e-10 pu,
tensions alternatives et continues) et les mêmes valeurs propres (à 1e-8
relatif) que la classe posée aux mêmes bus avec les mêmes paramètres ; un test
le vérifie pour chaque classe (sur la liaison `hvdc2t` pour un port continu,
en doublant une ligne ou le câble pour une branche). *Créer* écrit ce modèle
dans la bibliothèque de l'atelier sous le nom qu'on lui donne ; on y modifie
ensuite ses équations.

Deux limites, propres aux classes à port continu : `GFL2DC` règle son gain de
tension continue sur la capacité de **son** paramètre `Cdc_pu`, là où la
classe, posée par `T_GFL2s`, prend celle de tout son nœud (câbles et
condensateurs compris) ; les paramètres des charges continues (`P0`, `R`)
sont, comme ceux de leur classe, en pu de la base du réseau.

Le modèle à équations décrit le **fonctionnement libre** de la classe : ses
limitations de courant et ses saturations ne sont pas reprises (elles
n'agissent pas en petit signal tant qu'elles ne sont pas atteintes), et les
gains que la classe règle d'elle-même le sont pour un réseau à 50 Hz. La
classe reste la référence ; le modèle est le point de départ d'une variante.

Restent hors du catalogue, et donc posés par leurs tables ou en code :

- `Branch`, la classe commune aux lignes et aux transformateurs (le catalogue
  propose `Line` et `Transformer`) ;
- les éléments dont le port alternatif n'a pas **deux consignes à caler** :
  réactance shunt, charge à impédance constante, redresseur à diodes ;
- les **défauts**, alternatif et continu, qui ne sont pas des équipements (ils
  n'existent qu'en simulation, posés et retirés par une manœuvre).

Ceux-là s'éditent en équations depuis le réseau où ils sont posés (onglet
*Équations*, {doc}`equations_modifiables`).

## Un réglage par défaut à connaître

Posé avec ses réglages par défaut sur le petit réseau d'essai (un bus infini
et une ligne), `GFMMatching` est **instable**, comme classe comme en modèle à
équations : ce sont ses réglages, pas sa conversion.

- **GFMMatching** -- sa fréquence suit sa tension continue. Avec
  `Cdc_pu = 0,1` et `Kpdc = 1/mdc = 50`, la constante de temps
  `Cdc/(wb.Kpdc)` vaut 6 µs : il se comporte en formeur à statisme de 2 % sans
  filtre de puissance, dont la boucle de synchronisation, rapide sur un
  réseau fort, se couple aux dynamiques électromagnétiques des lignes (un
  mode à 48 Hz, instable pour tout SCR essayé, de 3 à 67). Une constante de
  temps de 30 ms (`Cdc_pu` vers 500) ou un statisme plus raide
  (`mdc = 0,5 %`) le stabilisent, comme les réglages du réseau `smib_gfm`.

`GFL2` l'était aussi, au-delà de 0,4 pu, avec son ancien condensateur continu
(`Cdc_pu = 0,2`) : le convertisseur tire une puissance constante de son bus
continu, d'où un pôle instable vers `wb.P0/Cdc` plus rapide que sa boucle de
courant. Son défaut vaut maintenant 2 pu, en Python comme dans `GFL2.m`
(MATLAB), et il est stable jusqu'à pleine puissance ({doc}`../equivalence_matlab`,
§F).

## Et les autres formes

- Une **classe du paquet** porte, en plus de ses équations libres, ses
  limitations et ses saturations (`gardes`, `limiteurs`), son initialisation
  et ses réglages : c'est le fichier `"genre": "equipement"` (section
  [Les classes du paquet](#les-classes-du-paquet)).
  *Créer* (onglet *Catalogue*) écrit son modèle à équations dans la
  bibliothèque de l'atelier sous le nom qu'on lui donne ; *Modifier* l'ouvre
  sous la liste (ses équations et ses paramètres, ou son JSON).
- Modifier les équations d'un équipement déjà posé sur un réseau :
  {doc}`equations_modifiables`.
