# Changelog / Journal des versions

*[Version française plus bas](#version-française)*

## 2.1.0 — 2026-11-23

### Equipment

- **Every piece of equipment is a JSON file**: each class of `equipements/`
  (`"genre": "equipement"`) holds its equations, default parameters,
  automatic tuning, initialisation, limits (guards), equation sheet, load flow
  setpoint calibration and French/English descriptions; the loader turns each
  file into the class exported under its name. No equipment is written in
  Python any more (former import paths remain valid). Multi-mass
  turbo-generators unfold from a template (`TurboAlternateur.json`, shaft
  lines in `lignes_arbre.json`). No reference value moved: every JSON class is
  checked against the numbers of the original Python classes (construction,
  initialisation, equations and guards, to 1e-12).
- The **equation sheets** of the converters (GFL, GFM, MMC) are part of their
  JSON file and stay verified exactly against the compiled model.
- The **catalogue** computes the equation model of each class when reading
  it: identical to the former exported files.

### Workshop (web interface)

- **Operating point in the element sheet** (double-click): what sets the
  equipment in the load flow, edited in place (bus type and setpoints of a
  source, power of a load, DC side), then what the load flow gives (voltage,
  angle, power). An **R-L load** is set by its power P and Q: its impedance
  R + jX = |V|²/conj(P + jQ), in pu and ohms, and its inductance L follow.
- The **load flow behaviour** in each equipment file (`load_flow`: slack for
  a synchronous machine or an infinite bus, PV for a grid-former, PQ for a
  grid-follower) is the equipment's **default**: the type its bus takes when
  it is placed (a synchronous machine now takes the slack of its island from
  a grid-former), recalled in its sheet with « Back to the default
  behaviour », and changed in its operating point.
- **Operating point** tab: a summary of every piece of equipment (sources,
  R-L and special loads, load models, DC side) with its setpoints, editable
  here as in its sheet, and the load flow results; the load flow runs when
  the tab opens.
- **Blocks tab removed**, with everything that created or managed block
  diagrams.

### Fixes

- `BatterieDCDC` in the catalogue: load flow behaviour `Vdc` (it holds its DC
  node voltage), as its equation model always had.

## 2.0.0 — 2026-11-18

### Workshop (web interface)

- **Element sheet** (double-click on an element): three sections only —
  *Equations* (editable for equipment, read-only with the reason for nodes,
  branches and DC elements), *Parameters* (value, short description, edited in
  place, « Load the default parameters ») and *Symbols* (each symbol of the
  equations described, with its value at equilibrium). Descriptions are
  written once, in French and English, for every name of every model class.
- **Element-specific parameters**: `PARAMS_PAR_ELEMENT` (one element, by its
  name), applied after construction; saved in network files, zones, notebook
  cells; validation reports and repairs a parameter the element does not have.
- **Converter equations** are written like those of the synchronous machine:
  named intermediate signals, grouped by sub-system (synchronisation, outer
  loops, current loop, filter, DC bus), exactly equal to the expanded ones.
- **Catalogue** tab: create an equipment from a native model (synchronous
  machine, grid-forming and grid-following converters, infinite bus, R-L
  load), as equations or as a block diagram; edit it in the Blocks tab; place
  it on the network (also from the Network tab palette).
- **Edit as blocks** for every element: branches, transformers, DC-port
  stations and DC cables are drawn as block diagrams (each port with its
  inputs and outputs) to be read and edited; only single-AC-port elements can
  replace the network element.
- **Time domain** tab: linear model, non-linear model or both; solver choice;
  a right-hand column with every displayable variable (setpoints and
  measurements) and a check box each; several graphs, each variable on the
  graph of your choice; the whole tab in pu or SI units; measurements of the
  linear model. The non-linear model always keeps its non-linearities.
- **Events** tab: non-linear model only; the « Points » and « Bounds »
  settings are gone (voltage bounds fixed at 0.9–1.1 pu).
- **Code** tab: the script in Python or as a G2Elin V2 (MATLAB) script
  following the template of `reseaux_test/wscc/WSCC_script.m`, equipment
  settings included.
- Removed: the « Limits and impedances » tab (continuation, droop sweep and
  minor-loop criterion remain available in Python and through the API) and
  the « replay on the diagram » of the Time domain tab.

### Fixes

- A step applied at t0 > 0 gave an identically zero linear response.
- The « Parameters » block of a machine's or converter's properties was
  replaced by another function of the same name (it showed « Model
  parameters (2) »); a test now forbids duplicate global names in the scripts.

## 0.1.0 — 2026-11-14

First published version.

---

## Version française

## 2.1.0 — 23 novembre 2026

### Équipements

- **Chaque équipement est un fichier JSON** : chaque classe de
  `equipements/` (`"genre": "equipement"`) y porte ses équations, ses
  paramètres par défaut, ses réglages automatiques, son initialisation, ses
  butées (gardes), sa fiche d'équations, le calage de ses consignes au load
  flow et ses descriptions en français et en anglais ; le chargeur fait de
  chaque fichier la classe exportée sous son nom. Plus aucun équipement n'est
  écrit en Python (les anciens chemins d'import restent valides). Les
  turbo-alternateurs multi-masses se déplient d'un gabarit
  (`TurboAlternateur.json`, lignes d'arbre dans `lignes_arbre.json`). Aucune
  valeur de référence n'a bougé : chaque classe JSON est comparée aux nombres
  des classes Python d'origine (construction, initialisation, équations et
  gardes, à 1e-12).
- Les **fiches d'équations** des convertisseurs (GFL, GFM, MMC) sont dans
  leur fichier JSON, toujours vérifiées exactement contre le modèle compilé.
- Le **catalogue** calcule le modèle à équations de chaque classe à la
  lecture : identique aux anciens fichiers exportés.

### Atelier (interface web)

- **Point de fonctionnement dans la fiche** (double-clic) : ce qui fixe
  l'équipement au load flow, modifiable sur place (type du bus et consignes
  d'une source, puissance d'une charge, côté continu), puis ce que le load
  flow en donne (tension, angle, puissance). Une **charge R-L** se règle par
  sa puissance P et Q : son impédance R + jX = |V|²/conj(P + jQ), en pu et en
  ohms, et son inductance L suivent.
- Le **comportement au load flow** de chaque fichier d'équipement
  (`load_flow` : slack pour une machine synchrone ou un bus infini, PV pour
  un formeur, PQ pour un suiveur) est le comportement **par défaut** de
  l'équipement : le type que prend son bus quand on le pose (une machine
  synchrone prend désormais le slack de son île à un formeur), rappelé dans
  sa fiche avec « Revenir au comportement par défaut », et changé dans son
  point de fonctionnement.
- Onglet **Point de fonctionnement** : le récapitulatif de chaque équipement
  (sources, charges R-L et spéciales, modèles de charge, côté continu) avec
  ses consignes, modifiables ici comme dans sa fiche, et les résultats du
  load flow ; le load flow se calcule à l'ouverture de l'onglet.
- **Onglet Blocs retiré**, avec tout ce qui créait ou gérait des
  schémas-blocs.

### Corrections

- `BatterieDCDC` au catalogue : comportement au load flow `Vdc` (elle tient
  la tension de son nœud continu), celui que son modèle à équations a
  toujours eu.

## 2.0.0 — 18 novembre 2026

### Atelier (interface web)

- **Fiche d'un élément** (double-clic) : trois sections seulement —
  *Équations* (modifiables pour un équipement, à lire avec la raison pour un
  nœud, une branche, un élément continu), *Paramètres* (valeur, quelques mots
  de description, modifiables sur place, « Charger les paramètres par
  défaut ») et *Symboles* (chaque symbole des équations décrit, avec sa valeur
  à l'équilibre). Les descriptions sont écrites une fois, en français et en
  anglais, pour chaque nom de chaque classe.
- **Paramètres propres à un élément** : `PARAMS_PAR_ELEMENT` (un élément, par
  son nom), appliqués après sa construction ; enregistrés dans les fichiers,
  les zones, les cellules de notebook ; la validation signale et répare un
  paramètre que l'élément n'a pas.
- **Équations des convertisseurs** écrites comme celles de la machine
  synchrone : signaux intermédiaires nommés, rangées par sous-système,
  exactement égales aux équations développées.
- Onglet **Catalogue** : créer un équipement depuis un modèle natif, en
  équations ou en schéma-bloc ; le modifier dans l'onglet Blocs ; le poser
  sur le réseau (aussi depuis la palette de l'onglet Réseau).
- **Éditer en blocs** pour tout élément : branches, transformateurs, stations
  à port continu et câbles continus se dessinent en blocs (chaque port ses
  entrées et sorties), se lisent et se modifient ; seuls les éléments à un
  port alternatif remplacent l'élément du réseau.
- Onglet **Temporel** : modèle linéaire, non linéaire ou les deux ; choix du
  solveur ; à droite, toutes les variables affichables (consignes et mesures)
  avec une case chacune ; plusieurs graphes, chaque variable sur le graphe de
  son choix ; tout l'onglet en pu ou en SI ; mesures du modèle linéaire. Le
  modèle non linéaire garde toujours ses non-linéarités.
- Onglet **Événements** : modèle non linéaire seul ; plus de champs
  « Points » ni « Bornes » (bornes de tension fixées à 0,9–1,1 pu).
- Onglet **Code** : le script en Python ou en G2Elin V2 (MATLAB), au gabarit
  de `reseaux_test/wscc/WSCC_script.m`, réglages des équipements compris.
- Retraits : l'onglet « Limites et impédances » (continuation, balayage des
  statismes et boucle mineure restent en Python et par l'API) et le « rejeu
  sur le schéma » de l'onglet Temporel.

### Corrections

- Un échelon posé à t0 > 0 donnait une réponse linéaire identiquement nulle.
- Le bloc « Paramètres » des propriétés d'une machine ou d'un convertisseur
  était remplacé par une autre fonction du même nom ; un test interdit
  désormais les noms globaux en double dans les scripts.

## 0.1.0 — 14 novembre 2026

Première version publiée.
