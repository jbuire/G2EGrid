# Équations dynamiques modifiables

Les équations `dx/dt = f(x, u)` de chaque équipement sont lisibles et
modifiables, élément par élément ou dans une **liste globale** du réseau
(onglet Équations de l'atelier ; tout ce qu'il fait se fait aussi en code).

## Le modèle à équations

Un élément s'écrit en texte, nom par nom : états (`dx/dt = ...`), variables
algébriques (`z = ...`, ou `0 = résidu` si elles ne s'explicitent pas),
consignes, paramètres, sorties (`id`, `iq`). Les expressions passent par un
analyseur sûr (arithmétique et fonctions usuelles, rien d'autre n'est jamais
évalué). Les entrées du réseau s'appellent `vd`, `vq`,
`V`, `w`, `theta_g` ; `wb` et `kS` sont fournis par le réseau.

```python
from g2egrid.elements.modele import compiler
from g2egrid.elements.modele_json import equations_depuis_element

m = equations_depuis_element("GFL1")
assert m["genre"] == "equations"
print([e["nom"] for e in m["etats"]][:4])
print(m["etats"][-1]["nom"], "=", m["etats"][-1]["derivee"])
assert len(compiler(m).etats) == 12
```

Les variables algébriques natives restent des signaux nommés (`w_pll`, `md`,
`mq` pour un GFL1) : on ne les développe pas dans les dérivées.

Ce même format, écrit dans un fichier, décrit un équipement entier du
catalogue : voir {doc}`equipements_json`.

## La liste globale

```python
import g2egrid.catalogue as cat
from g2egrid.reseau.equations_reseau import equations_reseau

t = cat.charger("wscc9_gfm")
lignes = equations_reseau(t)
gfm = [x for x in lignes if x["element"] == "GFM2" and x["genre"] == "etat"]
print(len(lignes), "equations ;", len(gfm), "etats pour GFM2")
ligne = next(x for x in lignes if x["classe"] == "Line")
print(ligne["modifiable"], "-", ligne["pourquoi"])
```

Une ligne par équation de chaque élément assemblé, branches et nœuds compris.
Ces derniers ne se modifient pas ; `pourquoi` donne la raison.

## Modifier une équation

```python
import copy
from g2egrid.reseau.equations_reseau import modifier_equation, revenir_au_natif

t = copy.deepcopy(cat.charger("smib_gfl"))
t.T_GFL1s, t.T_GFL2s = t.T_GFL2s, []
# on double Kipll dans dM_pll/dt de l'element GFL2 (GFL1 natif, bus 2)
t2 = modifier_equation(t, "GFL2", "M_pll", "2*Kipll*veq")
assert t2.T_GFL1s == [] and len(t2.T_Blocs) == 1   # remplace par son modele
# les tables recues n'ont pas bouge ; une erreur les laisse intactes
t3 = revenir_au_natif(t2, ("T_Blocs", 0))
assert t3.T_GFL1s == t.T_GFL1s and t3.T_Blocs == []
```

L'élément natif est d'abord remplacé par son modèle à équations (avec ses
paramètres), rangé dans `MODELES_BLOCS` sous `<classe>_<élément>` et posé dans
`T_Blocs` ; l'équation y est ensuite remplacée. Le spectre obtenu est celui du
natif avec `Kipll` doublé (écart de l'ordre de 1e-14). Autres opérations
(`g2egrid.reseau.equations_reseau`) :

- `ajouter_equation` (nouvel état ou nouvelle variable, avec sa valeur de
  départ), `supprimer_equation` (si plus personne ne l'emploie) ;
- `modifier_parametre` : la valeur d'un paramètre du modèle ; les équations
  ne changent pas ;
- `remplacer_par_modele(t, element)` : le remplacement seul, sans rien
  modifier ;
- `revenir_au_natif` (ou `retour_au_natif`, qui rend aussi l'emplacement de la
  ligne rendue).

Le modèle garde son **origine** (la ligne native, et pour une charge la
puissance reportée à son bus) : le retour au natif rend les tables de départ,
à l'identique, y compris après avoir enregistré puis rouvert le réseau. Si le
bus a été retouché entre-temps, seules les puissances déplacées reviennent ;
si l'identifiant de la ligne a été repris, elle en reçoit un neuf.

Un modèle **partagé** par plusieurs lignes de `T_Blocs` est d'abord dupliqué :
seul l'élément visé change.

Une modification que la compilation refuse (nom inconnu, valeur non finie,
paramètre nul au dénominateur d'une équation...) laisse les tables intactes
et dit pourquoi.

Limites : un modèle à équations décrit le fonctionnement **libre** (les
drapeaux de limiteur deviennent des paramètres à 0) ; les branches et les
nœuds ne se modifient pas (leurs équations sont celles du réseau) ; un élément
cité par `SIMPLIFICATIONS` ou ouvert par un disjoncteur ne passe pas dans
`T_Blocs`.

## Les équipements modifiés sur place

Tous les équipements se modifient. Ceux que `T_Blocs` ne sait pas porter —
convertisseurs raccordés à un bus continu (`GFM3DC`, `GFM4DC`, `GFL2DC`,
`MMC`), convertisseurs DC/DC, charges continues, réactances shunt — se
modifient **sur place** : leur ligne reste où elle est (bus continu, mode de
la station dans `T_VSCs`, admittance du Y-bus, load flow), et seules leurs
équations changent. Elles vont dans `Tables.EQUATIONS_PAR_ELEMENT`, par nom
d'élément.

```python
from g2egrid.reseau import equations_reseau as er

t = cat.charger("cigre_b4")
m = er.modele_element(t, "GFM121")  # un GFM3DC, raccorde au bus continu 221
print(m["surcharge"], sorted(m["sorties"]))
d = next(e["derivee"] for e in m["etats"] if e["nom"] == "pm")
t2 = er.modifier_equation(t, "GFM121", "pm", f"2*({d})")
assert list(t2.EQUATIONS_PAR_ELEMENT) == ["GFM121"]
assert t2.T_GFM3s == t.T_GFM3s and t2.T_Blocs == []  # la ligne n'a pas bouge
t3 = er.revenir_au_natif(t2, "GFM121")  # ses equations natives reviennent
assert t3.EQUATIONS_PAR_ELEMENT == {}
```

Le modèle s'écrit comme celui d'un équipement à un port (la fiche du
convertisseur : signaux nommés, rangés par sous-système), avec en plus la
tension `v_<p>` de chaque port continu en entrée (`v_dc`) et son courant
injecté `i_<p>` en sortie (`i_dc`). Les états et variables algébriques
natifs gardent leur nom : leur équation se change, ils ne se retirent pas ;
on peut en ajouter. Les paramètres restent ceux de l'élément :
`modifier_parametre` écrit dans `PARAMS_PAR_ELEMENT`, comme sa fiche.

L'initialisation part de celle de la classe native, puis recale les deux
consignes que la classe cale sur le load flow (`p_ref` et `ve_ref` d'un
formeur, `vdc_ref` et `q_ref` d'une station) pour que le courant injecté
reste celui du load flow ; le load flow continu, lui, lit le courant que rend
le modèle modifié. Un modèle inchangé rend le spectre natif (écart relatif
inférieur à 1e-9 sur `cigre_b4`, `cigre_b4_mmc` et un réseau multi-terminal
avec convertisseurs DC/DC et charges continues), et le réseau reste un point
fixe du modèle non linéaire après une modification qui déplace l'équilibre.
Comme tout modèle à équations, il décrit le fonctionnement libre : limitation,
saturation et blocage du convertisseur ne sont pas repris.

## L'API

| route | corps | réponse |
|---|---|---|
| `POST /api/equations/reseau` | `{tables}` | `{lignes}` |
| `POST /api/equations/element` | `{tables, table, index}` | `{modele}` ; pour une ligne de `T_Blocs`, en plus `natif` (l'élément natif remplacé, ou `null`) ; pour un équipement modifié sur place, `en_place`, `modifie`, `entrees` (dont `v_dc`) et `natives` (ses variables natives) |
| `POST /api/equations/modifier` | `{tables, table, index, variable, expression}` | `{tables, modele, table, index}` |
| `POST /api/equations/ajouter` | `{..., genre, variable, expression, depart?}` | `{tables, modele, table, index}` |
| `POST /api/equations/supprimer` | `{..., variable}` | `{tables, modele, table, index}` |
| `POST /api/equations/parametre` | `{..., nom, valeur}` | `{tables, modele, table, index}` ; un élément natif est refusé (ses paramètres se règlent par `PARAMS_PAR_BUS`), sauf s'il se modifie sur place : la valeur va dans `PARAMS_PAR_ELEMENT` |
| `POST /api/equations/revenir` | `{tables, table, index}` | `{tables, table, index}` |
| `POST /api/equations/verifier` | `{modele}` | `{ok, message?, equations}` |

`table` et `index` de la réponse donnent l'emplacement de l'élément dans les
nouvelles tables (un natif modifié est passé dans `T_Blocs`, un élément rendu
à son modèle natif a retrouvé sa table ; un équipement modifié sur place ne
bouge pas). Dans l'atelier, la section
**Équations** d'un équipement liste aussi les **paramètres** du modèle :
modifiables sur place pour un élément converti, en lecture seule pour un natif.
