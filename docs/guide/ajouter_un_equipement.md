# Ajouter un équipement

**Un équipement est un fichier JSON** de `g2egrid/equipements/`, au nom de sa
classe : il **déclare** ses variables et ses équations, et le chargeur
(`g2egrid/elements/chargeur.py`) en fait une classe d'élément ; les jacobiens et
le code numérique en sont dérivés automatiquement, une fois par classe
(chapitre {doc}`../manuel/05_python`). Aucun équipement n'est écrit en Python.

Une branche R-L entre un bus et la terre, `equipements/MonElement.json` :

```json
{
 "genre": "equipement",
 "nom": "MonElement",
 "titre": "Inductance R-L vers la terre",
 "description": "Une branche R-L entre le bus et la terre : deux etats, le courant dans le repere global.",
 "classe": {
  "constructeur": {"bus": ["bus"], "arguments": ["R", "X", "wb"]}
 },
 "parametres_modele": ["R", "X", "wb"],
 "ports": [{"nom": "t", "type": "AC"}],
 "consignes": ["consigne"],
 "etats": [
  {"nom": "i_d", "derivee": "(wb/X)*(vd_t - R*i_d + w_ref*X*i_q)"},
  {"nom": "i_q", "derivee": "(wb/X)*(vq_t - R*i_q - w_ref*X*i_d)"}
 ],
 "sorties": [
  {"nom": "id_t", "expr": "-i_d"},
  {"nom": "iq_t", "expr": "-i_q"},
  {"nom": "p", "expr": "vd_t*i_d + vq_t*i_q"}
 ],
 "initialisation": [
  {"erreur": "{nom} : impedance nulle", "si": "R == 0 and X == 0"},
  {"nom": "courant", "expr": "V_t/complex(R, X)"},
  {"nom": "i_d", "expr": "real(courant)"},
  {"nom": "i_q", "expr": "imag(courant)"},
  {"nom": "consigne", "expr": "0.0"}
 ],
 "descriptions": {
  "R": {"fr": "resistance serie [pu]", "en": "series resistance [pu]"},
  "X": {"fr": "reactance serie [pu]", "en": "series reactance [pu]"},
  "i_d": {"fr": "courant appele, axe D [pu]", "en": "drawn current, D axis [pu]"},
  "i_q": {"fr": "courant appele, axe Q [pu]", "en": "drawn current, Q axis [pu]"},
  "consigne": {"fr": "consigne d'exemple", "en": "example setpoint"},
  "p": {"fr": "puissance active appelee [pu]", "en": "drawn active power [pu]"}
 }
}
```

Il se charge et se pose comme toute classe :

```python
from g2egrid.elements import chargeur

MonElement = chargeur.classe_depuis_json("MonElement")
el = MonElement("e1", 3, R=0.01, X=0.1, wb=314.16)
```

Les règles :

- chaque port `p` ajoute les entrées `vd_p`, `vq_p` (tension du bus) et les
  sorties `id_p`, `iq_p` (courant **injecté** dans le bus) ; tous les éléments
  reçoivent aussi `w_ref` et `theta_g` ;
- `sorties` donne d'abord les courants de chaque port, puis les sorties de
  service (ici `p`) ;
- `initialisation` donne la valeur d'équilibre de **tous** les états,
  variables algébriques et consignes, à partir de la tension `V_t` et de la
  puissance `S_t` que le load flow attribue à l'élément ; un Newton la raffine
  ensuite ;
- les expressions sont du texte lu par un analyseur sûr : rien d'autre que
  l'arithmétique et les fonctions admises n'est jamais évalué ;
- les conventions de signe et de repère sont celles de {mod}`g2egrid.noyau.element`.

Le format complet -- réglages automatiques, butées et modes discrets,
héritage d'une classe parente, fiche d'équations, calage des consignes,
injections au load flow -- est dans {doc}`equipements_json`
(section *Les classes du paquet*). Pour qu'il apparaisse dans
`g2egrid.elements` sous son nom, une ligne suffit dans
`g2egrid/elements/__init__.py` : `MonElement = _c("MonElement")`.

La nouvelle classe bénéficie aussitôt de tout le reste : sélection des
dynamiques ({doc}`dynamiques`), sensibilités ({doc}`sensibilites`), simulation.
Ses équations s'ajoutent à la page {doc}`../equations_modeles` en la
régénérant :

```bash
uv run python -m g2egrid.elements.equations > docs/equations_modeles.md
```
