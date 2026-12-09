"""Les scripts de l'interface partagent UN espace de noms global.

``index.html`` charge ``i18n.js``, ``app.js``, ``fiche.js``, ``modeles.js``,
``equations.js`` puis ``catalogue.js`` comme scripts classiques : une fonction
de premier niveau declaree deux fois n'est pas une erreur, la DERNIERE
l'emporte en silence.
C'est arrive : le ``blocParametres`` d'``equations.js`` avait remplace celui
d'``app.js``, et le bloc Parametres des proprietes d'une machine affichait
« Parametres du modele (2) » -- les deux lettres de ``"SM"``.
"""

from __future__ import annotations

import pathlib
import re
from collections import Counter

WEB = pathlib.Path(__file__).resolve().parents[1] / "g2egrid_api" / "web"
_DECL = re.compile(
    r"^(?:async\s+)?function\s+([A-Za-z_$][\w$]*)|^(?:const|let|var)\s+([A-Za-z_$][\w$]*)",
    re.MULTILINE,
)


def _scripts() -> list[pathlib.Path]:
    html = (WEB / "index.html").read_text(encoding="utf-8")
    noms = re.findall(r'<script src="/web/([\w.]+\.js)"', html)
    return [WEB / n for n in noms]


def test_les_scripts_charges_existent():
    scripts = _scripts()
    assert scripts and all(s.is_file() for s in scripts)


def test_aucun_nom_global_declare_deux_fois():
    vus: Counter = Counter()
    ou: dict[str, list[str]] = {}
    for s in _scripts():
        for m in _DECL.finditer(s.read_text(encoding="utf-8")):
            nom = m.group(1) or m.group(2)
            vus[nom] += 1
            ou.setdefault(nom, []).append(s.name)
    doubles = {n: ou[n] for n, k in vus.items() if k > 1}
    assert not doubles, doubles
