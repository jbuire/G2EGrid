"""Les expressions des equipements decrits en JSON sont lues par un analyseur
SUR.

``sympy.parse_expr`` evalue le texte en Python : ``__import__('os')`` dans une
expression s'executait. Ce fichier verifie que :

* l'arithmetique legitime passe et donne la meme expression SymPy que
  ``sympify`` du meme texte ;
* tout le reste (appels hors liste, attributs, indices, lambdas,
  comprehensions, chaines, exposants gigantesques, expressions geantes) est
  refuse avec un message, sans rien executer.
"""

from __future__ import annotations

import copy
import json
import pathlib

import pytest
import sympy as sp

from g2egrid.elements.modele import SchemaInvalide, compiler

#: un equipement decrit en JSON, livre : la source P-Q a courant filtre
SOURCE = json.loads(
    (
        pathlib.Path(__file__).resolve().parents[1] / "equipements" / "source_pq.json"
    ).read_text(encoding="utf-8")
)


def _modele_expr(expr: str) -> dict:
    """La source P-Q, plus un parametre ``u`` et une variable algebrique ``y``
    egale a ``expr``."""
    m = copy.deepcopy(SOURCE)
    m["parametres"] = dict(m["parametres"], u=0.5)
    m["algebriques"] = [{"nom": "y", "expr": expr}]
    return m


@pytest.mark.parametrize(
    "expr, attendu",
    [
        ("Tf*u^2", "Tf*u**2"),
        ("u + 2.5*Tf - u/3", "u + 2.5*Tf - u/3"),
        ("-u**2 + (u - 1)*(u + 1)", "-u**2 + (u - 1)*(u + 1)"),
        (
            "sin(u)*cos(2*u) + exp(-u) + sqrt(Tf)",
            "sin(u)*cos(2*u) + exp(-u) + sqrt(Tf)",
        ),
        (
            "tanh(u) + atan2(u, Tf) + log(Tf) + tan(u)",
            "tanh(u) + atan2(u, Tf) + log(Tf) + tan(u)",
        ),
        (
            "Abs(u) + abs(u) + max(u, Tf) + min(u, Tf) + pi",
            "2*Abs(u) + Max(u, Tf) + Min(u, Tf) + pi",
        ),
    ],
)
def test_expressions_legitimes_inchangees(expr, attendu):
    c = compiler(_modele_expr(expr))
    j = c.algebriques.index("y")
    syms = {n: sp.Symbol(n) for n in ("u", "Tf")}
    voulu = sp.sympify(attendu, locals=syms)
    assert sp.simplify(c.g[j] - (sp.Symbol("y") - voulu)) == 0


@pytest.mark.parametrize(
    "expr",
    [
        "__import__('os').system('echo pwn')",
        "().__class__.__bases__[0].__subclasses__()",
        "u.__class__",
        "(lambda: 1)()",
        "[x for x in (1, 2)]",
        "{x: 1 for x in (1, 2)}",
        "(x for x in (1, 2))",
        "'a' + 'b'",
        "u if u else tau",
        "u and tau",
        "u < tau",
        "u[0]",
        "open('a')",
        "eval('1')",
        "exec('1')",
        "sin(u, x=1)",
        "sin(*[u])",
        "Symbol('z')",
        "Integer(3)",
        "u; import os",
        "u @ tau",
        "u // tau",
        "u % tau",
        "True",
        "None",
        "1j",
        "(u := 3)",
        "u**1000000",
        "9**9**9",
        "10**(10**6)",
        "sin(" * 60 + "u" + ")" * 60,
        "u+" * 600 + "u",
    ],
)
def test_expressions_malveillantes_refusees(expr, tmp_path, monkeypatch):
    marque = tmp_path / "pwn"
    monkeypatch.setattr("os.system", lambda *a, **k: marque.write_text("x"))
    with pytest.raises(SchemaInvalide):
        compiler(_modele_expr(expr))
    assert not marque.exists()


def test_expression_refusee_dit_pourquoi():
    with pytest.raises(SchemaInvalide, match="appel refuse"):
        compiler(_modele_expr("__import__('os').system('id')"))
    with pytest.raises(SchemaInvalide, match="Attribute refuse"):
        compiler(_modele_expr("u.real"))
    with pytest.raises(SchemaInvalide, match="Lambda refuse"):
        compiler(_modele_expr("(lambda: 1)"))
    with pytest.raises(SchemaInvalide, match="exposant constant"):
        compiler(_modele_expr("u**1000000"))


def test_valeur_d_une_consigne_passe_par_le_meme_analyseur():
    """La valeur d'une consigne non calee est une expression : elle non plus
    ne doit pas executer de Python."""
    m = copy.deepcopy(SOURCE)
    m["consignes"] = [
        m["consignes"][0],
        {"nom": "Q_ref", "calee": False, "valeur": "__import__('os').getcwd()"},
    ]
    with pytest.raises(SchemaInvalide):
        compiler(m)


def test_les_equipements_livres_compilent():
    """Tous les equipements livres compilent toujours : un modele a equations
    tel qu'ecrit ; une classe du paquet (``"genre": "equipement"``) comme
    classe, et, si elle entre au catalogue, son modele a equations, avec ses
    expressions de Park (le GFL et le GFM)."""
    from g2egrid.elements import chargeur, modele_json

    dossier = pathlib.Path(__file__).resolve().parents[1] / "equipements"
    for f in sorted(dossier.glob("*.json")):
        brut = json.loads(f.read_text(encoding="utf-8"))
        if brut.get("genre") == "equations":
            modeles = [brut]
        elif brut.get("genre") == "equipement" and not brut["classe"].get("gabarit"):
            cls = chargeur.classe_depuis_json(f.stem)
            assert cls.compiled() is not None, f.stem
            if brut["classe"].get("catalogue") is False:
                continue
            modeles = [
                modele_json.charge_native(
                    modele_json.equations_depuis_element(f.stem, None, 50.0)
                )
            ]
        else:
            continue  # les donnees des lignes d'arbre, un gabarit
        for m in modeles:
            c = compiler(m)
            assert c.etats or c.algebriques or c.h, f.stem
