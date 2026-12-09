"""Les fiches d'equipement : les equations d'un modele, LISIBLES et ordonnees.

POURQUOI -- :mod:`g2egrid.elements.equations` rend ce que SymPy compile : c'est exact,
mais tout y est developpe. Une consigne de courant limitee apparait
recopiee, avec son ``Min(1, Imax/|i*|)``, dans chacune des equations qui
la lisent ; ``d isd/dt`` d'un GFM occupe dix lignes. Une fiche ecrit le meme
modele comme on le dessine : par SOUS-SYSTEME (repere, synchronisation,
boucles externes, boucle de courant, onduleur et filtre, bus continu), avec
ses signaux intermediaires nommes (``i_sd*``, ``m_d``, ``omega``...).

LA FICHE S'ECRIT DANS LE FICHIER DE L'EQUIPEMENT : la section ``fiche`` de
``g2egrid/equipements/<nom>.json`` (guide : ``docs/guide/equipements_json.md``)
range ses blocs dans l'ordre, chacun avec son titre, son texte et ses lignes
-- un signal intermediaire (``{"signal": "isd_ref", "expr": ...}``), une
variable algebrique du modele (``"algebrique"``), la derivee d'un etat
(``{"etat": "isd", "derivee": ...}``) ou une sortie (``"sortie"``). Une
expression lit les noms du modele et les signaux definis plus haut ; elle
est relue operateur par operateur, comme l'aurait ecrite du code Python, et
l'affichage garde l'ordre ecrit des termes. Ce module ne contient AUCUNE
equation d'equipement : il lit, verifie et met en forme.

LA FICHE NE PEUT PAS DERIVER DU MODELE. :func:`verifier` substitue chaque
signal intermediaire par sa definition et compare le resultat au modele
compile, etat par etat, variable algebrique par variable algebrique, sortie
par sortie : la difference doit etre nulle, exactement
(``tests/test_fiches.py``). La fiche decrit le fonctionnement LIBRE --
limitation de courant inactive (``mode_lim = 0``), convertisseur en service
(``bloque = 0``) -- et le dit ; les modes discrets sont decrits en texte.

Un modele sans fiche en recoit une generique : ses equations compilees,
rangees en etats, variables algebriques et sorties.

- :func:`fiche` : la fiche d'une classe, en MathML (affichage navigateur),
  LaTeX et texte ;
- :func:`verifier` : l'ecart entre la fiche et le modele compile ;
- :func:`fiche_de` : la section ``fiche`` du fichier d'une classe.
"""

from __future__ import annotations

import contextlib
import inspect
import re
from dataclasses import dataclass, field

import sympy as sp

from g2egrid.elements import chargeur
from g2egrid.elements.equations import _classe, _symboles

__all__ = [
    "FICHES",
    "SCHEMAS",
    "fiche",
    "fiche_de",
    "mathml_symbole",
    "symbole_affiche",
    "verifier",
]

# ------------------------------------------------------------------ symboles
#: noms de modele -> nom d'affichage (sympy le met en indices/exposants)
_NOMS = {
    "isd": "i_sd",
    "isq": "i_sq",
    "igd": "i_gd",
    "igq": "i_gq",
    "ved": "v_ed",
    "veq": "v_eq",
    "vd_t": "v_D",
    "vq_t": "v_Q",
    "vdc": "v_dc",
    "v_dc": "v_dc",
    "vdc_f": "v_dc,f",
    "idc": "i_dc",
    "pm": "p_m",
    "qm": "q_m",
    "Dw": "Δω",
    "w": "ω",
    "w_ref": "ω_ref",
    "w_pll": "ω_pll",
    "wb": "ω_b",
    "wff": "ω_ff",
    "wf_p": "ω_fp",
    "wf_q": "ω_fq",
    "wc": "ω_c",
    "theta": "θ",
    "theta_g": "θ_g",
    "theta_pll": "θ_pll",
    "C_pu": "C_f",
    "kS": "k_S",
    "kVdc": "k_Vdc",
    "mp": "m_p",
    "nq": "n_q",
    "md": "m_d",
    "mq": "m_q",
    "Vr": "V_r",
    "W0": "W_0",
    "Imax": "I_max",
    "Taw": "T_aw",
    "Tdc": "T_dc",
    "T_vdc": "T_vdc",
    "id_t": "i_D",
    "iq_t": "i_Q",
    "i_dc": "i_dc,port",
    "eta": "η",
    "alpha": "α",
    "mode_lim": "mode_lim",
}

#: ce que designe chaque symbole (etats, parametres, signaux des fiches)
DESCRIPTIONS = {
    "isd": "courant cote onduleur (axe d)",
    "isq": "courant cote onduleur (axe q)",
    "igd": "courant injecte au reseau (axe d)",
    "igq": "courant injecte au reseau (axe q)",
    "ved": "tension du condensateur de filtre (axe d)",
    "veq": "tension du condensateur de filtre (axe q)",
    "vd_t": "tension du bus, repere global (axe D)",
    "vq_t": "tension du bus, repere global (axe Q)",
    "v_gd": "tension du bus dans le repere du convertisseur (d)",
    "v_gq": "tension du bus dans le repere du convertisseur (q)",
    "vdc": "tension continue",
    "v_dc": "tension du noeud continu",
    "vdc_f": "tension continue mesuree, filtree",
    "idc": "courant continu",
    "pm": "puissance active mesuree (filtree)",
    "qm": "puissance reactive mesuree (filtree)",
    "p_e": "puissance active instantanee",
    "q_e": "puissance reactive instantanee",
    "Dw": "ecart de pulsation (statisme du 2e ordre)",
    "w": "pulsation du formeur",
    "w_ref": "pulsation du repere (systeme)",
    "w_pll": "pulsation estimee par la PLL",
    "theta": "angle du formeur",
    "theta_g": "angle du repere de reference",
    "theta_pll": "angle de la PLL",
    "M_d": "integrateur de la boucle externe (d)",
    "M_q": "integrateur de la boucle externe (q)",
    "M_VLd": "integrateur de la boucle de tension (d)",
    "M_VLq": "integrateur de la boucle de tension (q)",
    "M_CLd": "integrateur de la boucle de courant (d)",
    "M_CLq": "integrateur de la boucle de courant (q)",
    "M_pll": "integrateur de la PLL",
    "M_z": "integrateur de la boucle de courant continu",
    "M_W": "integrateur de la boucle d'energie",
    "W": "energie stockee dans les sous-modules",
    "Vr": "amplitude de l'oscillateur virtuel",
    "md": "indice de modulation (d)",
    "mq": "indice de modulation (q)",
    "e_d": "tension fabriquee par l'onduleur (d)",
    "e_q": "tension fabriquee par l'onduleur (q)",
    "v_z": "tension continue des bras",
    "R1_pu": "resistance cote onduleur",
    "L1_pu": "inductance cote onduleur",
    "C_pu": "capacite du filtre",
    "R2_pu": "resistance cote reseau",
    "L2_pu": "inductance cote reseau",
    "Ldc_pu": "inductance continue des bras",
    "Rdc_pu": "resistance continue des bras",
    "Cdc_pu": "capacite continue",
    "Gdc_pu": "conductance de fuite continue",
    "W0": "energie nominale des sous-modules",
    "mp": "statisme P-f",
    "nq": "statisme Q-V",
    "wf_p": "pulsation de coupure du filtre de P",
    "wf_q": "pulsation de coupure du filtre de Q",
    "wc": "pulsation de coupure du statisme du 2e ordre",
    "wff": "pulsation de decouplage",
    "Kffv": "anticipation de tension",
    "Kffi": "anticipation de courant",
    "kS": "rapport des puissances Sn/Sb",
    "wb": "pulsation de base",
    "p_ref": "consigne de puissance active",
    "q_ref": "consigne de puissance reactive",
    "ve_ref": "consigne de tension",
    "vdc_ref": "consigne de tension continue",
    "idc_ref": "consigne de courant continu",
}


def symbole_affiche(nom: str) -> sp.Symbol:
    """Le symbole d'affichage d'un nom de modele : ``KpCL`` -> ``K_pCL``,
    ``R1_pu`` -> ``R_1``, ``p_ref`` -> ``p^*``, ``isd`` -> ``i_sd``."""
    if nom in _NOMS:
        return sp.Symbol(_NOMS[nom])
    m = re.fullmatch(r"(.+)_ref", nom)
    if m:
        base = _NOMS.get(m.group(1), m.group(1))
        if base == m.group(1) and len(base) > 1 and "_" not in base:
            base = base[0] + "_" + base[1:]
        return sp.Symbol(base + "^*")
    m = re.fullmatch(r"([A-Za-z]+?)(\d*)_pu", nom)
    if m:
        lettres, chiffres = m.groups()
        if chiffres:
            return sp.Symbol(f"{lettres}_{chiffres}")
        return sp.Symbol(f"{lettres[0]}_{lettres[1:]}" if len(lettres) > 1 else lettres)
    m = re.fullmatch(r"K([a-z]+[A-Za-z]*)", nom)
    if m:
        return sp.Symbol("K_" + m.group(1))
    m = re.fullmatch(r"M_(\w+)", nom)
    if m:
        return sp.Symbol("M_" + m.group(1))
    return sp.Symbol(nom)


def mathml_symbole(nom: str) -> str:
    """Le symbole d'affichage de ``nom``, en MathML."""
    return (
        "<math>" + sp.mathml(symbole_affiche(nom), printer="presentation") + "</math>"
    )


# --------------------------------------------------------------------- fiche
@dataclass
class Ligne:
    """Une equation de la fiche.

    ``genre`` : ``"def"`` (signal intermediaire, ``nom = expr``), ``"alg"``
    (variable algebrique du modele, ``nom = expr``), ``"etat"``
    (``d nom/dt = expr``) ou ``"sortie"`` (``nom = expr``).
    """

    genre: str
    nom: str
    expr: sp.Expr


@dataclass
class Bloc:
    titre: str
    texte: str = ""
    lignes: list[Ligne] = field(default_factory=list)


class _Redaction:
    """Ce qu'une fiche ecrit : ses blocs, et la definition de chaque signal
    intermediaire, pour la verification."""

    def __init__(self, s):
        self.s = s
        self.blocs: list[Bloc] = []
        self.defs: dict[sp.Symbol, sp.Expr] = {}

    def bloc(self, titre: str, texte: str = "") -> Bloc:
        b = Bloc(titre, texte)
        self.blocs.append(b)
        return b

    def signal(self, b: Bloc, nom: str, expr) -> sp.Symbol:
        x = sp.Symbol(f"§{nom}", real=True)
        self.defs[x] = sp.sympify(expr)
        b.lignes.append(Ligne("def", nom, sp.sympify(expr)))
        return x

    @staticmethod
    def etat(b: Bloc, nom: str, expr) -> None:
        b.lignes.append(Ligne("etat", nom, sp.sympify(expr)))

    @staticmethod
    def alg(b: Bloc, nom: str, expr) -> None:
        b.lignes.append(Ligne("alg", nom, sp.sympify(expr)))

    @staticmethod
    def sortie(b: Bloc, nom: str, expr) -> None:
        b.lignes.append(Ligne("sortie", nom, sp.sympify(expr)))


#: le texte des hypotheses communes aux convertisseurs
LIBRE = (
    "Fonctionnement libre : limitation de courant inactive (mode_lim = 0), "
    "saturation de tension inactive (mode_vsat = 0, GFM), impedance virtuelle "
    "inactive (kRv = 0, GFM) et convertisseur en service (bloque = 0). En "
    "limitation, la consigne de courant est ramenee "
    "dans le disque |i*| <= I_max, direction conservee, et les integrateurs de "
    "la boucle externe la suivent par retro-calcul (constante T_aw) ; en "
    "saturation de tension, la modulation est ramenee dans |m| <= M_max et ce "
    "sont les integrateurs de la boucle de courant qui la suivent."
)


# ------------------------------------------------------- lecture du JSON
#: les genres de ligne d'une fiche -> genre de :class:`Ligne`
_GENRES = {"signal": "def", "algebrique": "alg", "etat": "etat", "sortie": "sortie"}


def fiche_de(nom_ou_classe) -> dict | None:
    """La section ``fiche`` du fichier de l'equipement (``None`` : pas de
    fiche ecrite, ou une classe qui ne vient pas d'un fichier)."""
    nom = getattr(nom_ou_classe, "__name__", nom_ou_classe)
    spec = chargeur.modele_de(str(nom))
    f = (spec or {}).get("fiche")
    return f if isinstance(f, dict) and f.get("blocs") else None


def _lire(r: _Redaction, f: dict, nom: str, spec) -> None:
    """Les blocs de la fiche ``f`` de ``nom``, relus dans ``r`` : chaque
    expression est construite sur les symboles du modele et les signaux
    deja definis, operateur par operateur (l'ordre ecrit des termes reste
    celui du fichier quand l'evaluation automatique est coupee)."""
    noms_modele = {
        "etat": spec.states,
        "algebrique": spec.algebs,
        "sortie": spec.outputs,
    }
    env = dict(vars(r.s))
    for bloc in f["blocs"]:
        if not isinstance(bloc, dict) or not isinstance(bloc.get("titre"), str):
            raise chargeur.EquipementInvalide(f"{nom} : fiche : un bloc sans titre")
        b = r.bloc(bloc["titre"], str(bloc.get("texte") or ""))
        for li in bloc.get("lignes") or []:
            genres = [g for g in _GENRES if g in li] if isinstance(li, dict) else []
            if len(genres) != 1:
                raise chargeur.EquipementInvalide(
                    f"{nom} : fiche, bloc {b.titre!r} : chaque ligne est un "
                    f"signal, une algebrique, un etat ou une sortie : {li!r}"
                )
            genre = genres[0]
            n = li[genre]
            if genre in noms_modele and n not in noms_modele[genre]:
                raise chargeur.EquipementInvalide(
                    f"{nom} : fiche : {n!r} n'est pas un(e) {genre} du modele"
                )
            texte = li.get("derivee" if genre == "etat" else "expr")
            e = chargeur._symbolique(texte, env, f"{nom} : fiche : {n}")
            if genre == "signal":
                env[n] = r.signal(b, n, e)
            else:
                b.lignes.append(Ligne(_GENRES[genre], n, e))


def _fiches() -> dict[str, dict]:
    return {nom: f for nom in chargeur.classes() if (f := fiche_de(nom)) is not None}


#: les classes qui ont une fiche ecrite (dans leur fichier), et cette fiche
FICHES = _fiches()

#: le schema (electrique et de commande) que chaque fiche nomme
SCHEMAS = {nom: f["schema"] for nom, f in FICHES.items() if f.get("schema")}


def _base(c) -> type:
    """La classe COMPLETE d'une variante reduite (meme nom)."""
    while c.__bases__ and c.__bases__[0].__name__ == c.__name__:
        c = c.__bases__[0]
    return c


def _rediger(c) -> _Redaction:
    spec = c.spec()
    s = _symboles(spec)
    r = _Redaction(s)
    ecrite = fiche_de(c)
    if ecrite is not None:
        _lire(r, ecrite, c.__name__, spec)
        return r
    f, g, h = spec.equations(s)
    b = r.bloc("Equations d'etat", "dx/dt = f(x, z, u)")
    for n, e in zip(spec.states, f):
        r.etat(b, n, e)
    if spec.algebs:
        b = r.bloc("Equations algebriques", "0 = g(x, z, u)")
        for n, e in zip(spec.algebs, g):
            b.lignes.append(Ligne("residu", n, sp.sympify(e)))
    b = r.bloc("Sorties", "y = h(x, z, u)")
    for n, e in zip(spec.outputs, h):
        r.sortie(b, n, e)
    return r


def _deplier(e: sp.Expr, defs: dict) -> sp.Expr:
    for _ in range(len(defs) + 1):
        if not (e.free_symbols & defs.keys()):
            return e
        e = e.xreplace(defs)
    return e


def verifier(nom_ou_classe) -> dict[str, sp.Expr]:
    """``{equation: ecart}`` entre la fiche et le modele compile, en
    fonctionnement libre (``mode_lim = 0``, ``bloque = 0``). Une fiche
    exacte rend des ecarts tous nuls."""
    c = _base(_classe(nom_ou_classe))
    spec = c.spec()
    s = _symboles(spec)
    f, g, h = spec.equations(s)
    libre = {
        getattr(s, n): 0
        for n in ("mode_lim", "mode_vsat", "bloque", "kRv")
        if hasattr(s, n)
    }
    if fiche_de(c) is None:
        return {}
    r = _rediger(c)
    modele = {("etat", n): e for n, e in zip(spec.states, f)}
    modele |= {("sortie", n): e for n, e in zip(spec.outputs, h)}
    algs = dict(zip(spec.algebs, g))
    ecarts: dict[str, sp.Expr] = {}
    vus = set()
    for b in r.blocs:
        for li in b.lignes:
            if li.genre == "def":
                continue
            fiche_e = _deplier(li.expr, r.defs)
            if li.genre == "alg":
                # le residu du modele s'annule quand z vaut sa definition
                ref = sp.sympify(algs[li.nom]).xreplace({getattr(s, li.nom): fiche_e})
                d = ref.xreplace(libre)
            else:
                vus.add((li.genre, li.nom))
                d = sp.sympify(modele[(li.genre, li.nom)]).xreplace(libre) - fiche_e
            d = sp.simplify(sp.expand(d))
            ecarts[f"{li.genre}:{li.nom}"] = d
    for n in spec.states:
        if ("etat", n) not in vus:
            ecarts[f"etat:{n}"] = sp.nan  # un etat que la fiche oublie
    return ecarts


# ------------------------------------------------------------------- rendus
def _aplatir(e):
    """Les sommes imbriquees ``((a + b) - c)`` d'une expression non evaluee,
    remises a plat ``a + b - c``, sans changer l'ordre des termes."""
    if not getattr(e, "args", ()) or isinstance(e, sp.Symbol):
        return e
    args = [_aplatir(a) for a in e.args]
    if isinstance(e, sp.Add):
        plats = []
        for a in args:
            plats.extend(a.args if isinstance(a, sp.Add) else (a,))
        return sp.Add(*plats, evaluate=False)
    if isinstance(e, sp.Derivative) or isinstance(e, sp.Function) and not args:
        return e
    try:
        return e.func(*args, evaluate=False)
    except TypeError:
        return e.func(*args)


def _affiche(e: sp.Expr, ecrite: bool = True) -> sp.Expr:
    rempl = {}
    for x in e.free_symbols:
        nom = x.name
        rempl[x] = symbole_affiche(nom[1:] if nom.startswith("§") else nom)
    if not ecrite:
        return e.xreplace(rempl)
    with sp.evaluate(False):
        return _aplatir(e.xreplace(rempl))


def _gauche(li: Ligne) -> sp.Expr:
    x = symbole_affiche(li.nom)
    if li.genre == "etat":
        return sp.Derivative(sp.Function(x.name)(sp.Symbol("t")), sp.Symbol("t"))
    return x


def _mathml(gauche, droite, residu: bool = False) -> str:
    g = "<mn>0</mn>" if residu else _mathml_gauche(gauche)
    d = sp.mathml(droite, printer="presentation", order="none")
    return f'<math display="block"><mrow>{g}<mo>=</mo>{d}</mrow></math>'


def _mathml_gauche(x) -> str:
    if isinstance(x, sp.Derivative):
        nom = sp.mathml(sp.Symbol(x.expr.func.__name__), printer="presentation")
        return f"<mfrac><mrow><mi>d</mi>{nom}</mrow><mrow><mi>d</mi><mi>t</mi></mrow></mfrac>"
    return sp.mathml(x, printer="presentation")


def _latex_gauche(x) -> str:
    if isinstance(x, sp.Derivative):
        return rf"\frac{{d\,{sp.latex(sp.Symbol(x.expr.func.__name__))}}}{{dt}}"
    return sp.latex(x)


def fiche(nom_ou_classe) -> dict:
    """La fiche d'un modele : blocs ordonnes d'equations (MathML, LaTeX,
    texte), le schema a dessiner et la legende de ses symboles."""
    c = _base(_classe(nom_ou_classe))
    spec = c.spec()
    # L'affichage garde l'ordre REDIGE des termes (i* - i, et non -i + i*) :
    # les expressions sont construites sans evaluation. La verification, elle,
    # travaille sur la forme evaluee (:func:`verifier`).
    ecrite = fiche_de(c)
    with sp.evaluate(False) if ecrite else contextlib.nullcontext():
        r = _rediger(c)
    blocs = []
    noms: set[str] = set()
    for b in r.blocs:
        lignes = []
        for li in b.lignes:
            droite = _affiche(li.expr, ecrite)
            gauche = _gauche(li)
            residu = li.genre == "residu"
            lignes.append(
                {
                    "genre": li.genre,
                    "nom": li.nom,
                    "mathml": _mathml(gauche, droite, residu),
                    "latex": ("0" if residu else _latex_gauche(gauche))
                    + " = "
                    + sp.latex(droite, order="none"),
                    "texte": sp.sstr(li.expr).replace("§", ""),
                }
            )
            noms.add(li.nom)
            noms |= {x.name.lstrip("§") for x in li.expr.free_symbols}
        blocs.append({"titre": b.titre, "texte": b.texte, "lignes": lignes})
    legende = [
        {
            "nom": n,
            "mathml": mathml_symbole(n),
            "description": DESCRIPTIONS.get(n, ""),
            "genre": (
                "etat"
                if n in spec.states
                else "parametre"
                if n in spec.params
                else "entree"
                if n in spec.inputs
                else "algebrique"
                if n in spec.algebs
                else "sortie"
                if n in spec.outputs
                else "signal"
            ),
        }
        for n in sorted(noms)
    ]
    doc = inspect.getdoc(c) or ""
    resume = doc.split("\n\n", 1)[0].replace("\n", " ")
    resume = re.sub(r":\w+:`~?([^`]+)`", lambda m: m.group(1).split(".")[-1], resume)
    return {
        "classe": c.__name__,
        "resume": resume.replace("``", ""),
        "ecrite": ecrite is not None,
        "hypotheses": ecrite.get("hypotheses", LIBRE) if ecrite else "",
        "schema": ecrite.get("schema") if ecrite else None,
        "etats": list(spec.states),
        "blocs": blocs,
        "legende": legende,
    }
