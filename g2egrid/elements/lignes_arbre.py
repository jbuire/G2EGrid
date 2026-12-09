"""Lignes d'arbre MULTI-MASSES des turbo-alternateurs et des groupes
hydrauliques : la structure de donnees, les lignes nommees et la classe d'une
machine a ligne d'arbre.

LES EQUATIONS SONT DANS ``g2egrid/equipements/TurboAlternateur.json`` : une
masse et un troncon types (un GABARIT), que :func:`classe_multi_masses` deplie
pour chaque topologie de ligne -- autant de masses et de troncons que la ligne
en a --, par dessus celles de ``SynchronousMachine.json`` (17 etats, regulateur
de vitesse et AVR compris). Le modele est celui a masses concentrees des
etudes de resonance sous-synchrone (IEEE First Benchmark Model, 1977) et des
papiers sur la fatigue des lignes d'arbres (Hossain et al., arXiv 2605.01173,
eq. 1 ; Chatterjee et al., arXiv 2607.14412) ::

    dd_i/dt          = wb.(Dw_i - Dw_(i+1))                       torsion du troncon i
    C_i              = K_i.d_i + Dm_i.(Dw_i - Dw_(i+1))           couple transmis de i a i+1
    2.H_r.dDw_r/dt   = Cm_r + C_(r-1) - C_r - D_r.Dw_r - [Ce si r = alternateur]

``d_i`` en radians ELECTRIQUES, ``K`` en pu de couple par radian electrique,
``H`` en s, tout en base de la machine (``Sn``). La masse de l'alternateur porte
l'inertie ``H`` et l'amortissement ``KD`` de la machine ; le couple moteur
``Pm`` se repartit entre les etages selon les fractions ``F_r`` (somme 1),
``Cm_r = F_r.Pm/(w_ref + kCm.Dw_r)``. Les couples de troncon ``C_<troncon>``
sont des sorties de service : les grandeurs de la fatigue
(:mod:`g2egrid.fatigue`).

LES LIGNES NOMMEES sont dans ``g2egrid/equipements/lignes_arbre.json`` :
:data:`ARBRE_FBM` (IEEE First Benchmark Model, 892,4 MVA, 3600 tr/min, six
masses), :data:`ARBRE_NUCLEAIRE_EPRI` (groupe nucleaire de 1500 MVA du rapport
EPRI 1013460, neuf masses) et :data:`ARBRE_AM600` (projet AM600, trois
masses) ; :data:`LIGNES_ARBRE` les nomme pour les tables
(``SM_PARAMS["arbre"]``, :mod:`g2egrid.reseau.tables`). :func:`ligne_deux_masses`
et :func:`ligne_depuis_physique` construisent une ligne a partir de grandeurs
physiques, :func:`ligne_a_l_echelle` la ramene a l'inertie d'une autre machine
(memes frequences de torsion) -- une hypothese de travail, dite comme telle la
ou elle est employee.
"""

from __future__ import annotations

import itertools
import json
from dataclasses import dataclass

import numpy as np

from g2egrid.elements import chargeur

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
]


@dataclass(frozen=True)
class LigneArbre:
    """Une ligne d'arbre a masses concentrees, en pu de la machine.

    ``masses`` : noms dans l'ordre de la ligne ; ``generateur`` : nom de la masse
    de l'alternateur (son inertie est le ``H`` de la machine, son amortissement
    son ``KD``). ``H``, ``D`` (amortissement propre), ``F`` (fraction du couple
    moteur) : un par masse, celles de l'alternateur ignorees. ``K``, ``Dm``
    (raideur et amortissement mutuel) : un par troncon.
    """

    masses: tuple[str, ...]
    generateur: str
    H: tuple[float, ...]
    K: tuple[float, ...]
    D: tuple[float, ...]
    Dm: tuple[float, ...]
    F: tuple[float, ...]
    nom: str = ""
    #: les troncons qui sont des ARBRES PHYSIQUES (accouplements entre rotors),
    #: quand le modele decoupe un rotor en plusieurs masses : c'est sur eux que
    #: se juge la fatigue. Vide : tous les troncons.
    accouplements: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        n = len(self.masses)
        if self.generateur not in self.masses:
            raise ValueError("la masse de l'alternateur doit etre dans la ligne")
        if not (len(self.H) == len(self.D) == len(self.F) == n):
            raise ValueError("H, D, F : une valeur par masse")
        if not (len(self.K) == len(self.Dm) == n - 1):
            raise ValueError("K, Dm : une valeur par troncon")
        if min(self.K) <= 0.0:
            raise ValueError("raideurs > 0")
        g = self.masses.index(self.generateur)
        if abs(sum(f for i, f in enumerate(self.F) if i != g) - 1.0) > 1e-9:
            raise ValueError("les fractions du couple moteur doivent faire 1")
        inconnus = set(self.accouplements) - set(self.troncons)
        if inconnus:
            raise ValueError(f"accouplements inconnus : {sorted(inconnus)}")

    @property
    def arbres(self) -> tuple[str, ...]:
        """Les troncons a juger en fatigue : :attr:`accouplements`, ou tous."""
        return self.accouplements or self.troncons

    @property
    def H_total(self) -> float:
        """L'inertie de toute la ligne [s], alternateur compris."""
        return float(sum(self.H))

    @property
    def troncons(self) -> tuple[str, ...]:
        return tuple(f"{a}_{b}" for a, b in zip(self.masses[:-1], self.masses[1:]))

    def frequences_libres(self, wb: float, H_gen: float | None = None) -> np.ndarray:
        """Frequences de torsion [Hz] de la ligne seule, alternateur libre (sans
        raideur electrique), amortissement ignore. Le mode rigide (0 Hz) est rendu."""
        n = len(self.masses)
        H = np.array(self.H, dtype=float)
        if H_gen is not None:
            H[self.masses.index(self.generateur)] = H_gen
        Km = np.zeros((n, n))
        for i, k in enumerate(self.K):
            Km[i, i] += k
            Km[i + 1, i + 1] += k
            Km[i, i + 1] -= k
            Km[i + 1, i] -= k
        w2 = np.linalg.eigvals(np.diag(wb / (2.0 * H)) @ Km).real
        return np.sort(np.sqrt(np.abs(w2))) / (2.0 * np.pi)

    def modele_mecanique(
        self, wb: float, H_gen: float | None = None, D_gen: float = 0.0
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Le modele d'etat LINEAIRE de la ligne seule, ``(A, B, C)`` :
        entree le couple electrique ``Ce`` [pu] applique a l'alternateur (couple
        moteur fige), sorties les couples des troncons [pu], etats
        ``(Dw_1..Dw_n, d_1..d_(n-1))``. C'est la fonction ``H_plant`` du PNNL
        (arXiv 2607.14412, eq. 4 : couple d'arbre sur couple electrique) ; avec le
        reseau, la machine ajoute la raideur et l'amortissement electriques
        (``Network.build_state_space`` les contient)."""
        n = len(self.masses)
        g = self.masses.index(self.generateur)
        H = np.array(self.H, dtype=float)
        D = np.array(self.D, dtype=float)
        if H_gen is not None:
            H[g] = H_gen
        D[g] = D_gen
        K = np.array(self.K, dtype=float)
        Dm = np.array(self.Dm, dtype=float)
        m = n - 1
        # couples de troncon : C = K.d + Dm.(Dw_i - Dw_(i+1))
        Cw = np.zeros((m, n))
        for i in range(m):
            Cw[i, i], Cw[i, i + 1] = Dm[i], -Dm[i]
        Cd = np.diag(K)
        # accelerations : 2H.dDw_r/dt = C_(r-1) - C_r - D_r.Dw_r - Ce.[r = g]
        T = np.zeros((n, m))  # couple de troncon recu par chaque masse
        for i in range(m):
            T[i, i], T[i + 1, i] = -1.0, 1.0
        Minv = np.diag(1.0 / (2.0 * H))
        A = np.zeros((n + m, n + m))
        A[:n, :n] = Minv @ (T @ Cw - np.diag(D))
        A[:n, n:] = Minv @ T @ Cd
        for i in range(m):
            A[n + i, i], A[n + i, i + 1] = wb, -wb
        B = np.zeros((n + m, 1))
        B[g, 0] = -1.0 / (2.0 * H[g])
        C = np.hstack([Cw, Cd])
        return A, B, C


def _donnees() -> dict:
    return json.loads(
        (chargeur.dossier() / "lignes_arbre.json").read_text(encoding="utf-8")
    )


_DONNEES = _donnees()
#: Amortissement mecanique par defaut : PROPORTIONNEL A L'INERTIE (amortissement
#: de Rayleigh en masse), ``D_r = 4.H_r/tau``. Chaque mode de torsion a rotor
#: libre decroit alors en ``exp(-t/tau)`` ; ``tau = 10 s`` est au milieu de la
#: plage de 4 a 30 s que donne Kundur pour les modes de torsion
#: (``lignes_arbre.json``, ``tau_torsion``).
TAU_TORSION = float(_DONNEES["tau_torsion"])


def ligne_deux_masses(
    J_turbine: float,
    J_generateur: float,
    K: float,
    D_turbine: float,
    Sn_VA: float,
    vitesse_tr_min: float,
    f0: float = 50.0,
    nom: str = "",
) -> tuple[LigneArbre, float]:
    """Une ligne turbine - alternateur a partir de grandeurs PHYSIQUES.

    ``J`` en kg.m2, ``K`` en N.m/rad (mecanique), ``D_turbine`` en N.m.s/rad
    (amortissement visqueux de l'eau sur la roue). Conversion en pu de la machine
    (``Sn``, vitesse ``w_m``, ``p = 60 f0 / vitesse`` paires de poles) ::

        H = J.w_m^2/(2.Sn)     K_pu = K/(p.C_base)     D_pu = D.w_m/C_base

    avec ``C_base = Sn/w_m`` ; le ``1/p`` de ``K_pu`` vient de l'angle en radians
    ELECTRIQUES du modele (``theta_m = theta_e/p``). Rend ``(ligne, H_generateur)``,
    a passer comme ``H`` de la machine."""
    wm = 2.0 * np.pi * vitesse_tr_min / 60.0
    p = 60.0 * f0 / vitesse_tr_min
    cb = Sn_VA / wm
    Ht = J_turbine * wm**2 / (2.0 * Sn_VA)
    Hg = J_generateur * wm**2 / (2.0 * Sn_VA)
    ligne = LigneArbre(
        masses=("TURB", "GEN"),
        generateur="GEN",
        H=(Ht, Hg),
        K=(K / (p * cb),),
        D=(D_turbine * wm / cb, 0.0),
        Dm=(0.0,),
        F=(1.0, 0.0),
        nom=nom,
    )
    return ligne, Hg


def ligne_depuis_physique(
    masses: tuple[str, ...],
    generateur: str,
    J: tuple[float, ...],
    K: tuple[float, ...],
    F: tuple[float, ...],
    Sn_VA: float,
    vitesse_tr_min: float,
    f0: float = 50.0,
    tau: float = TAU_TORSION,
    nom: str = "",
    accouplements: tuple[str, ...] = (),
) -> LigneArbre:
    """Une ligne a ``n`` masses a partir de grandeurs PHYSIQUES : ``J`` [kg.m2]
    par masse, ``K`` [N.m/rad mecanique] par troncon, ``F`` la fraction du
    couple moteur de chaque masse (0 pour l'alternateur).

    Memes conversions que :func:`ligne_deux_masses` ::

        H = J.w_m^2/(2.Sn)      K_pu = K/(p.C_base),  C_base = Sn/w_m

    L'amortissement, que les donnees publiees ne donnent pas, est celui de
    :data:`TAU_TORSION` (proportionnel a l'inertie, ``D = 4.H/tau``)."""
    wm = 2.0 * np.pi * vitesse_tr_min / 60.0
    p = 60.0 * f0 / vitesse_tr_min
    cb = Sn_VA / wm
    H = tuple(float(j) * wm**2 / (2.0 * Sn_VA) for j in J)
    return LigneArbre(
        masses=tuple(masses),
        generateur=generateur,
        H=H,
        K=tuple(float(k) / (p * cb) for k in K),
        D=tuple(4.0 * h / tau for h in H),
        Dm=(0.0,) * (len(masses) - 1),
        F=tuple(F),
        nom=nom,
        accouplements=tuple(accouplements),
    )


def ligne_a_l_echelle(
    ligne: LigneArbre,
    H_total: float,
    rapport_f0: float = 1.0,
    nom: str | None = None,
) -> LigneArbre:
    """La ligne ``ligne`` ramenee a l'inertie totale ``H_total`` [s] d'une
    autre machine, SANS CHANGER ses frequences de torsion ni ses deformees.

    Toutes les inerties sont multipliees par ``k = H_total / ligne.H_total`` ;
    les raideurs et les amortissements le sont aussi, de sorte que chaque
    pulsation ``w^2 ~ wb.K/(2.H)`` est conservee. ``rapport_f0 = f0 d'origine /
    f0 de la machine cible`` (1,2 pour porter une ligne a 60 Hz sur un reseau a
    50 Hz) corrige les raideurs du changement de ``wb``, pour garder les
    frequences en hertz.

    C'EST UNE HYPOTHESE DE TRAVAIL, pas une donnee : elle suppose que la machine
    cible a la meme repartition d'inertie et de raideur que la machine d'origine.
    Elle sert quand on ne connait d'une machine que son ``H`` total."""
    if H_total <= 0.0 or rapport_f0 <= 0.0:
        raise ValueError("H_total et rapport_f0 > 0")
    k = H_total / ligne.H_total
    return LigneArbre(
        masses=ligne.masses,
        generateur=ligne.generateur,
        H=tuple(h * k for h in ligne.H),
        K=tuple(x * k * rapport_f0 for x in ligne.K),
        D=tuple(d * k for d in ligne.D),
        Dm=tuple(d * k for d in ligne.Dm),
        F=ligne.F,
        nom=ligne.nom if nom is None else nom,
        accouplements=ligne.accouplements,
    )


def _ligne_nommee(d: dict) -> LigneArbre:
    """Une ligne de ``lignes_arbre.json``, en pu ou en grandeurs physiques."""
    if d.get("unites") == "pu":
        H = tuple(float(h) for h in d["H"])
        n = len(H)
        D = (
            tuple(float(x) for x in d["D"])
            if "D" in d
            else tuple(4.0 * h / TAU_TORSION for h in H)
        )
        return LigneArbre(
            masses=tuple(d["masses"]),
            generateur=d["generateur"],
            H=H,
            K=tuple(float(k) for k in d["K"]),
            D=D,
            Dm=tuple(float(x) for x in d.get("Dm") or (0.0,) * (n - 1)),
            F=tuple(float(f) for f in d["F"]),
            nom=d.get("nom", ""),
            accouplements=tuple(d.get("accouplements") or ()),
        )
    return ligne_depuis_physique(
        masses=tuple(d["masses"]),
        generateur=d["generateur"],
        J=tuple(d["J"]),
        K=tuple(d["K"]),
        F=tuple(d["F"]),
        Sn_VA=float(d["Sn_VA"]),
        vitesse_tr_min=float(d["vitesse_tr_min"]),
        f0=float(d["f0"]),
        nom=d.get("nom", ""),
        accouplements=tuple(d.get("accouplements") or ()),
    )


#: Les lignes d'arbre NOMMEES, pour les tables et le catalogue
#: (``SM_PARAMS["arbre"]``) : nom -> (ligne, frequence du reseau d'origine).
LIGNES_ARBRE: dict[str, tuple[LigneArbre, float]] = {
    cle: (_ligne_nommee(d), float(d["f0"])) for cle, d in _DONNEES["lignes"].items()
}
ARBRE_FBM = LIGNES_ARBRE["fbm"][0]
ARBRE_NUCLEAIRE_EPRI = LIGNES_ARBRE["nucleaire_epri"][0]
ARBRE_AM600 = LIGNES_ARBRE["am600"][0]


# ======================================================== classe de la machine
_CLASSES: dict[tuple, type] = {}


def _remplir(texte, valeurs: dict[str, str]):
    """Le gabarit ``texte`` (un texte, ou un objet de textes), ses champs
    ``{m}``, ``{t}``, ``{dw}``... remplaces."""
    if isinstance(texte, dict):
        return {k: _remplir(v, valeurs) for k, v in texte.items()}
    if not isinstance(texte, str):
        return texte
    for k, v in valeurs.items():
        texte = texte.replace("{" + k + "}", v)
    return texte


def _modele_deplie(masses: tuple[str, ...], gen: str) -> dict:
    """Le modele de la machine a cette ligne d'arbre : celui de
    ``SynchronousMachine.json``, et le gabarit de ``TurboAlternateur.json``
    deplie masse par masse et troncon par troncon."""
    import copy

    sm = copy.deepcopy(chargeur.json_classe("SynchronousMachine"))
    gab = chargeur.json_classe("TurboAlternateur")
    la = gab["ligne_arbre"]
    g = masses.index(gen)
    autres = [m for m in masses if m != gen]
    troncons = tuple(f"{a}_{b}" for a, b in itertools.pairwise(masses))

    def dw(i: int) -> str:
        return "Dwr" if i == g else f"Dw_{masses[i]}"

    def couple(i: int) -> str:
        amont = f"C_{troncons[i - 1]}" if i > 0 else "0"
        aval = f"C_{troncons[i]}" if i < len(troncons) else "0"
        return _remplir(la["couple"], {"amont": amont, "aval": aval})

    params = list(sm["parametres_modele"]) + list(la["parametres_modele"])
    defs = list(sm["definitions"])
    etats = []
    sorties = list(sm["sorties"])
    init = list(sm["initialisation"]) + [{"nom": "cumul", "expr": "0.0"}]
    desc = dict(sm.get("descriptions") or {})
    gab_desc = gab.get("descriptions") or {}
    desc["kCm"] = gab_desc["kCm"]
    for m in autres:
        params += [_remplir(p, {"m": m}) for p in la["masse"]["parametres"]]
    for t in troncons:
        params += [_remplir(p, {"t": t}) for p in la["troncon"]["parametres"]]
    for i, t in enumerate(troncons):
        v = {"t": t, "dw": dw(i), "dw_aval": dw(i + 1)}
        defs += [_remplir(d, v) for d in la["troncon"]["definitions"]]
        sorties.append(_remplir(la["troncon"]["sortie"], v))
    for i, m in enumerate(masses):
        if i == g:
            continue
        v = {"m": m, "dw": dw(i), "couple": couple(i)}
        defs += [_remplir(d, v) for d in la["masse"]["definitions"]]
    for e in sm["etats"]:
        if e["nom"] == "Dwr":
            e = dict(
                e, derivee=_remplir(la["alternateur"]["derivee"], {"couple": couple(g)})
            )
        etats.append(e)
    for i, m in enumerate(masses):
        if i != g:
            v = {"m": m, "dw": dw(i), "couple": couple(i)}
            etats.append(_remplir(la["masse"]["etat"], v))
    for i, t in enumerate(troncons):
        etats.append(
            _remplir(la["troncon"]["etat"], {"t": t, "dw": dw(i), "dw_aval": dw(i + 1)})
        )
    for i, t in enumerate(troncons):
        m = masses[i]
        apport = (
            la["troncon"]["apport_alternateur"]
            if i == g
            else _remplir(la["troncon"]["apport_masse"], {"m": m})
        )
        v = {"t": t, "m": m, "apport": apport}
        init += [_remplir(x, v) for x in la["troncon"]["initialisation"]]
    for m in autres:
        init += [_remplir(x, {"m": m}) for x in la["masse"]["initialisation"]]
    for cle, d in gab_desc.items():
        if "{m}" in cle:
            for m in autres:
                desc[_remplir(cle, {"m": m})] = _remplir(d, {"m": m})
        elif "{t}" in cle:
            for t in troncons:
                desc[_remplir(cle, {"t": t})] = _remplir(d, {"t": t})
    nom = "MultiMasses_" + "_".join(masses)
    sm.update(
        nom=nom,
        titre=f"{gab['titre']} ({', '.join(masses)})",
        description=f"Machine synchrone a ligne d'arbre {', '.join(masses)}.",
        parametres_modele=params,
        reglages=list(sm.get("reglages") or []) + list(la.get("reglages") or []),
        definitions=defs,
        etats=etats,
        sorties=sorties,
        initialisation=init,
        descriptions=desc,
    )
    sm["classe"] = dict(
        sm["classe"],
        catalogue=False,
        attributs_classe={"model_name": nom, "troncons": troncons},
    )
    return sm


def classe_multi_masses(ligne: LigneArbre) -> type:
    """La classe d'element (mise en cache) d'une machine a cette TOPOLOGIE de
    ligne d'arbre : memes masses, meme alternateur. Les valeurs numeriques
    (H, K, D...) sont des parametres de l'instance, qui partent de celles de
    la ligne (``ligne_`` a la construction, ou celle qui a cree la classe)."""
    cle = (ligne.masses, ligne.generateur)
    if cle in _CLASSES:
        return _CLASSES[cle]
    masses, gen = ligne.masses, ligne.generateur
    g = masses.index(gen)
    spec = _modele_deplie(masses, gen)
    base = chargeur.classe_depuis_json("SynchronousMachine")
    cls = chargeur.classe_depuis_spec(spec["nom"], spec, base)
    init_json = cls.__init__

    def __init__(self, name, bus, Sn, Sb, wb, ligne_=None, **params):
        lg = ligne if ligne_ is None else ligne_
        if (lg.masses, lg.generateur) != cle:
            raise ValueError(f"{name}: ligne d'arbre d'une autre topologie")
        for i, m in enumerate(lg.masses):
            if m == gen:
                continue
            params.setdefault(f"H_{m}", lg.H[i])
            params.setdefault(f"D_{m}", lg.D[i])
            params.setdefault(f"F_{m}", lg.F[i])
        for i, t in enumerate(lg.troncons):
            params.setdefault(f"K_{t}", lg.K[i])
            params.setdefault(f"Dm_{t}", lg.Dm[i])
        params.setdefault("kCm", 0.0)
        params.setdefault("H", lg.H[g])
        # l'amortissement mecanique est porte par la ligne (D, Dm) : pas de KD
        # global sur l'alternateur, qui amortirait aussi les modes de torsion
        params.setdefault("KD", lg.D[g])
        init_json(self, name, bus, Sn=Sn, Sb=Sb, wb=wb, **params)
        self.ligne = lg

    cls.__init__ = __init__
    _CLASSES[cle] = cls
    return cls


def turbo_alternateur(
    name: str,
    bus: int,
    Sn: float,
    Sb: float,
    wb: float,
    ligne: LigneArbre = ARBRE_FBM,
    **params,
):
    """Une machine synchrone a ligne d'arbre ``ligne`` (FBM par defaut).

    Les parametres electriques et de regulation sont ceux de
    ``SynchronousMachine`` (``SM_DEFAULT``), surchargeables ; ``H`` de
    l'alternateur et les valeurs de la ligne viennent de ``ligne``."""
    return classe_multi_masses(ligne)(name, bus, Sn, Sb, wb, ligne_=ligne, **params)


def turbo_alternateur_nomme(
    name: str,
    bus: int,
    Sn: float,
    Sb: float,
    wb: float,
    arbre: str,
    **params,
):
    """Une machine a la ligne d'arbre NOMMEE ``arbre`` (cle de
    :data:`LIGNES_ARBRE`), mise a l'echelle de SON inertie.

    C'est la porte des tables et du catalogue (``SM_PARAMS["arbre"]`` ou
    ``PARAMS_PAR_BUS[bus]["arbre"]``). Le ``H`` de la machine y garde son sens
    de fiche constructeur -- l'inertie de TOUTE la ligne, turbines comprises -- et
    la ligne nommee le repartit entre ses masses par :func:`ligne_a_l_echelle`,
    frequences de torsion conservees en hertz."""
    cle = str(arbre).lower()
    if cle not in LIGNES_ARBRE:
        raise ValueError(
            f"{name}: ligne d'arbre {arbre!r} inconnue ; {', '.join(LIGNES_ARBRE)}"
        )
    ligne, f0_origine = LIGNES_ARBRE[cle]
    H_defaut = chargeur.parametres_par_defaut("SynchronousMachine")["H"]
    H_total = float(params.pop("H", H_defaut))
    f0 = wb / (2.0 * np.pi)
    lg = ligne_a_l_echelle(ligne, H_total, rapport_f0=f0_origine / f0)
    return turbo_alternateur(name, bus, Sn, Sb, wb, ligne=lg, **params)
