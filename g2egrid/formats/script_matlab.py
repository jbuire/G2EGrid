"""Le SCRIPT G2Elin V2 (MATLAB) d'un reseau : l'onglet Code de l'atelier.

Le pendant MATLAB du script Python (``g2egrid_api.analyse.code_python``) : ce
qu'on a dessine et regle dans l'atelier, repris par un script G2Elin V2 qui
suit le gabarit des scripts de ``matlab/G2Elin_V2/reseaux_test``
(``wscc/WSCC_script.m``) :

* Section I -- les parametres de l'etude (analyse petit-signal, tableau et
  trace des valeurs propres, reponse indicielle) ;
* Section II -- la description du reseau, en unites SI : ``Parameters``, les
  treize tables de ``buildFromMatrices`` et ses tables optionnelles (shunts,
  charges speciales, reseau continu :
  :func:`g2egrid.formats.export.donnees_matlab`, le rendu du fichier reseau) ;
* Section III -- la construction, les reglages des equipements, le load flow ;
* Section IV -- l'analyse petit-signal, telle que le gabarit l'ecrit.

LES REGLAGES. G2Elin V2 regle un equipement en modifiant l'objet apres sa
construction (``reseaux_test/README.md``, « Changer les parametres des
equipements »). Le script ecrit donc, pour chaque machine et chaque
convertisseur, les parametres dont la valeur EFFECTIVE (celle de l'element
assemble par g2egrid) differe de la valeur par defaut de sa classe : les
reglages de famille, de bus et propres a l'element se retrouvent ainsi en
valeurs, gains de boucle compris (les classes MATLAB les recalculent a la
construction ; on les ecrit apres les autres). Ce qui n'a pas d'equivalent
-- un parametre de branche ou de charge, une loi de commande, une dynamique
supprimee -- est dit en commentaire et dans les avertissements, comme pour le
fichier reseau.

LE CONTINU. Les stations (``GFL2DC``, ``GFM3DC``, ``GFM4DC``) se reglent comme
les autres convertisseurs, a deux exceptions pres. Leur ``Cdc_pu`` est celui du
CONVERTISSEUR (G2Elin V2 le verse lui-meme a son noeud continu, quand g2egrid
donne au ``GFL2DC`` celui du noeud). Et le ``Kpdc`` d'un GFL se recale au point
de fonctionnement sur ``tau_VL``, des deux cotes : le script ecrit donc
``tau_VL`` quand il differe du defaut, ou ``tau_VL = []`` puis ``Kpdc`` et
``Kidc`` quand g2egrid les impose. Comme le fichier reseau, un reseau dont la
partie continue a ce que G2Elin V2 ne porte pas (``Vtheta``, statismes, MMC)
est refuse.
"""

from __future__ import annotations

import math

from g2egrid.elements import GFL2_DEFAULT
from g2egrid.formats.export import (
    _nom_fonction,
    _nombre,
    _refuser_continu,
    appel_construction,
    donnees_matlab,
)
from g2egrid.reseau.noms import noms_element
from g2egrid.reseau.tables import CDC_DEFAUT, PARAMS_RESEAU, Tables, assembler

__all__ = ["CLASSES_MATLAB", "script_matlab"]

#: classe g2egrid -> classe G2Elin V2 (les tables qui portent des equipements
#: reglables)
CLASSES_MATLAB = {
    "SynchronousMachine": "SM",
    "SynchronousMachineTR": "SMTR",
    "GFM1": "GFM1",
    "GFM2": "GFM2",
    "GFM3": "GFM3",
    "GFM4": "GFM4",
    "GFL1": "GFL1",
    "GFL2": "GFL2",
    # les stations du reseau continu (core/continu de G2Elin V2)
    "GFM3DC": "GFM3DC",
    "GFM4DC": "GFM4DC",
    "GFL2DC": "GFL2DC",
}

#: les stations, et la table de leur ligne : leur Cdc_pu PROPRE fait, avec les
#: cables et les condensateurs, la capacite de leur noeud continu
_STATIONS = {"GFL2DC": "T_GFL2s", "GFM3DC": "T_GFM3s", "GFM4DC": "T_GFM4s"}
#: les GFL dont Kpdc se recale au point de fonctionnement sur tau_VL, dans
#: g2egrid comme dans G2Elin V2 (GFL2.computeEquilibrium, GFL2DC.equilibre)
_KPDC_RECALE = ("GFL2", "GFL2DC")

#: la propriete G2Elin V2 d'un parametre de machine synchrone
_MACHINE = {
    **{
        k: f"Electrical.{k}"
        for k in (
            "Ra", "Ll", "Lad", "Laq", "Lfd", "L1d", "L1q", "L2q",
            "Rfd", "R1d", "R1q", "R2q", "Rg",
        )
    },
    "H": "Mechanical.H",
    "KD": "Mechanical.K_D",
    "mp": "Governor.mp",
    "Tg": "Governor.Tg",
    **{k: f"AVR.{k}" for k in ("Tr", "Ka", "Ta", "Ke", "Te", "Kfd", "Tfd")},
    **{k: f"PSS.{k}" for k in ("K_PSS", "T_LP", "T_HP", "T1n", "T1d", "T2n", "T2d")},
}  # fmt: skip
#: les gains de boucle d'un convertisseur : ecrits APRES les autres
#: parametres (le constructeur MATLAB les deduit du filtre et des temps de
#: reponse ; on ecrit ceux de g2egrid, qui suivent les memes regles)
_GAINS = (
    "KpVL", "KiVL", "KpCL", "KiCL", "Kpp", "Kip", "Kpq", "Kiq",
    "Kppll", "Kipll", "Kpdc", "Kidc",
)  # fmt: skip
#: les parametres d'un convertisseur que G2Elin V2 porte sous le meme nom
_CONVERTISSEUR = (
    "R1_pu", "L1_pu", "C_pu", "R2_pu", "L2_pu", "Cdc_pu", "Gdc_pu", "Tdc",
    "mp", "nq", "wf_p", "wf_q", "wc", "wff", "Kffi", "Kffv", *_GAINS,
)  # fmt: skip
#: ce qui ne se reecrit pas : fourni par le reseau, recale au point de
#: fonctionnement, drapeau d'evenement
_HORS = frozenset(PARAMS_RESEAU) | {
    "theta_g0", "mode_e2", "mode_lim", "mode_vsat", "bloque", "mode_fuel",
}  # fmt: skip

#: Section I et IV du gabarit (matlab/G2Elin_V2/reseaux_test/wscc/WSCC_script.m)
_SECTION_IV = r"""%% ========================================================================
%  Section IV : Analyse petit-signal
%  ========================================================================
if ss_analysis
    net.propagateLoad_flow(R_Nodes);
    [Sys, EigenValues, LinearModel] = net.buildGlobalModel();
    input_names  = LinearModel.input_names.closed_loop;
    output_names = LinearModel.output_names.closed_loop;

    fprintf('\n--- Valeurs propres dominantes ---\n');
    [~, idx] = sort(real(EigenValues), 'descend');
    for i = 1:min(10, numel(EigenValues))
        ev = EigenValues(idx(i)); fhz = abs(imag(ev))/(2*pi);
        if abs(ev) > 1e-10, zeta = -real(ev)/abs(ev); else, zeta = 1; end
        fprintf('   l%-2d = %+10.3f %+10.3fj  (f=%6.2f Hz, zeta=%5.1f%%)\n', ...
            i, real(ev), imag(ev), fhz, zeta*100);
    end

    n_unstable = sum(real(EigenValues) > 1e-6);
    if n_unstable == 0
        fprintf('\n[OK]  Systeme STABLE  (%d etats)\n', numel(EigenValues));
    else
        fprintf('\n[!!]  Systeme INSTABLE (%d etats, %d mode(s) instable(s))\n', ...
            numel(EigenValues), n_unstable);
    end
    if EigenVal_Table
        net.displayModalAnalysis(LinearModel.A_cl, EigenValues, LinearModel.state_names.all);
    end

    if EigenVal_Plot
        figure('Name', 'Analyse Modale', 'Position', [100 100 1200 500]);
        subplot(1, 2, 1);
        plot(real(EigenValues), imag(EigenValues)/(2*pi), 'bx', 'MarkerSize', 10, 'LineWidth', 2);
        hold on; xline(0, 'r--', 'LineWidth', 1.5);
        xlabel('Re(\lambda) [1/s]'); ylabel('Frequence [Hz]'); title('Lieu des poles'); grid on;
        subplot(1, 2, 2);
        zetas = arrayfun(@(ev) -real(ev)/max(abs(ev), 1e-10)*100, EigenValues);
        histogram(zetas, 20); xlabel('Amortissement (%)'); ylabel('Nombre de modes');
        title('Distribution des amortissements'); xline(5, 'g--', '5%'); grid on;
    end

    if step_resp
        y0_cl  = LinearModel.y0_cl;
        idx_in = find(contains(input_names, step_input), 1);
        if isempty(idx_in)
            error('Entree "%s" introuvable. Disponibles:\n%s', step_input, strjoin(input_names, '\n'));
        end
        if ischar(step_outputs) || isstring(step_outputs), step_outputs = cellstr(step_outputs); end
        n_plots = numel(step_outputs); idx_out = zeros(1, n_plots);
        for k = 1:n_plots
            tmp = find(contains(output_names, step_outputs{k}), 1);
            if isempty(tmp)
                error('Sortie "%s" introuvable. Disponibles:\n%s', step_outputs{k}, strjoin(output_names, '\n'));
            end
            idx_out(k) = tmp;
        end
        dt = 1e-4; t = (0:dt:step_Tf)';
        u_step = zeros(numel(t), numel(input_names)); u_step(:, idx_in) = StepM;
        y_delta = lsim(Sys, u_step, t);
        figure('Name', sprintf('Reponse indicielle : %s', input_names{idx_in}), ...
               'Position', [100, 100, 900, 250*n_plots]);
        for k = 1:n_plots
            subplot(n_plots, 1, k);
            if strcmp(step_display, "delta")
                plot(t, y_delta(:, idx_out(k)), 'LineWidth', 1.5);
                ylabel(sprintf('\\Delta %s', output_names{idx_out(k)}), 'Interpreter', 'none');
            else
                plot(t, y0_cl(idx_out(k)) + y_delta(:, idx_out(k)), 'b-', 'LineWidth', 1.5);
                hold on; yline(y0_cl(idx_out(k)), 'k--'); hold off;
                ylabel(output_names{idx_out(k)}, 'Interpreter', 'none');
            end
            grid on;
            if k == 1, title(sprintf('Step : %s = %.3g p.u.', input_names{idx_in}, StepM), 'Interpreter', 'none'); end
            if k == n_plots, xlabel('Temps (s)'); end
        end
    end
end
"""


def _proche(a: float, b: float) -> bool:
    return math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-12)


def _sans_reglages(t: Tables) -> Tables:
    """Les tables sans aucun reglage de parametre : les valeurs par defaut des
    classes. Les choix qui ne sont pas des parametres (modele, loi, commande,
    dynamiques) restent : ils ne se traduisent pas en valeurs."""
    garder = ("dynamiques", "modele", "loi", "arbre", "statisme_qv", "kdroop")
    return t.copie(
        SM_PARAMS={k: v for k, v in t.SM_PARAMS.items() if k in garder},
        GFM_PARAMS={k: v for k, v in t.GFM_PARAMS.items() if k in garder},
        GFL_PARAMS={k: v for k, v in t.GFL_PARAMS.items() if k in garder},
        PARAMS_PAR_BUS={
            b: {k: v for k, v in r.items() if k in garder}
            for b, r in t.PARAMS_PAR_BUS.items()
        },
        PARAMS_PAR_ELEMENT={},
        EQUATIONS_PAR_ELEMENT={},
    )


def _identites(t: Tables) -> dict[str, tuple[str, int]]:
    """Nom g2egrid d'un equipement -> ``(table, ID)`` de sa ligne : G2Elin V2
    designe un equipement par sa classe et son ID."""
    out: dict[str, tuple[str, int]] = {}
    for table in (
        "T_SMs",
        "T_GFM1s",
        "T_GFM2s",
        "T_GFM3s",
        "T_GFM4s",
        "T_GFL1s",
        "T_GFL2s",
    ):
        for i, r in enumerate(getattr(t, table)):
            for nom in noms_element(t, table, i):
                out.setdefault(nom, (table, int(r[0])))
    return out


def _reglages(t: Tables, av: list[str]) -> list[str]:
    """Les lignes de la Section III qui reglent les equipements."""
    try:
        net = assembler(t)
        defauts = {e.name: e for e in assembler(_sans_reglages(t)).all_elements}
    except Exception as err:  # noqa: BLE001 -- le script reste utile sans reglages
        av.append(f"reglages des equipements non repris : {err}")
        return ["% (reglages des equipements non repris : voir les avertissements)"]
    ids = _identites(t)
    L: list[str] = []
    for el in net.all_elements:
        classe = type(el).__name__
        de = defauts.get(el.name)
        if de is None:
            continue
        ecarts = {
            k: float(el.pdict[k])
            for k in el.params
            if k not in _HORS
            and k in de.pdict
            and not _proche(float(el.pdict[k]), float(de.pdict[k]))
        }
        tete = _tete_continu(t, el, ecarts, av)
        if not ecarts and not tete:
            continue
        cm = CLASSES_MATLAB.get(classe)
        if cm is None or el.name not in ids:
            av.append(
                f"{el.name} ({classe}) : parametre(s) {', '.join(sorted(ecarts))} "
                "sans equivalent dans G2Elin V2 (le script garde les valeurs des "
                "tables et des classes)."
            )
            L.append(
                f"% {el.name} ({classe}) : "
                + ", ".join(f"{k} = {_nombre(v)}" for k, v in sorted(ecarts.items()))
                + " -- sans equivalent G2Elin V2"
            )
            continue
        _table, ident = ids[el.name]
        machine = cm in ("SM", "SMTR")
        L.append(
            f"el = net.Elements{{cellfun(@(e) strcmp(class(e), '{cm}') "
            f"&& e.ID == {ident}, net.Elements)}};   % {el.name}"
        )
        L.extend(f"el.{k} = {v};" for k, v in tete.items())
        ordre = sorted(ecarts, key=lambda k: (k in _GAINS, list(el.params).index(k)))
        omis = []
        for k in ordre:
            if machine:
                prop = _MACHINE.get(k)
            else:
                prop = k if k in _CONVERTISSEUR else None
            if prop is None:
                omis.append(k)
                continue
            L.append(f"el.{prop} = {_nombre(ecarts[k])};")
        if omis:
            L.append(
                "% sans equivalent G2Elin V2 : "
                + ", ".join(f"{k} = {_nombre(ecarts[k])}" for k in omis)
            )
            av.append(
                f"{el.name} : parametre(s) {', '.join(omis)} sans propriete "
                f"correspondante dans {cm}.m (en commentaire dans le script)."
            )
    for b, r in t.PARAMS_PAR_BUS.items():
        if r.get("dynamiques"):
            av.append(
                f"bus {b} : dynamiques supprimees ({', '.join(sorted(r['dynamiques']))}) "
                "sans equivalent dans G2Elin V2 (le script garde le modele complet)."
            )
        if r.get("loi"):
            av.append(
                f"bus {b} : loi de commande {r['loi']!r} sans classe G2Elin V2 "
                "(le script garde le statisme)."
            )
    if not L:
        return ["% (aucun reglage : les valeurs par defaut des classes)"]
    return L


def _tete_continu(t: Tables, el, ecarts: dict, av: list[str]) -> dict[str, str]:
    """Ce qu'une station ou un GFL a Kpdc recale demande AVANT ses autres
    parametres (``propriete -> valeur MATLAB``), et ce qui sort alors de
    ``ecarts`` : voir le module. ``tau_VL`` vient en premier : G2Elin V2
    recalcule ses gains quand il change, le script les ecrit ensuite."""
    classe = type(el).__name__
    tete: dict[str, str] = {}
    if classe in _KPDC_RECALE:
        if el._auto_kpdc:
            ecarts.pop("Kpdc", None)
            kidc = ecarts.pop("Kidc", None)
            if kidc is not None and not _proche(kidc, 0.0):
                av.append(
                    f"{el.name} : Kidc = {_nombre(kidc)} avec un Kpdc recale ; "
                    "G2Elin V2 remet Kidc a 0 en recalant Kpdc."
                )
            tau = float(el.tuning["tau_VL"])
            if not _proche(tau, float(GFL2_DEFAULT["tau_VL"])):
                tete["tau_VL"] = _nombre(tau)
        else:
            tete["tau_VL"] = "[]"
            ecarts["Kpdc"] = float(el.pdict["Kpdc"])
            ecarts["Kidc"] = float(el.pdict["Kidc"])
    if classe in _STATIONS:
        # le Cdc_pu de g2egrid est, pour un GFL2DC, celui du NOEUD continu
        ecarts.pop("Cdc_pu", None)
        table = _STATIONS[classe]
        famille = t.GFL_PARAMS if table == "T_GFL2s" else t.GFM_PARAMS
        reg = dict(famille) | dict(t.PARAMS_PAR_BUS.get(int(el.buses[0]), {}))
        propre = float(reg.get("Cdc_pu", CDC_DEFAUT[table]))
        if not _proche(propre, CDC_DEFAUT[table]):
            tete["Cdc_pu"] = _nombre(propre)
    return tete


def _echelon(t: Tables) -> tuple[str, list[str]]:
    """L'entree et les sorties de la reponse indicielle du gabarit : celles du
    premier equipement reglable (``<Classe>_<ID>_<signal>`` dans G2Elin V2)."""
    for r in t.T_SMs:
        cm = "SMTR" if len(r) > 3 and r[3] not in (None, "") else "SM"
        p = f"{cm}_{int(r[0])}_"
        return p + "p_ref", [p + "P", p + "Omega", p + "V"]
    stations = {int(v[1]) for v in t.T_VSCs}
    for table in ("T_GFM1s", "T_GFM2s", "T_GFM3s", "T_GFM4s", "T_GFL1s", "T_GFL2s"):
        for r in getattr(t, table):
            station = int(r[1]) in stations and table in _STATIONS.values()
            p = f"{table[2:6]}{'DC' if station else ''}_{int(r[0])}_"
            if station and table == "T_GFL2s":
                return p + "vdc_ref", [p + "P", p + "Q", p + "vdc"]
            return p + "p_ref", [p + "P", p + "Q", p + "Vt"]
    return "p_ref", ["P"]


def script_matlab(t: Tables) -> tuple[str, list[str]]:
    """Le script G2Elin V2 du reseau, et ce qu'il n'a pas pu emporter :
    ``(source, avertissements)``. Leve ``ValueError`` si la partie continue a
    ce que G2Elin V2 ne porte pas."""
    _refuser_continu(t)
    av: list[str] = []
    nom = " ".join(str(t.nom).split())
    entree, sorties = _echelon(t)
    L = [
        f"%% {nom} -- script G2Elin V2 (MATLAB)",
        "%  Genere par G2Egrid (onglet Code, g2egrid.formats.script_matlab) a partir",
        f'%  du reseau "{nom}". Il suit le gabarit des scripts de',
        "%  matlab/G2Elin_V2/reseaux_test (wscc/WSCC_script.m).",
        "%",
        "%  Avant de l'executer, depuis la racine du depot :",
        "%    addpath(genpath('matlab/G2Elin_V2'));",
        "",
        "clc; clear;",
        "",
        "%% ========================================================================",
        "%  Section I : Parametres",
        "%  ========================================================================",
        "ss_analysis            = 1;  % Analyse petit-signal (1=oui, 0=non)",
        "EigenVal_Table         = 1;  % Tableau des valeurs propres",
        "EigenVal_Plot          = 0;  % Trace des valeurs propres (1 pour activer)",
        "step_resp              = 0;  % Reponse indicielle",
        f'step_input             = "{entree}";',
        "step_outputs           = {" + ", ".join(f'"{s}"' for s in sorties) + "};",
        "StepM                  = 0.1;",
        "step_Tf                = 5;",
        'step_display           = "pu";',
        "",
        "%% ========================================================================",
        "%  Section II : Description du reseau (unites SI)",
        "%  ========================================================================",
        f"Parameters.fb = {_nombre(t.f0)};",
        f"Parameters.Sb = {_nombre(t.Sb)};",
        "",
        "% BusType: 1=slack bus, 2=PV bus , 3=PQ bus",
    ]
    L += donnees_matlab(t, av, indent="")
    L += [
        "",
        "%% ========================================================================",
        "%  Section III : Construction du reseau et load flow",
        "%  ========================================================================",
        "net = Network(Parameters.fb, Parameters.Sb);",
        *appel_construction(t, indent=""),
        "",
        "% Reglages des equipements : les valeurs qui different des defauts des",
        "% classes (reglages de famille, de bus et propres a l'element dans G2Egrid),",
        "% poses sur les objets apres la construction, avant le load flow.",
    ]
    L += _reglages(t, av)
    L += [
        "",
        "[R_Nodes, conv] = net.Load_flow(Y_DER, true);",
        "net.displayLoadFlow(R_Nodes);",
        "",
        f"if ~conv, warning('{_nom_fonction(nom)}:loadFlow', 'Load flow non converge'); end",
        "",
    ]
    L.append(_SECTION_IV)
    if t.EQUATIONS_PAR_ELEMENT:
        av.append(
            "EQUATIONS_PAR_ELEMENT : equations modifiees de "
            f"{len(t.EQUATIONS_PAR_ELEMENT)} element(s) "
            f"({', '.join(sorted(t.EQUATIONS_PAR_ELEMENT))}) sans equivalent "
            "MATLAB : le script garde leurs equations natives."
        )
    return "\n".join(L).rstrip("\n") + "\n", av
