/* g2egrid -- la FICHE d'un element : un double-clic sur un element du schema
   (ou le bouton « Fiche » de ses proprietes) ouvre une page qui le decrit en
   quatre sections, et seulement elles :

   * Point de fonctionnement : ce qui fixe l'equipement au load flow (type de
     son bus et consignes d'une source, puissance d'une charge...), saisi la
     ou l'onglet Point de fonctionnement le saisit (champsPoint, app.js), et
     ce que le load flow en donne : tension, puissance, et pour une charge
     R-L l'impedance R + jX et l'inductance L qui consomment cette puissance ;
   * Equations : dx/dt = f(x, u). Celles d'un equipement se modifient sur
     place (section commune avec les proprietes, equations.js) ; celles d'un
     noeud, d'une branche ou d'un element a port continu se lisent ;
   * Parametres : la valeur de chaque parametre, modifiable quand elle peut
     l'etre, quelques mots qui le decrivent, et « Charger les parametres par
     defaut » ;
   * Symboles : chaque symbole des equations (etats, variables algebriques,
     entrees, consignes, sorties), decrit de meme, avec sa valeur a
     l'equilibre pour un etat.

   Le serveur (/api/fiche) donne les valeurs, les descriptions (et leur
   traduction anglaise, chargee dans I18N), ou s'ecrit chaque parametre et
   ce que la remise aux defauts retire : ce fichier ne calcule rien. Une
   valeur modifiee s'ecrit dans les tables par modifie() -- annuler et
   retablir la couvrent. */

"use strict";

// --------------------------------------------------------------- ouverture
async function ouvrirFiche(table, index) {
  const fond = $("#fiche");
  const corps = $("#fiche-corps");
  // le premier calcul d'un reseau compile ses modeles : le dire, pour qu'une
  // attente de quelques dizaines de secondes ne passe pas pour un plantage
  corps.replaceChildren(el("p", { class: "attente" },
    "calcul de la fiche... (le premier calcul d'un reseau compile ses modeles : jusqu'a une demi-minute)"));
  $("#fiche-titre").textContent = `${table} [${index}]`;
  fond.hidden = false;
  document.body.classList.add("fiche-ouverte");
  E.ficheRef = { table, index };
  try {
    // les tables de la VUE courante : c'est la que vit la ligne visee
    const d = await lireFiche(table, index);
    E.fiche = d;
    rendreFiche(d);
  } catch (err) {
    corps.replaceChildren(el("div", { class: "pb erreur" }, err.message));
  }
}

function fermerFiche() {
  $("#fiche").hidden = true;
  document.body.classList.remove("fiche-ouverte");
}

function initFiche() {
  $("#fiche-fermer").addEventListener("click", fermerFiche);
  $("#fiche").addEventListener("click", (ev) => {
    if (ev.target.id === "fiche") fermerFiche();
  });
  document.addEventListener("keydown", (ev) => {
    if (ev.key === "Escape" && !$("#fiche").hidden) fermerFiche();
  });
}

/** La fiche de ``table[index]`` lue au serveur ; ses traductions entrent
 *  dans la couche de langue avant tout affichage. */
async function lireFiche(table, index) {
  const d = await api("/api/fiche", { tables: E.tables, table, index });
  if (d && d.traductions && typeof I18N !== "undefined") I18N.charger(d.traductions);
  return d;
}

// ------------------------------------------------------------------- rendu
function rendreFiche(d) {
  const e = d.element;
  $("#fiche-titre").textContent = `${e.nom} — ${e.modele}`;
  const corps = $("#fiche-corps");
  corps.replaceChildren();
  const info = [];
  if (e.bus.length) info.push(`bus ${e.bus.join(" / ")}`);
  if (e.Sn) info.push(`Sn = ${fmt(e.Sn / 1e6, 1)} MVA`);
  info.push(`${d.etats.length} etat(s)`);
  corps.append(el("p", { class: "doux fiche-info" }, info.join(" · ")));
  // un condensateur shunt n'a pas d'equation propre : sa fiche est celle de
  // son noeud, et le serveur dit pourquoi (traduit par d.traductions)
  if (d.note) corps.append(el("p", { class: "pb avis fiche-note" }, d.note));
  // le point de fonctionnement d'abord : c'est ce qu'on regle en premier
  const hotePoint = el("div", { class: "fiche-point-hote" });
  corps.append(hotePoint);
  dessinerPoint(hotePoint, d);
  const ref = E.ficheRef;
  if (ref && typeof sectionEquations === "function") corps.append(sectionEquations(ref.table, ref.index, "fiche"));
  const suite = el("div", { class: "fiche-suite" });
  corps.append(suite);
  // parametres et symboles se relisent apres chaque ecriture (parametre,
  // equation, annuler) : la section s'inscrit avec celles des equations
  const ctl = {
    det: suite,
    rafraichir: async () => {
      // fiche fermee : rien a relire (elle se relit a la prochaine ouverture)
      if (!suite.isConnected || !E.ficheRef || $("#fiche").hidden) return;
      try {
        const n = await lireFiche(E.ficheRef.table, E.ficheRef.index);
        if (!suite.isConnected) return;
        E.fiche = n;
        $("#fiche-titre").textContent = `${n.element.nom} — ${n.element.modele}`;
        dessinerPoint(hotePoint, n);
        dessinerSuite(suite, n);
      } catch (err) {
        if (suite.isConnected) suite.replaceChildren(el("div", { class: "pb erreur" }, err.message));
      }
    },
    dessiner: () => {},
  };
  if (typeof Q !== "undefined") Q.sections.add(ctl);
  dessinerSuite(suite, d);
}

function dessinerSuite(suite, d) {
  suite.replaceChildren(
    sectionParametres(d, { cle: "fiche", ouvert: true }),
    sectionSymboles(d),
  );
}

// ------------------------------------------------- point de fonctionnement
function dessinerPoint(hote, d) {
  const s = sectionPoint(d);
  hote.replaceChildren(...(s ? [s] : []));
}

/** La section Point de fonctionnement : les grandeurs qui fixent l'element
 *  au load flow (``champsPoint`` : les memes cellules que l'onglet Point de
 *  fonctionnement), puis ce que le load flow en donne (``d.point``, calcule
 *  par le serveur). Une valeur ecrite relit la fiche : la tension, la
 *  puissance et l'impedance d'une charge R-L suivent. ``null`` pour un
 *  element qui n'a pas de point a fixer ni de bus (une branche). */
function sectionPoint(d) {
  const e = d.element;
  // un noeud alternatif (la fiche d'un bus, d'un condensateur shunt) n'a pas
  // de consigne a lui : celles de ses charges sont dans leur propre fiche
  const noeud = ["Bus", "IdealBus", "ResistiveBus"].includes(e.classe);
  const p = typeof champsPoint === "function" && !noeud ? champsPoint(e.table, e.index) : null;
  const res = d.point || {};
  if (!p && !(res.converge && (res.V !== undefined || res.V_dc !== undefined))) return null;
  const det = el("details", { class: "avance fiche-point", "data-section-point": "", open: "" },
    el("summary", { title: "Ce qui fixe l'element au load flow, et ce que le load flow en donne" },
      "Point de fonctionnement"));
  if (p && p.champs.length) {
    det.append(el("p", { class: "doux" }, `${p.role} au bus ${p.bus}`));
    const t = el("table", { class: "fiche-table fiche-point-champs" });
    t.append(el("thead", {}, el("tr", {}, el("th", {}, "Grandeur"), el("th", {}, "Valeur"), el("th", {}, "Unite"))));
    const tb = el("tbody");
    for (const c of p.champs)
      tb.append(el("tr", { "data-champ": c.cle },
        el("td", { title: c.actif ? "" : c.pourquoi || "" }, c.libelle),
        el("td", {}, champPoint(c, { apres: rafraichirParametresElement })),
        el("td", { class: "doux" }, c.unite || "")));
    t.append(tb);
    det.append(t);
    // le comportement PAR DEFAUT : la cle load_flow du fichier de l'equipement
    const def = p.defaut;
    if (def) {
      const ty = +((lignes("Y_DER").find((r) => +r[0] === +p.bus) || [])[1]);
      const raz = el("button", {
        type: "button", "data-action": "comportement-defaut",
        title: "Le type que le fichier de l'equipement donne a son bus ; il se change ci-dessus",
      }, "Revenir au comportement par defaut");
      raz.disabled = ty === def.type;
      raz.addEventListener("click", () => {
        if (appliquerComportementDefaut(p)) rafraichirParametresElement();
      });
      det.append(el("div", { class: "eq-barre fiche-point-defaut" },
        el("span", { class: "doux", "data-defaut": def.comportement },
          `comportement par defaut : ${def.comportement} (${def.source})`), raz));
    }
    if (p.note) det.append(el("p", { class: "doux fiche-note" }, p.note));
  }
  const lf = el("div", { class: "fiche-point-lf", "data-point-resultat": "" });
  if (!res.converge) {
    lf.append(el("p", { class: "doux" }, "Load flow non converge : pas de point de fonctionnement a montrer."));
  } else {
    lf.append(el("p", { class: "fiche-point-titre" }, "Au load flow :"));
    const ul = el("ul", { class: "fiche-point-valeurs" });
    if (res.V !== undefined)
      ul.append(el("li", { class: "mono", "data-point": "tension" }, `|V| = ${fmt(res.V, 4)} pu, angle = ${fmt(res.angle, 3)} deg`));
    if (res.P !== undefined)
      ul.append(el("li", { class: "mono", "data-point": "puissance" },
        `P ${res.sens} = ${fmt(net0(res.P), 3)} MW, Q ${res.sens} = ${fmt(net0(res.Q), 3)} Mvar`));
    if (res.V_dc !== undefined)
      ul.append(el("li", { class: "mono", "data-point": "tension-continue" }, `Vdc = ${fmt(res.V_dc, 4)} pu`));
    lf.append(ul);
    const z = res.impedance;
    if (z) {
      lf.append(el("p", { class: "fiche-point-titre" },
        `Impedance qui consomme cette puissance a la tension du load flow (Un = ${fmt(z.Un_kV, 3)} kV) :`));
      const t = el("table", { class: "fiche-table fiche-point-impedance" });
      t.append(el("thead", {}, el("tr", {}, el("th", {}, ""), el("th", {}, "pu (base reseau)"), el("th", {}, "SI"))));
      const tb = el("tbody");
      tb.append(el("tr", { "data-impedance": "R" }, el("td", { class: "mono" }, "R"),
        el("td", { class: "mono" }, fmt(z.R, 5)), el("td", { class: "mono" }, `${fmt(z.R_ohm, 4)} ohm`)));
      tb.append(el("tr", { "data-impedance": "X" }, el("td", { class: "mono" }, "X"),
        el("td", { class: "mono" }, fmt(z.X, 5)), el("td", { class: "mono" }, `${fmt(z.X_ohm, 4)} ohm`)));
      tb.append(el("tr", { "data-impedance": "L" }, el("td", { class: "mono" }, "L"),
        el("td", { class: "mono" }, ""), el("td", { class: "mono" }, `${fmt(z.L_mH, 4)} mH`)));
      t.append(tb);
      lf.append(t);
    }
  }
  det.append(lf);
  return det;
}

// -------------------------------------------------------------- parametres
/** La section Parametres d'un element (fiche et proprietes) : ``d`` est la
 *  fiche rendue par le serveur. Une valeur modifiable s'ecrit a la
 *  validation du champ ; une valeur grisee ne se modifie pas, et le survol
 *  dit pourquoi. */
function sectionParametres(d, opts = {}) {
  const det = el("details", {
    class: "avance fiche-parametres", "data-section-parametres-element": opts.cle || "", open: opts.ouvert ? "" : null,
  }, el("summary", { title: "Les parametres de l'element, leur valeur et leur sens" }, `Parametres (${d.parametres.length})`));
  if (!d.parametres.length) {
    det.append(el("p", { class: "doux" }, "Aucun parametre."));
    return det;
  }
  const t = el("table", { class: "fiche-table fiche-params" });
  t.append(el("thead", {}, el("tr", {},
    el("th", {}, ""), el("th", {}, "Nom"), el("th", {}, "Valeur"), el("th", {}, "Description"))));
  const tb = el("tbody");
  for (const p of d.parametres) {
    const sym = el("td", { class: "fiche-sym" });
    sym.innerHTML = p.mathml; // MathML ecrit par SymPy cote serveur
    let val;
    // la puissance nominale (cible "ligne") s'affiche dans son unite (MVA,
    // MW) : ``echelle`` passe de la valeur des tables (VA, W) au champ
    const echelle = p.echelle || 1;
    if (p.cible) {
      const inp = el("input", {
        type: "number", step: "any", value: String(valeurChamp(p.valeur / echelle)), class: "mono",
        "data-parametre": p.nom, "aria-label": `parametre ${p.nom}`,
        title: p.cible === "ligne" ? p.description : `defaut : ${fmt(p.defaut, 6)}`,
      });
      inp.addEventListener("change", () => {
        const x = parseFloat(inp.value);
        if (!Number.isFinite(x)) {
          inp.value = String(valeurChamp(p.valeur / echelle));
          return;
        }
        if (p.cible === "ligne") ecrireParametreLigne(d, p, x * echelle, inp);
        else ecrireParametreElement(d, p, x);
      });
      val = el("td", {}, inp);
    } else {
      val = el("td", { class: "mono fiche-fige", title: p.pourquoi }, fmt(p.valeur, 6));
    }
    const nom = el("td", { class: "mono" }, p.nom);
    if (p.unite) nom.append(el("span", { class: "doux" }, ` [${p.unite}]`));
    tb.append(el("tr", {
      "data-parametre": p.nom, "data-cible": p.cible || "", class: p.modifie ? "param-modifie" : "",
    }, sym, nom, val, el("td", { class: "fiche-desc" }, p.description)));
  }
  t.append(tb);
  det.append(t);
  const raz = el("button", {
    type: "button", "data-action": "parametres-defaut",
    title: "Retire les valeurs propres a cet element : ses parametres reprennent leurs valeurs initiales (annulable par Ctrl+Z)",
  }, "Charger les parametres par defaut");
  raz.disabled = !d.parametres.some((p) => p.modifie);
  raz.addEventListener("click", () => chargerParametresDefaut(d.reinitialiser));
  det.append(el("div", { class: "eq-barre" }, raz));
  det.append(el("p", { class: "doux fiche-note" },
    "En gras : valeurs propres a cet element. Une valeur grisee ne se modifie pas (survoler pour la raison)."));
  return det;
}

/** La section Parametres des proprietes d'un element : repliee, elle lit
 *  la fiche au serveur a l'ouverture seulement (le calcul refait le point de
 *  fonctionnement). */
function sectionParametresDifferee(table, index) {
  const det = el("details", { class: "avance fiche-parametres", "data-section-parametres-element": "inspecteur" },
    el("summary", { title: "Les parametres de l'element, modifiables, et leur sens" }, "Parametres"));
  const corps = el("div", {});
  det.append(corps);
  const ctl = {
    det,
    charge: -1,
    rafraichir: async () => {
      if (!det.open || !det.isConnected) return;
      const v = E.version;
      corps.replaceChildren(el("p", { class: "doux" }, "lecture des parametres..."));
      try {
        const d = await lireFiche(table, index);
        if (!det.isConnected) return;
        ctl.charge = v;
        const s = sectionParametres(d, { cle: "inspecteur", ouvert: true });
        // le contenu de la section, sans son propre titre replie
        corps.replaceChildren(...[...s.childNodes].filter((n) => n.tagName !== "SUMMARY"));
      } catch (err) {
        if (det.isConnected) corps.replaceChildren(el("div", { class: "pb erreur" }, err.message));
      }
    },
    dessiner: () => {},
  };
  det.addEventListener("toggle", () => {
    if (det.open && ctl.charge !== E.version) ctl.rafraichir();
  });
  if (typeof Q !== "undefined") Q.sections.add(ctl);
  return det;
}

/** Une valeur lisible dans un champ, sans perdre ce qui compte. */
function valeurChamp(v) {
  return +(+v).toPrecision(10);
}

/** Ecrit la valeur ``x`` du parametre ``p`` de l'element de la fiche ``d`` :
 *  dans PARAMS_PAR_BUS pour un reglage de famille (le constructeur le
 *  recoit, les gains qui en dependent suivent), dans PARAMS_PAR_ELEMENT
 *  sinon. Le serveur a dit lequel (``p.cible``). */
function ecrireParametreElement(d, p, x) {
  const nom = d.element.nom;
  const pe = (E.tables.PARAMS_PAR_ELEMENT = E.tables.PARAMS_PAR_ELEMENT || {});
  if (p.cible === "bus" && d.element.bus_reglages !== null && d.element.bus_reglages !== undefined) {
    const pb = (E.tables.PARAMS_PAR_BUS = E.tables.PARAMS_PAR_BUS || {});
    const b = String(d.element.bus_reglages);
    pb[b] = Object.assign({}, pb[b] || {}, { [p.nom]: x });
    // une valeur propre a l'element masquerait ce reglage : la plus recente gagne
    if (pe[nom]) {
      delete pe[nom][p.nom];
      if (!Object.keys(pe[nom]).length) delete pe[nom];
    }
  } else {
    pe[nom] = Object.assign({}, pe[nom] || {}, { [p.nom]: x });
  }
  modifie();
  etat(`${nom} : ${p.nom} = ${x} (annulable par Ctrl+Z)`);
  rafraichirParametresElement();
}

/** Ecrit la puissance nominale ``v`` (VA, ou W d'un DC/DC) sur la ligne de
 *  table de l'element, dans la colonne que le serveur a nommee
 *  (``p.colonne`` : Sn_VA, Pn_W) : l'assembleur la lit la, et ``kS = Sn/Sb``
 *  la suit. Une puissance nulle ou negative est refusee. */
function ecrireParametreLigne(d, p, v, champ = null) {
  const { table, index, nom } = d.element;
  const ligne = lignes(table)[index];
  const j = COLS(table).indexOf(p.colonne);
  if (!ligne || j < 0) return;
  if (!(v > 0)) {
    if (champ) champ.value = String(valeurChamp(p.valeur / (p.echelle || 1)));
    etat(`${nom} : une puissance nominale est strictement positive`, true);
    return;
  }
  ligne[j] = v;
  modifie();
  etat(`${nom} : ${p.nom} = ${fmt(v / (p.echelle || 1), 6)} ${p.unite || ""} (annulable par Ctrl+Z)`.replace("  (", " ("));
  rafraichirParametresElement();
}

/** « Charger les parametres par defaut » : retire ce que le serveur a nomme
 *  (les valeurs propres de l'element, les reglages numeriques de son bus ;
 *  modele, loi, commande et dynamiques restent). */
function chargerParametresDefaut(r) {
  if (!r) return;
  const pe = E.tables.PARAMS_PAR_ELEMENT || {};
  delete pe[r.element];
  if (r.bus !== null && r.bus !== undefined && r.cles_bus && r.cles_bus.length) {
    const pb = E.tables.PARAMS_PAR_BUS || {};
    const b = String(r.bus);
    const reste = Object.assign({}, pb[b] || {});
    for (const k of r.cles_bus) delete reste[k];
    if (Object.keys(reste).length) pb[b] = reste;
    else delete pb[b];
  }
  modifie();
  etat(`${r.element} : parametres par defaut recharges (annulable par Ctrl+Z)`);
  rafraichirParametresElement();
}

/** Les sections qui montrent des parametres ou des equations se relisent. */
function rafraichirParametresElement() {
  if (typeof rafraichirEquations === "function") rafraichirEquations(true);
}

// ---------------------------------------------------------------- symboles
function sectionSymboles(d) {
  const det = el("details", { class: "avance fiche-symboles", "data-section-symboles": "", open: "" },
    el("summary", { title: "Les symboles des equations ci-dessus, et leur sens" }, `Symboles (${d.symboles.length})`));
  if (!d.symboles.length) {
    det.append(el("p", { class: "doux" }, "Aucun symbole."));
    return det;
  }
  const t = el("table", { class: "fiche-table fiche-syms" });
  t.append(el("thead", {}, el("tr", {},
    el("th", {}, ""), el("th", {}, "Nom"), el("th", {}, "Genre"), el("th", {}, "Description"), el("th", {}, "A l'equilibre"))));
  const tb = el("tbody");
  for (const s of d.symboles) {
    const sym = el("td", { class: "fiche-sym" });
    sym.innerHTML = s.mathml; // MathML ecrit par SymPy cote serveur
    tb.append(el("tr", { "data-symbole": s.nom }, sym,
      el("td", { class: "mono" }, s.nom),
      el("td", { class: "doux" }, s.genre),
      el("td", { class: "fiche-desc" }, s.description),
      el("td", { class: "mono doux" }, s.x0 === undefined ? "" : fmt(s.x0, 5))));
  }
  t.append(tb);
  det.append(t);
  return det;
}

initFiche();
