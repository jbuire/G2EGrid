/* g2egrid -- le CATALOGUE D'EQUIPEMENTS : la bibliotheque de modeles, partagee
   entre les reseaux, vue comme une liste d'equipements.

   * Creer : un equipement part d'un modele natif (machine synchrone, formeur
     ou suiveur de reseau, bus infini, charge...) ecrit en equations avec ses
     parametres par defaut, ou de l'exemple source_pq ; le serveur l'ecrit et
     le range (/api/catalogue/equipements).
   * Modifier : l'equipement s'ouvre sous la liste -- ses equations et ses
     parametres, ou son JSON -- ; une modification est compilee a blanc par le
     serveur avant d'etre gardee, et « Enregistrer dans la bibliotheque » la
     range (/api/catalogue/bibliotheque).
   * Poser sur le reseau : le modele entre dans le reseau (MODELES_BLOCS) et
     l'outil « Equipement » de l'onglet Reseau le pose sur le bus clique. La
     palette de l'onglet Reseau propose les memes equipements.

   Un equipement est un fichier JSON : ceux de g2egrid/equipements/ sont
   LIVRES (suivis par git ; « Modifier » puis enregistrer en range une copie
   dans la bibliotheque de l'atelier, qui le masque), les autres sont ceux que
   l'atelier a enregistres. La liste se relit a chaque ouverture de l'onglet :
   un fichier depose y apparait, un fichier illisible avec son erreur.

   Ce fichier ne calcule rien ; aucun nom venu du serveur n'entre dans la
   page par innerHTML. */

"use strict";

const CAT = {
  modeles: [],
  natifs: [],
  charge: false,
  // l'equipement en cours de modification : son nom, une COPIE de son modele
  // (rien n'est ecrit avant « Enregistrer »), la vue (equations ou json)
  edition: null,
};

async function appelCatalogue(methode, chemin, corps) {
  const r = await fetch(chemin, {
    method: methode,
    headers: corps ? { "Content-Type": "application/json" } : {},
    body: corps ? JSON.stringify(corps) : undefined,
  });
  const txt = await r.text();
  let data = null;
  try {
    data = JSON.parse(txt);
  } catch {
    // pas du JSON : le statut parlera
  }
  if (r.ok) return data;
  const detail = data && data.detail;
  throw new Error(typeof detail === "string" ? detail : `erreur ${r.status}`);
}

async function chargerEquipements() {
  try {
    const d = await appelCatalogue("GET", "/api/catalogue/equipements");
    CAT.modeles = d.modeles || [];
    CAT.natifs = d.natifs || [];
    CAT.charge = true;
  } catch (err) {
    const n = $("#cat-liste");
    if (n) n.replaceChildren(el("div", { class: "pb erreur" }, "Catalogue : " + err.message));
    return;
  }
  rendreCatalogue();
  rendrePaletteCatalogue();
}

function rendreCatalogue() {
  const sel = $("#cat-natif");
  if (sel && !sel.options.length) {
    // « titre · classe » : la traduction anglaise reconnait le titre seul
    for (const n of CAT.natifs) sel.append(el("option", { value: n.classe }, `${n.titre} · ${n.classe}`));
    sel.append(el("option", { value: "" }, "source P-Q d'exemple, a completer"));
  }
  const liste = $("#cat-liste");
  if (!liste) return;
  liste.textContent = "";
  if (!CAT.modeles.length) {
    liste.append(el("p", { class: "doux" },
      "Le catalogue est vide : creer un equipement a gauche, ou deposer un fichier JSON dans g2egrid/equipements/."));
    return;
  }
  const t = el("table", { class: "cat-table" });
  t.append(el("thead", {}, el("tr", {},
    el("th", {}, "Equipement"), el("th", {}, "Forme"),
    el("th", { title: "Le genre de chaque port : alternatif (AC) ou continu (DC)" }, "Ports"),
    el("th", { title: "Le comportement au load flow : slack, PV, PQ, charge, branche, convertisseur..." }, "Load flow"),
    el("th", {}, "Origine"), el("th", {}, "Etats"),
    el("th", {}, "Modifie le"), el("th", {}, ""))));
  const tb = el("tbody");
  for (const m of CAT.modeles) {
    const forme = m.genre === "equations" ? "equations" : "?";
    const actions = el("td", { class: "cat-actions" });
    const bouton = (texte, action, titre, fn) => {
      const b = el("button", { type: "button", "data-action": action, "data-equipement": m.nom, title: titre }, texte);
      b.addEventListener("click", fn);
      actions.append(b, " ");
    };
    // un fichier illisible : son erreur, et rien a en faire depuis ici
    if (!m.erreur) {
      bouton("Modifier", "modifier-equipement", "Ouvrir ses equations, ses parametres et son JSON sous la liste", () => modifierEquipement(m.nom));
      bouton("Poser sur le reseau", "poser-equipement", aidePoser(m), () => poserDepuisCatalogue(m.nom));
    }
    // un equipement livre se retire de g2egrid/equipements/, pas d'ici
    if (m.source !== "livre")
      bouton("✕", "supprimer-equipement", "Retirer du catalogue (les reseaux qui l'ont deja le gardent)", () => supprimerEquipement(m.nom));
    const nom = el("td", {}, el("b", { class: "mono" }, nomCoupable(m.nom)), m.titre && m.titre !== m.nom ? el("div", { class: "doux" }, m.titre) : "");
    if (m.source === "livre")
      nom.append(el("div", { class: "doux cat-livre", title: "Equipement livre : son fichier JSON est dans g2egrid/equipements/" },
        `livre : equipements/${m.nom}.json`));
    if (m.erreur) nom.append(el("div", { class: "pb erreur cat-erreur" }, m.erreur));
    tb.append(el("tr", { "data-equipement": m.nom, "data-source": m.source || "", class: m.erreur ? "cat-illisible" : null },
      nom,
      el("td", {}, forme + (m.formeur ? " · formeur" : "")),
      el("td", { class: "mono cat-ports" }, (m.ports || []).join(" + ")),
      // le mot-cle du JSON (load_flow), tel qu'on l'ecrit : il ne se traduit pas
      el("td", { class: "mono cat-lf", "data-i18n": "non" }, m.load_flow || ""),
      el("td", { class: "mono" }, nomCoupable(m.origine || "")),
      el("td", { class: "mono" }, m.etats === null || m.etats === undefined ? "" : String(m.etats)),
      el("td", { class: "doux cat-date", "data-i18n": "non" }, ...dateModif(m.modifie)),
      actions));
  }
  t.append(tb);
  liste.append(t);
}

/** Ou cliquer pour poser l'equipement ``m``, selon ses ports et son
 *  comportement au load flow. */
function aidePoser(m) {
  const f = (m.ports && m.ports.length ? m.ports : ["AC"]).join("+");
  if (f === "AC+AC") return "Puis cliquer deux bus dans l'onglet Reseau : celui du port from, puis celui du port to";
  if (f === "DC+DC") return "Puis cliquer deux bus CONTINUS dans l'onglet Reseau : celui du port from, puis celui du port to";
  if (f === "DC") return "Puis cliquer un bus CONTINU dans l'onglet Reseau";
  if (f === "AC+DC") return "Puis cliquer un bus alternatif dans l'onglet Reseau : son bus continu est pose avec lui";
  if (m.load_flow === "charge") return "Puis cliquer dans l'onglet Reseau le bus qu'elle alimente";
  return "Puis cliquer un bus dans l'onglet Reseau";
}

/** Le message de pose du modele ``local`` (deja dans le reseau). */
function messagePose(nom, local) {
  const f = formeModele(local);
  if (f === "AC+AC") return `${nom} : cliquer le bus de son port from, puis celui de son port to`;
  if (f === "DC+DC") return `${nom} : cliquer le bus continu de son port from, puis celui de son port to`;
  if (f === "DC") return `${nom} : cliquer un bus continu pour le poser`;
  if (modeleCharge(local)) return `${nom} : cliquer le bus qu'elle alimente`;
  return `${nom} : cliquer un bus pour le poser`;
}

/** « 2026-11-21 » et « 15:18 UTC » : deux morceaux qui ne se coupent pas. */
function dateModif(iso) {
  const [jour, heure] = String(iso || "").split("T");
  if (!heure) return [jour || ""];
  const utc = /(\+00:00|Z)$/.test(heure) ? " UTC" : "";
  return [el("span", {}, jour), " ", el("span", {}, heure.slice(0, 5) + utc)];
}

/** Les equipements du catalogue dans la palette de l'onglet Reseau. */
function rendrePaletteCatalogue() {
  const n = $("#palette-catalogue");
  if (!n) return;
  n.textContent = "";
  if (!CAT.modeles.length) return;
  n.append(el("div", { class: "sep" }, "Catalogue"));
  for (const m of CAT.modeles.filter((x) => !x.erreur)) {
    const b = el("button", { type: "button", "data-catalogue": m.nom, title: `${m.titre || m.nom} : ${aidePoser(m)}` }, nomCoupable(m.nom));
    b.addEventListener("click", () => poserDepuisCatalogue(m.nom, false));
    n.append(b);
  }
}

async function creerEquipement() {
  const nom = $("#cat-nom").value.trim();
  const msg = $("#cat-etat");
  msg.className = "doux";
  if (!/^[A-Za-z0-9_-]{1,64}$/.test(nom)) {
    msg.className = "pb erreur";
    msg.textContent = "nom invalide : lettres, chiffres, _ et - (64 caracteres au plus)";
    return;
  }
  msg.textContent = "creation...";
  try {
    await appelCatalogue("POST", "/api/catalogue/equipements", {
      nom,
      classe: $("#cat-natif").value || null,
      f0: (E.tables && +E.tables.f0) || 50,
    });
    msg.textContent = `${nom} cree : « Modifier » l'ouvre sous la liste`;
    $("#cat-nom").value = "";
    await chargerEquipements();
  } catch (err) {
    msg.className = "pb erreur";
    msg.textContent = err.message;
  }
}

/** Le modele ``nom`` du catalogue dans le reseau : il y entre s'il n'y est
 *  pas (sous un nom libre si le reseau a deja un autre modele de ce nom).
 *  Rend le nom qu'il porte dans le reseau. */
async function modeleDuCatalogue(nom) {
  if (!E.tables) throw new Error("charger ou creer un reseau d'abord");
  const d = await appelCatalogue("GET", "/api/catalogue/bibliotheque/" + encodeURIComponent(nom));
  const schema = d.schema;
  const m = modelesReseau();
  const present = m[nom];
  if (present && JSON.stringify(present) === JSON.stringify(schema)) return nom;
  schema.nom = present ? nomLibre(nom) : nom;
  m[schema.nom] = schema;
  modifie();
  return schema.nom;
}

async function modifierEquipement(nom) {
  try {
    const d = await appelCatalogue("GET", "/api/catalogue/bibliotheque/" + encodeURIComponent(nom));
    CAT.edition = { nom, modele: d.schema, vue: "equations", modifie: false };
    rendreEdition();
    const p = $("#cat-edition");
    if (p && p.scrollIntoView) p.scrollIntoView({ block: "start" });
    etat(`${nom} ouvert sous la liste : « Enregistrer dans la bibliotheque » range ses modifications`);
  } catch (err) {
    etat("Catalogue : " + err.message, true);
  }
}

/** Le modele modifie est-il accepte ? Le serveur le compile a blanc. */
async function verifierModele(modele) {
  const d = await appelCatalogue("POST", "/api/equations/verifier", { modele });
  if (d && d.ok === false) throw new Error(d.message || "modele refuse par la compilation");
  return d;
}

/** Le modele en cours de modification devient ``modele`` (deja verifie). */
function garderEdition(modele, message) {
  CAT.edition.modele = modele;
  CAT.edition.modifie = true;
  rendreEdition();
  etat(message);
}

async function modifierEquationEdition(l, expr) {
  const copie = structuredClone(CAT.edition.modele);
  let trouve = false;
  if (l.genre === "etat") {
    const e = (copie.etats || []).find((x) => x.nom === l.variable);
    if (e) e.derivee = expr, trouve = true;
  } else if (l.genre === "algebrique") {
    const a = (copie.algebriques || []).find((x) => x.nom === l.variable);
    if (a) {
      if (a.implicite || (a.residu !== undefined && a.expr === undefined)) a.residu = expr;
      else a.expr = expr;
      trouve = true;
    }
  } else if (copie.sorties && l.variable in copie.sorties) {
    copie.sorties[l.variable] = expr;
    trouve = true;
  }
  if (!trouve) throw new Error(`${l.variable} n'est plus dans ce modele`);
  await verifierModele(copie);
  garderEdition(copie, `equation de ${l.variable} modifiee (non enregistree)`);
}

async function modifierParametreEdition(nom, valeur) {
  const copie = structuredClone(CAT.edition.modele);
  if (!copie.parametres || !(nom in copie.parametres)) throw new Error(`${nom} n'est plus un parametre de ce modele`);
  copie.parametres[nom] = valeur;
  await verifierModele(copie);
  garderEdition(copie, `parametre ${nom} = ${valeur} (non enregistre)`);
}

/** Le panneau de modification : les equations et les parametres du modele,
 *  ou son JSON, modifiables ; une modification est compilee a blanc par le
 *  serveur avant d'etre gardee. */
function rendreEdition() {
  const p = $("#cat-edition");
  if (!p) return;
  const ed = CAT.edition;
  p.hidden = !ed;
  p.textContent = "";
  if (!ed) return;
  const m = ed.modele;
  p.append(el("h2", {}, `Modifier ${ed.nom}`, ed.modifie ? el("span", { class: "doux" }, " modifie, non enregistre") : ""));
  const barre = el("div", { class: "formulaire" });
  const vue = (nom, titre) => {
    const b = el("button", { type: "button", "data-action": `vue-${nom}`, class: ed.vue === nom ? "actif" : null }, titre);
    b.addEventListener("click", () => {
      ed.vue = nom;
      rendreEdition();
    });
    return b;
  };
  const enreg = el("button", { type: "button", class: "primaire", "data-action": "enregistrer-equipement",
    title: "Range ce modele dans la bibliotheque de l'atelier, partagee entre les reseaux" }, "Enregistrer dans la bibliotheque");
  enreg.addEventListener("click", enregistrerEdition);
  const fermer = el("button", { type: "button", "data-action": "fermer-edition" }, "Fermer");
  fermer.addEventListener("click", () => {
    CAT.edition = null;
    rendreEdition();
  });
  barre.append(vue("equations", "Equations et parametres"), vue("json", "JSON"), enreg, fermer);
  p.append(barre);
  const msg = el("div", { class: "pb", hidden: "" });
  if (ed.vue === "json") {
    p.append(el("p", { class: "doux" },
      "Le fichier de l'equipement, tel qu'il sera enregistre : ses ports, son comportement au load flow, ses variables. " +
      "« Appliquer » le fait compiler par le serveur avant de le garder."));
    const zone = el("textarea", { class: "mono cat-json", rows: "24", spellcheck: "false", "data-i18n": "non" });
    zone.value = JSON.stringify(m, null, 1);
    const appliquer = el("button", { type: "button", "data-action": "appliquer-json" }, "Appliquer");
    appliquer.addEventListener("click", async () => {
      msg.hidden = true;
      try {
        const nouveau = JSON.parse(zone.value);
        await verifierModele(nouveau);
        garderEdition(nouveau, `${ed.nom} : JSON applique (non enregistre)`);
      } catch (err) {
        msg.className = "pb erreur";
        msg.textContent = err.message;
        msg.hidden = false;
      }
    });
    p.append(zone, el("div", { class: "formulaire" }, appliquer), msg);
    return;
  }
  p.append(el("p", { class: "doux" },
    "Les equations dx/dt = f(x, u) du modele. Une modification est verifiee (analyseur sur, noms connus, compilation) " +
    "avant d'etre gardee ; ajouter une variable, un port ou un comportement se fait dans la vue JSON."));
  const rows = lignesDeModele(m, { table: "MODELES_BLOCS", index: 0 }, true, false);
  p.append(tableEquations(rows, { modifier: (l, expr) => modifierEquationEdition(l, expr), noms: "cat-noms-modele" }));
  const par = blocParametresModele(m.parametres, {
    ouvert: true,
    modifier: (nom, valeur) => modifierParametreEdition(nom, valeur),
    note: "Une valeur validee (Entree) est verifiee par une compilation avant d'etre gardee.",
  });
  if (par) p.append(par);
  const dl = el("datalist", { id: "cat-noms-modele" });
  for (const n of nomsDuModele(m)) dl.append(el("option", { value: n }));
  p.append(dl, msg);
}

async function enregistrerEdition() {
  const ed = CAT.edition;
  if (!ed) return;
  try {
    const modele = structuredClone(ed.modele);
    modele.nom = ed.nom;
    await appelCatalogue("POST", "/api/catalogue/bibliotheque", { modele });
    ed.modifie = false;
    rendreEdition();
    await chargerEquipements();
    etat(`${ed.nom} enregistre dans la bibliotheque de l'atelier`);
  } catch (err) {
    etat("Catalogue : " + err.message, true);
  }
}

async function poserDepuisCatalogue(nom, changerOnglet = true) {
  try {
    const local = await modeleDuCatalogue(nom);
    MOD.courant = local;
    if (changerOnglet) activerOnglet("constructeur");
    outil("Blocs");
    etat(messagePose(nom, local));
  } catch (err) {
    etat("Catalogue : " + err.message, true);
  }
}

async function supprimerEquipement(nom) {
  try {
    await appelCatalogue("DELETE", "/api/catalogue/bibliotheque/" + encodeURIComponent(nom));
    etat(`${nom} retire du catalogue`);
    await chargerEquipements();
  } catch (err) {
    etat("Catalogue : " + err.message, true);
  }
}

function installerCatalogue() {
  const b = $("#btn-cat-creer");
  if (b) b.addEventListener("click", creerEquipement);
  const n = $("#cat-nom");
  if (n) n.addEventListener("keydown", (ev) => {
    if (ev.key === "Enter") creerEquipement();
  });
  // la palette de l'onglet Reseau propose le catalogue des le depart
  chargerEquipements();
}

installerCatalogue();
