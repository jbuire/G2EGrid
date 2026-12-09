// =====================================================================
// Les modeles d'equipement du reseau (equipements decrits en JSON)
// =====================================================================
// Un equipement decrit en JSON (un modele a equations, voir
// docs/guide/equipements_json.md) vit dans E.tables.MODELES_BLOCS : il voyage
// avec le reseau (fichier, annuler/retablir) ; une ligne de T_Blocs designe
// son modele par son nom. L'outil « Equipement » de la palette du reseau pose
// le modele courant (MOD.courant), celui que le catalogue vient de choisir.

const MOD = {
  courant: null, // nom du modele que l'outil de la palette pose
};

function modelesReseau() {
  if (!E.tables) return {};
  return E.tables.MODELES_BLOCS || (E.tables.MODELES_BLOCS = {});
}

/** Le modele que l'outil de la palette du reseau pose : celui que le
 *  catalogue a choisi, sinon le premier du reseau. Rend null si le reseau
 *  n'en a aucun (il se choisit alors dans le catalogue). */
function modeleCourant() {
  const m = modelesReseau();
  if (MOD.courant && m[MOD.courant]) return MOD.courant;
  const noms = Object.keys(m);
  return noms.length ? (MOD.courant = noms[0]) : null;
}

/** Le modele ``nom`` ecrit-il son angle et sa vitesse (sorties theta et w) ?
 *  Il peut alors porter le repere du reseau : c'est un formeur. */
function modeleFormeur(nom) {
  const s = modelesReseau()[nom];
  return !!(s && s.sorties && "theta" in s.sorties && "w" in s.sorties);
}

/** La forme du raccordement du modele ``nom`` : ``AC``, ``DC`` (un port),
 *  ``AC+AC``, ``DC+DC`` (une branche : ports from et to) ou ``AC+DC`` (un
 *  convertisseur). Le modele la dit dans ``ports`` ; sans cette cle, un port
 *  alternatif. */
function formeModele(nom) {
  const s = modelesReseau()[nom];
  const ports = s && Array.isArray(s.ports) ? s.ports : null;
  if (!ports || !ports.length) return "AC";
  const types = ports.map((p) => String((p && p.type) || "").toUpperCase());
  if (types.length === 1) return types[0] === "DC" ? "DC" : "AC";
  // deux ports : from puis to (dans l'ordre du fichier s'ils ne sont pas nommes)
  const role = (p, k) => (p && p.nom) || ["from", "to"][k];
  const de = ports.findIndex((p, k) => role(p, k) === "from");
  const vers = ports.findIndex((p, k) => role(p, k) === "to");
  return de >= 0 && vers >= 0 ? `${types[de]}+${types[vers]}` : types.join("+");
}

/** Un equipement purement continu : il se pose sur un noeud continu. */
function modeleContinuSeul(nom) {
  return formeModele(nom) === "DC";
}

/** Un convertisseur (port alternatif from, port continu to) : T_VSCs le
 *  raccorde a son noeud continu. */
function modeleConvertisseur(nom) {
  return formeModele(nom) === "AC+DC";
}

/** Une branche (deux ports de meme genre) : elle relie deux bus. */
function modeleBranche(nom) {
  const f = formeModele(nom);
  return f === "AC+AC" || f === "DC+DC";
}

/** Le comportement au load flow du modele ``nom`` (sa cle ``load_flow``, les
 *  familles sg, gfm, gfl lues comme slack, PV, PQ) : ``slack``, ``PV``,
 *  ``PQ``, ``charge``, ``Vdc``, ``P``, ``branche`` ou ``convertisseur``.
 *  Sans la cle : PV pour un formeur, PQ sinon ; P pour un port continu. */
function comportementModele(nom) {
  const s = modelesReseau()[nom] || {};
  const lf = s.load_flow;
  const brut = typeof lf === "string" ? lf : lf && typeof lf.type === "string" ? lf.type : null;
  const f = formeModele(nom);
  if (brut) {
    const t = ({ sg: "slack", gfm: "PV", gfl: "PQ" })[brut.toLowerCase()] || brut;
    const connus = ["slack", "PV", "PQ", "charge", "Vdc", "P", "branche", "convertisseur"];
    const trouve = connus.find((c) => c.toLowerCase() === t.toLowerCase());
    if (trouve) return trouve;
  }
  if (f === "AC") return modeleFormeur(nom) ? "PV" : "PQ";
  if (f === "DC") return "P";
  return f === "AC+DC" ? "convertisseur" : "branche";
}

/** Une charge (un port alternatif, comportement charge) : elle se pose sur le
 *  bus qu'elle alimente, sans bus ni transformateur a elle. */
function modeleCharge(nom) {
  return formeModele(nom) === "AC" && comportementModele(nom) === "charge";
}

/** Les modes de load flow que le convertisseur ``nom`` sait tenir : ceux de
 *  son ``load_flow`` (ou de sa cle ``modes_dc``), ceux que le catalogue en a
 *  lus, ou, a defaut, celui ou sa puissance alternative vient du load flow
 *  (PV formeur, PQ suiveur). */
function modesModele(nom) {
  const s = modelesReseau()[nom] || {};
  const lf = s.load_flow && typeof s.load_flow === "object" ? s.load_flow : {};
  if (Array.isArray(lf.modes) && lf.modes.length) return lf.modes;
  if (Array.isArray(s.modes_dc) && s.modes_dc.length) return s.modes_dc;
  const cat = ((typeof CAT !== "undefined" && CAT.modeles) || []).find((m) => m.nom === nom);
  if (cat && Array.isArray(cat.modes_dc) && cat.modes_dc.length) return cat.modes_dc;
  return modeleFormeur(nom) ? ["PV"] : ["PQ"];
}

/** Un nom de modele libre dans le reseau, a partir de ``base``. */
function nomLibre(base) {
  const m = modelesReseau();
  let nom = base, k = 2;
  while (m[nom]) nom = `${base}_${k++}`;
  return nom;
}
