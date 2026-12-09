"""Le nom que l'assembleur donne a l'element d'une ligne de table.

:func:`g2egrid.reseau.tables.assembler` nomme chaque element d'apres sa ligne
(``SM3``, ``L1_4_5``, ``Load5``, ``Blocs7_12``...). Ce nom est la cle de tout
ce qui designe un element sans passer par le reseau assemble : les hypotheses
de simplification, les parametres propres a un element
(``Tables.PARAMS_PAR_ELEMENT``), la liste des equations. Il se calcule ici, a
partir de la ligne seule, et nulle part ailleurs.
"""

from __future__ import annotations

from typing import Any

__all__ = ["ligne_portee", "nom_principal", "noms_element"]

#: les tables d'un convertisseur : celles que ``T_VSCs`` designe par son bus
#: alternatif
_CONVERTISSEURS = ("T_GFM1s", "T_GFM2s", "T_GFM3s", "T_GFM4s", "T_GFL1s", "T_GFL2s")


def noms_element(t: Any, table: str, index: int) -> list[str]:
    """Les noms que l'assembleur donne a l'element de ``table[index]`` (le
    premier present dans le reseau est le bon). Une ligne de ``Y_DER`` donne
    la charge (``Load<bus>``, si le bus en porte une) puis le noeud
    (``bus<bus>``) ; une ligne de ``T_Shunts`` la reactance (``Xsh...``) puis
    le condensateur (``Csh...``, qui n'est pas un element : sa capacite est
    celle du noeud) ; une ligne de ``T_VSCs`` le convertisseur de son bus
    alternatif, GFL ou GFM."""
    r = list(getattr(t, table)[index])
    if table.startswith(("T_GFM", "T_GFL")):
        return [f"{table[2:5]}{int(r[1])}"]
    if table in ("T_SMs", "T_IBs"):
        return [f"{table[2:4]}{int(r[1])}"]
    if table in ("T_Lines_SI", "T_Lines_pu"):
        return [f"L{int(r[0])}_{int(r[1])}_{int(r[2])}"]
    if table == "T_Transfos":
        return [f"T{int(r[0])}_{int(r[1])}_{int(r[2])}"]
    if table == "T_LinesDC":
        return [f"CDC{int(r[0])}_{int(r[1])}_{int(r[2])}"]
    if table == "T_Loads":
        return [f"Load{r[4]}{int(r[0])}_{int(r[1])}"]
    if table == "T_Shunts":
        return [f"Xsh{int(r[0])}_{int(r[1])}", f"Csh{int(r[0])}_{int(r[1])}"]
    if table == "T_Blocs":
        return [f"Blocs{int(r[0])}_{int(r[1])}"]
    if table == "T_DCDC":
        return [f"DCDC{int(r[0])}_{int(r[1])}"]
    if table == "T_LoadsDC":
        return [f"LoadDC{int(r[0])}_{int(r[1])}"]
    if table == "Y_DER":
        return [f"Load{int(r[0])}", f"bus{int(r[0])}"]
    if table == "T_BusDC":
        return [f"bus{int(r[0])}"]
    if table == "T_VSCs":
        return [f"GFL{int(r[1])}", f"GFM{int(r[1])}"]
    return []


def nom_principal(t: Any, table: str, index: int) -> str | None:
    """Le premier nom de :func:`noms_element` (``None`` pour une table sans
    element : ``T_ShuntsDC``...)."""
    noms = noms_element(t, table, index)
    return noms[0] if noms else None


def ligne_portee(t: Any, table: str, index: int) -> tuple[str, int, str | None]:
    """``(table, indice, nom)`` de la ligne qui porte VRAIMENT l'element de
    ``table[index]`` ; ``nom`` est celui de l'element quand la ligne seule ne
    le dit pas (``None`` sinon : :func:`noms_element` le donne).

    * une ligne de ``T_VSCs`` designe le convertisseur de son bus alternatif :
      sa propre ligne (``T_GFM3s``, ``T_GFL2s``...) ;
    * un condensateur shunt (``T_Shunts`` a ``B >= 0``, ``T_ShuntsDC``) n'est
      pas un element : sa capacite s'ajoute a celle de son noeud, dont la
      ligne (``Y_DER``, ``T_BusDC``) et le nom (``bus<n>``) sont rendus.

    Toute autre ligne est rendue telle quelle, comme une ligne introuvable
    (le message d'erreur viendra de qui la cherche)."""
    r = list(getattr(t, table)[index])
    if table == "T_VSCs":
        bus = int(r[1])
        for tab in _CONVERTISSEURS:
            for k, x in enumerate(getattr(t, tab)):
                if int(x[1]) == bus:
                    return tab, k, None
    elif (table == "T_Shunts" and float(r[2]) >= 0) or table == "T_ShuntsDC":
        noeuds = "Y_DER" if table == "T_Shunts" else "T_BusDC"
        bus = int(r[1])
        for k, x in enumerate(getattr(t, noeuds)):
            if int(x[0]) == bus:
                return noeuds, k, f"bus{bus}"
    return table, index, None
