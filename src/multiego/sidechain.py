"""
Side-chain / backbone pair correction of the mg prior.

The chi1 and chi2 rotamer populations of the mg prior are corrected towards the Dunbrack 2010 backbone-dependent rotamer
library (Shapovalov & Dunbrack, Structure 19:844, 2011; ODC-BY) by two cheap terms:

* the chi1-chi4 dihedrals, which live in ``multi-ego-basic.ff/aminoacids.rtp`` (written by pdb2gmx);
* rescaled repulsions between the gamma / delta side-chain atoms of residue i and the nearby backbone atoms
  (N, C, O, H of residue i, C of residue i-1, N of residue i+1), applied here to the intramolecular [ pairs ].

c12(pair) = scale(class) x reference, where the reference is the c12 multi-eGO already generated for that pair (when the
pair exists) or the combination rule sqrt(c12_i c12_j) of the mg atom types (``h_ref`` for an amide H partner, whose c12 is 0).  A pair that did
not exist is added, so it is also excluded from the nonbonded interactions; a zero scale leaves an excluded pair with c12 = 0.
The scale factors and the residue / atom classes are read from ``data/sidechain_pairs.json``.
"""

import json
import os

import numpy as np
import pandas as pd

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "sidechain_pairs.json")
_PARAMS = None


def params():
    global _PARAMS
    if _PARAMS is None:
        with open(DATA) as f:
            _PARAMS = json.load(f)
    return _PARAMS


def sidechain_pairs(reduced_topology, sbtype_c12_dict):
    """
    Lists the corrected side-chain / backbone pairs of one molecule.

    Parameters
    ----------
    reduced_topology : pd.DataFrame
        Per-atom topology of the molecule with columns ``number``, ``sb_type``, ``resnum``, ``resname`` and ``name``.
    sbtype_c12_dict : dict
        sb_type -> mg c12 of the atom type (the [ atomtypes ] c12 of the mg prior; combination-rule input).

    Returns
    -------
    list of tuple
        ``(ai, aj, scale, reference)`` with atom numbers (int, ai < aj); ``reference`` is the combination-rule value
        used when the pair does not exist yet.
    """
    p = params()
    top = reduced_topology.copy()
    top["number"] = top["number"].astype(int)
    ix = {
        (int(r), n): (int(a), s) for a, r, n, s in top[["number", "resnum", "name", "sb_type"]].itertuples(index=False)
    }
    resn = dict(zip(top["resnum"].astype(int), top["resname"]))
    gam, dlt = set(p["gamma_atoms"]), set(p["delta_atoms"])
    out = []

    def add(a, b, scale, h=False):
        ref = p["h_ref"] if h else float(np.sqrt(sbtype_c12_dict[a[1]] * sbtype_c12_dict[b[1]]))
        out.append((min(a[0], b[0]), max(a[0], b[0]), float(scale), ref))

    for r in sorted(resn):
        res = resn[r]
        if res in p["gamma_residues"]:
            part = {
                "N14": (r, "N"),
                "C14": (r, "C"),
                "Cm15": (r - 1, "C"),
                "O15": (r, "O"),
                "Np15": (r + 1, "N"),
                "H15": (r, "H"),
            }
            for (rr, name), g in ix.items():
                if rr != r or name not in gam:
                    continue
                for cls, key in part.items():
                    if key in ix:
                        add(
                            g,
                            ix[key],
                            p["gamma_scale"][cls + ("_O" if name.startswith("O") else "_C")],
                            h=key[1] == "H",
                        )
        if res in p["delta_residues"]:
            part = {"N15": (r, "N"), "C15": (r, "C"), "Cm16": (r - 1, "C"), "Np16": (r + 1, "N")}
            for (rr, name), d in ix.items():
                if rr != r or name not in dlt:
                    continue
                for cls, key in part.items():
                    if key not in ix:
                        continue
                    c = (
                        f"{cls}_L"
                        if res == "LEU" and cls in ("N15", "C15")
                        else f"{cls}_{'C' if name[0] == 'C' else 'P'}"
                    )
                    add(d, ix[key], p["delta_scale"][c])
    return out


def apply(pairs, reduced_topology, sbtype_c12_dict):
    """
    Applies the side-chain / backbone correction to the final pairs of one molecule.

    Parameters
    ----------
    pairs : pd.DataFrame
        Write-ready pairs (``ai`` < ``aj`` atom numbers, ``func``, ``c6``, ``c12``, ``source``).
    reduced_topology, sbtype_c12_dict
        See ``sidechain_pairs``.

    Returns
    -------
    pd.DataFrame
        Pairs with the corrected entries (source ``sidechain``), sorted by atom numbers.
    """
    corr = sidechain_pairs(reduced_topology, sbtype_c12_dict)
    if not corr:
        return pairs
    pairs = pairs.copy()
    key = dict(zip(zip(pairs["ai"].astype(int), pairs["aj"].astype(int)), pairs.index))
    new = []
    for ai, aj, scale, ref in corr:
        i = key.get((ai, aj))
        if i is not None:
            pairs.loc[i, ["c6", "c12", "source"]] = [0.0, scale * float(pairs.loc[i, "c12"]), "sidechain"]
        else:
            new.append({"ai": ai, "aj": aj, "func": 1, "c6": 0.0, "c12": scale * ref, "source": "sidechain"})
    if new:
        pairs = pd.concat([pairs, pd.DataFrame(new)], ignore_index=True)
    pairs["source"] = pairs["source"].astype(str)
    return pairs.sort_values(by=["ai", "aj"], ignore_index=True)


def molecules_without_rotamer_dihedrals(meGO_ensemble):
    """
    Protein molecules whose input topology lacks the chi rotamer dihedrals of aminoacids.rtp (topology made with an
    older multi-ego-basic.ff, where every dihedral is funct 1): the pair half of the side-chain correction is applied
    anyway, so these inputs should be regenerated with pdb2gmx.
    """
    p = params()
    out = []
    top = meGO_ensemble.topology_dataframe
    for molecule, bonded in meGO_ensemble.meGO_bonded_interactions.items():
        res = set(top.loc[top["molecule_name"] == molecule, "resname"])
        if not res & set(p["gamma_residues"]):
            continue
        dih = bonded.get("dihedrals")
        if dih is None or dih.empty or not (dih["funct"].astype(int) == 9).any():
            out.append(molecule)
    return out
