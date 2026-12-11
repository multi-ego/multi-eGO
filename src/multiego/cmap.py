"""
Coil CMAP backbone term.

multi-ego-basic.ff no longer defines backbone phi/psi proper dihedrals: each protein residue X that has both
backbone neighbours gets a neighbour-dependent CMAP V(phi, psi | L, X, R) from the transferable library in
``data/coil_cmap_300K.npz``. The library was fitted at 300 K against the NDRD TCB coil library (Ting et al.
PLoS Comput Biol 6:e1000763, 2010; https://dunbrack.fccc.edu/lab/ndrd; CC BY 4.0), using bare multi-eGO MG references of ACE-X-NME and ACE-X-Y-NME peptides
(see tools/coil_cmap), plus a residue-specific helix-propensity correction on the helical core fitted to the
Moreau et al. 2009 host-guest data (tools/coil_cmap/helix_correction.py). L or R is ``CAP`` when the neighbour is a cap (ACE, NME, NH2) or a residue without
library data.

In multi-ego-basic.ff each residue carries one zero-strength placeholder per backbone torsion (``gd_cmap``), which
only stops pdb2gmx from generating unparametrised torsions. For every residue that gets a CMAP, all backbone phi/psi
proper dihedrals of the input topology (placeholders, or real cosines from a topology made with the old force
field) are removed. Torsions that a CMAP cannot cover (psi of a chain's first residue, phi of its last one, and
residues without a library grid) get the original per-residue rtp cosines from
``data/backbone_terminal_cosines.json``, unless the input topology already gives them a non-zero term.

(psi, chi1) CMAP: every residue with a chi1 (not Gly, Ala, Pro) and a bonded right neighbour also gets a second CMAP
over the five atoms G-CB-CA-C-N(i+1), i.e. (G-CB-CA-C, CB-CA-C-N(i+1)) = (chi1 - 125, psi + 125) deg, from
``data/psichi_cmap_300K.npz`` (one 24x24 grid per residue type). It couples the chi1 rotamer to psi: fitted by exact
reweighting of ACE-X-NME so that the chi1 rotamer populations at each psi follow the Dunbrack 2010
backbone-dependent library (averaged over the model's phi at that psi) while the psi distribution is kept
(AAQAA/exp_benchmarks/local_fix/psichi_rw.py, psichi_refit.py). The grid absorbs the n=1 chi1 term of
aminoacids.rtp ("chi1 rotamer fit", funct 9), which is removed from the residues that get the CMAP; the n=3 term stays.
Set MEGO_NO_PSICHI=1 to leave the CMAP out (and keep the n=1 term).
HIS, PHE and TYR get a second side-chain CMAP, (phi', chi1) on C(i-1)-N-CA-CB-CG, from ``data/phichi_cmap_300K.npz``:
Dunbrack's chi1 also depends on phi (beta vs PPII), which the (psi, chi1) grid cannot resolve
(cmap_rebuild/phichi/fit.py, fitted on top of h013h + psi-chi1). Set MEGO_NO_PHICHI=1 to leave it out.

Uncapped chain termini (``data/terminal_300K.npz``, since 5 Dec 2026): the first residue of a chain without a left
neighbour gets a Fourier series (type 9, n = 1..6) on psi = N-CA-C-N(+1) instead of the old rtp psi cosines, and a last
residue with a carboxylate (atoms O1/O2, aminoacids.c.tdb [COO-]) gets a CMAP over C(-1)-N-CA-C-O2, i.e. (phi, psiT),
instead of the old rtp phi cosines and the c.tdb N-CA-C-O1/O2 cosines. Both were fitted at 300 K by exact reweighting of
bare mg runs to Amber ff19SB/OPC zwitterionic peptides H3N+-X-AA-NHMe and Ac-AA-X-COO- (200 ns each; tools/terminal).
Amber, not CHARMM36m, because c36m makes the C-terminal residue too beta (Ala 3J(HN,Ha) 8.1 Hz vs exp 6.5) and has
frozen/floppy terminal chi1 (missing CT1-CT2 torsions next to CC/NH3). Amber's C-terminal residues are too PPII for
some types, so the Amber target was reweighted (max-ent on phi) to C-terminal 3J(HN,Ha): Ser 7.57, Thr 8.25, Ile 7.45,
Val 7.61 Hz (AX dipeptides, Hagarman et al. 2006) and, without data, Cys/Phe/Trp/Tyr 7.5 Hz (assumed). The grid is 180-deg periodic in psiT, so putting it on O2 alone treats both
oxygens alike.
Set MEGO_NO_TERMINAL=1 to keep the old terminal cosines.
"""

import json
import os
from functools import lru_cache

import numpy as np
import pandas as pd

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
LIBRARY = os.path.join(DATA_DIR, "coil_cmap_300K.npz")
TERMINAL_COSINES = os.path.join(DATA_DIR, "backbone_terminal_cosines.json")
PSICHI = os.path.join(DATA_DIR, "psichi_cmap_300K.npz")
PHICHI = os.path.join(DATA_DIR, "phichi_cmap_300K.npz")
TERMINAL = os.path.join(DATA_DIR, "terminal_300K.npz")
# chi1 gamma atom: CMAP over (G-CB-CA-C, CB-CA-C-N(i+1)) = (chi1 - 125, psi + 125) deg
GAMMA1 = {"SER": "OG", "CYS": "SG", "THR": "OG1", "VAL": "CG1", "ILE": "CG1"}
CAP = "CAP"
CAP_RESIDUES = {"ACE", "NME", "NH2", "NAC", "CT3"}
ALIAS = {
    "HIE": "HIS",
    "HID": "HIS",
    "HIP": "HIS",
    "HSD": "HIS",
    "HSE": "HIS",
    "HSP": "HIS",
    "HISD": "HIS",
    "HISE": "HIS",
    "HISH": "HIS",
    "CYS2": "CYS",
    "CYX": "CYS",
    "LYSN": "LYS",
}
CMAP_COLUMNS = ["ai", "aj", "ak", "al", "am", "funct"]


@lru_cache(maxsize=4)
def load_library(path=LIBRARY):
    """Return ({'L|X|R': 24x24 grid in kJ/mol}, metadata string)."""
    z = np.load(path)
    grids = {k: z[k].astype(float) for k in z.files if not k.startswith("_")}
    meta = str(z["_meta"][0]) if "_meta" in z.files else ""
    return grids, meta


@lru_cache(maxsize=4)
def load_terminal_cosines(path=TERMINAL_COSINES):
    with open(path) as f:
        data = json.load(f)
    return {k: v for k, v in data.items() if not k.startswith("_")}


def _canonical(resname):
    return ALIAS.get(resname, resname)


def _torsion_mask(dihedrals, quad):
    """Rows of a dihedrals DataFrame that are proper (funct 1/9) torsions over the atom quadruple (either direction)."""
    if dihedrals.empty:
        return pd.Series(False, index=dihedrals.index)
    idx = dihedrals[["ai", "aj", "ak", "al"]].astype(int).to_numpy()
    q = np.array(quad)
    hit = np.all(idx == q, axis=1) | np.all(idx == q[::-1], axis=1)
    return pd.Series(hit, index=dihedrals.index) & dihedrals["funct"].astype(int).isin([1, 9])


def build_backbone_terms(meGO_ensemble, library_path=LIBRARY):
    """
    Assign the coil CMAP to every protein residue with both backbone neighbours and fix the remaining backbone
    torsions. Modifies ``meGO_ensemble.meGO_bonded_interactions[molecule]['dihedrals']`` in place.

    Returns
    -------
    dict
        ``{"meta": str, "molecules": {molecule: {"cmap": DataFrame(ai, aj, ak, al, am, funct),
        "types": [(5 sb_types, 24x24 grid, label)], "removed": int, "added": int, "missing": [str]}}}``
    """
    grids, meta = load_library(library_path)
    psichi = load_library(PSICHI)[0] if os.path.exists(PSICHI) and not os.environ.get("MEGO_NO_PSICHI") else {}
    phichi = (
        load_library(PHICHI)[0] if psichi and os.path.exists(PHICHI) and not os.environ.get("MEGO_NO_PHICHI") else {}
    )
    cosines = load_terminal_cosines()
    terminal = load_library(TERMINAL)[0] if os.path.exists(TERMINAL) and not os.environ.get("MEGO_NO_TERMINAL") else {}
    topo = meGO_ensemble.topology_dataframe
    out = {"meta": meta, "molecules": {}}
    for molecule, moltype in meGO_ensemble.molecule_type_dict.items():
        if moltype != "protein" or molecule not in meGO_ensemble.meGO_bonded_interactions:
            continue
        bonded = meGO_ensemble.meGO_bonded_interactions[molecule]
        mol = topo.loc[topo["molecule_name"] == molecule]
        atom = {
            (int(r), n): (int(i), t) for r, n, i, t in mol[["resnum", "name", "number", "sb_type"]].itertuples(False)
        }
        resname = {int(r): rn for r, rn in mol[["resnum", "resname"]].drop_duplicates().itertuples(False)}
        bonds = set()
        for ai, aj in bonded["bonds"][["ai", "aj"]].astype(int).itertuples(False):
            bonds.add((ai, aj))
            bonds.add((aj, ai))

        def linked(r_prev, r_next):
            c, n = atom.get((r_prev, "C")), atom.get((r_next, "N"))
            return c is not None and n is not None and (c[0], n[0]) in bonds

        dihedrals = bonded["dihedrals"]
        drop = pd.Series(False, index=dihedrals.index)
        cmap_rows, types, added, missing = [], [], [], []
        for r in sorted(resname):
            x = _canonical(resname[r])
            if x in CAP_RESIDUES or (r, "CA") not in atom or (r, "N") not in atom or (r, "C") not in atom:
                continue
            has_left = linked(r - 1, r)
            has_right = linked(r, r + 1)
            left = _canonical(resname[r - 1]) if has_left else None
            right = _canonical(resname[r + 1]) if has_right else None
            phi = [atom[(r - 1, "C")], atom[(r, "N")], atom[(r, "CA")], atom[(r, "C")]] if has_left else None
            psi = [atom[(r, "N")], atom[(r, "CA")], atom[(r, "C")], atom[(r + 1, "N")]] if has_right else None
            g = GAMMA1.get(x, "CG")
            if has_right and x in psichi and (r, g) in atom and (r, "CB") in atom:
                five = [atom[(r, g)], atom[(r, "CB")], atom[(r, "CA")], atom[(r, "C")], atom[(r + 1, "N")]]
                cmap_rows.append([a[0] for a in five] + [1])
                types.append(([a[1] for a in five], psichi[x], f"{resname[r]}{r} psi-chi1"))
                # the grid includes the n=1 chi1 term of aminoacids.rtp ("chi1 rotamer fit"): drop it, keep n=3
                chi1 = _torsion_mask(dihedrals, [atom[(r, n)][0] for n in ("N", "CA", "CB", g)])
                drop |= chi1 & (pd.to_numeric(dihedrals.get("per"), errors="coerce") == 1)
            # (phi', chi1) for HIS/PHE/TYR: fitted on top of the psi-chi1 grid, so only where that grid is applied
            if has_left and has_right and x in phichi and x in psichi and (r, g) in atom and (r, "CB") in atom:
                five = [atom[(r - 1, "C")], atom[(r, "N")], atom[(r, "CA")], atom[(r, "CB")], atom[(r, g)]]
                cmap_rows.append([a[0] for a in five] + [1])
                types.append(([a[1] for a in five], phichi[x], f"{resname[r]}{r} phi-chi1"))
            # uncapped C-terminal carboxylate: (phi, psiT) CMAP over C(-1)-N-CA-C-O2
            ct_key = f"CT|{x}"
            if has_left and not has_right and ct_key in terminal and (r, "O2") in atom:
                five = phi + [atom[(r, "O2")]]
                cmap_rows.append([a[0] for a in five] + [1])
                types.append(([a[1] for a in five], terminal[ct_key], f"{resname[r]}{r} C-term"))
                drop |= _torsion_mask(dihedrals, [a[0] for a in phi])
                for o in ("O1", "O2"):
                    if (r, o) in atom:
                        drop |= _torsion_mask(
                            dihedrals, [atom[(r, n)][0] for n in ("N", "CA", "C")] + [atom[(r, o)][0]]
                        )
                continue
            # uncapped N-terminus: Fourier series on psi of the first residue
            nt_key = f"NT|{x}"
            if not has_left and has_right and nt_key in terminal:
                drop |= _torsion_mask(dihedrals, [a[0] for a in psi])
                for k, phase, mult in terminal[nt_key]:
                    added.append(
                        {
                            "ai": psi[0][0],
                            "aj": psi[1][0],
                            "ak": psi[2][0],
                            "al": psi[3][0],
                            "funct": 9,
                            "phase": round(float(phase), 3),
                            "phi_k": round(float(k), 5),
                            "per": int(mult),
                        }
                    )
                continue
            label = None
            if has_left and has_right:
                lkey = left if f"{left}|{x}|{CAP}" in grids else CAP
                rkey = right if f"{CAP}|{x}|{right}" in grids else CAP
                label = f"{lkey}|{x}|{rkey}"
                if label not in grids:
                    label = None
            if label is not None:
                five = phi + [psi[-1]]
                cmap_rows.append([a[0] for a in five] + [1])
                types.append(([a[1] for a in five], grids[label], f"{resname[r]}{r} {label}"))
                for quad in (phi, psi):
                    drop |= _torsion_mask(dihedrals, [a[0] for a in quad])
                continue
            # no CMAP: keep existing phi/psi terms, add the original rtp cosines where none (or only the
            # zero-strength gd_cmap placeholders of multi-ego-basic.ff) are defined
            for kind, quad in (("phi", phi), ("psi", psi)):
                if quad is None:
                    continue
                present = _torsion_mask(dihedrals, [a[0] for a in quad])
                if present.any() and (dihedrals.loc[present, "phi_k"].astype(float).abs() > 0).any():
                    continue
                drop |= present
                terms = cosines.get(resname[r], cosines.get(x, {})).get(kind, [])
                if not terms:
                    missing.append(f"{resname[r]}{r} {kind}")
                for t in terms:
                    added.append(
                        {
                            "ai": quad[0][0],
                            "aj": quad[1][0],
                            "ak": quad[2][0],
                            "al": quad[3][0],
                            "funct": 1,
                            "phase": t["phase"],
                            "phi_k": t["k"],
                            "per": t["mult"],
                        }
                    )
        removed = int(drop.sum())
        dihedrals = dihedrals.loc[~drop]
        if added:
            dihedrals = pd.concat([dihedrals, pd.DataFrame(added)], ignore_index=True)
        bonded["dihedrals"] = dihedrals.reset_index(drop=True)
        out["molecules"][molecule] = {
            "cmap": pd.DataFrame(cmap_rows, columns=CMAP_COLUMNS),
            "types": types,
            "removed": removed,
            "added": len(added),
            "missing": missing,
        }
    return out


def write_cmap_itp(backbone_terms, path, header=""):
    """Write the [ cmaptypes ] of all molecules (24x24 grids, phi outer loop, from -180 deg)."""
    lines = [
        header.rstrip(),
        "; coil CMAP (multiego/cmap.py): " + backbone_terms["meta"],
        "; coil target: Neighbor-Dependent Ramachandran Distributions (NDRD, TCB), https://dunbrack.fccc.edu/lab/ndrd",
        "; Ting et al., PLoS Comput Biol 6:e1000763 (2010). NDRD is distributed under CC BY 4.0",
        "; (https://creativecommons.org/licenses/by/4.0/). These CMAPs are adapted from it: NDRD densities smoothed and",
        "; combined with bare multi-eGO distributions (see multi-eGO tools/coil_cmap). Keep this notice when sharing.",
        "",
        "[ cmaptypes ]",
        "",
    ]
    for molecule, data in backbone_terms["molecules"].items():
        for five, grid, label in data["types"]:
            v = np.asarray(grid, float).ravel()
            rows = [v[i:j] for i, j in zip(range(0, len(v), 10), range(10, len(v) + 10, 10))]
            body = "\\\n".join(" ".join(f"{x:.6f}" for x in row) for row in rows)
            lines.append(f"; {molecule} {label}\n" + " ".join(five) + " 1 24 24\\\n" + body + "\n")
    with open(path, "w") as f:
        f.write("\n".join(lines))
