"""Build zwitterionic terminal reference peptides (heavy atoms; pdb2gmx adds H).
  nt_X : H3N+-X-A-A-NME      (N-terminal residue X)
  ct_X : ACE-A-A-X-COO-      (C-terminal residue X)
Built as [G]-seq-[G] with PeptideBuilder (extended), the capping Gly cut to ACE (CA,C,O) / NME (N,CA); C-term gets OXT.
usage: python build.py <nt_X|ct_X> <out.pdb> [charmm|amber]   (HIS -> HSD / HID)"""

import sys
import PeptideBuilder
from Bio.PDB import PDBIO
from PeptideBuilder import Geometry

name, out = sys.argv[1], sys.argv[2]
mode = sys.argv[3] if len(sys.argv) > 3 else "mg"
charmm = mode in ("charmm", "amber")
kind, x = name.split("_")
full = x + "AAG" if kind == "nt" else "GAA" + x
geos = []
for aa in full:
    g = Geometry.geometry(aa)
    g.phi, g.psi_im1 = -120.0, 130.0
    geos.append(g)
s = PeptideBuilder.initialize_res(geos[0])
for g in geos[1:]:
    PeptideBuilder.add_residue(s, g)
chain = list(s[0])[0]
res = list(chain)
if kind == "nt":
    cap = {len(res) - 1: ("NME", {"N", "CA"})}
else:
    cap = {0: ("ACE", {"CA", "C", "O"})}
    PeptideBuilder.add_terminal_OXT(s)
for k, r in enumerate(res):
    if k in cap:
        nm, keep = cap[k]
        for a in [a.get_id() for a in r if a.get_id() not in keep]:
            r.detach_child(a)
        r.resname = nm
    elif charmm and r.resname == "HIS":
        r.resname = "HSD" if mode == "charmm" else "HID"
    if kind == "nt":
        for a in [a.get_id() for a in r if a.get_id() == "OXT"]:
            r.detach_child(a)
io = PDBIO()
io.set_structure(s)
io.save(out)
if charmm:  # CHARMM caps call the methyl carbon CH3; Amber: ACE CH3, NME C

    def cap(ln):
        if ln.startswith(("ATOM", "HETATM")) and ln[17:20] in ("ACE", "NME") and ln[12:16].strip() == "CA":
            return ln[:12] + (" C  " if (mode == "amber" and ln[17:20] == "NME") else " CH3") + ln[16:]
        return ln

    lines = [cap(ln) for ln in open(out)]
    open(out, "w").writelines(lines)
