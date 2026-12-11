"""Terminal dihedrals of one run with gmx angle -> <out>.npz (deg).
nt_X (X1 A2 A3 NME4): psi1, chi1_1, phi2, psi2.   ct_X (ACE1 A2 A3 X4): phi4, psiTa, psiTb (N CA C O1/O2), chi1_4, phi3, psi3.
usage: python extract_term.py <name> <gro> <xtc> <out_prefix>"""

import subprocess
import sys
import numpy as np

GMX = __import__("os").environ.get("GMX", "gmx_mpi")
name, gro, xtc, out = sys.argv[1:5]
G1 = {"SER": "OG", "CYS": "SG", "THR": "OG1", "VAL": "CG1", "ILE": "CG1"}
atoms, rn = {}, {}
for i, l in enumerate(open(gro).readlines()[2:-1], start=1):
    r, n = int(l[0:5]), l[10:15].strip()
    nm = l[5:10].strip()
    if len(nm) == 4 and nm[0] in "NC":  # Amber terminal residue names NALA / CALA
        nm = nm[1:]
    rn[r] = {"HSD": "HIS", "HID": "HIS", "HIE": "HIS"}.get(nm, nm)
    atoms[(r, {"OT1": "O1", "OT2": "O2", "OXT": "O2", "OC1": "O1", "OC2": "O2"}.get(n, n))] = i
if (4, "O1") not in atoms and (4, "O") in atoms and (4, "O2") in atoms:  # Amber C-terminal residue: O / OXT
    atoms[(4, "O1")] = atoms[(4, "O")]
d = {}
if name.startswith("nt"):
    d["psi1"] = [(1, "N"), (1, "CA"), (1, "C"), (2, "N")]
    d["phi2"] = [(1, "C"), (2, "N"), (2, "CA"), (2, "C")]
    d["psi2"] = [(2, "N"), (2, "CA"), (2, "C"), (3, "N")]
    t = 1
else:
    d["phi4"] = [(3, "C"), (4, "N"), (4, "CA"), (4, "C")]
    d["psiTa"] = [(4, "N"), (4, "CA"), (4, "C"), (4, "O1")]
    d["psiTb"] = [(4, "N"), (4, "CA"), (4, "C"), (4, "O2")]
    d["phi3"] = [(2, "C"), (3, "N"), (3, "CA"), (3, "C")]
    d["psi3"] = [(3, "N"), (3, "CA"), (3, "C"), (4, "N")]
    t = 4
if rn[t] not in ("GLY", "ALA", "PRO"):
    d[f"chi1_{t}"] = [(t, "N"), (t, "CA"), (t, "CB"), (t, G1.get(rn[t], "CG"))]
names = list(d)
with open(out + ".ndx", "w") as f:
    f.write("[ dih ]\n" + "".join(" ".join(str(atoms[a]) for a in d[n]) + "\n" for n in names))
subprocess.run(
    [
        GMX,
        "angle",
        "-f",
        xtc,
        "-n",
        out + ".ndx",
        "-type",
        "dihedral",
        "-all",
        "-ov",
        out + "_ang.xvg",
        "-od",
        out + "_d.xvg",
        "-b",
        "1000",
    ],
    input=b"0\n",
    check=True,
    capture_output=True,
)
a = np.loadtxt(out + "_ang.xvg", comments=("#", "@"), dtype=np.float32)
np.savez(out + ".npz", **{n: a[:, 2 + i] for i, n in enumerate(names)}, resname=rn[t])
for s in ("_ang.xvg", "_d.xvg", ".ndx"):
    __import__("os").remove(out + s)
print(out, a.shape[0])
