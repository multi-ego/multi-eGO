"""Remove the backbone torsion terms of the chain-terminal residues from a multi-eGO MG topology:
psi of an uncapped first residue (N CA C N+1), phi of an uncapped last residue (C-1 N CA C) and the carboxylate
torsions N CA C O1/O2 (aminoacids.c.tdb [COO-]). CMAPs, chi terms and everything else are kept.
usage: python strip_termini.py <topol_mego.top> <out.top>"""

import sys

CAPS = {"ACE", "NME", "NH2"}
top, out = sys.argv[1], sys.argv[2]
lines = open(top).readlines()
atoms, sec = {}, None
for line in lines:
    s = line.split(";")[0].strip()
    if s.startswith("["):
        sec = s.strip("[] ").strip()
    elif sec == "atoms" and s and not s.startswith("#"):
        t = s.split()
        atoms[int(t[0])] = (int(t[2]), t[3], t[4])
res = sorted({(r, n) for r, n, _ in atoms.values()})
first = res[0] if res[0][1] not in CAPS else None
last = res[-1] if res[-1][1] not in CAPS else None
kept, removed, sec = [], [], None
for line in lines:
    s = line.split(";")[0].strip()
    if s.startswith("["):
        sec = s.strip("[] ").strip()
    elif sec == "dihedrals" and s and not s.startswith("#"):
        t = s.split()
        if len(t) >= 5 and t[4] in ("1", "9"):
            a = [atoms[int(x)] for x in t[:4]]
            names = tuple(x[2] for x in a)
            hit = None
            if first and names == ("N", "CA", "C", "N") and a[1][0] == first[0]:
                hit = f"{first[1]}{first[0]} psi"
            elif last and names == ("C", "N", "CA", "C") and a[2][0] == last[0]:
                hit = f"{last[1]}{last[0]} phi"
            elif last and names[:3] == ("N", "CA", "C") and names[3] in ("O1", "O2", "OXT") and a[1][0] == last[0]:
                hit = f"{last[1]}{last[0]} psiT({names[3]})"
            if hit:
                removed.append(hit + " " + " ".join(t[4:]))
                continue
    kept.append(line)
open(out, "w").writelines(kept)
print(out, "removed:", "; ".join(removed) if removed else "nothing")
