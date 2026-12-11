"""Direct MD check of the Amber-fitted terminal terms: mg 'newamb' runs vs Amber ff19SB/OPC (target), with mg old
(full: old terminal cosines) and mg new (c36m fit) for reference.  -> fit/validate_amber.txt
The Amber Met reference is the 2 fs rerun (4 fs + HMR crashed for Met)."""

import numpy as np

e = np.linspace(-180, 180, 37)


def h(x):
    c, _ = np.histogram(x, e)
    c = c + 1e-3 * c.sum() / 36
    return c / c.sum()


def jsd(p, q):
    m = 0.5 * (p + q)
    return 0.5 * (p * np.log(p / m)).sum() + 0.5 * (q * np.log(q / m)).sum()


L = lambda s, n: dict(np.load(f"fit/ang/{s}_{n}.npz"))
pT = lambda D: np.r_[D["psiTa"], D["psiTb"]]
S = ("mgfull", "mgnew", "mgamb")
K = [
    ("N psi1", "nt", lambda D: D["psi1"]),
    ("N phi2", "nt", lambda D: D["phi2"]),
    ("N chi1", "nt", lambda D: D.get("chi1_1")),
    ("C phi", "ct", lambda D: D["phi4"]),
    ("C psiT", "ct", pT),
    ("C psi3", "ct", lambda D: D["psi3"]),
    ("C chi1", "ct", lambda D: D.get("chi1_4")),
]
rows = [
    "JSD vs Amber ff19SB/OPC (nats, 10-deg bins); columns per torsion: mg old | mg c36m-fit | mg Amber-fit",
    "res  " + "".join(f"{k:>20s}" for k, _, _ in K),
]
tot = {k: np.zeros(3) for k, _, _ in K}
cnt = {k: 0 for k, _, _ in K}
for x in "ARNDCQEGHILKMFPSTWYV":
    r = f"{x}    "
    for k, t, f in K:
        a = f(L("amber", f"{t}_{x}"))
        if a is None:
            r += f"{'-':>20s}"
            continue
        v = [jsd(h(a), h(f(L(s, f"{t}_{x}")))) for s in S]
        tot[k] += v
        cnt[k] += 1
        r += "    " + " ".join(f"{u:.3f}" for u in v) + " "
    rows.append(r)
rows.append("mean " + "".join("    " + " ".join(f"{u / cnt[k]:.3f}" for u in tot[k]) + " " for k, _, _ in K))
rows.append("(psi1/phi/psiT are fitted; phi2, psi3 = neighbours; chi1 not fitted)")
open("fit/validate_amber.txt", "w").write("\n".join(rows) + "\n")
print("\n".join(rows))
