"""Fit the chain-terminal backbone terms of the mg prior to the CHARMM36m zwitterionic reference peptides.

N-terminus (nt_X = H3N+-X-A-A-NME): psi1 = N-CA-C-N(2) of the first residue has no phi partner, so it gets a 1D
correction V_N(psi) = -kT ln(p_aa / p_bare), written as a Fourier series (GROMACS type 9, n = 1..NF).
C-terminus (ct_X = Ac-A-A-X-COO-): a CMAP over C(i-1)-N-CA-C-O2, V_C(phi, psiT) = -kT ln(p_aa / p_bare) with psiT pooled
over both carboxylate oxygens (both distributions are then 180-deg periodic in psiT, so applying the grid to O2 alone is
exact).
p_bare = mg prior without the terminal torsion terms (mg/runs/*/bare); T = 300 K; same smoothing / floor / clip as the coil
library (tools/coil_cmap): sigma 7.5 deg, floor 0.01 x uniform, |V| <= 6 kT, gauge zero mean under the target.

python fit/fit_termini.py  -> fit/terminal_300K.npz, fit/fit_report.txt, fit/fit_termini.png
TARGET=amber python fit/fit_termini.py -> the same files with suffix _amber (target Amber ff19SB/OPC peptides)

Experimental correction (Amber target only; EXPCORR=0 to skip): the C-terminal phi of Amber is too PPII for Ser, Thr,
Ile and Val (3J(HN,Ha) 6.41/6.79/7.02/7.17 Hz vs 7.57/8.25/7.45/7.61 Hz for the AX dipeptides of Hagarman et al. 2006);
Cys, Phe, Trp and Tyr have no C-terminal data and are moved to an assumed 7.5 Hz. For these residues the target
frames are reweighted by maximum entropy, w = exp(-lam J(phi)), with lam such that the mean 3J(HN,Ha) (average of four
Karplus sets) equals the experimental value; the CMAP is then fitted to the reweighted target.
"""

import os

import numpy as np

TGT = os.environ.get("TARGET", "aa")  # aa = CHARMM36m, amber = ff19SB/OPC
TAG = "" if TGT == "aa" else f"_{TGT}"
R = 0.0083144626
T = 300.0
kT = R * T
SIG, FLOOR, VMAX, NF = 7.5, 0.01, 6.0, 6
NB = 72
CEN = -177.5 + 5.0 * np.arange(NB)
AA = "ARNDCQEGHILKMFPSTWYV"
THREE = dict(
    A="ALA",
    R="ARG",
    N="ASN",
    D="ASP",
    C="CYS",
    Q="GLN",
    E="GLU",
    G="GLY",
    H="HIS",
    I="ILE",
    L="LEU",
    K="LYS",
    M="MET",
    F="PHE",
    P="PRO",
    S="SER",
    T="THR",
    W="TRP",
    Y="TYR",
    V="VAL",
)
L = lambda s, n: dict(np.load(f"fit/ang/{s}_{n}.npz"))
# C-terminal 3J(HN,Ha) targets, Hz (user decisions 6 Dec 2026). S T I V: Hagarman et al. J Phys Chem B 110:6979 (2006),
# AX dipeptides. C F W Y: no C-terminal data found -> assumed 7.5 Hz (Amber 6.6-7.1, the measured non-Ala AX are 7.1-8.3).
EXPCORR = (
    {"S": 7.57, "T": 8.25, "I": 7.45, "V": 7.61, "C": 7.5, "F": 7.5, "W": 7.5, "Y": 7.5}
    if (TGT == "amber" and os.environ.get("EXPCORR", "1") != "0")
    else {}
)
# 3J(HN,Ha) Karplus (A, B, C, theta): Vuister-Bax 93, Wang-Bax 96, Hu-Bax 97, Vogeli 07
KARPLUS = [(6.51, -1.76, 1.60, -60), (6.98, -1.38, 1.72, -60), (7.09, -1.42, 1.55, -60), (7.97, -1.26, 0.63, -60)]


def j_hnha(phi):
    c = [np.cos(np.radians(np.asarray(phi) + th)) for *_, th in KARPLUS]
    return np.mean([a * ci**2 + b * ci + cc for (a, b, cc, _), ci in zip(KARPLUS, c)], axis=0)


def maxent(phi, jexp):
    """frame weights exp(-lam J) whose mean J equals jexp; returns (w, lam, n_eff fraction)"""
    J = j_hnha(phi)
    d = J - J.mean()
    f = lambda lam: (np.exp(-lam * d) * J).sum() / np.exp(-lam * d).sum() - jexp
    lo, hi = -5.0, 5.0
    for _ in range(100):  # bisection; f decreases with lam
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    lam = 0.5 * (lo + hi)
    w = np.exp(-lam * d)
    w /= w.sum()
    return w, lam, 1.0 / (w**2).sum() / len(w)


def kern():
    d = np.minimum(np.arange(NB), NB - np.arange(NB)) * 5.0
    k = np.exp(-0.5 * (d / SIG) ** 2)
    return k / k.sum()


K1 = kern()


def h1(x, w=None):
    i = np.floor((np.asarray(x) + 180) / 5).astype(int) % NB
    H = np.bincount(i, weights=w, minlength=NB).astype(float)
    return H / H.sum()


def h2(x, y, w=None):
    i = np.floor((np.asarray(x) + 180) / 5).astype(int) % NB
    j = np.floor((np.asarray(y) + 180) / 5).astype(int) % NB
    H = np.zeros((NB, NB))
    np.add.at(H, (i, j), 1.0 if w is None else w)
    return H / H.sum()


def sm1(P):
    P = np.maximum(np.fft.irfft(np.fft.rfft(P) * np.fft.rfft(K1), n=NB), 0)
    return P / P.sum()


def sm2(P):
    P = np.maximum(np.fft.irfft2(np.fft.rfft2(P) * np.fft.rfft2(np.outer(K1, K1)), s=P.shape), 0)
    return P / P.sum()


def jsd(p, q):
    p, q = p.ravel() + 1e-12, q.ravel() + 1e-12
    p, q = p / p.sum(), q / q.sum()
    m = 0.5 * (p + q)
    return 0.5 * (np.sum(p * np.log2(p / m)) + np.sum(q * np.log2(q / m)))


def downsample(V):
    Vc = 0.25 * (V + np.roll(V, 1, 0) + np.roll(V, 1, 1) + np.roll(np.roll(V, 1, 0), 1, 1))
    return Vc[::3, ::3]


def bil(G, phi, psi):
    x, y = (phi + 180) / 15.0, (psi + 180) / 15.0
    i, j = np.floor(x).astype(int) % 24, np.floor(y).astype(int) % 24
    fx, fy = x - np.floor(x), y - np.floor(y)
    return (
        G[i, j] * (1 - fx) * (1 - fy)
        + G[(i + 1) % 24, j] * fx * (1 - fy)
        + G[i, (j + 1) % 24] * (1 - fx) * fy
        + G[(i + 1) % 24, (j + 1) % 24] * fx * fy
    )


def fourier_fit(V, w):
    """weighted least squares V(x) ~ c0 + sum_n a_n cos(nx) + b_n sin(nx) -> type 9 terms [(k, phase_deg, n)]"""
    x = np.radians(CEN)
    cols = [np.ones(NB)] + [f(n * x) for n in range(1, NF + 1) for f in (np.cos, np.sin)]
    A = np.array(cols).T
    sw = np.sqrt(w)
    c = np.linalg.lstsq(A * sw[:, None], V * sw, rcond=None)[0]
    terms = []
    for n in range(1, NF + 1):
        a, b = c[2 * n - 1], c[2 * n]
        k = np.hypot(a, b)
        # a cos + b sin = k cos(nx - d) = k (1 + cos(nx - d)) - k
        terms.append((float(k), float(np.degrees(np.arctan2(b, a))), n))
    return terms


def vfour(terms, x):
    x = np.radians(np.asarray(x))
    return sum(k * (1 + np.cos(n * x - np.radians(d))) for k, d, n in terms)


out, rep = {}, []
P = rep.append
P(f"T={T} K, sigma {SIG}, floor {FLOOR}, |V|<={VMAX} kT, Fourier n<={NF}. JSD in bits, 5-deg bins (2D: 5x5).")
P(
    "N-term psi1:  JSD(aa, mg full)  JSD(aa, bare)  JSD(aa, bare+V_N)   | C-term (phi,psiT) 2D: full bare bare+V_C | "
    "phi 1D: full new | psiT 1D: full new"
)
figs = {}
for x in AA:
    # ---------------- N-terminus
    a, b, f = L(TGT, f"nt_{x}"), L("mgbare", f"nt_{x}"), L("mgfull", f"nt_{x}")
    pa, pb = sm1(h1(a["psi1"])), sm1(h1(b["psi1"]))
    fl = FLOOR / NB
    V = -kT * np.log((pa + fl) / (pb + fl))
    V -= (pa * V).sum()
    V = np.clip(V, -VMAX * kT, VMAX * kT)
    terms = fourier_fit(V, 0.5 * (pa + pb) + fl)
    w = np.exp(-vfour(terms, b["psi1"]) / kT)
    pn = h1(b["psi1"], w)
    jn = (jsd(h1(a["psi1"]), h1(f["psi1"])), jsd(h1(a["psi1"]), h1(b["psi1"])), jsd(h1(a["psi1"]), pn))
    neff_n = w.sum() ** 2 / (w**2).sum() / len(w)
    out[f"NT|{THREE[x]}"] = np.array(terms, dtype=np.float64)  # rows (k kJ/mol, phase deg, n)
    # ---------------- C-terminus
    A, B, F = L(TGT, f"ct_{x}"), L("mgbare", f"ct_{x}"), L("mgfull", f"ct_{x}")
    pool = lambda D: (np.r_[D["phi4"], D["phi4"]], np.r_[D["psiTa"], D["psiTb"]])
    wA = None
    if x in EXPCORR:
        wA, lam, ne = maxent(A["phi4"], EXPCORR[x])
        P(
            f"   exp correction {x}: 3J(HN,Ha) {j_hnha(A['phi4']).mean():.2f} -> {EXPCORR[x]:.2f} Hz, lam {lam:+.3f}/Hz, "
            f"n_eff {ne:.2f}"
        )
        wA = np.r_[wA, wA]
    PA, PB = sm2(h2(*pool(A), wA)), sm2(h2(*pool(B)))
    fl2 = FLOOR / NB**2
    V2 = -kT * np.log((PA + fl2) / (PB + fl2))
    V2 -= (PA * V2).sum()
    V2 = np.clip(V2, -VMAX * kT, VMAX * kT)
    Gd = downsample(V2)
    Gd = 0.5 * (Gd + np.roll(Gd, 12, axis=1))  # enforce psiT 180-deg periodicity exactly
    phB, psB = pool(B)
    wc = np.exp(-bil(Gd, phB, psB) / kT)  # both pooled copies carry the same weight because Gd is 180-periodic
    hA, hF, hB = h2(*pool(A), wA), h2(*pool(F)), h2(*pool(B))
    hN = h2(phB, psB, wc)
    jc = (jsd(hA, hF), jsd(hA, hB), jsd(hA, hN))
    j1 = (jsd(hA.sum(1), hF.sum(1)), jsd(hA.sum(1), hN.sum(1)), jsd(hA.sum(0), hF.sum(0)), jsd(hA.sum(0), hN.sum(0)))
    wcs = np.exp(-bil(Gd, B["phi4"], B["psiTb"]) / kT)
    neff_c = wcs.sum() ** 2 / (wcs**2).sum() / len(wcs)
    if x in EXPCORR:
        P(f"   {x} 3J(HN,Ha) of bare+V_C (reweighted): {(wcs * j_hnha(B['phi4'])).sum() / wcs.sum():.2f} Hz")
    out[f"CT|{THREE[x]}"] = Gd.astype(np.float32)
    P(
        f"{x}  {jn[0]:.3f} {jn[1]:.3f} {jn[2]:.3f}  neff {neff_n:.2f}  |  {jc[0]:.3f} {jc[1]:.3f} {jc[2]:.3f}  neff {neff_c:.2f}"
        f" | {j1[0]:.3f} {j1[1]:.3f} | {j1[2]:.3f} {j1[3]:.3f}   NT k={max(t[0] for t in terms):.1f} CT range "
        f"{Gd.min():.1f}..{Gd.max():.1f}"
    )
    figs[x] = (h1(a["psi1"]), h1(f["psi1"]), pn, hA.sum(1), hF.sum(1), hN.sum(1), hA.sum(0), hF.sum(0), hN.sum(0))

tdesc = "CHARMM36m TIP3P" if TGT == "aa" else "Amber ff19SB OPC"
meta = (
    f"T_fit={T} sigma={SIG} floor={FLOOR} vmax={VMAX} nfourier={NF}; target {tdesc} 0.15 M NaCl 300 K "
    f"zwitterionic peptides nt_X=H3N+-X-AA-NHMe, ct_X=Ac-AA-X-COO- (200 ns each); bare = multi-eGO 4fd91b81 mg "
    f"without terminal torsions. NT|X rows (k kJ/mol, phase deg, n) type 9 on N-CA-C-N(+1) of the first residue; "
    f"CT|X 24x24 CMAP (phi outer, from -180) on C(-1)-N-CA-C-O2 of the last residue, kJ/mol"
    + (
        f"; CT target max-ent reweighted to C-terminal 3J(HN,Ha) of Hagarman 2006 for {sorted(EXPCORR)}"
        if EXPCORR
        else ""
    )
)
np.savez_compressed(f"fit/terminal_300K{TAG}.npz", **out, _meta=np.array([meta]))
open(f"fit/fit_report{TAG}.txt", "w").write("\n".join(rep) + "\n")
print("\n".join(rep))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, ax = plt.subplots(20, 3, figsize=(11, 40))
for r, x in enumerate(AA):
    v = figs[x]
    for c, (i, t) in enumerate(((0, "N-term ψ1"), (3, "C-term φ"), (6, "C-term ψT"))):
        ax[r, c].plot(CEN, v[i], "k", lw=1.5, label=TGT)
        ax[r, c].plot(CEN, v[i + 1], "tab:blue", lw=1, label="mg now")
        ax[r, c].plot(CEN, v[i + 2], "tab:red", lw=1.5, label="mg fitted")
        ax[r, c].set_title(f"{x} {t}", fontsize=9)
        ax[r, c].set_xlim(-180, 180)
        ax[r, c].set_xticks(range(-180, 181, 90))
ax[0, 0].legend(fontsize=7)
fig.tight_layout()
fig.savefig(f"fit/fit_termini{TAG}.png", dpi=70)
