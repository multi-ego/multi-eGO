# terminal — backbone terms for uncapped chain termini

multi-eGO (`src/multiego/cmap.py`) gives uncapped termini their own backbone terms from `src/multiego/data/terminal_300K.npz`:
- **N-terminus** (`NT|<RES>`): a type-9 Fourier series (n = 1..6) on ψ1 = N-CA-C-N(+1) of the first residue. This replaces the old rtp ψ cosines.
- **C-terminus** (`CT|<RES>`): a 24×24 CMAP on C(−1)-N-CA-C-O2, i.e. (φ, ψT) of the last residue. It replaces:
  - the old rtp φ cosines;
  - the `aminoacids.c.tdb` N-CA-C-O1/O2 cosines.

  The grid is 180°-periodic in ψT, so putting it on O2 alone treats both oxygens alike.

`MEGO_NO_TERMINAL=1` restores the old terminal cosines.

## Target and fit
- **Reference set:** 40 zwitterionic peptides, 200 ns each, 300 K, 0.15 M NaCl:
  - `nt_X` = H3N+-X-Ala-Ala-NHMe;
  - `ct_X` = Ac-Ala-Ala-X-COO−.
- **Target: Amber ff19SB/OPC.** It replaced CHARMM36m as the target on 6 Dec 2026.
  - **φ of the C-terminal residue:** CHARMM36m makes the last residue too β. For Ala its 3J(HN,Hα) is 8.1 Hz, against 6.5–6.6 Hz measured for Ala3–Ala7 (Graf et al. 2007); Amber gives 6.5 Hz.
  - **χ1 of the terminal residues:** CHARMM36m has a parameter artefact. The terminal CC and NH3 atoms have no specific CT1-CT2 torsions, so the C-terminal χ1 is frozen and the N-terminal χ1 is floppy.
  - **Residue dependence of the C-terminal φ:** neither force field reproduces it. For the AX dipeptides of Hagarman et al. 2006, Amber gives RMSD 0.72 Hz and r 0.29; Ser and Thr come out about 1.2–1.5 Hz too low.
- **Experimental correction (C-terminal φ, 8 residue types):** for these types the Amber target frames are reweighted by maximum entropy, w = exp(−λ J(φ)), so that the mean 3J(HN,Hα) reaches a target value. J(φ) is the mean of four Karplus sets. Set `EXPCORR=0` to fit without it.

  | residue | target (Hz) | source | Amber | mg after correction (direct MD) | β (φ < −90°), Amber → mg |
  |---|---|---|---|---|---|
  | Ser | 7.57 | Hagarman AS | 6.41 | 7.58 | 0.35 → 0.57 |
  | Thr | 8.25 | Hagarman AT | 6.79 | 8.21 | 0.42 → 0.71 |
  | Ile | 7.45 | Hagarman AI | 7.02 | 7.49 | 0.40 → 0.51 |
  | Val | 7.61 | Hagarman AV | 7.17 | 7.66 | 0.46 → 0.57 |
  | Cys | 7.5 | assumed: no C-terminal data found | 6.56 | 7.49 | 0.34 → 0.53 |
  | Phe | 7.5 | assumed | 6.77 | 7.53 | 0.41 → 0.57 |
  | Trp | 7.5 | assumed | 7.06 | 7.56 | 0.47 → 0.58 |
  | Tyr | 7.5 | assumed | 6.92 | 7.54 | 0.46 → 0.59 |

  Effective sample size after reweighting: 0.67 (Thr) to 0.96. The other 12 residue types stay plain Amber. Against the 8 Hagarman AX values the RMSD drops from 0.68 to 0.17 Hz (r 0.24 → 0.95; partly by construction, since four of the eight are fitted).
- **Fit:** `fit_termini.py`, run with `TARGET=amber`.
  - The correction is V = −kT ln(p_target / p_bare). The bare mg runs are generated with the terminal torsions removed (`strip_termini.py`).
  - Smoothing σ 7.5°, floor 0.01, |V| ≤ 6 kT.
- **Direct MD check:** `validate_amber.py`. Mean JSD between mg and Amber, before → after:

  | torsion | old terms | Amber fit |
  |---|---|---|
  | ψ1 | 0.083 | 0.002 |
  | C-terminal φ | 0.118 | 0.003 |
  | ψT | 0.038 | 0.002 |

## Scripts
Run everything from a work directory. Copy `mdp_charmm/` to `aa/mdp` and `mdp_amber/` to `amber/mdp`.

| script | what it does |
|---|---|
| `build.py <name> <pdb> <amber\|charmm>` | builds an extended peptide (PeptideBuilder) |
| `setup_amber.sh <name>` | ff19SB + OPC topology, box, ions, em.tpr, in `amber/runs/<name>` |
| `setup_aa.sh <name>` | CHARMM36m + TIP3P set-up (the earlier target) |
| `setup_mg.sh <name>`, `strip_termini.py` | mg full and bare topologies |
| `extract_term.py <name> <gro> <xtc> <out>` | writes ψ1, φ2, ψ2, χ1 (`nt_X`) or φ4, ψTa, ψTb, φ3, ψ3, χ1 (`ct_X`) to `<out>.npz`, skipping the first 1 ns |
| `fit_termini.py` | the fit, reading `fit/ang/{amber,mgbare,mgfull}_<name>.npz` |
| `validate_amber.py` | the direct MD check |

Running notes:
- OPC has virtual sites, so the md step needs `-update cpu` on GPUs.
- With HMR ×3 and a 4 fs step, Met crashed ("Too many LINCS warnings"). Use `mdp_amber/md_2fs.mdp` for Met: 2 fs, 100 ns.

Full record: meGO `termini/README.md` (project notes, 5–6 Dec 2026).
