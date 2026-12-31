import pandas as pd
import os
from .model_config import config

mg_OO_c12_rep = 7.5e-7
mg_OMOM_c12_rep = 2.5e-6  # This might be shifted down looking at ATDhisto
mg_HH_c12_rep = 1.2e-8
mg_ON_c12_rep = 7.5e-7
mg_NN_c12_rep = 2.5e-5

mg_HO_sigma = 0.169500
mg_eps_HO = 0.15


eps_O = 0.085
eps_OM = 0.085
eps_OA = 0.085
eps_N = 0.085
eps_NT = 0.085
eps_NL = 0.085
eps_NR = 0.085
eps_NZ = 0.085
eps_NE = 0.085
eps_C = 0.085
eps_CZ = 0.085
eps_CH = 0.15
eps_CH1 = 0.07
eps_CH1t = 0.085
eps_CAH = 0.085
eps_CH2 = 0.13
eps_CAH2 = 0.15
eps_CH3 = 0.13
eps_CH2r = 0.085
eps_S = 0.085
eps_SH = 0.085
eps_CH3p = 0.00
eps_P = 0.00
eps_OE = 0.00
eps_CR1 = 0.00
eps_H = 0.00
eps_C0 = 0.00

# Dataframe with atom types and associated parameters
gromos_atp = pd.DataFrame(
    {
        "name": [
            "O",
            "OS",
            "OM",
            "OA",
            "OAr",
            "N",
            "NT",
            "NL",
            "NR",
            "NRd",
            "NZ",
            "NE",
            "C",
            "CR",
            "CS",
            "CZ",
            "CH",
            "CH1",
            "CH1b",
            "CH1t",
            "CAH",
            "CH2",
            "CH2b",
            "CH2t",
            "CAH2",
            "CH3",
            "CH3t",
            "CH3b",
            "CH2r",
            "S",
            "SM",
            "SH",
            "CH3p",
            "P",
            "OE",
            "CR1",
            "H",
            "C0",
        ],
        "at.num": [8, 8, 8, 8, 8, 7, 7, 7, 7, 7, 7, 7, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6,  6, 6, 6, 6, 6, 6, 16, 16, 16, 6, 15, 8, 6, 1, 20],
        "rc_c12": [
            2.5 * 0.262134**12,  # "O",   2.631580e-07
            2.5 * 0.262134**12,  # "OS",   2.631580e-07
            2.5 * 0.253061**12,  # "OM",  1.724403e-07
            2.5 * 0.276621**12,  # "OA",  5.018430e-07
            2.5 * 0.276621**12,  # "OAr",  5.018430e-07
            2.5 * 0.289746**12,  # "N",   8.752940e-07
            2.5 * 0.317224**12,  # "NT",  2.596154e-06
            2.5 * 0.289746**12,  # "NL",  8.752940e-07
            2.5 * 0.303155**12,  # "NR",  1.506347e-06
            2.5 * 0.303155**12,  # "NRd",  1.506347e-06
            2.5 * 0.289746**12,  # "NZ",  8.752940e-07
            2.5 * 0.289746**12,  # "NE",  8.752940e-07
            2.5 * 0.317248**12,  # "C",   2.598570e-06
            2.5 * 0.317248**12,  # "CR",   2.598570e-06
            2.5 * 0.317248**12,  # "CS",   2.598570e-06
            2.5 * 0.317248**12,  # "CZ",   2.598570e-06
            2.5 * 0.317248**12,  # "CH",  2.598570e-06
            2.5 * 0.415167**12,  # "CH1", 6.555574e-05
            2.5 * 0.415167**12,  # "CH1b", 6.555574e-05
            2.5 * 0.415167**12,  # "CH1t", 6.555574e-05
            2.5 * 0.415167**12,  # "CAH", 6.555574e-05
            2.5 * 0.368035**12,  # "CH2", 1.543890e-05
            2.5 * 0.368035**12,  # "CH2b", 1.543890e-05
            2.5 * 0.368035**12,  # "CAH2",1.543890e-05
            2.5 * 0.350505**12,  # "CH3", 8.595562e-06
            2.5 * 0.350505**12,  # "CH3t", 8.595562e-06
            2.5 * 0.350505**12,  # "CH3b", 8.595562e-06
            2.5 * 0.368035**12,  # "CH2t",1.543890e-05
            2.5 * 0.360236**12,  # "CH2r",1.193966e-05
            2.5 * 0.318498**12,  # "S",   2.724050e-06
            2.5 * 0.318498**12,  # "SM",   2.724050e-06
            2.5 * 0.318498**12,  # "SH",   2.724050e-06
            2.5 * 0.350981**12,  # "CH3p",8.736473e-06
            2.5 * 0.328121**12,  # "P",   3.893600e-06
            2.5 * 0.268811**12,  # "OE",  3.558824e-07
            2.5 * 0.341540**12,  # "CR1", 6.298560e-06
            2.5 * 0.163538**12,  # "H",   9.148590e-10
            2.5 * 0.262363**12,  # "C0",  2.659360e-07
        ],
        # all to ch2 except ch e ch3
        "mg_c12": [
            4.0 * 0.27601**12 * eps_O,  # "O",  sig=0.27601
            4.0 * 0.27601**12 * eps_O,  # "OS",  sig=0.27601
            4.0 * 0.26259**12 * eps_OM,  # "OM", sig=0.26259
            4.0 * 0.29548**12 * eps_OA,  # "OA", sig=0.29548
            4.0 * 0.29548**12 * eps_OA,  # "OA", sig=0.29548
            4.0 * 0.31365**12 * eps_N,  # "N",  sig=0.31365
            4.0 * 0.35722**12 * eps_NT,  # "NT", sig=0.35722
            4.0 * 0.31365**12 * eps_NL,  # "NL", sig=0.31365
            4.0 * 0.33411**12 * eps_NR,  # "NR", sig=0.33411
            4.0 * 0.33411**12 * eps_NR,  # "NR", sig=0.33411
            4.0 * 0.31365**12 * eps_NZ,  # "NZ", sig=0.31365
            4.0 * 0.31365**12 * eps_NE,  # "NE", sig=0.31365
            4.0 * 0.35812**12 * eps_C,  # "C",  sig=0.35812
            4.0 * 0.35812**12 * eps_C,  # "CR",  sig=0.35812
            4.0 * 0.35812**12 * eps_C,  # "CS",  sig=0.35812
            4.0 * 0.35812**12 * eps_CZ,  # "CZ",  sig=0.35812
            4.0 * 0.35812**12 * eps_CH,  # "CH", sig=0.35812
            4.0 * 0.44592**12 * eps_CH1,  # "CH1",  sig=0.50192
            4.0 * 0.44592**12 * eps_CH1,  # "CH1b",  sig=0.50192
            4.0 * 0.44592**12 * eps_CH1t,  # "CH1t",  sig=0.50192
            4.0 * 0.44592**12 * eps_CAH,  # "CAH",  sig=0.50192
            4.0 * 0.40704**12 * eps_CH2,  # "CH2",  sig=0.40704
            4.0 * 0.40704**12 * eps_CH2,  # "CH2b",  sig=0.40704
            4.0 * 0.40704**12 * eps_CH2,  # "CH2t",  sig=0.40704
            4.0 * 0.40704**12 * eps_CAH2,  # "CAH2", sig=0.40704
            4.0 * 0.37479**12 * eps_CH3,  # "CH3",  sig=0.37479
            4.0 * 0.37479**12 * eps_CH3,  # "CH3t",  sig=0.37479
            4.0 * 0.37479**12 * eps_CH3,  # "CH3b",  sig=0.37479
            4.0 * 0.39547**12 * eps_CH2r,  # "CH2r", sig=0.39547
            4.0 * 0.33077**12 * eps_S,  # "S",    sig=0.33077
            4.0 * 0.33077**12 * eps_S,  # "S",    sig=0.33077
            4.0 * 0.33077**12 * eps_SH,  # "SH",    sig=0.33077
            4.0 * 0.37479**12 * eps_CH3p,  # "CH3p", sig=0.37479
            4.0 * 0.33856**12 * eps_P,  # "P",    sig=0.33856
            4.0 * 0.28492**12 * eps_OE,  # "OE",   sig=0.28492
            4.0 * 0.37412**12 * eps_CR1,  # "CR1",  sig=0.37412
            4.0 * 0.000000000 * eps_H,  # "H",
            4.0 * 0.000000000 * eps_C0,  # "C0",
        ],
        "mg_c6": [
            4.0 * 0.27601**6 * eps_O,  # "O",
            4.0 * 0.27601**6 * eps_O,  # "OS",
            4.0 * 0.26259**6 * eps_OM,  # "OM",
            4.0 * 0.29548**6 * eps_OA,  # "OA",
            4.0 * 0.29548**6 * eps_OA,  # "OA",
            4.0 * 0.31365**6 * eps_N,  # "N",
            4.0 * 0.35722**6 * eps_NT,  # "NT",
            4.0 * 0.31365**6 * eps_NL,  # "NL",
            4.0 * 0.33411**6 * eps_NR,  # "NR",
            4.0 * 0.33411**6 * eps_NR,  # "NR",
            4.0 * 0.31365**6 * eps_NZ,  # "NZ",
            4.0 * 0.31365**6 * eps_NE,  # "NE",
            4.0 * 0.35812**6 * eps_C,  # "C",
            4.0 * 0.35812**6 * eps_C,  # "CR",
            4.0 * 0.35812**6 * eps_C,  # "CS",
            4.0 * 0.35812**6 * eps_CZ,  # "CZ",
            4.0 * 0.35812**6 * eps_CH,  # "CH"
            4.0 * 0.44592**6 * eps_CH1,  # "CH1"
            4.0 * 0.44592**6 * eps_CH1,  # "CH1b"
            4.0 * 0.44592**6 * eps_CH1t,  # "CH1t"
            4.0 * 0.44592**6 * eps_CAH,  # "CAH"
            4.0 * 0.40704**6 * eps_CH2,  # "CH2"
            4.0 * 0.40704**6 * eps_CH2,  # "CH2b"
            4.0 * 0.40704**6 * eps_CH2,  # "CH2t"
            4.0 * 0.40704**6 * eps_CAH2,  # "CAH2"
            4.0 * 0.37479**6 * eps_CH3,  # "CH3"
            4.0 * 0.37479**6 * eps_CH3,  # "CH3t"
            4.0 * 0.37479**6 * eps_CH3,  # "CH3b"
            4.0 * 0.39547**6 * eps_CH2r,  # "CH2r"
            4.0 * 0.33077**6 * eps_S,  # "S",
            4.0 * 0.33077**6 * eps_S,  # "S",
            4.0 * 0.33077**6 * eps_SH,  # "SH",
            4.0 * 0.37479**6 * eps_CH3p,  # "CH3p"
            4.0 * 0.33856**6 * eps_P,  # "P",
            4.0 * 0.28492**6 * eps_OE,  # "OE",
            4.0 * 0.37412**6 * eps_CR1,  # "CR1",
            4.0 * 0.00000000 * eps_H,  # "H",
            4.0 * 0.00000000 * eps_C0,  # "C0",
        ],
    }
)

# Atom types that clone another type: same c6/c12, contact statistics, nth-bond c12 and matrix class as the parent; pair
# energies of their own only through PAIR_EPS (the parent's PAIR_EPS / PAIR_RMIN entries are not inherited).
# - 14 Dec 2026 (user): Pro backbone N is NP (no H: it cannot donate, so no backbone / side-chain H-bond N-O terms).
# - 14 Dec 2026 (user, model M2): Tyr CZ is CHz, a clone of the aromatic CH (was CR since the 3 Dec retype: CR carries the
#   ring-junction statistics, weak and repulsive with the backbone, so all-Tyr A1 variants were too expanded). Mass 12.011 (no H).
TYPE_CLONES = {"NP": "N", "CHz": "CH"}

from .interaction_matrix import clone_pair_rows


gromos_atp = pd.concat([gromos_atp] + [gromos_atp[gromos_atp["name"] == old].assign(name=new) for new, old in TYPE_CLONES.items()],
                       ignore_index=True)

# Dictionary mapping atom types from a force field to multiego representation
from_ff_to_multiego = {
    "HN": "H",
    "OC1": "O1",
    "OC2": "O2",
    "OT1": "O1",
    "OT2": "O2",
    "Ca+2": "Cal",
}


# Special local repulsion which can be asymmetric
# List of atom type combinations for LJ14 pairs
atom_type_combinations = [
    # Tuple of atom type combinations for LJ14 pairs
    ("backbone_nitrogen", "sidechain_cb", None, 5.0e-7, -1),
    ("first_backbone_nitrogen", "backbone_nitrogen", None, 4.0e-6, 1),
    # softer 1-5 backbone repulsions than the generic nonlocal c12: c12/r^12 = kT(300 K) at the 10th percentile of
    # the crystal-helix distance. O(i)-C(i+1) 0.288 nm (n->pi* contact, median 0.300; generic O-C c12 2.064e-6 puts
    # kT at 0.311 nm and stretches N(i+3)..O(i)); C(i)-N(i+2) 0.320 nm (median 0.330; generic N-C c12 3.421e-6)
    ("backbone_oxygen", "backbone_carbonyl", None, 8.12e-7, 1),
    ("backbone_carbonyl", "backbone_nitrogen", None, 2.88e-6, 2),
]

# Special non-local interactions different from basic mg combination rules
# PROTEIN
# special_non_local = [
#     {
#         "atomtypes": (["O"], ["O", "OM"]),  # charged oxygen-oxygen repulsion
#         "interaction": "rep",
#         "sigma": None,  # not needed for repulsion
#         "epsilon": mg_OO_c12_rep,
#     },
#     {
#         "atomtypes": (["OM"], ["OM"]),  # charged oxygen-oxygen repulsion
#         "interaction": "rep",
#         "sigma": None,  # not needed for repulsion
#         "epsilon": mg_OMOM_c12_rep,
#     },
#     {
#         "atomtypes": (["NL", "NZ"], ["NL"]),  # charged nitrogen-nitrogen repulsion
#         "interaction": "rep",
#         "sigma": None,  # not needed for repulsion
#         "epsilon": mg_NN_c12_rep,
#     },
#     {
#         "atomtypes": (["NZ"], ["NZ"]),  # less repulsive to allow ARG-ARG pi stacking
#         "interaction": "rep",
#         "sigma": None,  # not needed for repulsion
#         "epsilon": None,
#     },
#     {
#         "atomtypes": (["H"], ["H"]),  # hydrogen-hydrogen repulsion
#         "interaction": "rep",
#         "sigma": None,  # not needed for repulsion
#         "epsilon": mg_HH_c12_rep,
#     },
#     {
#         "atomtypes": (["O", "OM", "OA"], ["H"]),  # hydrogen bond attraction
#         "interaction": "att",
#         "sigma": mg_HO_sigma,
#         "epsilon": mg_eps_HO,
#     },
#     {
#         "atomtypes": (
#             ["NZ"],
#             ["N", "NT", "NR", "C", "CH1", "CAH", "CH2", "CH3"],
#         ),  # Repulsion of charged N with all but CH, CH2r (aromatic) and CZ, NE (for ARG-ARG interactions)
#         "interaction": "rep",
#         "sigma": None,
#         "epsilon": None,
#     },
#     {
#         "atomtypes": (
#             ["NL"],
#             ["N", "NT", "NR", "C", "NE", "CZ", "CH1", "CAH", "CH2", "CH3", "CH2r"],
#         ),  # Repulsion of charged N with all but CH (interacts less then NZ to make ARG stickier than LYS)
#         "interaction": "rep",
#         "sigma": None,
#         "epsilon": None,
#     },
#     {
#         "atomtypes": (
#             ["NL", "NZ"],
#             ["CAH2", "CH1t"],
#         ),  # Weak interaction of charged N based on hyd of CAH2  from local fingerprint Parrinello and ATDhisto contact probability
#         "interaction": "att",
#         "sigma": None,
#         "epsilon": 0.085,
#     },
#     {
#         "atomtypes": (["OM"], ["CH", "CH1", "CAH", "CH3", "CH2r", "S"]),  # repulsion of charged O with hydrophobic
#         "interaction": "rep",
#         "sigma": None,
#         "epsilon": None,
#     },
#     {
#         "atomtypes": (
#             ["OM"],
#             ["CAH2", "CH2", "CH1t"],
#         ),  # Weak interaction of OM based on hyd of CAH2 and CH2 (Not sure about CH2) from local fingerprint Parrinello and ATDhisto contact probability
#         "interaction": "att",
#         "sigma": None,
#         "epsilon": 0.085,
#     },
#     {
#         "atomtypes": (["NZ", "CZ", "NE"], ["CH"]),  # cation-pi generic
#         "interaction": "att",
#         "sigma": None,
#         "epsilon": 0.13,
#     },
#     {
#         "atomtypes": (["NL"], ["CH"]),  # cation-pi generic
#         "interaction": "att",
#         "sigma": None,
#         "epsilon": 0.10,
#     },
#     {
#         "atomtypes": (["NT", "N"], ["CH", "CH2", "CH3", "CH1", "CH2r"]),  # weak interactions of polar N
#         "interaction": "att",
#         "sigma": None,
#         "epsilon": 0.07,
#     },
#     {
#         "atomtypes": (["NR"], ["CH"]),  # weak cation-pi
#         "interaction": "att",
#         "sigma": None,
#         "epsilon": 0.085,
#     },
#     {
#         "atomtypes": (["CZ", "C", "NE", "NR"], ["CH2", "CH3", "CH1", "CH2r"]),  # polar-hyd weak interactions but not CH
#         "interaction": "att",
#         "sigma": None,
#         "epsilon": 0.07,
#     },
#     {
#         "atomtypes": (["OA", "SH"], ["CH"]),  # weaker OA-CH  and SH-CH cation-pi interaction
#         "interaction": "att",
#         "sigma": None,
#         "epsilon": 0.10,
#     },
#     {
#         "atomtypes": (
#             ["OA"],
#             ["NR", "NT", "NE", "S", "O", "OA", "OM", "NZ", "NL", "CH1t"],
#         ),  # H-bond of OA with polar and charged
#         "interaction": "att",
#         "sigma": None,
#         "epsilon": mg_eps_HO,
#     },
#     {
#         "atomtypes": (["OA"], ["CH2", "CH3", "CAH2"]),  # H-bond of OA with polar and charged
#         "interaction": "att",
#         "sigma": None,
#         "epsilon": 0.085,
#     },
#     {
#         "atomtypes": (["CH1t"], ["CH2", "CH3", "CAH2", "CH1", "CH"]),  # H-bond of OA with polar and charged
#         "interaction": "att",
#         "sigma": None,
#         "epsilon": 0.085,
#     },
#     {
#         "atomtypes": (["OM"], ["NL", "NZ", "NE"]),  # salt bridges
#         "interaction": "att",
#         "sigma": None,
#         "epsilon": 0.15,
#     },
# ]

# from .atdhist_matrix import special_nonlocal as special_non_local 
from .interaction_matrix import InteractionMatrix

_this_dir = os.path.dirname(os.path.abspath(__file__))
_csv_path = os.path.join(_this_dir, "Minimum_CUTOFF_Manual_modif.csv")
# _csv_path = os.path.join(_this_dir, "Merged_c12_sigma.csv")

# Fallback: older layout had the CSV in src/multiego relative to project root
if not os.path.exists(_csv_path):
    _csv_path = os.path.join(_this_dir, "..", "src", "multiego", "Minimum_CUTOFF_Manual_modif.csv")
try:
    _c12_df = pd.read_csv(_csv_path, sep=r'\s+')
    _c12_df = clone_pair_rows(_c12_df, "atp1", "atp2", TYPE_CLONES)

except Exception:
    # If file not found or parsing fails, expose an empty list so other code
    # can import the module without crashing.
    raise RuntimeError(
        f"Failed to load Minimum_CUTOFF_Manual_modif.csv from {_csv_path}. "
        "Please ensure the file exists and is formatted correctly."
    )

# Energies of atomtype interaction matrix
SCALE = 1
# EMAX 0.20 -> 0.227 (16 Dec 2026): rebalances the IDP Rg for the symmetric Gly coil CMAP (564a6a10/fa902370), which
# expands the chains (linear-response estimate +2.9 % mean Rg); reweighting of mr_cal2 gives RMS 7.2 %, MSD +1.4 %
# (cmap_rebuild/md_cal2/idprw/gsym_bal.txt). IDP round mr_gfix and the AB40/42 priors use it.
# 29 Dec 2026 ("set Q", for LJ / coulomb cut-off 1.5 nm in the mdp; matrix_rules/step16_polar, step17_setQ): EMAX 0.227 -> 0.255,
# EMAX_SC_BKBN 0.084 -> 0.071, EMAX_BKBN 0.125 -> 0.147, backbone H-bond x0.974 (H-O 3.36), Gly CA repulsion 1.75, Tyr OH (OAr) eps x1.5,
# 15 like-charge / donor-donor / acceptor-acceptor polar side-chain pairs repulsive. Chosen by reweighting for the IDP Rg and the
# dilute-phase concentration of A1 slabs. MD: 19 IDPs Rg MSD +3.2 %, RMS 7.4 % (14 short ones +2.8 / 5.8 %), r 0.976; AAXAA vs Moreau RMSD
# 0.03 kcal/mol; 100-chain slabs c_dil A1 44, A1 -12F+12Y 24, A1 -9F+3Y 153 uM (exp 102, 54, ~1300).
EMAX = 0.255 * SCALE
# EMAX_SC_BKBN x0.6 (0.16 -> 0.096) with the Gly CA rule below ("gg06", 4 Dec 2026): IDP Rg of CTD2, SH4UD, hNL3cyt,
# A1, M10R within 10 % of SAXS (RMS 6.7 %; defaults without it: LR estimate RMS 14 %, A1 family -13 to -27 %)
# 11 Dec 2026 (Q_NORM below): with the old rule the sc-bkbn and bkbn-bkbn classes were normalised by a pair that
# PAIR_EPS overrides (CH-CAH2, H-O), so their written pairs peaked at 0.087 and 0.126, never at EMAX. With Q_NORM the
# scales are set to the values that keep those energies (least squares over the written pairs, max deviation 0.0013
# sc-bkbn, 0.0007 bkbn-bkbn): EMAX_SC_BKBN 0.096 -> 0.084, EMAX_BKBN 0.17 -> 0.125.
# set Q: 0.084 -> 0.071, 0.125 -> 0.147
EMAX_SC_BKBN = 0.071 * SCALE
EMAX_BKBN = 0.147 * SCALE
# Q_NORM: per-class normalisation of the probability -> epsilon map (InteractionMatrix q_norm). 0.95: the 95 % quantile of
# log(p/P_TH) over the written attractive pairs of a class (PAIR_EPS pairs and H with non-acceptors excluded) maps to
# EMAX and the top 5 % saturate there. With the old rule (None) one sc-sc pair, SH-SH (p 3.84; next OM-NZ 2.51), set the
# scale and the sc-sc median was 0.092; with 0.95, 15 sc-sc pairs reach EMAX and the attractive sc-sc sum rises x1.24.
# Reweighting of the h013h IDP runs (matrix_rules/qnorm): Rg RMS 10.1 -> 8.0 %, MSD +4.7 -> -0.4 %; AAXAA f_h +0.001..+0.006.
Q_NORM = 0.95
# Threshold probability for contact matrix, they define the energy scaling and rep vs attraction atomtype itneraction
# P_TH 0.54/2 (was 0.55/2): retuned upstream (ATDhisto cb3a5f5c/da09043e) with the OAr/NRd/CH2t/CR matrix update
P_TH = 0.54/2
# P_TH_SC_BKBN: the 0.0125 IDP-Rg fit (30 Nov 2026; SAXS Rg of 16 IDPs + 3 A1 variants, RMS 6.1%, Gly CA (CAH2)
# counted as backbone) was made with sc-bkbn probabilities = p_density_allpdbs. The ATDhisto matrix update (Dec 2026)
# takes them from the per-PDB density instead (~1.46x higher, geo-mean): 0.018 keeps the total attractive sc-bkbn
# energy of the 0.0125 fit (12.36 vs 12.38) -- iso-energy rescale, Rg not yet re-checked. Upstream ATDhisto uses 0.017
# (CAH2 not backbone).
P_TH_SC_BKBN = 0.018
P_TH_BKBN = 0.4/2
# OM atomtype scaling factor. Probability is reduced by a factor to account for the protonation simmetry-breaking that can be found in protein cores 
OM_SCALEDOWN = 1
# sigma of attractive pairs: "exp_aver" (rmin = soft-min of the contact histogram, ~5th percentile)
# or "rrep" (sigma = c12_rep^(1/12) from the repulsive table, rmin at the contact peak)
ATT_SIGMA = "rrep"
# separate energy scale of the attractive H-acceptor pairs (H with O, OA, OM, OS); None = part of their class
EMAX_HB = None
# per atomtype-pair overrides: PAIR_RMIN {(atp1, atp2): rmin nm} for attractive pairs (instead of ATT_SIGMA),
# PAIR_EPS {(atp1, atp2): epsilon} (positive = attractive) instead of the probability-derived energy
# Defaults (27 Nov 2026):
# - backbone H-bond made mildly directional by splitting it over H-O, N-O and C-H (minima from crystal H-bonds:
#   H..O 0.20, N..O 0.293 (rrep), C..H 0.31 nm); H-O : N-O : C-H = 2 : 1 : 1, scale (x0.90) tuned to ~20% DSSP helix
#   of Ac-(AAQAA)3-NH2 at 303 K with the coil CMAP refitted on this prior (refit whenever these values change)
# - CA-CA minimum 0.47 nm (crystal nonlocal CA-CA peak ~0.465; rrep 0.515 put antiparallel non-H-bonded pairs on the wall)
# - CA-CB(Val/Ile, CH1b) attractive like CA-CB(Thr) (contact probability 0.009 fell just below P_TH_SC_BKBN)
# - 5 Dec 2026: H-bond minimum moved toward the crystal beta geometry (H..O 0.195 / N..O 0.292 in sheets, 0.207 / 0.298
#   in helices): H-O 0.190, N-O 0.285, C-H 0.30 nm (combined minimum H..O 0.190).  MD H-bond geometry follows (GB1 cross-strand
#   H..O mode 0.204 -> 0.196), dipeptide 3J unchanged, Ala Lifson-Roig v 0.074 -> 0.062; no measurable beta stabilisation.
#   Coil CMAP = boxRJM library (AAQAA/exp_benchmarks/local_fix/ashape): alpha-R shape kept, dipeptide 3J held, guest ddG
#   calibrated in MD (AAXAA ddG RMSD 0.08 kcal/mol vs Moreau).
PAIR_RMIN = {("H", "O"): 0.190, ("N", "O"): 0.285, ("C", "H"): 0.30, ("CAH", "CAH"): 0.47}
# - 2 Dec 2026: H-bond scale x1.5 (H-O 3.0, N-O 1.5, C-H 1.5) with the low-nucleation coil CMAP (theta-0.3 J max-ent
#   reweighting, alpha-L kept): Lifson-Roig v_A 0.111 -> 0.076 at unchanged w_A, 1J(N,Ca) MSD -0.80 -> -0.14 Hz,
#   beta hairpins / sheets stable to higher temperature (GB1 native state to ~200 K vs ~150 K)
# - 9 Dec 2026 (rebuilt coil CMAP h013h, cmap_rebuild): backbone H-bond x1.15 (H-O 3.45, N-O 1.725, C-H 1.725); with h013h
#   AAXAA vs Moreau RMSD 0.11 kcal/mol (no Pro), A15 f_h 0.25 at 303 K, GB1 hairpin native to ~225 K
# - 29 Dec 2026 (set Q): H-O 3.45 -> 3.36, N-O and C-H 1.725 -> 1.68
PAIR_EPS = {("H", "O"): 3.36, ("N", "O"): 1.68, ("C", "H"): 1.68, ("CAH", "CH1b"): 0.095}
# - 4 Dec 2026 ("gg06"): Gly CA (CAH2) repulsive to every side-chain type and to itself (Gly-rich IDPs over-collapsed)
GLY_CA_REPULSIVE = ("CH", "CH1", "CH1b", "CH1t", "CH2", "CH2b", "CH2r", "CH2t", "CH3", "CH3b", "CH3t", "CR", "CS", "CZ",
                    "NE", "NL", "NR", "NRd", "NT", "NZ", "OA", "OAr", "OM", "OS", "SH", "SM", "CAH2", "CHz")
PAIR_EPS.update({("CAH2", t): -1.0 for t in GLY_CA_REPULSIVE})
# - 11 Dec 2026: side chain-backbone H-bond. Backbone H and N with the side-chain acceptors get their own term, weaker
#   than the backbone one and with its own minima (before: ordinary probability-derived sc-bkbn pairs, eps 0.075-0.086).
#   Minima from the modes of the contact distributions of the matrix data: H..O 0.189 (OS, OM) - 0.204 (OA), N..O
#   0.287 (OM) - 0.304 (OA). H : N = 2 : 1 as in the backbone H-bond; no C-H component (the carbons bonded to the side-chain
#   acceptors, CS / CH2t / CH1t / CR, are shared with non-acceptor atoms). N-OAr left out: its N..O distribution has no
#   H-bond peak (mode 0.382 nm). Starting values, to be optimised.
SC_HB_ACCEPTORS_H = ("OA", "OS", "OM", "OAr")
SC_HB_ACCEPTORS_N = ("OA", "OS", "OM")
EPS_SC_HB_H, RMIN_SC_HB_H = 0.5, 0.192  # step 3 reduced (was 1.7)
EPS_SC_HB_N, RMIN_SC_HB_N = 0.25, 0.290  # step 3 reduced (was 0.85)
PAIR_EPS.update({("H", t): EPS_SC_HB_H for t in SC_HB_ACCEPTORS_H})
PAIR_EPS.update({("N", t): EPS_SC_HB_N for t in SC_HB_ACCEPTORS_N})
PAIR_RMIN.update({("H", t): RMIN_SC_HB_H for t in SC_HB_ACCEPTORS_H})
PAIR_RMIN.update({("N", t): RMIN_SC_HB_N for t in SC_HB_ACCEPTORS_N})
# - 11 Dec 2026: heavy-atom side-chain H-bonds (no side-chain H in the model). Pairs = donor x acceptor chemistry (donors
#   OA OAr NT NL NZ NE NRd NR, acceptors OA OAr OS OM NR and backbone O) kept only where the contact-distance KDE of the
#   matrix data has an H-bond peak (mode <= 0.30 nm, >= 45 % of the density below 0.32 nm); r_min = that mode (nm).
#   Left out (no peak): OAr accepting from N donors (NT/NL/NZ/NE-OAr, modes 0.35-0.38), NE with OA/OAr/OS, N donors with NR,
#   NR-OS, NR-NR, O-NE, O-NR. One eps per class, starting values to be optimised.
#   (matrix_rules/hb_pairs_data.txt, matrix_rules/PLAN.md)
SC_HB_BBO = {("O", "OA"): 0.272, ("O", "OAr"): 0.264, ("O", "NT"): 0.292, ("O", "NL"): 0.282, ("O", "NZ"): 0.287,
             ("O", "NRd"): 0.287}
SC_HB_SCSC = {("OA", "OA"): 0.272, ("OA", "OAr"): 0.269, ("OA", "OS"): 0.269, ("OA", "OM"): 0.262, ("OA", "NR"): 0.274,
              ("OAr", "OAr"): 0.267, ("OAr", "OS"): 0.262, ("OAr", "OM"): 0.257, ("OAr", "NR"): 0.267,
              ("NT", "OA"): 0.294, ("NT", "OS"): 0.292, ("NT", "OM"): 0.289,
              ("NL", "OA"): 0.284, ("NL", "OS"): 0.282, ("NL", "OM"): 0.277,
              ("NZ", "OA"): 0.292, ("NZ", "OS"): 0.287, ("NZ", "OM"): 0.284, ("NE", "OM"): 0.282,
              ("NRd", "OA"): 0.289, ("NRd", "OAr"): 0.294, ("NRd", "OS"): 0.284, ("NRd", "OM"): 0.284, ("NR", "OM"): 0.272}
EPS_SC_HB_BBO = 0.25  # step 3 reduced (was 0.85)
EPS_SC_HB_SCSC = 0.25  # step 3 reduced (was 0.85)
PAIR_EPS.update({p: EPS_SC_HB_BBO for p in SC_HB_BBO})
PAIR_EPS.update({p: EPS_SC_HB_SCSC for p in SC_HB_SCSC})
PAIR_RMIN.update(SC_HB_BBO)
PAIR_RMIN.update(SC_HB_SCSC)

# - 13 Dec 2026 (matrix_rules step 5 C, model M0): exact reweighting of the mr_s3 IDP runs (19 SAXS Rg, CMAP hsmg0.5) +
#   AAXAA/A15/hairpin runs: the A1-family over-compaction is carried by aromatic ring CH contacts and the Gly backbone.
#   Aromatic CH (type CH) attractive sc-sc eps x0.865 (floor 0.07), Gly CA (CAH2) repulsive c12 x1.365: IDP Rg RMS 9.6 -> 6.1 %
#   (LOO 6.3 %), helix unchanged (AAGAA f_h 0.098 -> 0.094), GB1 ~+0.6 kJ/mol. MD round mr_s5 (15/19 IDPs done, 13 Dec): Rg RMS 6.4 %, MSD -0.5 % (mr_s3 same window 9.7 %, -5.7 %).
# - 14 Dec 2026 (user, matrix_rules step 6 ch_generic.txt): the CH-only scale generalised to all aromatic ring types, CH + CR x0.85
#   (one factor per pair). Exact RW on the 19 final mr_s5 runs: IDP Rg RMS 6.42 -> 6.42 %, MSD -0.45 -> +0.13 %, A1 family -1.2 -> -0.6 %,
#   helix unchanged, beta +0.06 kJ/mol. (CH x0.865 alone was the M0 value.)
# - 14 Dec 2026 (user, model M2): aromatic CH/CR scale removed (Tyr CZ now CHz, the CH clone).
SCSC_EPS_SCALE = {}  # was {"CH": 0.85, "CR": 0.85}
# - 14 Dec 2026 (user, model M2): Gly CA repulsion 1.365 -> 1.70, with EMAX_BKBN 0.125 -> 0.1217 (theta) restores the M1c mean IDP Rg
#   after the aromatic-scale removal + Tyr CZ CHz (RW step7/arg/m2_gca.txt: RMS 6.06 %, A1 +0.3/2.76 r 0.67, beta +0.06).
# - 29 Dec 2026 (set Q): 1.70 -> 1.75.
REP_C12_SCALE = {"CAH2": 1.75}
# - 14 Dec 2026 (user, model M1c, matrix_rules step 6 nb_fit_cap.txt, basis = M0 + CH/CR x0.85 + Pro N NP): Pro N (NP) compensation
#   only: Pro ring CH2r attractive eps x1.30 (sc-sc and sc-bb, eps cap 0.25), solved to restore the pre-NP mean IDP Rg. Exact RW on the
#   19 final mr_s5 runs: IDP Rg RMS 6.69 -> 6.49 %, MSD +1.15 -> +0.12 %, A1 family -0.6/3.12, r(sim, exp) 0.55; helix 0, beta u +0.06.
# - 14 Dec 2026 (user, model M2b): Pro ring CH2r x1.30 removed (with EMAX_BKBN back to 0.125 it cancels: RW step7/arg/m2_noch2r.txt).
# - 29 Dec 2026 (set Q): Tyr OH (OAr) attractive eps x1.5 (cap below): Tyr was less sticky than Phe, all-Tyr A1 too expanded.
EPS_SCALE = [(("OAr",), 1.5, "all")]  # M1c/M2: [(("CH2r",), 1.30, "all")]
EPS_SCALE_CAP = 0.25
# - 14 Dec 2026 (user, matrix_rules step 6 pro_n.py): Pro N (NP) with the H-bond acceptors is repulsive (wall of the N pair):
#   as type N it carried the N-O (1.725) and N-OA/OS/OM (0.25) H-bond terms without an H. mr_s5 frames: Pro N had an O within
#   0.32 nm in 2 % of frames (other N 10 %), <E> -0.55 kJ/mol per Pro N; removing it: Rg GHRICD +1.2 %, ANAC046 +1.4 % (RW).
PAIR_EPS.update({("NP", t): -1.0 for t in ("O", "OA", "OAr", "OS", "OM")})
# - 29 Dec 2026 (set Q): donor-donor and acceptor-acceptor polar side-chain pairs repulsive (matrix probability <= 0.62: NZ-NZ 0.618,
#   OM-OM 0.315). Salt bridges, side-chain H-bonds (SC_HB_SCSC) and the OAr-N pairs are unchanged.
POLAR_REPULSIVE = (("NZ", "NZ"), ("OM", "OM"), ("OM", "OS"), ("OS", "OS"), ("NT", "NT"), ("NT", "NZ"), ("NE", "NZ"), ("NR", "NZ"),
                   ("NR", "NR"), ("NE", "NR"), ("NR", "NT"), ("NRd", "NRd"), ("NRd", "NT"), ("NR", "NRd"), ("NE", "NRd"))
PAIR_EPS.update({p: -1.0 for p in POLAR_REPULSIVE})

SHOW = False

PKL = "atdhisto.pkl"
# PKL = "atdhisto_nosimm.pkl"

#PKL_SB     = "sb_atdhisto_3res.pkl"
PKL_SB = "atdhisto.pkl"
# R2_CORR_SB_= "scbk_correction_3res.csv" # Correction for sc-bkbn interactions # TODO merge the r2 in pkl file or viceversa
# PKL_SB = None#"atdhisto_sb.pkl" 
matrix = InteractionMatrix(pkl_file=PKL, type_clones=TYPE_CLONES, emax = EMAX, c12_rep_df = _c12_df, pth=P_TH, pth_bkbn=P_TH_BKBN, show=SHOW, emax_bkbn=EMAX_BKBN, pth_sc_bkbn=P_TH_SC_BKBN, emax_sc_bkbn=EMAX_SC_BKBN, om_scaledown=OM_SCALEDOWN, pkl_file2=PKL_SB, att_sigma=ATT_SIGMA, emax_hb=EMAX_HB, pair_rmin=PAIR_RMIN, pair_eps=PAIR_EPS, q_norm=Q_NORM, scsc_eps_scale=SCSC_EPS_SCALE, eps_scale=EPS_SCALE, eps_scale_cap=EPS_SCALE_CAP, rep_c12_scale=REP_C12_SCALE)#, r2_corr_sb=R2_CORR_SB_)
special_non_local = matrix.special_nonlocal_dict

# Verify that every attractive special interaction carries an epsilon at least
# as large as the global minimum.  A violation here means the entry was
# mis-typed and would silently produce interactions weaker than the threshold
# used elsewhere in the pipeline.
assert all(
    entry["epsilon"] >= config.epsilon_min
    for entry in special_non_local
    if entry["interaction"] == "att" and entry["epsilon"] is not None
), (
    "special_non_local contains an attractive interaction with epsilon below "
    f"epsilon_min ({config.epsilon_min} kJ/mol): "
    + str(
        [
            entry
            for entry in special_non_local
            if entry["interaction"] == "att" and entry["epsilon"] is not None and entry["epsilon"] < config.epsilon_min
        ]
    )
)

# Verify that the mg self-pair epsilon for every atom type with mg_c6 > 0 is
# at least epsilon_min.  Self-pair epsilon = mg_c6² / (4 · mg_c12).
# Cross-pair epsilons are geometric means and are automatically bounded if all
# individual atoms satisfy this constraint.
_atp_with_c6 = gromos_atp[gromos_atp["mg_c6"] > 0].copy()
_atp_with_c6["_mg_epsilon_self"] = _atp_with_c6["mg_c6"] ** 2 / (4.0 * _atp_with_c6["mg_c12"])
_violating = _atp_with_c6[_atp_with_c6["_mg_epsilon_self"] < config.epsilon_min]
assert (
    _violating.empty
), "gromos_atp contains atom type(s) whose mg self-pair epsilon is below " f"epsilon_min ({config.epsilon_min} kJ/mol):\n" + _violating[
    ["name", "_mg_epsilon_self"]
].to_string(
    index=False
)
del _atp_with_c6, _violating

# The following lines are the special repulsive rule to be applied
# in pairs.py to apply the nth-bond rule, that is that within n-bonds
# all interactions in the molten globule are repulsive, and can have
# special values

# Atom types allowed to pair with H in nth-bond repulsions.
# H-X pairs where X is NOT in this set are skipped entirely.
# H_ALLOWED_PARTNERS = H_interactions#{"H", "O", "OM", "OA", "OS"}

# Data-driven c12 overrides for nth-bond repulsive pairs (egos == "mg").
# Each entry: (types_ai, types_aj, c12_value)
# Rules are applied symmetrically: (A, B) also matches (B, A).
# Order matters — later entries override earlier ones for the same pair.

# temporary override of the above hard-coded values with a data-driven approach
# TODO make a rc_12 not merged with 4-5 bond df
# this must then be used as a substitute of rc_12

# Load data-driven c12 overrides for nth-bond repulsive pairs from the
# Minimum_CUTOFF_Manual_modif.csv file located next to this module. This makes
# NTHBOND_C12_OVERRIDES available automatically when the module is imported
# import pandas as pd

NTHBOND_C12_OVERRIDES = [
    ({str(row["atp1"]).strip()}, {str(row["atp2"]).strip()}, float(row["c12"])) for _, row in _c12_df.iterrows()
]

NTHBOND_C12_OVERRIDES_4_5 = NTHBOND_C12_OVERRIDES.copy()  # Use the same overrides for 4-5 pairs for now
# Later should become this and use the 4-5 c12 when is much smaller than the >6 bond c12
# NTHBOND_C12_OVERRIDES_1_5 = [
#     ({str(row["atp1"]).strip()}, {str(row["atp2"]).strip()}, float(row["c12.2"])) if float(row["c12.2"])*5 < float(row["c12.1"]) else 
#      ({str(row["atp1"]).strip()}, {str(row["atp2"]).strip()}, float(row["c12.1"])) for _, row in _c12_df.iterrows()
# ]

# NTHBOND_C12_OVERRIDES = [
#     ({"O", "OM"}, {"O", "OM"}, mg_OO_c12_rep),
#     ({"OM"}, {"OM"}, mg_OMOM_c12_rep),
#     ({"H"}, {"H"}, mg_HH_c12_rep),
#     ({"NL"}, {"NL", "NZ"}, mg_NN_c12_rep),
#     ({"O"}, {"N"}, mg_ON_c12_rep),
# ]

# List of amino acids and nucleic acids
aminoacids_list = [
    "VAL",
    "ILE",
    "LEU",
    "GLU",
    "GLN",
    "ASP",
    "ASN",
    "HIS",
    "TRP",
    "PHE",
    "TYR",
    "ARG",
    "LYS",
    "SER",
    "THR",
    "MET",
    "ALA",
    "GLY",
    "PRO",
    "CYS",
    "ACE",
    "NME",
]
# TODO to check
nucleic_acid_list = ["A", "C", "G", "T"]
