from fileinput import filename

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import pickle
import os
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm, Normalize
from matplotlib.cm import ScalarMappable

# Gly CA (CAH2) is a backbone atom type for the matrix classes (bb-bb / sc-bb / sc-sc thresholds and scales)
bkbn_attypes = ["H", "O", "N", "NP", "C", "CAH", "CAH2"]
H_interactions = ["O", "H", "OA", "OM", "OS", "OAr"]
HB_acceptors = ["O", "OA", "OM", "OS", "OAr"]

noplot = ["C0", "CH3p", "CR1", "OE", "P"]

def clone_pair_rows(df, col1, col2, clones):
    """rows of a pair table (columns col1, col2) for every clone {new: parent}: parent in either column -> clone (both, if both)"""
    out = [df]
    for new, old in clones.items():
        out.append(df[df[col1] == old].assign(**{col1: new}))
        out.append(df[(df[col2] == old) & (df[col1] != old)].assign(**{col2: new}))
        out.append(df[(df[col1] == old) & (df[col2] == old)].assign(**{col1: new, col2: new}))
    return pd.concat(out, ignore_index=True)

class AttrDict(dict):
    def __getattr__(self, key):
        return self[key]

# TODO re-define the pickle to avoid the utils module, which is not available anymore. This is a temporary fix to load the pickle file.
class RemapUnpickler(pickle.Unpickler):
    def find_class(self, module, name):
        if module == "utils":
            # point this at wherever that class/function now lives
            module = __name__  # this file's current module name
        return super().find_class(module, name)

class InteractionMatrix:

    def __init__(self, pkl_file, type_clones=None, emax=0.16, c12_rep_df=None, pth=None, show=False, pth_bkbn=None, emax_bkbn=None, pth_sc_bkbn=None, emax_sc_bkbn=None, om_scaledown=None, pkl_file2=None, r2_corr_sb=None, att_sigma="exp_aver", emax_hb=None, pair_rmin=None, pair_eps=None, q_norm=None, scsc_eps_scale=None, eps_scale=None, eps_scale_cap=0.25, rep_c12_scale=None):
        # q_norm: normalisation of the probability -> epsilon map within each class (sc-sc, sc-bkbn, bkbn-bkbn).
        #   None: x = log(p/pth) / max over all pairs of the class (original rule; the maximum may be a pair that pair_eps
        #         later overrides, so the pairs actually written may never reach emax).
        #   float q, or {"scsc": q, "scbb": q, "bbbb": q}: x = min(1, log(p/pth) / L_q), L_q = q-quantile of log(p/pth)
        #         over the attractive pairs that are written with their probability-derived energy (no pair_eps, no H with
        #         non-acceptors); pairs above L_q get emax. A class missing from the dict keeps the original rule.
        self.q_norm = q_norm
        # att_sigma: how the LJ sigma of attractive pairs is set (rmin = 2^(1/6) sigma):
        #   "exp_aver" soft-min of the contact histogram (~5th percentile, the c12 average of make_mat)
        #   "rrep"     sigma = c12_rep^(1/12) from c12_rep_df, i.e. the attractive LJ shares sigma with the
        #              repulsive table (rmin = 2^(1/6) c12_rep^(1/12), which matches the KDE contact peak
        #              wherever the pair has one)
        if att_sigma not in ("exp_aver", "rrep"):
            raise ValueError(f"att_sigma must be 'exp_aver' or 'rrep', not {att_sigma!r}")
        self.att_sigma = att_sigma
        # emax_hb: separate energy scale of the attractive H-acceptor pairs (H with O, OA, OM, OS); None keeps them
        # in their bkbn-bkbn / sc-bkbn class. The strongest H-bond pair of a class gets emax_hb, the others scale
        # linearly within [0.07, emax_hb] keeping their position in the class.
        self.emax_hb = emax_hb
        # pair_rmin: {(atp1, atp2): rmin_nm} LJ minimum of attractive atomtype pairs, overriding att_sigma for those pairs
        # pair_eps:  {(atp1, atp2): epsilon} energy of atomtype pairs, overriding the probability-derived value
        #            (positive = attractive); applied after EMAX_HB
        self.pair_rmin = {frozenset(k): v for k, v in (pair_rmin or {}).items()}
        self.pair_eps = {frozenset(k): v for k, v in (pair_eps or {}).items()}
        # scsc_eps_scale: {atp: f} attractive sc-sc pairs containing atp (no pair_eps) get eps -> max(0.07, f eps) at fixed
        #                 sigma (pairs at 0.07 stay); a pair with both atoms listed is scaled once (product not applied)
        # rep_c12_scale:  {atp: g} repulsive pairs containing atp get c12 -> g c12
        # type_clones: {new: parent} the clone gets the parent's matrix rows and energies (after the probability rules and
        #              the scales, before pair_eps, so it inherits no pair_eps of the parent)
        self.type_clones = dict(type_clones or {})
        self.scsc_eps_scale = dict(scsc_eps_scale or {})
        # eps_scale: [(types, f, classes)] applied in order after scsc_eps_scale (classes "scsc", "scbb", "bbbb" or "all"), PAIR_EPS
        #            pairs untouched, one factor per pair per group. f > 1: attractive pairs (incl. 0.07) eps -> min(f eps, max(cap, eps))
        #            (cap = eps_scale_cap; pairs already above it stay); f < 1: pairs above 0.07, eps -> max(0.07, f eps). Sigma fixed.
        self.eps_scale = [(tuple(t), float(f), c) for t, f, c in (eps_scale or [])]
        self.eps_scale_cap = eps_scale_cap
        self.rep_c12_scale = dict(rep_c12_scale or {})
        self.atmat = self.build_matrix_dataframe(pkl_file, filename2=pkl_file2, r2_corr_sb=r2_corr_sb)
        self.emax = emax
        self.emax_bkbn = emax_bkbn if emax_bkbn is not None else emax
        self.emax_sc_bkbn = emax_sc_bkbn if emax_sc_bkbn is not None else self.emax_bkbn
        self.pth = pth
        self.pth_bkbn = pth_bkbn if pth_bkbn is not None else pth
        self.pth_sc_bkbn = pth_sc_bkbn if pth_sc_bkbn is not None else (self.pth + self.pth_bkbn) / 2
        self.om_scaledown = om_scaledown
        self.r2_corr_sb = r2_corr_sb
        self.c12_rep_df = c12_rep_df

        # self.define_p_threshold()
        self.nonlocal_matrix()
        if show:
            self.plot_energy_matrix(show=show)

    def roundPartial(self, value, resolution=0.005):
        """
        Regularize the epsilon values to have minimum resolution in decimal places
        """
        return float(round (value / resolution) * resolution)

    def regall(self, ps, preference, emax, pth, quantile=None, used=None):
        """
        Regularize the energy values to have minimum resolution in decimal places
        Arguments:
        ps: probability of the atomtype pair
        preference: (Now is 1). In principle it could be a reference probability per atomtype pair to reweight probabilities (e.g. water interaction probabilities)
        emax: maximum energy value
        pth: threshold probability to split attractive and repulsive interactions
        quantile: None = normalise by the class maximum; q = normalise by the q-quantile of the attractive pairs in `used`
                  and cap at 1 (see q_norm in __init__)
        used: boolean mask of the pairs that define the normalisation (required with quantile)
        """
        e = - emax/np.log(1e-4) * np.log((ps + 1e-10)/(np.maximum(1e-4, preference*pth)))
        if quantile is None:
            e /= np.max(e)
        else:
            ref = np.quantile(e[used & (e > 0)], quantile)
            e = np.minimum(e / ref, 1.0)
        e = np.where(e==-np.inf, -2, e)
        e = np.where(e > 0.0, 0.07 + e* (emax-0.07), e)
        # e = np.array([self.roundPartial(ei) for ei in e])
        return e

    def _class_quantile(self, cls):
        q = self.q_norm
        return q.get(cls) if isinstance(q, dict) else q

    def _norm_pairs(self, cond):
        """pairs of a class that define the normalisation: written with their probability-derived energy (no pair_eps
        override, not an H with a non-acceptor, which define_special_nonlocal_dict skips)"""
        a1, a2 = self.atmat["attype1"], self.atmat["attype2"]
        fixed = np.array([frozenset((a, b)) in self.pair_eps for a, b in zip(a1, a2)])
        hskip = ((a1 == "H") & ~a2.isin(H_interactions)) | ((a2 == "H") & ~a1.isin(H_interactions))
        return (~fixed & ~hskip.to_numpy())[cond.to_numpy()]

    def plot_energy_matrix(self, out_path = None, show = False):
        """
        Plot the energy matrix as a heatmap.
        """

        # TODO read them by gromos to avoid hardcoding them here
        bkbnd_atoms = ["C", "O", "N", "CAH", "CAH2", "H"]
        attype_ordering_charged = [ "OM",  "NL", "NZ"]
        attype_ordering_polar = [ "NE", "NR", "NRd", "NT", "OA", "OAr", "OS", "CZ", "CS", "CH1t", "CH2r", "CH2t", "CH3t", "S", "SM", "SH"]
        attype_ordering_apolar = ["CH1", "CR", "CH",  "CH2", "CH3", "CH3b", "CH2b", "CH1b"]



        list_atom1 = np.sort(np.array(self.atmat["attype1"].unique()))
        list_atom2 = np.sort(np.array(self.atmat["attype2"].unique()))

        # TODO read them by gromos to avoid hardcoding them here
        # remove from list_atom1 and list_atom2 the atoms in noplot
        list_atom1 = [at for at in list_atom1 if at not in noplot]
        list_atom2 = [at for at in list_atom2 if at not in noplot]

        # create ordered list of atom types based on attype_ordering
        order_list_atom1 = [at for at in bkbnd_atoms if at in list_atom1] + [at for at in attype_ordering_charged if at in list_atom1] + [at for at in attype_ordering_polar if at in list_atom1] + [at for at in attype_ordering_apolar if at in list_atom1]
        order_list_atom2 = [at for at in bkbnd_atoms if at in list_atom2] + [at for at in attype_ordering_charged if at in list_atom2] + [at for at in attype_ordering_polar if at in list_atom2] + [at for at in attype_ordering_apolar if at in list_atom2]

        energies = []
        for at1 in order_list_atom1:
            for at2 in order_list_atom2:
                if at1 in noplot or at2 in noplot:
                    continue
                energy = self.atmat.loc[((self.atmat["attype1"]==at1) & (self.atmat["attype2"]==at2)) | ((self.atmat["attype1"]==at2) & (self.atmat["attype2"]==at1)), "energy"].values
                if (at1 == "H" and at2 not in H_interactions) or (at2 == "H" and at1 not in H_interactions):
                    energies.append(-np.inf) # force repulsion for H interactions with non-interaction-H atoms
                    continue
                if len(energy) > 0:
                    energy = energy[0]
                else:
                    energy = -1
                if energy > 0:
                    energies.append(energy)
                else:
                    energies.append(-1)
                
        colors = ["tab:orange", "white", "blue"]
        cmap = LinearSegmentedColormap.from_list(
            "red_white_blue", ["tab:orange", "white", "blue"]
        )

        # Full normalization for the image
        energy_matrix = np.array(energies).reshape(len(order_list_atom1), len(order_list_atom2))
        norm = TwoSlopeNorm(vmin=-1,vcenter=0.07,   vmax=np.maximum(self.emax, self.emax_bkbn))
        # set -2 values to grey 
        energy_matrix = np.where(energy_matrix == -2, np.nan, energy_matrix)
        # set nan values to grey
        cmap.set_bad(color="grey", alpha=0.6)

        fig, ax = plt.subplots()
        im = ax.imshow(energy_matrix, cmap=cmap, norm=norm, origin="lower")
        blue_part = cmap(np.linspace(0.5, 1, 256))
        blue_cmap = LinearSegmentedColormap.from_list("blue_part", blue_part)

        pos_norm = Normalize(vmin=0.07, vmax=np.maximum(self.emax, self.emax_bkbn))
        sm = ScalarMappable(norm=pos_norm, cmap=blue_cmap)
        sm.set_array([])  # required for colorbar
        ax.set_xticks(ticks=np.arange(len(order_list_atom2)), labels=order_list_atom2, rotation=90)
        ax.set_yticks(ticks=np.arange(len(order_list_atom1)), labels=order_list_atom1)
        cbar = fig.colorbar(sm, ax=ax)
        cbar.set_label("Attractive interaction strenght")
        ax.grid()
        if out_path is not None:
            plt.savefig(out_path)
        if show:
            plt.show()

    def read_pickle_file(self, filename):
        _this_dir = os.path.dirname(os.path.abspath(__file__))
        pikle_path = os.path.join(_this_dir, filename)

        # Fallback: older layout had the CSV in src/multiego relative to project root
        if not os.path.exists(pikle_path):
            pikle_path = os.path.join(_this_dir, "..", "src", "multiego", filename)

        with open(pikle_path, "rb") as f:
            data = RemapUnpickler(f).load()
            
        atmat = pd.DataFrame()
        atmat["atom_pair"] = data.keys()
        probs = []
        probs_perpdb = []
        dists = []
        cutoffs = []
        bins = []
        kde = []
        tot_reps = []
        sum_probs = []
        r2 = []
        for key in data.keys():
            # probs.append(data[key].p_repeats_n2)
            probs_perpdb.append(data[key].p_density)
            probs.append(data[key].p_density_allpdbs)
            dists.append(data[key].exp_aver)
            cutoffs.append(data[key].cutoff)
            bins.append(data[key].xbins)
            kde.append(data[key].kde)
            tot_reps.append(data[key].tot_repeats)
            sum_probs.append(np.sum(data[key].sum_probs))
            if hasattr(data[key], "r2"):
                r2.append(data[key].r2)
            else:
                r2.append(None)
        atmat["probability"] = np.array(probs)
        atmat["probability_perpdb"] = np.array(probs_perpdb)
        atmat["exp_aver"] = np.array(dists)
        atmat["attype1"] = atmat["atom_pair"].str.split("_").str[0]
        atmat["attype2"] = atmat["atom_pair"].str.split("_").str[1]
        atmat["cutoff"] = np.array(cutoffs)
        atmat["bins"] = bins
        atmat["kde"] = kde
        atmat["tot_repeats"] = tot_reps
        atmat["sum_probs"] = sum_probs
        atmat["r2"] = r2
        # fill nan values in probability with 0
        atmat["probability"] = atmat["probability"].fillna(0)
        atmat["probability_perpdb"] = atmat["probability_perpdb"].fillna(0)
        return atmat

    def build_matrix_dataframe(self, filename, filename2=None, r2_corr_sb=None):
        """
        Read atdhito data from pikle file per atomtype pair and return a pandas dataframe with the following columns:
        - atom_pair: atomtype pair
        - probability: probability of the atomtype pair
        - exp_aver: expected average distance of the atomtype pair
        - attype1: first atomtype
        - attype2: second atomtype
        - cutoff: cutoff distance of the atomtype pair
        """
        _this_dir = os.path.dirname(os.path.abspath(__file__))
        
        atmat = self.read_pickle_file(filename)
        
        if filename2 != None:
            atmat_sb = self.read_pickle_file(filename2)

        # use exp_aver and probability from atmat_sb for atom pairs where one of the atomtypes is in bkbn_attypes and the other is not
        if filename2 != None:
            for index, row in atmat.iterrows():
                at1 = row["attype1"]
                at2 = row["attype2"]
                if (at1 in bkbn_attypes and at2 not in bkbn_attypes) or (at2 in bkbn_attypes and at1 not in bkbn_attypes):
                    # find the corresponding row in atmat_sb
                    sb_row = atmat_sb.loc[(atmat_sb["attype1"]==at1) & (atmat_sb["attype2"]==at2)]
                    if len(sb_row) == 0:
                        sb_row = atmat_sb.loc[(atmat_sb["attype1"]==at2) & (atmat_sb["attype2"]==at1)]
                    if len(sb_row) > 0:
                        atmat.at[index, "exp_aver"] = sb_row["exp_aver"].values[0]
                        atmat.at[index, "probability"] = sb_row["probability_perpdb"].values[0]
                        atmat.at[index, "r2"] = sb_row["r2"].values[0]
        # read sc-bkbn correction:
        if filename2 != None:
            atmat.loc[atmat["r2"].notnull(), "probability"] -= atmat.loc[atmat["r2"].notnull(), "probability"] * atmat.loc[atmat["r2"].notnull(), "r2"]
        return atmat

    def c12_rep(self, atp1, atp2):
        """repulsive c12 of an atomtype pair from c12_rep_df (either order)"""
        df = self.c12_rep_df
        row = df.loc[((df["atp1"] == atp1) & (df["atp2"] == atp2)) | ((df["atp1"] == atp2) & (df["atp2"] == atp1)), "c12"]
        if len(row) == 0:
            raise ValueError(f"no repulsive c12 for the atomtype pair {atp1}-{atp2}")
        return float(row.values[0])

    def att_sigma_value(self, atp1, atp2):
        """LJ sigma of an attractive atomtype pair, following self.att_sigma (and self.pair_rmin overrides)"""
        if frozenset((atp1, atp2)) in self.pair_rmin:
            return self.pair_rmin[frozenset((atp1, atp2))] / 2 ** (1 / 6)
        if self.att_sigma == "rrep":
            return self.c12_rep(atp1, atp2) ** (1 / 12)
        exp_aver = self.atmat.loc[self.atmat["atom_pair"] == f"{atp1}_{atp2}", "exp_aver"].values[0]
        return exp_aver / 2 ** (1 / 6)

    def define_special_nonlocal_dict(self):
        """
        Define the special_nonlocal_dict based on the energy values in atmat.
        positive energy: attractive interaction, negative energy: repulsive interaction
        """
        special_nonlocal_dict = []
        for atom_pair in self.atmat["atom_pair"].unique():
            atp1, atp2 = atom_pair.split("_")
            # write only H-O interaction, skip all the rest (unless the pair has an explicit pair_eps)
            if ((atp1 == "H" and atp2 not in H_interactions) or (atp2 == "H" and atp1 not in H_interactions)) and frozenset((atp1, atp2)) not in self.pair_eps:
                continue
            energy = self.atmat.loc[self.atmat["atom_pair"]==atom_pair, "energy"].values[0]
            sigma = self.att_sigma_value(atp1, atp2)
            if energy > 0:
                special_nonlocal_dict.append({
                    "atomtypes": ([atom_pair.split("_")[0]], [atom_pair.split("_")[1]]),
                    "interaction": "att",
                    "sigma": float(sigma),
                    "epsilon": float(energy),
                })
            else:
                special_nonlocal_dict.append({
                    "atomtypes": ([atom_pair.split("_")[0]], [atom_pair.split("_")[1]]),
                    "interaction": "rep",
                    "sigma": None,
                    "epsilon": float(self.c12_rep_df.loc[((self.c12_rep_df["atp1"]==atp1) & (self.c12_rep_df["atp2"]==atp2)) | ((self.c12_rep_df["atp1"]==atp2) & (self.c12_rep_df["atp2"]==atp1)), "c12"].values[0])
                    * next((self.rep_c12_scale[t] for t in (atp1, atp2) if t in self.rep_c12_scale), 1.0),
                })
        return special_nonlocal_dict

    def nonlocal_matrix(self):
        """
        Calculate the energy values for the atomtype pairs based on the probability values and the p_threshold.
        """
        # sc-sc
        condition_sc_sc = ~(self.atmat["attype1"].isin(bkbn_attypes) | self.atmat["attype2"].isin(bkbn_attypes))
        # sc-bkbn
        condition_sc_bkbn = (self.atmat["attype1"].isin(bkbn_attypes) & ~self.atmat["attype2"].isin(bkbn_attypes)) | (self.atmat["attype2"].isin(bkbn_attypes) & ~self.atmat["attype1"].isin(bkbn_attypes))
        # bkbn-bkbn
        condition_bkbn_bkbn = self.atmat["attype1"].isin(bkbn_attypes) & self.atmat["attype2"].isin(bkbn_attypes)
        for cls, cond, emax, pth in (("scsc", condition_sc_sc, self.emax, self.pth),
                                     ("scbb", condition_sc_bkbn, self.emax_sc_bkbn, self.pth_sc_bkbn),
                                     ("bbbb", condition_bkbn_bkbn, self.emax_bkbn, self.pth_bkbn)):
            q = self._class_quantile(cls)
            used = self._norm_pairs(cond) if q is not None else None
            self.atmat.loc[cond, "energy"] = np.array(self.regall(self.atmat.loc[cond, "probability"].to_numpy(), 1, emax, pth, quantile=q, used=used))
        # H-bond pairs on their own energy scale
        if self.emax_hb is not None:
            a1, a2 = self.atmat["attype1"], self.atmat["attype2"]
            hb = ((a1 == "H") & a2.isin(HB_acceptors)) | ((a2 == "H") & a1.isin(HB_acceptors))
            for cond, emax in ((condition_bkbn_bkbn, self.emax_bkbn), (condition_sc_bkbn, self.emax_sc_bkbn)):
                m = hb & cond & (self.atmat["energy"] > 0)
                self.atmat.loc[m, "energy"] = 0.07 + (self.atmat.loc[m, "energy"] - 0.07) * (self.emax_hb - 0.07) / (emax - 0.07)

        # per-atomtype scale of attractive sc-sc pairs (before the explicit pair energies, which it does not touch)
        # one factor per pair: a pair with both atom types listed is scaled once, by the smaller factor
        if self.scsc_eps_scale:
            s = self.scsc_eps_scale
            f = np.fmin(self.atmat["attype1"].map(s), self.atmat["attype2"].map(s)).fillna(1.0).to_numpy()
            e = self.atmat["energy"].to_numpy()
            m = condition_sc_sc.to_numpy() & (f != 1.0) & (e > 0.07)
            m &= ~self.atmat.apply(lambda r: frozenset((r["attype1"], r["attype2"])) in self.pair_eps, axis=1).to_numpy()
            self.atmat.loc[m, "energy"] = np.maximum(0.07, f[m] * e[m])

        # per-atomtype eps scale groups
        if self.eps_scale:
            fixed = self.atmat.apply(lambda r: frozenset((r["attype1"], r["attype2"])) in self.pair_eps, axis=1).to_numpy()
            CL = {"scsc": condition_sc_sc, "scbb": condition_sc_bkbn, "bbbb": condition_bkbn_bkbn}
            for types, f, classes in self.eps_scale:
                e = self.atmat["energy"].to_numpy()
                m = (self.atmat["attype1"].isin(types) | self.atmat["attype2"].isin(types)).to_numpy() & ~fixed
                if classes != "all":
                    m &= CL[classes].to_numpy()
                if f > 1:
                    m &= e > 0
                    new = np.minimum(f * e, np.maximum(self.eps_scale_cap, e))
                else:
                    m &= e > 0.07
                    new = np.maximum(0.07, f * e)
                self.atmat.loc[m, "energy"] = new[m]

        # cloned atom types
        if self.type_clones:
            self.atmat = clone_pair_rows(self.atmat, "attype1", "attype2", self.type_clones)
            self.atmat["atom_pair"] = self.atmat["attype1"] + "_" + self.atmat["attype2"]

        # explicit pair energies
        for pair, eps in self.pair_eps.items():
            a, b = (tuple(pair) * 2)[:2]
            m = ((self.atmat["attype1"] == a) & (self.atmat["attype2"] == b)) | ((self.atmat["attype1"] == b) & (self.atmat["attype2"] == a))
            if not m.any():
                raise ValueError(f"pair_eps: atomtype pair {a}-{b} not in the interaction matrix")
            self.atmat.loc[m, "energy"] = eps

        self.special_nonlocal_dict = self.define_special_nonlocal_dict()
