from . import type_definitions
from . import mg
from . import bonded
from . import _term
from .model_config import config
from . import fileio

import numpy as np
import pandas as pd
import itertools
import time


def create_linearized_mask(
    set1,
    set2,
    types,
    symmetrize=False,
    inner_op=lambda x, y: x == y,
    outer_op=lambda x, y: x * y,
):
    """
    Creates a linearized boolean mask based on comparison operations between two sets.

    For each ``(type1, type2)`` pair in ``types``, ``inner_op`` is applied
    element-wise to each set and the results are combined with ``outer_op``.
    The final mask is the logical OR across all type pairs.  When
    ``symmetrize=True`` each ``(type1, type2)`` entry is automatically
    complemented by ``(type2, type1)``.

    Parameters
    ----------
    set1 : numpy.ndarray
        First 1-D array of values (e.g. atom-type labels).
    set2 : numpy.ndarray
        Second 1-D array of values, same length as ``set1``.
    types : list of tuple
        Pairs ``(type1, type2)`` used for element-wise comparisons.
    symmetrize : bool, optional
        If ``True``, automatically add the reversed pair ``(type2, type1)``
        for every entry in ``types`` (default ``False``).
    inner_op : callable, optional
        Element-wise comparison applied to each array against a type value
        (default ``lambda x, y: x == y``).
    outer_op : callable, optional
        Combines the two per-set results into a single boolean array
        (default ``lambda x, y: x * y``, i.e. logical AND).

    Returns
    -------
    numpy.ndarray
        1-D boolean mask of length ``set1.shape[0]``.
    """
    if symmetrize:
        types = list(set(types + [(t[1], t[0]) for t in types]))

    mask = np.full(set1.shape[0], False)
    for type1, type2 in types:
        mask |= outer_op(inner_op(set1, type1), inner_op(set2, type2))

    return mask


LJ_RULES = ("anchored_cap", "anchored", "rc_threshold", "learning_r")


def set_sig_epsilon(meGO_LJ, parameters):
    """
    Set sigma and epsilon for all LJ interactions from the training and reference probabilities.

    The rule is chosen with ``parameters.lj_rule`` (``--lj_rule``, default ``anchored_cap``):

    - ``anchored_cap``: the rule described below (prior-anchored, single scale, training cap).
    - ``anchored``: the same without the training cap, epsilon = min(eps_lin, max(epsilon_0, eps_p)) (40c30def).
    - ``rc_threshold``: the rc_threshold / limit_rc_att mapping used before 40c30def, see ``_rule_rc_threshold``.
    - ``learning_r``: the April 2026 ``learning_r`` rule (a3537039), see ``_rule_learning_r``.

    Prior-anchored, single-scale rule (``anchored_cap``). With eps_p = max(0, epsilon_prior),

        s       = (epsilon_0 - epsilon_min) / |ln p_floor|      (energy per e-fold, same for all pairs)
        P       = max(rc_probability, p_floor)                  (reference probability, floored)
        eps_lin = eps_p + s * ln(probability / P)
        eps_train = epsilon_0 + s * ln(probability)             (training-only energy on the same scale)

    Only contacts with probability >= md_threshold are learned; the others keep the prior.

    1. Attractive, eps_lin > epsilon_min:
           epsilon = min(eps_lin, max(eps_p, eps_train)),  sigma = distance / 2^(1/6)
    2. Prior attractive (epsilon_prior > 0) depleted to eps_lin <= epsilon_min:
           bare wall, c12 = rep
    3. Prior repulsive (epsilon_prior <= 0) depleted by dE = s * ln(P / probability) > epsilon_min:
           harder wall, c12 = rep + dE * rc_distance^12
    4. Anything else keeps the prior.

    Properties:
    - Sign: p_floor <= md_threshold <= probability, so probability > rc_probability always gives
      epsilon >= epsilon_prior (and a depletion never gives more attraction).
    - Training cap: an enrichment gives at most eps_train, the energy the training probability alone
      earns on the absolute scale (epsilon_min at p_floor, epsilon_0 at probability 1), unless the prior
      is already above it, in which case the prior is kept. The cap binds only for prior-attractive
      pairs with eps_p > epsilon_0 + s * ln(P), i.e. a prior stronger than its own reference
      probability implies on the same scale (mostly nonlocal pairs unresolved in the reference).
      Prior-repulsive pairs and depleted pairs (probability < P) are unaffected. Since
      eps_train <= epsilon_0, epsilon_0 remains the largest learned epsilon (a prior above
      epsilon_0 is never lowered by an enrichment).
    - Window: a prior-repulsive contact becomes attractive only for probability / P > exp(epsilon_min / s).
    - Limit: epsilon_0 -> epsilon_min gives s -> 0 and every contact returns to its prior.

    Repulsive entries are stored as epsilon = -c12, with sigma = c12^(1/12) / 2^(1/6).

    Parameters
    ----------
    meGO_LJ : pd.DataFrame
        DataFrame with probability, rc_probability, md_threshold, p_floor, epsilon_0,
        epsilon_prior, sigma_prior, distance, rc_distance and rep.
    parameters : argparse.Namespace
        Parsed arguments; only ``lj_rule`` is read (missing means ``anchored_cap``). ``epsilon_min`` is read
        from ``config``.

    Returns
    -------
    pd.DataFrame
        Updated DataFrame with epsilon, sigma and learned set; rows with epsilon == 0 are dropped.
    """
    rule = getattr(parameters, "lj_rule", None) or "anchored_cap"
    if rule not in LJ_RULES:
        raise ValueError(f"unknown lj_rule {rule!r}, expected one of {LJ_RULES}")

    # first: all contacts are set as for the prior model
    # these contacts are not considered as learned so can be overriden
    meGO_LJ["learned"] = 0
    meGO_LJ["epsilon"] = meGO_LJ["epsilon_prior"]
    meGO_LJ["sigma"] = meGO_LJ["sigma_prior"]

    if rule in ("anchored_cap", "anchored"):
        _rule_anchored(meGO_LJ, cap=(rule == "anchored_cap"))
    elif rule == "rc_threshold":
        _rule_rc_threshold(meGO_LJ)
    else:
        _rule_learning_r(meGO_LJ)

    # for repulsive interactions reset sigma to its effective value for consistent merging
    meGO_LJ.loc[(meGO_LJ["epsilon"] < 0.0), "sigma"] = (-meGO_LJ["epsilon"]) ** (1.0 / 12.0) / (2.0 ** (1.0 / 6.0))

    meGO_LJ.dropna(subset=["epsilon"], inplace=True)
    meGO_LJ = meGO_LJ[meGO_LJ.epsilon != 0]

    return meGO_LJ


def _rule_anchored(meGO_LJ, cap=True):
    """Prior-anchored single-scale rule, in place (see ``set_sig_epsilon``). ``cap=False`` is the 40c30def rule."""
    eps_min = config.epsilon_min
    eps_p = np.maximum(0.0, meGO_LJ["epsilon_prior"])
    eps_0 = meGO_LJ["epsilon_0"]
    s = (eps_0 - eps_min) / np.abs(np.log(meGO_LJ["p_floor"]))
    P = np.maximum(meGO_LJ["rc_probability"], meGO_LJ["p_floor"])
    above_md = meGO_LJ["probability"] >= meGO_LJ["md_threshold"]
    with np.errstate(divide="ignore", invalid="ignore"):
        log_ratio = np.log(meGO_LJ["probability"] / P)
    eps_lin = eps_p + s * log_ratio
    if cap:
        # absolute (training-only) energy on the same scale: epsilon_min at p_floor, epsilon_0 at probability 1
        with np.errstate(divide="ignore"):
            eps_train = eps_0 + s * np.log(meGO_LJ["probability"])
        upper = np.maximum(eps_p, eps_train)
    else:
        upper = np.maximum(eps_0, eps_p)
    prior_att = meGO_LJ["epsilon_prior"] > 0

    # 1. attractive: an enrichment never lowers the prior (and, with the cap, never gives more than eps_train)
    att = above_md & (eps_lin > eps_min)
    meGO_LJ.loc[att, "epsilon"] = np.minimum(eps_lin, upper)[att]
    meGO_LJ.loc[att, "sigma"] = (meGO_LJ["distance"] / 2.0 ** (1.0 / 6.0))[att]
    meGO_LJ.loc[att, "learned"] = 1

    # 2. prior attractive depleted below epsilon_min: bare wall
    wall = above_md & prior_att & (eps_lin <= eps_min)
    meGO_LJ.loc[wall, "epsilon"] = -meGO_LJ.loc[wall, "rep"]
    meGO_LJ.loc[wall, "learned"] = 1

    # 3. prior repulsive depleted on the same scale: wall raised by dE at the reference contact distance
    dE = -s * log_ratio
    dep = above_md & ~prior_att & (dE > eps_min)
    meGO_LJ.loc[dep, "epsilon"] = -(meGO_LJ["rep"] + dE * meGO_LJ["rc_distance"] ** 12)[dep]
    meGO_LJ.loc[dep, "learned"] = 1


def _rc_thresholds(meGO_LJ):
    """
    Per-contact ``rc_threshold`` and ``limit_rc_att`` as computed by contacts.py before 40c30def:

        rc_threshold = md_threshold ** ((epsilon_0 - eps_p) / (epsilon_0 - epsilon_min))
        limit_rc_att = rc_threshold ** ((eps_p - epsilon_min) / (epsilon_0 - eps_p)),  clamped to >= 1 when epsilon_prior < 0

    with eps_p = max(0, epsilon_prior). Returns the threshold P_att = limit_rc_att * max(rc_probability, rc_threshold)
    together with rc_threshold.
    """
    eps_min = config.epsilon_min
    eps_p = np.maximum(0.0, meGO_LJ["epsilon_prior"])
    eps_0 = meGO_LJ["epsilon_0"]
    with np.errstate(divide="ignore", invalid="ignore"):
        rc_threshold = meGO_LJ["md_threshold"] ** ((eps_0 - eps_p) / (eps_0 - eps_min))
        limit_rc_att = rc_threshold ** ((eps_p - eps_min) / (eps_0 - eps_p))
    limit_rc_att = limit_rc_att.where(~((limit_rc_att < 1) & (meGO_LJ["epsilon_prior"] < 0)), 1.0)
    P = np.maximum(meGO_LJ["rc_probability"], rc_threshold)
    return limit_rc_att * P, P, rc_threshold


def _rule_rc_threshold(meGO_LJ):
    """
    The rule used before 40c30def, in place. Learned only for probability > md_threshold (strict).

    1. probability > P_att: attractive, epsilon = eps_p - (epsilon_0 - eps_p) / ln(rc_threshold) * ln(probability / P),
       with P = max(rc_probability, rc_threshold); sigma from the training distance.
    2. probability <= P_att and rc_probability > md_threshold: repulsive,
       c12 = rep * (distance / rc_distance)^12 clipped to [0.05, 2] * rep.

    Known issue (the reason for 40c30def): a contact with rc_probability < probability < rc_threshold is read as
    depleted and can get epsilon < epsilon_prior.
    """
    eps_p = np.maximum(0.0, meGO_LJ["epsilon_prior"])
    p_att, P, rc_threshold = _rc_thresholds(meGO_LJ)
    above_md = meGO_LJ["probability"] > meGO_LJ["md_threshold"]

    att = (meGO_LJ["probability"] > p_att) & above_md
    with np.errstate(divide="ignore", invalid="ignore"):
        eps = eps_p - ((meGO_LJ["epsilon_0"] - eps_p) / np.log(rc_threshold)) * np.log(meGO_LJ["probability"] / P)
    meGO_LJ.loc[att, "epsilon"] = eps[att]
    meGO_LJ.loc[att, "learned"] = 1
    meGO_LJ.loc[att, "sigma"] = (meGO_LJ["distance"] / 2.0 ** (1.0 / 6.0))[att]

    rep = (meGO_LJ["probability"] <= p_att) & above_md & (meGO_LJ["rc_probability"] > meGO_LJ["md_threshold"])
    wall = (-meGO_LJ["rep"] * (meGO_LJ["distance"] / meGO_LJ["rc_distance"]) ** 12).clip(
        lower=-2 * meGO_LJ["rep"], upper=-0.05 * meGO_LJ["rep"]
    )
    meGO_LJ.loc[rep, "epsilon"] = wall[rep]
    meGO_LJ.loc[rep, "learned"] = 1


def _rule_learning_r(meGO_LJ):
    """
    The April 2026 ``learning_r`` rule (a3537039), in place. Same thresholds as ``rc_threshold``
    (P_att, P, md_threshold, strict), but split by the sign of the bare MG prior (``mg_epsilon``):

    1. mg attractive, probability > P_att: attractive as in ``rc_threshold``.
    2. mg attractive, probability <= P_att, outside the same-chain 5-bond region: kept attractive at
       epsilon_min (a3537039 hard-coded 0.07 = epsilon_min), sigma from the training distance.
    3. mg repulsive, probability > P_att: repulsive wall from the distance ratio,
       c12 = rep * (distance / rc_distance)^12 clipped to [0.05, 2] * rep when rc_probability > md_threshold,
       else -epsilon * distance^12 clipped the same way.
    4. mg repulsive, or inside the same-chain 5-bond region, probability <= P_att: as in 3.

    The ``rc_probability <= md_threshold`` branches of 3 and 4 are kept as in a3537039: for a repulsive
    prior, -epsilon_prior is the (positive) prior c12, so the product is positive and the clip returns
    -0.05 * rep, i.e. a soft wall.
    """
    eps_p = np.maximum(0.0, meGO_LJ["epsilon_prior"])
    p_att, P, rc_threshold = _rc_thresholds(meGO_LJ)
    above_md = meGO_LJ["probability"] > meGO_LJ["md_threshold"]
    enriched = meGO_LJ["probability"] > p_att
    mg_att = meGO_LJ["mg_epsilon"] > 0.0
    mg_rep = meGO_LJ["mg_epsilon"] < 0.0
    rc_above = meGO_LJ["rc_probability"] > meGO_LJ["md_threshold"]
    near = (meGO_LJ["bond_distance"] <= 5) & meGO_LJ["same_chain"].astype(bool)
    sig_md = meGO_LJ["distance"] / 2.0 ** (1.0 / 6.0)

    # wall shapes are evaluated before any assignment, as in a3537039 (epsilon == epsilon_prior here)
    wall_ratio = (-meGO_LJ["rep"] * (meGO_LJ["distance"] / meGO_LJ["rc_distance"]) ** 12).clip(
        lower=-2 * meGO_LJ["rep"], upper=-0.05 * meGO_LJ["rep"]
    )
    wall_prior = (-meGO_LJ["epsilon_prior"] * meGO_LJ["distance"] ** 12).clip(
        lower=-2 * meGO_LJ["rep"], upper=-0.05 * meGO_LJ["rep"]
    )

    # 1. mg attractive, enriched
    c = enriched & above_md & mg_att
    with np.errstate(divide="ignore", invalid="ignore"):
        eps = eps_p - ((meGO_LJ["epsilon_0"] - eps_p) / np.log(rc_threshold)) * np.log(meGO_LJ["probability"] / P)
    meGO_LJ.loc[c, "epsilon"] = eps[c]
    meGO_LJ.loc[c, "sigma"] = sig_md[c]
    meGO_LJ.loc[c, "learned"] = 1

    # 2. mg attractive, not enriched, nonlocal: weakest attraction
    c = ~enriched & above_md & mg_att & ~near
    meGO_LJ.loc[c, "epsilon"] = config.epsilon_min
    meGO_LJ.loc[c, "sigma"] = sig_md[c]
    meGO_LJ.loc[c, "learned"] = 1

    # 3. mg repulsive, enriched
    c = enriched & above_md & mg_rep
    meGO_LJ.loc[c & rc_above, "epsilon"] = wall_ratio[c & rc_above]
    meGO_LJ.loc[c & ~rc_above, "epsilon"] = wall_prior[c & ~rc_above]
    meGO_LJ.loc[c, "learned"] = 1

    # 4. mg repulsive or local, not enriched
    c = ~enriched & above_md & (mg_rep | near)
    meGO_LJ.loc[c & rc_above, "epsilon"] = wall_ratio[c & rc_above]
    meGO_LJ.loc[c & ~rc_above, "epsilon"] = wall_prior[c & ~rc_above]
    meGO_LJ.loc[c, "learned"] = 1


def apply_symmetries(meGO_ensemble, meGO_input, symmetry):
    """
    Apply symmetries to the molecular ensemble.

    Parameters
    ----------
    meGO_ensemble : dict
        A dictionary containing relevant meGO data.
    meGO_input : pd.DataFrame
        Input DataFrame containing molecular ensemble data.
    symmetry : list
        List of symmetry definitions parsed from arguments.

    Returns
    -------
    pd.DataFrame
        DataFrame with applied symmetries.
    """
    if meGO_input.empty:
        return pd.DataFrame(columns=meGO_input.columns)

    if not symmetry:
        return pd.DataFrame(columns=meGO_input.columns)

    topology_df = meGO_ensemble.topology_dataframe
    dict_sbtype_to_resname = topology_df.set_index("sb_type")["resname"].to_dict()

    # Pre-compute sb_types that belong to C-terminal (CTER) and N-terminal (NTER)
    # residues — the last and first residue of each molecule respectively.
    cter_sbtypes: set = set()
    nter_sbtypes: set = set()
    topology_df["_resnum_int"] = topology_df["resnum"].astype(int)
    for _, mol_group in topology_df.groupby("molecule_name"):
        resnums = mol_group["_resnum_int"]
        cter_sbtypes |= set(mol_group.loc[resnums == resnums.max(), "sb_type"])
        nter_sbtypes |= set(mol_group.loc[resnums == resnums.min(), "sb_type"])
    topology_df.drop(columns=["_resnum_int"], inplace=True)

    def _filter_and_masks(df, ai_col, aj_col, sym0):
        """Return (filtered_df, ai_mask, aj_mask) for a given residue specifier."""
        if sym0 == "CTER":
            terminal = cter_sbtypes
            ai_mask = df[ai_col].isin(terminal)
            aj_mask = df[aj_col].isin(terminal)
        elif sym0 == "NTER":
            terminal = nter_sbtypes
            ai_mask = df[ai_col].isin(terminal)
            aj_mask = df[aj_col].isin(terminal)
        else:
            resn_ai = df[ai_col].map(dict_sbtype_to_resname)
            resn_aj = df[aj_col].map(dict_sbtype_to_resname)
            ai_mask = resn_ai == sym0
            aj_mask = resn_aj == sym0
        return df[ai_mask | aj_mask], ai_mask, aj_mask

    df_list = []

    for sym in symmetry:
        if not sym:
            continue
        meGO_filtered, mgf_mask_ai, mgf_mask_aj = _filter_and_masks(meGO_input, "ai", "aj", sym[0])
        # Reindex masks to match the filtered frame
        mgf_mask_ai = mgf_mask_ai.reindex(meGO_filtered.index)
        mgf_mask_aj = mgf_mask_aj.reindex(meGO_filtered.index)
        for atypes in itertools.permutations(sym[1:]):
            t_df_ai = meGO_filtered[meGO_filtered["ai"].str.startswith(f"{atypes[0]}_") & mgf_mask_ai]
            t_df_aj = meGO_filtered[meGO_filtered["aj"].str.startswith(f"{atypes[0]}_") & mgf_mask_aj]
            t_df_ai.loc[:, "ai"] = t_df_ai["ai"].str.replace(r"^(.*?)_", atypes[1] + "_", regex=True)
            t_df_aj.loc[:, "aj"] = t_df_aj["aj"].str.replace(r"^(.*?)_", atypes[1] + "_", regex=True)
            df_list.extend([t_df_ai, t_df_aj])

    df_tmp = pd.concat(df_list, ignore_index=True)
    df_list = []
    df_tmp.drop_duplicates(inplace=True)

    for sym in symmetry:
        if not sym:
            continue
        df_tmp_filt, df_mask_ai, df_mask_aj = _filter_and_masks(df_tmp, "ai", "aj", sym[0])
        df_mask_ai = df_mask_ai.reindex(df_tmp_filt.index)
        df_mask_aj = df_mask_aj.reindex(df_tmp_filt.index)
        for atypes in itertools.permutations(sym[1:]):
            t_df_ai = df_tmp_filt[df_tmp_filt["ai"].str.startswith(f"{atypes[0]}_") & df_mask_ai]
            t_df_aj = df_tmp_filt[df_tmp_filt["aj"].str.startswith(f"{atypes[0]}_") & df_mask_aj]
            t_df_ai.loc[:, "ai"] = t_df_ai["ai"].str.replace(r"^(.*?)_", atypes[1] + "_", regex=True)
            t_df_aj.loc[:, "aj"] = t_df_aj["aj"].str.replace(r"^(.*?)_", atypes[1] + "_", regex=True)
            df_list.extend([t_df_ai, t_df_aj])

    tmp_df = pd.concat(df_list + [df_tmp], ignore_index=True)
    tmp_df.drop_duplicates(inplace=True)

    return tmp_df


def init_LJ_datasets(meGO_ensemble, matrices, args):
    """
    Assembles the full training dataset by merging train/reference contact matrices
    with 1-4 pair data and computing default repulsive and MG sigma/epsilon values.

    Parameters
    ----------
    meGO_ensemble : dict
        The initialized meGO ensemble.
    matrices : dict
        Contains 'reference_matrices' and 'train_matrices'.
    args : argparse.Namespace
        Parsed command-line arguments.

    Returns
    -------
    train_dataset : pd.DataFrame
        Fully assembled and annotated training dataset ready for generate_LJ.
    """
    td_fields = [
        "molecule_name_ai",
        "ai",
        "molecule_name_aj",
        "aj",
        "distance",
        "probability",
        "cutoff",
        "same_chain",
        "source",
        "reference",
        "epsilon_0",
        "epsilon_prior",
        "sigma_prior",
        "md_threshold",
        "p_floor",
        "rc_distance",
        "rc_probability",
        "learned",
    ]

    chunks = []
    for name, ref_name in meGO_ensemble.train_matrix_tuples:
        if ref_name not in matrices["reference_matrices"]:
            raise RuntimeError(
                f'Encountered error while trying to find {ref_name} in reference matrices {matrices["reference_matrices"].keys()}'
            )

        temp_merged = pd.merge(
            matrices["train_matrices"][name],
            matrices["reference_matrices"][ref_name],
            left_index=True,
            right_index=True,
            how="outer",
        )

        if (np.abs(temp_merged["rc_cutoff"] - temp_merged["cutoff"])).max() > 0:
            detail = (
                temp_merged[["ai", "aj", "rc_ai", "rc_aj", "source", "rc_source", "cutoff", "rc_cutoff", "same_chain"]]
                .loc[(np.abs(temp_merged["rc_cutoff"] - temp_merged["cutoff"]) > 0)]
                .to_string()
            )
            raise RuntimeError(
                f"Inconsistent cutoff values between the TRAINING and corresponding REFERENCE input data\n{detail}"
            )

        # Restrict the check to contacts that appear in both matrices: the outer
        # merge leaves rc_same_chain = NaN for training contacts that have no
        # counterpart in the reference, and those rows must not trigger the error.
        # Cast to bool before comparing: after an outer join, boolean columns that
        # receive any NaN are upcast to object dtype, and Series.equals() is
        # dtype-sensitive, so object([True]) != bool([True]) even though the
        # values are identical. A plain != on bool-cast values avoids this.
        both_present = temp_merged["same_chain"].notna() & temp_merged["rc_same_chain"].notna()
        mismatched = both_present & (
            temp_merged["same_chain"].astype(bool) != temp_merged["rc_same_chain"].astype(bool)
        )
        if mismatched.any():
            diff_indices = temp_merged.index[mismatched].tolist()
            raise RuntimeError(
                f"You are pairing intra and inter molecular training and reference data\n"
                f"Mismatched indices: {diff_indices}"
            )

        chunks.append(temp_merged[td_fields])

    train_dataset = (
        pd.concat(chunks, axis=0, sort=False, ignore_index=True) if chunks else pd.DataFrame(columns=td_fields)
    )

    train_dataset["molecule_name_ai"] = train_dataset["molecule_name_ai"].astype("category")
    train_dataset["molecule_name_aj"] = train_dataset["molecule_name_aj"].astype("category")
    train_dataset["source"] = train_dataset["source"].astype("category")

    all_bd = bonded.generate_bond_distance_data(meGO_ensemble)

    train_dataset = pd.merge(
        train_dataset,
        all_bd[["ai", "aj", "bond_distance"]],
        how="left",
        on=["ai", "aj"],
    )
    train_dataset["bond_distance"] = train_dataset["bond_distance"].fillna(config.max_bond_separation + 1).astype(int)

    train_dataset["ai"] = train_dataset["ai"].astype("category")
    train_dataset["aj"] = train_dataset["aj"].astype("category")

    # Remove 0_1_2_3 intramolecular interactions
    train_dataset = train_dataset[
        ~((train_dataset["same_chain"]) & (train_dataset["bond_distance"] <= config.bond14_separation))
    ]
    train_dataset.reset_index(inplace=True)

    # default repulsive C12
    train_dataset["rep"] = np.sqrt(
        train_dataset["ai"].map(meGO_ensemble.sbtype_c12_dict) * train_dataset["aj"].map(meGO_ensemble.sbtype_c12_dict)
    )
    train_dataset["type_pair"] = (
        train_dataset["ai"].map(meGO_ensemble.sbtype_type_dict)
        + "_"
        + train_dataset["aj"].map(meGO_ensemble.sbtype_type_dict)
    )

    # Build a lookup that covers both "atp1_atp2" and "atp2_atp1" orderings
    c12_lookup = pd.concat(
        [
            type_definitions._c12_df.set_index(
                type_definitions._c12_df["atp1"] + "_" + type_definitions._c12_df["atp2"]
            )["c12"],
            type_definitions._c12_df.set_index(
                type_definitions._c12_df["atp2"] + "_" + type_definitions._c12_df["atp1"]
            )["c12"],
        ]
    )
    # if a pair appears in both directions with different values, keep one consistently
    c12_lookup = c12_lookup[~c12_lookup.index.duplicated(keep="first")]

    # vectorized replace: use matched c12 where found, else keep existing rep
    train_dataset["rep"] = train_dataset["type_pair"].map(c12_lookup).fillna(0)

    # Local protein rules (type_definitions.atom_type_combinations) replace the type-table c12 for
    # specific same-chain pairs. make_mat uses them for the intramolecular cutoffs and pairs.py writes
    # them as pairs, so rep must follow them too. Pairs at <= 3 bonds were already removed above; this
    # matters for the 1-5 backbone rules, e.g. O(i)-C(i+1) and C(i)-N(i+2).
    pairs14 = bonded.generate_14_data(meGO_ensemble)
    if not pairs14.empty:
        mol_names = pairs14["molecule_name_ai"].astype(str).str.split("_", n=1).str[1]
        pairs14 = pairs14.loc[mol_names.map(meGO_ensemble.molecule_type_dict).eq("protein").to_numpy()]
    if not pairs14.empty:
        # later rules override earlier ones for the same pair, as in make_mat.generate_c12_values
        local_c12 = pairs14.assign(ai=pairs14["ai"].astype(str), aj=pairs14["aj"].astype(str))
        local_c12 = local_c12.drop_duplicates(subset=["ai", "aj"], keep="last").set_index(["ai", "aj"])["c12"]
        key = pd.MultiIndex.from_arrays([train_dataset["ai"].astype(str), train_dataset["aj"].astype(str)])
        local_rep = local_c12.reindex(key).to_numpy(dtype=float)
        is_local = train_dataset["same_chain"].fillna(False).astype(bool).to_numpy() & ~np.isnan(local_rep)
        train_dataset["rep"] = np.where(is_local, local_rep, train_dataset["rep"].to_numpy(dtype=float))

    # default (mg) sigma
    pairwise_mg_sigma = (
        train_dataset["ai"].map(meGO_ensemble.sbtype_mg_c12_dict)
        * train_dataset["aj"].map(meGO_ensemble.sbtype_mg_c12_dict)
        / (
            train_dataset["ai"].map(meGO_ensemble.sbtype_mg_c6_dict)
            * train_dataset["aj"].map(meGO_ensemble.sbtype_mg_c6_dict)
        )
    ) ** (1 / 12)
    train_dataset["mg_sigma"] = pairwise_mg_sigma

    # default (mg) epsilon
    pairwise_mg_epsilon = (
        train_dataset["ai"].map(meGO_ensemble.sbtype_mg_c6_dict)
        * train_dataset["aj"].map(meGO_ensemble.sbtype_mg_c6_dict)
    ) / (
        4
        * np.sqrt(
            train_dataset["ai"].map(meGO_ensemble.sbtype_mg_c12_dict)
            * train_dataset["aj"].map(meGO_ensemble.sbtype_mg_c12_dict)
        )
    )
    train_dataset["mg_epsilon"] = pairwise_mg_epsilon

    # Apply special non-local interaction rules from type_definitions.
    #
    # The naive approach iterates over every rule, computes a boolean mask by
    # scanning type_ai/type_aj for each (type_i, type_j) pair (186 scans total),
    # then writes results with .loc — slow for large datasets.
    #
    # Instead we build two tiny 2D lookup tables indexed by integer atom-type
    # codes, do a single vectorised fancy-index to get the per-row rule outcome,
    # then apply all updates with np.where on bare numpy arrays.

    # --- Step 1: assign a small integer code to every atom type in the rules ---
    # Types absent from the rules get code 0 ("no rule applies").
    all_rule_types = sorted(
        {atomtype for rule in type_definitions.special_non_local for side in rule["atomtypes"] for atomtype in side}
    )
    type_to_code = {atomtype: code for code, atomtype in enumerate(all_rule_types, start=1)}
    n_codes = len(all_rule_types) + 1  # +1 for the 0 sentinel

    # Rule-outcome codes (int8 to keep the tables tiny):
    #   1 = repulsive with a fixed epsilon value
    #   2 = repulsive, derive mg parameters from the existing rep (epsilon=None)
    #   3 = attractive
    REP_FIXED, REP_NONE, ATT = np.int8(1), np.int8(2), np.int8(3)

    # --- Step 2: fill the lookup tables (one entry per ordered type pair) ---
    lut_outcome = np.zeros((n_codes, n_codes), dtype=np.int8)
    lut_epsilon = np.full((n_codes, n_codes), np.nan)
    lut_sigma = np.full((n_codes, n_codes), np.nan)

    for rule in type_definitions.special_non_local:
        types_i, types_j = rule["atomtypes"]
        epsilon = rule["epsilon"]
        sigma = rule.get("sigma")
        if rule["interaction"] == "rep":
            outcome = REP_FIXED if epsilon is not None else REP_NONE
        else:
            outcome = ATT
        for ti in types_i:
            for tj in types_j:
                for ci, cj in ((type_to_code[ti], type_to_code[tj]), (type_to_code[tj], type_to_code[ti])):
                    lut_outcome[ci, cj] = outcome
                    lut_epsilon[ci, cj] = epsilon if epsilon is not None else np.nan
                    lut_sigma[ci, cj] = sigma if sigma is not None else np.nan

    # --- Step 3: encode every row's ai/aj type string as an integer code ---
    # Two chained pandas .map() calls; no Python loop over rows.
    ai_codes = (
        train_dataset["ai"].map(meGO_ensemble.sbtype_type_dict).map(type_to_code).fillna(0).to_numpy(dtype=np.intp)
    )
    aj_codes = (
        train_dataset["aj"].map(meGO_ensemble.sbtype_type_dict).map(type_to_code).fillna(0).to_numpy(dtype=np.intp)
    )

    # --- Step 4: single vectorised lookup — one numpy fancy-index per table ---
    row_outcome = lut_outcome[ai_codes, aj_codes]
    row_epsilon = lut_epsilon[ai_codes, aj_codes]
    row_sigma = lut_sigma[ai_codes, aj_codes]

    # --- Step 5: apply all rule outcomes in one pass with np.where on numpy arrays ---
    # Working on raw arrays avoids the per-call pandas alignment overhead of .loc.
    rep = train_dataset["rep"].to_numpy(dtype=float)
    mg_epsilon = train_dataset["mg_epsilon"].to_numpy(dtype=float)
    mg_sigma = train_dataset["mg_sigma"].to_numpy(dtype=float)

    is_rep_fixed = row_outcome == REP_FIXED
    is_rep_none = row_outcome == REP_NONE
    is_att = row_outcome == ATT

    # repulsive, fixed epsilon: override rep, mg_epsilon, and mg_sigma
    rep = np.where(is_rep_fixed, row_epsilon, rep)
    mg_epsilon = np.where(is_rep_fixed, -row_epsilon, mg_epsilon)
    mg_sigma = np.where(is_rep_fixed, row_epsilon ** (1 / 12) / 2 ** (1 / 6), mg_sigma)

    # repulsive, epsilon=None: derive mg_epsilon and mg_sigma from the existing rep
    mg_epsilon = np.where(is_rep_none, -rep, mg_epsilon)
    mg_sigma = np.where(is_rep_none, rep ** (1 / 12) / 2 ** (1 / 6), mg_sigma)

    # attractive: override mg_epsilon and/or mg_sigma where the rule specifies them
    mg_epsilon = np.where(is_att & ~np.isnan(row_epsilon), row_epsilon, mg_epsilon)
    mg_sigma = np.where(is_att & ~np.isnan(row_sigma), row_sigma, mg_sigma)

    train_dataset["rep"] = rep
    train_dataset["mg_epsilon"] = mg_epsilon
    train_dataset["mg_sigma"] = mg_sigma

    train_dataset.dropna(subset=["mg_sigma"], inplace=True)
    train_dataset = train_dataset.loc[train_dataset["rep"] > 0.0]

    if (np.abs(train_dataset["cutoff"] - 1.45 * train_dataset["rep"] ** (1 / 12))).max() > 1e-5:
        detail = (
            train_dataset[["ai", "aj", "source", "same_chain", "cutoff", "rep"]]
            .loc[(np.abs(train_dataset["cutoff"] - 1.45 * train_dataset["rep"] ** (1 / 12)) > 1e-5)]
            .to_string()
        )
        raise RuntimeError(f"Inconsistent cutoff and C12 repulsive values\n{detail}")

    return train_dataset


def _add_c6_c12(df):
    """Compute c6/c12 columns in-place from epsilon and sigma."""
    df["c6"] = np.where(df["epsilon"] < 0.0, 0.0, 4 * df["epsilon"] * df["sigma"] ** 6)
    df["c12"] = np.where(df["epsilon"] < 0.0, -df["epsilon"], 4 * df["epsilon"] * df["sigma"] ** 12)


def generate_LJ(meGO_ensemble, train_dataset, parameters):
    """
    Generates production LJ interactions from the training dataset.

    Parameters
    ----------
    meGO_ensemble : dict
        The initialized meGO ensemble.
    train_dataset : pd.DataFrame
        Output of init_LJ_datasets.
    parameters : argparse.Namespace
        Parsed command-line arguments.

    Returns
    -------
    meGO_LJ : pd.DataFrame
        Non-bonded LJ interactions for ffnonbonded.itp.
    meGO_LJ_14 : pd.DataFrame
        1-4 LJ interactions for the topology pairs section.
    stat_str : str
        Statistics string for the header.
    """
    st = time.time()
    _term.sub("Set sigma and epsilon")
    meGO_LJ = train_dataset[train_dataset["learned"] == 1].copy()

    needed_fields = [
        "molecule_name_ai",
        "ai",
        "molecule_name_aj",
        "aj",
        "probability",
        "same_chain",
        "source",
        "reference",
        "rc_probability",
        "sigma",
        "epsilon",
        "bond_distance",
        "rep",
        "sigma_prior",
        "epsilon_prior",
        "mg_sigma",
        "mg_epsilon",
        "md_threshold",
        "p_floor",
        "learned",
    ]

    with _term.spinner("computing sigma / epsilon"):
        meGO_LJ = set_sig_epsilon(meGO_LJ, parameters)[needed_fields]

    et = time.time()
    _term.timing(et - st)
    st = et

    if parameters.symmetry:
        _term.sub("Apply the defined atomic symmetries")
        with _term.spinner("applying symmetries"):
            meGO_LJ_sym = apply_symmetries(meGO_ensemble, meGO_LJ, parameters.symmetry)
        meGO_LJ = pd.concat([meGO_LJ, meGO_LJ_sym])
        meGO_LJ.reset_index(inplace=True)
        et = time.time()
        _term.timing(et - st)
        st = et

    _term.sub("Merging multiple states (training, symmetries, inter/intra)")

    with _term.spinner("merging"):
        # Merging priority: learned > not learned, attractive > repulsive, shorter > longer, stronger attractive, weaker repulsive
        meGO_LJ["type"] = np.sign(meGO_LJ["epsilon"])
        meGO_LJ.sort_values(
            by=["ai", "aj", "same_chain", "learned", "type", "sigma", "epsilon"],
            ascending=[True, True, True, False, False, True, False],
            inplace=True,
        )
        meGO_LJ = meGO_LJ.drop_duplicates(subset=["ai", "aj", "same_chain"], keep="first")

        # Remove contacts that are effectively identical to the default MG prior
        meGO_LJ = meGO_LJ.loc[
            ~(
                (meGO_LJ["epsilon"] > 0)
                & (meGO_LJ["mg_epsilon"] > 0)
                & ((abs(meGO_LJ["epsilon"] - meGO_LJ["mg_epsilon"]) / meGO_LJ["mg_epsilon"]) < config.learn_tolerance)
                & ((abs(meGO_LJ["sigma"] - meGO_LJ["mg_sigma"]) / meGO_LJ["mg_sigma"]) < config.learn_tolerance)
                & ((meGO_LJ["bond_distance"] > config.bond14_separation) | (~meGO_LJ["same_chain"]))
            )
        ]
        meGO_LJ = meGO_LJ.loc[
            ~(
                (meGO_LJ["epsilon"] < 0)
                & (meGO_LJ["mg_epsilon"] < 0)
                & (
                    (abs(meGO_LJ["epsilon"] - meGO_LJ["mg_epsilon"]) / abs(meGO_LJ["mg_epsilon"]))
                    < config.learn_tolerance
                )
                & ((meGO_LJ["bond_distance"] > config.bond14_separation) | (~meGO_LJ["same_chain"]))
                & ~((meGO_LJ["bond_distance"] <= config.max_bond_separation) & (meGO_LJ["same_chain"]))
            )
        ]

        meGO_LJ = meGO_LJ[needed_fields]

        stat_str = fileio.print_stats(meGO_LJ)

        # --- identify duplicates ON ORIGINAL DATA ---
        dup_mask = meGO_LJ.duplicated(subset=["ai", "aj"], keep=False)
        # --- pairs section (ONLY intramolecular interactions from duplicated pairs) ---
        dup_df = meGO_LJ.loc[dup_mask].copy()
        meGO_LJ_14 = (
            dup_df.assign(_priority=~dup_df["same_chain"])
            .sort_values(["ai", "aj", "_priority"])
            .drop_duplicates(subset=["ai", "aj"], keep="first")
            .drop(columns="_priority")
        )
        # ffnonbonded: prioritise intermolecular interactions on duplicate ai/aj
        meGO_LJ.sort_values(by=["ai", "aj", "same_chain"], ascending=[True, True, True], inplace=True)
        meGO_LJ = meGO_LJ.drop_duplicates(subset=["ai", "aj"], keep="first")

        # no cross interactions
        common = meGO_LJ_14["molecule_name_ai"].cat.categories.union(meGO_LJ_14["molecule_name_aj"].cat.categories)
        meGO_LJ_14["molecule_name_ai"] = meGO_LJ_14["molecule_name_ai"].cat.set_categories(common)
        meGO_LJ_14["molecule_name_aj"] = meGO_LJ_14["molecule_name_aj"].cat.set_categories(common)
        meGO_LJ_14 = meGO_LJ_14[meGO_LJ_14["molecule_name_ai"] == meGO_LJ_14["molecule_name_aj"]]
        # intramolecular interactions within few bonds should be move in pairs
        copy_intra = meGO_LJ.loc[(meGO_LJ["same_chain"]) & (meGO_LJ["bond_distance"] <= config.max_bond_separation)]
        meGO_LJ_14 = pd.concat([meGO_LJ_14, copy_intra], axis=0, sort=False, ignore_index=True)
        meGO_LJ = meGO_LJ.loc[~((meGO_LJ["same_chain"]) & (meGO_LJ["bond_distance"] <= config.max_bond_separation))]

        if parameters.force_split:
            split_ii = meGO_LJ.loc[(meGO_LJ["same_chain"])]
            meGO_LJ_14 = pd.concat([meGO_LJ_14, split_ii], axis=0, sort=False, ignore_index=True)
            meGO_LJ = meGO_LJ.loc[(~meGO_LJ["same_chain"])]

        # Add MG prior interactions for pairs not learned in any other way
        needed_fields_mg = [f for f in needed_fields if f not in {"sigma_prior", "epsilon_prior"}]
        basic_LJ = mg.generate_MG_LJ(meGO_ensemble)[needed_fields_mg]
        meGO_LJ = pd.concat([meGO_LJ, basic_LJ])

        # Symmetrize
        inverse_meGO_LJ = meGO_LJ.rename(
            columns={
                "ai": "aj",
                "aj": "ai",
                "molecule_name_ai": "molecule_name_aj",
                "molecule_name_aj": "molecule_name_ai",
            }
        )
        meGO_LJ = pd.concat([meGO_LJ, inverse_meGO_LJ], axis=0, sort=False, ignore_index=True)

        meGO_LJ["ai"] = meGO_LJ["ai"].astype("category")
        meGO_LJ["aj"] = meGO_LJ["aj"].astype("category")
        meGO_LJ["molecule_name_ai"] = meGO_LJ["molecule_name_ai"].astype("category")
        meGO_LJ["molecule_name_aj"] = meGO_LJ["molecule_name_aj"].astype("category")

        meGO_LJ.sort_values(by=["ai", "aj", "learned", "sigma"], ascending=[True, True, False, True], inplace=True)
        meGO_LJ = meGO_LJ.drop_duplicates(subset=["ai", "aj"], keep="first")

        _add_c6_c12(meGO_LJ)
        _add_c6_c12(meGO_LJ_14)

    et = time.time()
    _term.timing(et - st)

    return meGO_LJ, meGO_LJ_14, stat_str
