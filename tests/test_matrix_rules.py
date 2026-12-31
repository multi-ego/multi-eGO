"""Quantile normalisation of the interaction matrix (q_norm) and the side chain-backbone H-bond term."""
import numpy as np

from multiego import type_definitions as td
from multiego.interaction_matrix import InteractionMatrix


def _old_regall(ps, emax, pth):
    e = -emax / np.log(1e-4) * np.log((ps + 1e-10) / max(1e-4, pth))
    e /= np.max(e)
    e = np.where(e == -np.inf, -2, e)
    return np.where(e > 0.0, 0.07 + e * (emax - 0.07), e)


def test_regall_without_quantile_is_the_original_rule():
    ps = np.array([0.0, 0.01, 0.1, 0.3, 1.0, 3.0])
    got = InteractionMatrix.regall(None, ps, 1, 0.2, 0.27)
    assert np.allclose(got, _old_regall(ps, 0.2, 0.27))


def test_regall_quantile_saturates_and_ignores_unused_pairs():
    ps = np.array([0.0, 0.1, 0.3, 0.5, 1.0, 2.0, 50.0])
    used = np.array([True, True, True, True, True, True, False])  # the outlier is overridden elsewhere
    e = InteractionMatrix.regall(None, ps, 1, 0.2, 0.27, quantile=1.0, used=used)
    att = e > 0
    # attractive / repulsive split unchanged
    assert np.array_equal(att, _old_regall(ps, 0.2, 0.27) > 0)
    # the strongest used pair reaches emax, the unused outlier is capped there, the floor is kept
    assert np.isclose(e[5], 0.2) and np.isclose(e[6], 0.2)
    assert e[att].min() >= 0.07
    e95 = InteractionMatrix.regall(None, ps, 1, 0.2, 0.27, quantile=0.5, used=used)
    assert (np.isclose(e95[att], 0.2)).sum() >= 2
    assert np.all(e95[att] >= e[att] - 1e-12)


def test_default_matrix_classes_and_sc_hbond():
    m = td.matrix
    att = {frozenset((x["atomtypes"][0][0], x["atomtypes"][1][0])): x for x in td.special_non_local
           if x["interaction"] == "att"}
    for t in td.SC_HB_ACCEPTORS_H:
        x = att[frozenset(("H", t))]
        assert np.isclose(x["epsilon"], td.EPS_SC_HB_H)
        assert np.isclose(x["sigma"] * 2 ** (1 / 6), td.RMIN_SC_HB_H)
    for t in td.SC_HB_ACCEPTORS_N:
        x = att[frozenset(("N", t))]
        assert np.isclose(x["epsilon"], td.EPS_SC_HB_N)
        assert np.isclose(x["sigma"] * 2 ** (1 / 6), td.RMIN_SC_HB_N)
    assert frozenset(("N", "OAr")) not in m.pair_eps
    # heavy-atom side-chain H-bonds: pair epsilon and r_min = data mode
    for table, eps in ((td.SC_HB_BBO, td.EPS_SC_HB_BBO), (td.SC_HB_SCSC, td.EPS_SC_HB_SCSC)):
        for (a, b), rmin in table.items():
            x = att[frozenset((a, b))]
            assert np.isclose(x["epsilon"], eps)
            assert np.isclose(x["sigma"] * 2 ** (1 / 6), rmin)
    assert len(td.SC_HB_SCSC) == 24 and len(td.SC_HB_BBO) == 6
    for k in (("NT", "OAr"), ("NE", "OA"), ("O", "NE")):
        assert frozenset(k) not in m.pair_eps
    # set Q: like-charge / donor-donor / acceptor-acceptor polar side-chain pairs repulsive
    assert len(td.POLAR_REPULSIVE) == 15 and not set(map(frozenset, td.POLAR_REPULSIVE)) & set(att)
    # backbone H-bond (set Q)
    assert np.isclose(att[frozenset(("H", "O"))]["epsilon"], 3.36)
    # probability-derived pairs stay within [0.07, EMAX] of their class
    eps = [x["epsilon"] for k, x in att.items() if k not in m.pair_eps]
    assert min(eps) >= 0.07 - 1e-12 and max(eps) <= max(td.EMAX, td.EMAX_BKBN, td.EMAX_SC_BKBN) + 1e-12
