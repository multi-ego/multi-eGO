"""
Unit tests for the learning-rule switch of lj.set_sig_epsilon (--lj_rule).

Rules: anchored_cap (default), anchored (40c30def), rc_threshold (before 40c30def), learning_r (a3537039).
"""

import argparse
import numpy as np
import pandas as pd
import pytest

EPS_MIN = 0.07


def _row(**kw):
    d = dict(
        probability=0.2,
        rc_probability=0.01,
        md_threshold=0.001,
        p_floor=0.001,
        epsilon_prior=0.0,
        sigma_prior=0.35,
        epsilon_0=0.3,
        distance=0.38,
        rc_distance=0.40,
        rep=1e-6,
        bond_distance=10,
        same_chain=False,
        learned=False,
        mg_epsilon=0.085,
        mg_sigma=0.35,
    )
    d.update(kw)
    return pd.DataFrame([d])


def _rc(md, eps0, eps_prior):
    """rc_threshold and limit_rc_att as in contacts.py before 40c30def."""
    ep = max(0.0, eps_prior)
    rc_thr = md ** ((eps0 - ep) / (eps0 - EPS_MIN))
    lim = rc_thr ** ((ep - EPS_MIN) / (eps0 - ep))
    if lim < 1 and eps_prior < 0:
        lim = 1.0
    return rc_thr, lim


class TestLJRuleSwitch:

    @pytest.fixture(autouse=True)
    def load_module(self, stub_deps):
        from multiego import lj

        self.lj = lj

    def _run(self, rule, **kw):
        args = argparse.Namespace() if rule is None else argparse.Namespace(lj_rule=rule)
        return self.lj.set_sig_epsilon(_row(**kw), args)

    def test_default_is_anchored_cap(self):
        for kw in (
            dict(),
            dict(epsilon_prior=0.25, mg_epsilon=0.25),
            dict(probability=0.005, epsilon_prior=0.1),
            dict(probability=0.002, rc_probability=0.2, epsilon_prior=-1e-6, mg_epsilon=-1e-6),
        ):
            a = self._run(None, **kw)
            b = self._run("anchored_cap", **kw)
            pd.testing.assert_frame_equal(a.reset_index(drop=True), b.reset_index(drop=True))

    def test_unknown_rule_raises(self):
        with pytest.raises(ValueError):
            self._run("nope")

    def test_cap_only_difference(self):
        """Prior stronger than its reference implies: the cap keeps the prior, anchored allows up to epsilon_0."""
        p, prc, fl, e0, ep = 0.2, 0.01, 0.001, 0.3, 0.25
        s = (e0 - EPS_MIN) / abs(np.log(fl))
        eps_lin = ep + s * np.log(p / prc)
        eps_train = e0 + s * np.log(p)
        assert eps_lin > e0 > ep > eps_train
        cap = self._run("anchored_cap", epsilon_prior=ep).iloc[0]
        nocap = self._run("anchored", epsilon_prior=ep).iloc[0]
        assert cap["epsilon"] == pytest.approx(ep)
        assert nocap["epsilon"] == pytest.approx(e0)

    def test_anchored_same_as_cap_when_cap_does_not_bind(self):
        a = self._run("anchored_cap").iloc[0]
        b = self._run("anchored").iloc[0]
        assert a["epsilon"] == pytest.approx(b["epsilon"])

    def test_rc_threshold_attractive(self):
        p, prc, md, e0 = 0.2, 0.01, 0.001, 0.3
        rc_thr, lim = _rc(md, e0, 0.0)
        P = max(prc, rc_thr)
        assert p > lim * P
        exp = -(e0 / np.log(rc_thr)) * np.log(p / P)
        row = self._run("rc_threshold").iloc[0]
        assert row["learned"] == 1
        assert row["epsilon"] == pytest.approx(exp)
        assert row["sigma"] == pytest.approx(0.38 / 2 ** (1 / 6))

    def test_rc_threshold_mild_enrichment_below_prior(self):
        """The known issue fixed by 40c30def: p_rc < p < rc_threshold gives epsilon < epsilon_prior."""
        md, e0, ep, prc, p = 0.01, 0.3, 0.1, 0.001, 0.015
        rc_thr, lim = _rc(md, e0, ep)
        P = max(prc, rc_thr)
        assert prc < p < rc_thr and p > lim * P
        kw = dict(probability=p, rc_probability=prc, md_threshold=md, p_floor=md, epsilon_prior=ep)
        old = self._run("rc_threshold", **kw).iloc[0]
        new = self._run("anchored_cap", **kw).iloc[0]
        assert old["epsilon"] == pytest.approx(ep - ((e0 - ep) / np.log(rc_thr)) * np.log(p / P))
        assert old["epsilon"] < ep
        assert new["epsilon"] >= ep  # the training cap binds here and keeps the prior
        assert self._run("anchored", **kw).iloc[0]["epsilon"] > ep

    def test_rc_threshold_strict_md(self):
        """Old rules learn only for probability > md_threshold; anchored learns at equality."""
        kw = dict(probability=0.01, md_threshold=0.01, p_floor=0.001, rc_probability=0.0001)
        assert len(self._run("rc_threshold", **kw)) == 0
        assert len(self._run("learning_r", **kw)) == 0
        assert self._run("anchored_cap", **kw).iloc[0]["learned"] == 1

    # mg attractive prior, not enriched: p = 0.04 <= P_att = limit_rc_att * max(0.1, rc_threshold) ~ 0.055
    _NOT_ENRICHED = dict(probability=0.04, rc_probability=0.1, md_threshold=0.01, p_floor=0.01, epsilon_prior=0.1)

    def test_learning_r_weak_attraction_nonlocal(self):
        """mg attractive, not enriched, nonlocal: epsilon_min at the training distance."""
        rc_thr, lim = _rc(0.01, 0.3, 0.1)
        assert 0.04 <= lim * max(0.1, rc_thr)
        row = self._run("learning_r", **self._NOT_ENRICHED).iloc[0]
        assert row["epsilon"] == pytest.approx(EPS_MIN)
        assert row["sigma"] == pytest.approx(0.38 / 2 ** (1 / 6))

    def test_learning_r_local_wall(self):
        """Same contact inside the same-chain 5-bond region: distance-ratio wall."""
        row = self._run("learning_r", bond_distance=4, same_chain=True, **self._NOT_ENRICHED).iloc[0]
        assert row["epsilon"] == pytest.approx(np.clip(-1e-6 * (0.38 / 0.40) ** 12, -2e-6, -0.05e-6))

    def test_learning_r_mg_repulsive_enriched_soft_wall(self):
        """mg repulsive, enriched, rc_probability <= md_threshold: a3537039 gives -0.05 * rep."""
        kw = dict(probability=0.2, rc_probability=0.0005, epsilon_prior=-1e-6, mg_epsilon=-1e-6)
        row = self._run("learning_r", **kw).iloc[0]
        assert row["epsilon"] == pytest.approx(-0.05e-6)

    def test_learning_r_attractive_matches_rc_threshold(self):
        a = self._run("learning_r").iloc[0]
        b = self._run("rc_threshold").iloc[0]
        assert a["epsilon"] == pytest.approx(b["epsilon"])


def test_lj_rule_argument_choices(stub_deps):
    pytest.importorskip("yaml")
    from multiego.arguments import args_dict
    from multiego.lj import LJ_RULES

    spec = args_dict["--lj_rule"]
    assert spec["default"] == "anchored_cap"
    assert tuple(spec["choices"]) == LJ_RULES
