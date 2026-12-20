"""End-to-end checks on small fictional selection examples and the decision boundary."""

from copy import deepcopy

import numpy as np
import pytest

from oncopredict import active as study
from oncopredict.acquisition import Vault
from oncopredict.active_analysis import check_head, paired, verdict, verify_group
from oncopredict.active_policy import pair_matrix, select
from oncopredict.survival import concordance


def sample():
    rng = np.random.default_rng(621351)
    return (
        rng.normal(size=(62, 8)),
        rng.exponential(size=62),
        rng.random(62) < 0.45,
        rng.permutation(62),
    )


def test_sequential_refit_and_masking_at_both_checkpoints():
    x, t, d, perm = sample()
    for p in study.POLICIES:
        ids, history = select(x, Vault(t, d), perm, 38, p)
        prefix, earlier = select(x, Vault(t, d), perm, 25, p)
        np.testing.assert_array_equal(ids[:25], prefix)
        assert history[:12] == earlier
        unseen = np.ones(len(x), bool)
        unseen[prefix] = False
        y = np.where(unseen, t * 10 + 1, t)
        flag = d ^ unseen
        changed, _ = select(x, Vault(y, flag), perm, 38, p)
        np.testing.assert_array_equal(changed[:26], ids[:26])
        if p in ("coverage", "diversity", "static", "random"):
            np.testing.assert_array_equal(ids, changed)
        b, _ = study.fit_head(x, t, d, prefix, [])
        c, _ = study.fit_head(x, y, flag, prefix, [])
        np.testing.assert_array_equal(b, c)


def test_equal_profiles_and_all_censoring_are_charged():
    x, t, d, perm = sample()
    x[:] = 0
    d[:] = False
    coef, history = study.acquire(x, t, d, perm, [])
    assert not coef.any() and history["full_failed"]
    for policy, item in history["policies"].items():
        assert item["order"] == perm[:38].tolist()
        assert item["fail25"] == item["fail38"] == 1
        if policy in ("sign_only", "proposed", "product", "static"):
            assert all(item["fallback"])
    verify_group(x, t, d, perm, history, coef)


def test_constant_residual_only_rescales_information():
    x, t, d, perm = sample()
    design = np.column_stack([np.ones(len(x)), x])
    args = (design, np.ones(9) * 0.2, np.eye(9), np.ones(62), np.ones(62) * 2)
    a = pair_matrix(*args, np.full(62, 0.2))
    b = pair_matrix(*args, np.full(62, 0.9), residual=False)
    np.testing.assert_allclose(a, 0.8 * b, atol=1e-13)
    with pytest.raises(ValueError, match="coverage"):
        pair_matrix(*args, np.full(62, 1.1))
    with pytest.raises(ValueError, match="selection"):
        select(x, Vault(t, d), np.zeros_like(perm), 38)


def test_direct_pairs_and_history_validation():
    x, t, d, perm = sample()
    coef, history = study.acquire(x, t, d, perm, [])
    verify_group(x, t, d, perm, history, coef)
    bad = deepcopy(history)
    bad["policies"]["proposed"]["order"][20] = bad["policies"]["proposed"]["order"][0]
    with pytest.raises(ValueError, match="review history"):
        verify_group(x, t, d, perm, bad, coef)
    with pytest.raises(ValueError, match="Cox fit"):
        check_head(x, t, d, np.arange(62), coef[-1] + 0.1, 0)
    scores = coef @ x.T
    np.testing.assert_allclose(
        study.strict_c(t, d, scores), [concordance(t, d, s) for s in scores], atol=1e-14
    )


def test_test_split_unavailable_until_after_all_fits(monkeypatch):
    reads = []
    original = study.generate

    def fake(split, seed):
        reads.append(split)
        assert split == "target_train"
        return original(split, seed)

    monkeypatch.setattr(study, "generate", fake)
    params, log = study.fit_rep(142)
    assert reads == ["target_train"]
    monkeypatch.setattr(study, "generate", original)
    rows = study.evaluate(142, params, log)
    assert len(rows) == 8 and len({row["full"] for row in rows}) == 1
    assert rows[0]["seed"] == 951842


def test_decision_requires_lower_bound_strictly_greater():
    assert verdict(paired([0.005] * 2), 0.005) == "unresolved"
    assert verdict(paired([0.006] * 2), 0.005) == "met"
    assert verdict(paired([-0.02] * 2), -0.01) == "below target"
    assert verdict(paired([-0.06, 0.05]), -0.01) == "unresolved"
    assert paired([-0.02, -0.021, 0.003])["losses"] == 1
    assert len(study.settings(100)) == 6 and len(study.settings(101)) == 1
    assert study.seed_for(1) == 951701 and study.seed_for(400) == 952100
