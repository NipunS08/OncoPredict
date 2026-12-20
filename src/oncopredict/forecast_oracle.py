"""Simulation-only candidate controls. These functions never use realized follow-up."""

from functools import lru_cache
from itertools import product

import numpy as np
from scipy.special import expit, roots_hermitenorm

from .pretraining import require
from .synthetic import SPLITS


@lru_cache(maxsize=4)
def normal_rule(order):
    require(type(order) is int and 1 <= order <= 128, "Invalid quadrature order")
    nodes, mass = roots_hermitenorm(order)
    return nodes, mass / mass.sum()


@lru_cache(maxsize=3)
def independent_curve(order):
    """Average over the unobserved independent shortening factor, not its realized value."""
    nodes, mass = normal_rule(order)
    logits = np.linspace(-24, 24, 48001)
    offsets = np.logaddexp(0, 1.6 * nodes)
    rates = np.empty_like(logits)
    for i in range(0, len(logits), 2048):
        section = slice(i, i + 2048)
        rates[section] = expit(logits[section, None] - offsets) @ mass
    return logits, rates


def conditional_rates(factors, censor_order=64):
    """P(event before censoring) given the first four latent factors in each row."""
    f = np.asarray(factors, float)
    require(f.ndim == 2 and f.shape[1] == 4 and np.isfinite(f).all(), "Invalid hidden factors")
    a, b, c, d = f.T
    logit = 0.7 * a - 0.4 * b + 0.8 * np.tanh(c) * np.tanh(d) + np.log(0.45)
    grid, prob = independent_curve(censor_order)
    require(np.all(np.abs(logit) <= 24), "Independent probability beyond interpolation range")
    return {
        "base": expit(logit),
        "independent": np.interp(logit, grid, prob),
        "selective": expit(logit - np.logaddexp(0, 1.6 * a)),
    }


def latent_probabilities(seed, censor_order=64):
    """Only the training factors. No event, censor or independent shortening streams."""
    index = list(SPLITS).index("target_train")
    f = np.random.default_rng([seed, index, 0]).normal(size=(SPLITS["target_train"], 8))
    return conditional_rates(f[:, :4], censor_order)


def posterior(z, params):
    """Mean and covariance of the first four factors conditional on the eight PC scores."""
    p = params["components"]
    require(
        z.ndim == 2
        and z.shape[1] == 8
        and np.isfinite(z).all()
        and p.shape == (64, 8)
        and np.allclose(p.T @ p, np.eye(8), rtol=0, atol=1e-10)
        and np.all(params["pca_sd"] > 0),
        "Invalid fitted PCA",
    )
    s = z * params["pca_sd"] + params["pca_mean"] + params["center"] @ p
    loading = 0.7 * np.repeat(np.eye(8), 8, axis=0)
    b = p.T @ loading
    cov = np.linalg.inv(np.eye(8) + b.T @ b / 0.51)
    mean = s @ b @ cov / 0.51
    return mean[:, :4], cov[:4, :4]


@lru_cache(maxsize=3)
def product_rule(order):
    require(type(order) is int and 1 <= order <= 11, "Invalid product quadrature order")
    nodes, weights = normal_rule(order)
    ix = np.array(list(product(range(order), repeat=4)))
    return nodes[ix], weights[ix].prod(axis=1)


def feature_probabilities(z, params, order=7, censor_order=64):
    """Average over latent residual uncertainty at the visible training coordinates."""
    center, cov = posterior(z, params)
    nodes, mass = product_rule(order)
    offsets = nodes @ np.linalg.cholesky(cov).T
    result = {}
    for left in range(0, len(z), 16):
        ix = slice(left, left + 16)
        f = (center[ix, None, :] + offsets[None, :, :]).reshape(-1, 4)
        for key, probabilities in conditional_rates(f, censor_order).items():
            if key not in result:
                result[key] = np.empty(len(z))
            result[key][ix] = probabilities.reshape(-1, len(mass)) @ mass
    return result
