"""Model pipelines and the nested fit (docs/PROTOCOL.md, section Models)."""
from __future__ import annotations

import numpy as np
from sklearn.compose import ColumnTransformer
from sklearn.dummy import DummyRegressor
from sklearn.ensemble import RandomForestRegressor
from sklearn.impute import SimpleImputer
from sklearn.linear_model import Ridge
from sklearn.model_selection import GridSearchCV, GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

from .features import FEATURE_SETS, META_CAT

CONFIGS = {  # name: (model kind, feature set)
    "baseline": ("median", "F1"),
    "ridge_F1": ("ridge", "F1"),
    "ridge_F3": ("ridge", "F3"),
    "rf_F1": ("rf", "F1"),
    "rf_F2": ("rf", "F2"),
    "rf_F3": ("rf", "F3"),
}
MAIN = "rf_F3"
GRIDS = {
    "median": {},
    "ridge": {"model__alpha": [0.1, 1.0, 10.0, 100.0]},
    "rf": {"model__min_samples_leaf": [1, 3, 5], "model__max_features": [0.33, 1.0]},
}


def pipeline(kind: str, feature_set: str, seed: int = 0) -> Pipeline:
    cols = FEATURE_SETS[feature_set]
    num = [c for c in cols if c not in META_CAT]
    cat = [c for c in cols if c in META_CAT]
    parts = []
    if num:
        parts.append(("num", Pipeline([("impute", SimpleImputer(strategy="median")),
                                       ("scale", StandardScaler())]), num))
    if cat:
        parts.append(("cat", OneHotEncoder(handle_unknown="ignore", sparse_output=False), cat))
    pre = ColumnTransformer(parts, remainder="drop")  # any column not listed never reaches the model
    if kind == "median":
        model = DummyRegressor(strategy="median")
    elif kind == "ridge":
        model = Ridge()
    elif kind == "rf":
        model = RandomForestRegressor(n_estimators=500, random_state=seed, n_jobs=-1)
    else:
        raise ValueError(kind)
    return Pipeline([("pre", pre), ("model", model)])


def fit_nested(kind, feature_set, X, y, groups, seed=0):
    """Hyperparameters by grouped 3-fold inner CV on the training rows only. Returns the refitted pipeline."""
    pipe = pipeline(kind, feature_set, seed)
    grid = GRIDS[kind]
    if not grid:
        return pipe.fit(X, y), {}
    gs = GridSearchCV(pipe, grid, cv=GroupKFold(n_splits=3, shuffle=True, random_state=seed),
                      scoring="neg_mean_absolute_error", refit=True, n_jobs=1)
    gs.fit(X, y, groups=groups)
    return gs.best_estimator_, gs.best_params_


def conformal_quantile(kind, feature_set, params, X, y, groups, alpha=0.1, seed=0):
    """Split-conformal half-width from out-of-fold residuals of an inner grouped 5-fold on the training rows."""
    res = np.empty(len(y))
    inner = GroupKFold(n_splits=5, shuffle=True, random_state=seed)
    for tr, te in inner.split(X, y, groups):
        p = pipeline(kind, feature_set, seed).set_params(**params)
        p.fit(X.iloc[tr], y[tr])
        res[te] = np.abs(y[te] - p.predict(X.iloc[te]))
    return conformal_rank(res, alpha)


def conformal_rank(res: np.ndarray, alpha: float) -> float:
    """The k-th smallest residual, k = ceil((1 - alpha)(n + 1)); infinite when k > n (too few residuals)."""
    n = len(res)
    k = int(np.ceil((1 - alpha) * (n + 1)))
    return float("inf") if k > n else float(np.sort(res)[k - 1])
