"""Run the benchmark (docs/PROTOCOL.md). Saves out-of-fold predictions; metrics.py turns them into numbers."""
from __future__ import annotations

import json
import pathlib
import time

import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold

from . import data as D
from .features import analysis_table
from .metrics import compute_all
from .models import CONFIGS, MAIN, conformal_quantile, fit_nested

MIN_POOL = 12
ABLATIONS = {"rf_F3+Tm": ("rf", "F3+Tm")}
SEEDS = list(range(10))


def s1_splits(t: pd.DataFrame, seed: int):
    yield from GroupKFold(n_splits=5, shuffle=True, random_state=seed).split(t, t["y"], t["group"])


def s2_holdouts(t: pd.DataFrame) -> list[str]:
    counts = t["family"].value_counts()
    return sorted(f for f, n in counts.items() if n >= MIN_POOL)


def s2_splits(t: pd.DataFrame):
    for fam in s2_holdouts(t):
        te = np.flatnonzero(t["family"].to_numpy() == fam)
        # Grouping unit for every split is the canonical SMILES: a structure in the held-out family is removed
        # from training even when another polymer with that structure is filed under a different family.
        held = set(t["group"].to_numpy()[te])
        tr = np.flatnonzero((t["family"].to_numpy() != fam) & ~t["group"].isin(held).to_numpy())
        yield fam, tr, te


def _one(t, tr, te, cfg, seed, conformal=False, shuffle_labels=False):
    kind, fs = (CONFIGS | ABLATIONS)[cfg]   # KeyError on an unknown name, never a silent default
    Xtr, Xte = t.iloc[tr], t.iloc[te]
    ytr = t["y"].to_numpy()[tr].copy()
    if shuffle_labels:
        ytr = np.random.default_rng(1000 + seed).permutation(ytr)
    g = t["group"].to_numpy()[tr]
    model, params = fit_nested(kind, fs, Xtr, ytr, g, seed)
    pred = model.predict(Xte)
    out = pd.DataFrame({"Item": t["Item"].to_numpy()[te], "family": t["family"].to_numpy()[te],
                        "y": t["y"].to_numpy()[te], "pred": pred})
    if conformal:
        q = conformal_quantile(kind, fs, params, Xtr, ytr, g, alpha=0.1, seed=seed)
        out["lo"], out["hi"] = pred - q, pred + q
    out["params"] = json.dumps(params, sort_keys=True)
    return out


def run_all(raw_dir: pathlib.Path, results_dir: pathlib.Path, quick: bool = False) -> None:
    t0 = time.time()
    d = D.load_dataset(raw_dir)
    flags = D.quality_flags(d)
    seeds = SEEDS[:2] if quick else SEEDS
    rows = []
    plan = {"main": list(CONFIGS) + ["rf_F3+Tm", "shuffled"], "sensitivity": ["baseline", MAIN]}
    for set_name, cfgs in plan.items():
        t = analysis_table(d, flags, set_name)
        for seed in seeds:
            for k, (tr, te) in enumerate(s1_splits(t, seed)):
                for cfg in cfgs:
                    real = MAIN if cfg == "shuffled" else cfg
                    o = _one(t, tr, te, real, seed, conformal=(cfg == MAIN),
                             shuffle_labels=(cfg == "shuffled"))
                    o["set"], o["scheme"], o["config"], o["repeat"], o["fold"] = set_name, "S1", cfg, seed, k
                    rows.append(o)
            print(f"[{time.time() - t0:7.1f}s] {set_name} S1 seed {seed} done", flush=True)
        for fam, tr, te in s2_splits(t):
            for cfg in [c for c in cfgs if c not in ("rf_F3+Tm", "shuffled")]:
                o = _one(t, tr, te, cfg, 0, conformal=(cfg == MAIN))
                o["set"], o["scheme"], o["config"], o["repeat"], o["fold"] = set_name, "S2", cfg, 0, fam
                rows.append(o)
        print(f"[{time.time() - t0:7.1f}s] {set_name} S2 done", flush=True)
    oof = pd.concat(rows, ignore_index=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    tag = "_quick" if quick else ""
    oof.to_csv(results_dir / f"oof_predictions{tag}.csv", index=False, float_format="%.6g")
    compute_all(results_dir, tag=tag, n_random=200 if quick else 10_000)
    print(f"[{time.time() - t0:7.1f}s] finished", flush=True)
