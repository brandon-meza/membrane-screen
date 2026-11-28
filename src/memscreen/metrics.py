"""All reported numbers, computed from results/oof_predictions.csv (docs/PROTOCOL.md, sections Metrics to Controls).
Run alone (seconds): python -m memscreen.metrics
"""
from __future__ import annotations

import json
import math
import pathlib

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from .models import MAIN

N_BOOT = 2000
MIN_POOL = 12
SELECT_K = 5
SELECTION_CONFIGS = [MAIN, "rf_F1", "ridge_F3"]


def _mae(y, p):
    return float(np.mean(np.abs(y - p)))


def _rho(y, p):
    """Spearman correlation; undefined (nan) when the predictions are constant (median baseline)."""
    if np.unique(p).size < 2 or np.unique(y).size < 2:
        return float("nan")
    return float(spearmanr(y, p).statistic)


def _r2(y, p):
    return float(1 - np.sum((y - p) ** 2) / np.sum((y - np.mean(y)) ** 2))


def _point(y, p):
    return {"mae": _mae(y, p), "spearman": _rho(y, p), "r2": _r2(y, p), "n": int(len(y))}


def _boot(y, p, seed=0):
    rng = np.random.default_rng(seed)
    n = len(y)
    m, r = np.empty(N_BOOT), np.empty(N_BOOT)
    for b in range(N_BOOT):
        i = rng.integers(0, n, n)
        m[b], r[b] = _mae(y[i], p[i]), _rho(y[i], p[i])
    return {"mae_ci": [float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))],
            "spearman_ci": [float(np.nanpercentile(r, 2.5)), float(np.nanpercentile(r, 97.5))]}


def _paired(y, pa, pb, seed=0):
    """MAE(a) - MAE(b) on the same polymers with a bootstrap CI. Negative = a is better."""
    rng = np.random.default_rng(seed)
    da = np.abs(y - pa) - np.abs(y - pb)
    n = len(y)
    bs = np.array([da[rng.integers(0, n, n)].mean() for _ in range(N_BOOT)])
    return {"mae_diff": float(da.mean()), "ci": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
            "n": int(n)}


def _blank_spearman(v):
    """The median baseline predicts one constant per fold; a rank correlation of it is meaningless."""
    if isinstance(v, dict):
        for k in list(v):
            if k.startswith("spearman"):
                v[k] = None
            else:
                _blank_spearman(v[k])


def repeat_avg(df: pd.DataFrame) -> pd.DataFrame:
    return df.groupby("Item", as_index=False).agg(y=("y", "first"), pred=("pred", "mean"), family=("family", "first"))


def selection_pool(y_obs: np.ndarray, pred: np.ndarray, n_random: int, seed: int) -> dict:
    n = len(y_obs)
    pick = np.argsort(-pred, kind="stable")[:SELECT_K]
    score = float(y_obs[pick].mean())
    rng = np.random.default_rng(seed)
    rand = np.argsort(rng.random((n_random, n)), axis=1)[:, :SELECT_K]
    rscore = y_obs[rand].mean(axis=1)
    pct = float((np.sum(rscore < score) + 0.5 * np.sum(rscore == score)) / n_random * 100)
    k_top = math.ceil(n / 5)
    top = set(np.argsort(-y_obs, kind="stable")[:k_top])
    hits = int(sum(i in top for i in pick))
    return {"n_pool": int(n), "model_score": score, "random_mean": float(rscore.mean()), "percentile": pct,
            "hits_top_fifth": hits, "expected_hits": SELECT_K * k_top / n}


def compute_all(results_dir: pathlib.Path, tag: str = "", n_random: int = 10_000) -> dict:
    oof = pd.read_csv(results_dir / f"oof_predictions{tag}.csv", dtype={"fold": str})
    out = {"metrics": {}, "paired": {}, "selection_summary": {}, "conformal": {}, "controls": {}, "failure_case": {}}
    sel_rows = []
    for (st, sch, cfg), g in oof.groupby(["set", "scheme", "config"]):
        key = f"{st}/{sch}/{cfg}"
        if sch == "S1":
            per = [_point(r["y"].to_numpy(), r["pred"].to_numpy()) for _, r in g.groupby("repeat")]
            avg = repeat_avg(g)
            y, p = avg["y"].to_numpy(), avg["pred"].to_numpy()
            out["metrics"][key] = {
                "per_repeat_mean": {m: float(np.mean([x[m] for x in per])) for m in ("mae", "spearman", "r2")},
                "per_repeat_sd": {m: float(np.std([x[m] for x in per], ddof=1)) if len(per) > 1 else 0.0
                                  for m in ("mae", "spearman", "r2")},
                "repeat_avg": _point(y, p) | _boot(y, p), "n_repeats": int(g["repeat"].nunique())}
        else:
            named = g[g["fold"] != "Other"]
            m = {"named_families": _point(named["y"].to_numpy(), named["pred"].to_numpy())
                 | _boot(named["y"].to_numpy(), named["pred"].to_numpy())}
            for fam, gf in g.groupby("fold"):
                m[fam] = _point(gf["y"].to_numpy(), gf["pred"].to_numpy())
            out["metrics"][key] = m
        # conformal coverage
        if "lo" in g and g["lo"].notna().any():
            gc = g[g["lo"].notna()]
            cov = ((gc["y"] >= gc["lo"]) & (gc["y"] <= gc["hi"]))
            named = (gc["fold"] != "Other") if sch == "S2" else pd.Series(True, index=gc.index)
            # S2 summary over the named families only; "Other" is a mixed pool, reported on its own line
            res = {"coverage": float(cov[named].mean()),
                   "median_width": float((gc["hi"] - gc["lo"])[named].median()),
                   "n": int(named.sum()), "nominal": 0.9}
            if sch == "S2":
                res["per_family"] = {f: {"coverage": float(c.mean()), "n": int(len(c))}
                                     for f, c in cov.groupby(gc["fold"])}
            out["conformal"][key] = res
        # selection test
        if cfg in SELECTION_CONFIGS:
            pools = g.groupby(["repeat", "fold"]) if sch == "S1" else g.groupby("fold")
            for j, (pk, gp) in enumerate(sorted(pools, key=lambda kv: str(kv[0]))):
                if len(gp) < MIN_POOL:
                    continue
                r = selection_pool(gp["y"].to_numpy(), gp["pred"].to_numpy(), n_random, seed=j)
                sel_rows.append({"set": st, "scheme": sch, "config": cfg, "pool": str(pk)} | r)
    sel = pd.DataFrame(sel_rows)
    sel.to_csv(results_dir / f"selection{tag}.csv", index=False, float_format="%.6g")
    for (st, sch, cfg), g in sel.groupby(["set", "scheme", "config"]):
        if sch == "S2":   # named families only; the "Other" pool keeps its own row in selection.csv
            g = g[g["pool"] != "Other"]
        out["selection_summary"][f"{st}/{sch}/{cfg}"] = {
            "n_pools": int(len(g)), "median_percentile": float(g["percentile"].median()),
            "share_pools_above_median_random": float((g["percentile"] > 50).mean()),
            "mean_hits_top_fifth": float(g["hits_top_fifth"].mean()), "mean_expected_hits": float(g["expected_hits"].mean()),
            "mean_score_minus_random": float((g["model_score"] - g["random_mean"]).mean())}
    # paired comparisons on the same polymers
    for st in oof["set"].unique():
        for sch in ("S1", "S2"):
            sub = oof[(oof["set"] == st) & (oof["scheme"] == sch)]
            if sch == "S2":
                sub = sub[sub["fold"] != "Other"]
            avg = {c: repeat_avg(g).set_index("Item") for c, g in sub.groupby("config")}
            if MAIN not in avg:
                continue
            for other in ("baseline", "rf_F1"):
                if other in avg:
                    j = avg[MAIN].merge(avg[other], left_index=True, right_index=True, how="inner",
                                        suffixes=("", "_o"), validate="one_to_one")
                    out["paired"][f"{st}/{sch}/{MAIN}_vs_{other}"] = _paired(j["y"].to_numpy(), j["pred"].to_numpy(),
                                                                            j["pred_o"].to_numpy())
    # controls
    sh = oof[(oof["config"] == "shuffled") & (oof["scheme"] == "S1")]
    if len(sh):
        rhos = [_rho(g["y"].to_numpy(), g["pred"].to_numpy()) for _, g in sh.groupby("repeat")]
        out["controls"]["shuffled_labels_S1_spearman_mean"] = float(np.mean(rhos))
        out["controls"]["shuffled_labels_S1_spearman_per_repeat"] = [float(x) for x in rhos]
    # shrinkage toward the middle: slope of a line fitted to (observed, predicted), and the two tails
    m1 = oof[(oof["set"] == "main") & (oof["scheme"] == "S1") & (oof["config"] == MAIN)]
    if len(m1):
        a = repeat_avg(m1)
        y, p_ = a["y"].to_numpy(), a["pred"].to_numpy()
        slope, intercept = np.polyfit(y, p_, 1)
        lo, hi = a[a["y"] < -1], a[a["y"] > 2]
        out["shrinkage"] = {
            "slope_pred_on_observed": float(slope), "intercept": float(intercept),
            "n_observed_below_minus1": int(len(lo)),
            "of_those_over_predicted": int((lo["pred"] > lo["y"]).sum()),
            "n_observed_above_2": int(len(hi)),
            "of_those_under_predicted": int((hi["pred"] < hi["y"]).sum())}
    # failure case
    m1 = oof[(oof["set"] == "main") & (oof["scheme"] == "S1") & (oof["config"] == MAIN)]
    if len(m1):
        avg = repeat_avg(m1)
        avg["abs_err"] = (avg["y"] - avg["pred"]).abs()
        w = avg.sort_values("abs_err", ascending=False).iloc[0]
        out["failure_case"] = {"Item": int(w["Item"]), "family": w["family"], "y_log10": float(w["y"]),
                               "pred_log10": float(w["pred"]), "abs_err": float(w["abs_err"])}
    for k, v in out["metrics"].items():
        if k.split("/")[2] == "baseline":
            _blank_spearman(v)
    (results_dir / f"metrics{tag}.json").write_text(json.dumps(out, indent=2) + "\n")
    return out


if __name__ == "__main__":
    import sys
    root = pathlib.Path(__file__).resolve().parents[2]
    tag = sys.argv[1] if len(sys.argv) > 1 else ""
    # the quick run draws 200 random subsets per pool (run.run_all), the full run 10,000
    compute_all(root / "results", tag=tag, n_random=200 if tag == "_quick" else 10_000)
