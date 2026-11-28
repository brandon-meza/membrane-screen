"""Leakage and protocol tests (docs/PROTOCOL.md, section Controls and checks). Need `membrane-screen fetch` first."""
import pathlib

import numpy as np
import pandas as pd
import pytest

from memscreen import data as D
from memscreen import ftir
from memscreen.features import FEATURE_SETS, analysis_table
from memscreen.metrics import selection_pool
from memscreen.models import pipeline
from memscreen.run import s1_splits, s2_splits

RAW = pathlib.Path(__file__).resolve().parents[1] / "data" / "raw"
pytestmark = pytest.mark.skipif(not (RAW / "Dataset.csv").exists(), reason="run `membrane-screen fetch` first")


@pytest.fixture(scope="module")
def tables():
    d = D.load_dataset(RAW)
    f = D.quality_flags(d)
    return d, f, {w: analysis_table(d, f, w) for w in ("main", "sensitivity")}


def test_flags_catch_known_errors(tables):
    d, f, _ = tables
    fi = f.set_index("Item")
    assert fi.loc[2, "chlorine_missing"] and fi.loc[2, "empty_branch"]          # PVC "*CC()*"
    assert fi.loc[179, "chlorine_missing"] and fi.loc[179, "shared_smiles"]     # 2-chlorostyrene = polystyrene SMILES
    assert fi.loc[178, "shared_smiles"] and not fi.loc[178, "structure_ok"]     # polystyrene excluded too (rule cannot tell)
    assert not fi.loc[40, "structure_ok"]                                       # polyethylene: empty SMILES


def test_main_set_is_structure_ok_only(tables):
    _, f, t = tables
    ok = set(f.loc[f.structure_ok, "Item"])
    assert set(t["main"]["Item"]) == ok
    assert not t["main"]["Item"].duplicated().any()


@pytest.mark.parametrize("which", ["main", "sensitivity"])
@pytest.mark.parametrize("seed", range(10))
def test_s1_no_group_in_train_and_test(tables, which, seed):
    t = tables[2][which]
    for tr, te in s1_splits(t, seed):
        assert not set(t["group"].iloc[tr]) & set(t["group"].iloc[te])
        assert not set(t["Item"].iloc[tr]) & set(t["Item"].iloc[te])


@pytest.mark.parametrize("which", ["main", "sensitivity"])
def test_s2_train_has_no_heldout_family(tables, which):
    t = tables[2][which]
    n = 0
    for fam, tr, te in s2_splits(t):
        assert (t["family"].iloc[te] == fam).all()
        assert not (t["family"].iloc[tr] == fam).any()
        assert len(te) >= 12
        assert not set(t["group"].iloc[tr]) & set(t["group"].iloc[te])   # no structure on both sides
        n += 1
    assert n >= 2


def test_groups_never_missing(tables):
    _, f, _ = tables
    assert f["group"].notna().all() and f["group"].map(lambda g: isinstance(g, str)).all()


@pytest.mark.parametrize("n", [5, 8, 9, 19, 100, 126])
def test_conformal_rank_is_the_kth_smallest(n):
    from memscreen.models import conformal_rank
    res = np.arange(1.0, n + 1)
    k = int(np.ceil(0.9 * (n + 1)))
    assert conformal_rank(res, 0.1) == (float("inf") if k > n else float(k))


@pytest.mark.parametrize("fs", list(FEATURE_SETS))
def test_excluded_columns_never_reach_model(tables, fs):
    t = tables[2]["main"]
    for c in ["Item", "group", "y"]:
        assert c not in FEATURE_SETS[fs]
    X = t.copy()
    p = pipeline("ridge", fs).fit(X, t["y"])
    base = p.predict(X)
    X2 = X.copy()
    X2["y"], X2["Item"] = 0.0, -1          # a leaked target or id column would change the predictions
    X2["CO2"] = 123.0
    assert np.allclose(base, p.predict(X2))
    names = p.named_steps["pre"].get_feature_names_out()
    assert not any(k in n for n in names for k in ("__y", "Item", "CO2", "N2", "Atoms", "group"))


def test_imputer_and_scaler_fitted_on_train_rows_only(tables):
    t = tables[2]["main"].copy()
    t.loc[t.index[:5], "Tg"] = np.nan
    tr, te = next(s1_splits(t, 0))
    p = pipeline("ridge", "F1").fit(t.iloc[tr], t["y"].iloc[tr])
    num = p.named_steps["pre"].named_transformers_["num"]
    med = t["Tg"].iloc[tr].median()
    assert num.named_steps["impute"].statistics_[0] == pytest.approx(med)
    tg_imp = t["Tg"].iloc[tr].fillna(med)
    assert num.named_steps["scale"].mean_[0] == pytest.approx(tg_imp.mean())


def test_unseen_family_is_all_zero_onehot(tables):
    t = tables[2]["main"]
    fam, tr, te = next(iter(s2_splits(t)))
    p = pipeline("ridge", "F1").fit(t.iloc[tr], t["y"].iloc[tr])
    enc = p.named_steps["pre"].named_transformers_["cat"]
    assert fam not in enc.categories_[0]
    assert np.all(enc.transform(t.iloc[te][["family"]]) == 0)


def test_random_subsets_reproducible():
    y = np.arange(30, dtype=float)
    p = np.random.default_rng(3).random(30)
    a, b = selection_pool(y, p, 2000, seed=7), selection_pool(y, p, 2000, seed=7)
    assert a == b
    perfect = selection_pool(y, y, 2000, seed=7)
    assert perfect["hits_top_fifth"] == 5 and perfect["percentile"] > 99


def test_ftir_mapping_matches_audit(tables):
    d, _, _ = tables
    g = D.load_graphs(RAW)
    c = ftir.spectra_per_polymer(g, d)
    assert int(c["n_spectra"].sum()) == len(g)
    assert set(c.loc[~c.in_dataset, "Item"]) == set(g["Item"]) - set(d["Item"])


def test_ftir_without_spectra_raises(tmp_path):
    g = D.load_graphs(RAW)
    with pytest.raises(ftir.SpectraMissing):
        ftir.load_spectra(tmp_path / "FTIR_Spectra", g)
    with pytest.raises(ftir.SpectraMissing):
        ftir.load_spectra(tmp_path, g)  # exists but empty
