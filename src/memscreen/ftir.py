"""FTIR path - PENDING DATA. The spectra are not in the Bath deposit (see docs/DATA_MANIFEST.md).

Expected layout, from the authors' notebook: a folder of CSV files named <new_key>.csv, no header, two columns
(wavenumber in cm-1, absorbance). graphs.csv maps new_key -> Item. Nothing here generates spectra; without the
folder every entry point raises SpectraMissing.
"""
from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
from sklearn.cross_decomposition import PLSRegression
from sklearn.model_selection import GroupKFold


class SpectraMissing(FileNotFoundError):
    pass


HOW_TO = ("FTIR spectra are not part of the Bath 1709 deposit. Put one CSV per spectrum (<new_key>.csv, columns "
          "wavenumber, absorbance, no header) in {path}, obtained under the terms of their source. "
          "The mapping keys in graphs.csv are local integers, not SpectraBase ids.")


def spectra_per_polymer(graphs: pd.DataFrame, dataset: pd.DataFrame) -> pd.DataFrame:
    """Mapping logic only (no spectra needed): spectra count per Item and whether the Item exists in Dataset.csv."""
    c = graphs.groupby("Item").size().rename("n_spectra").reset_index()
    c["in_dataset"] = c["Item"].isin(set(dataset["Item"]))
    return c


def load_spectra(folder: pathlib.Path, graphs: pd.DataFrame) -> dict[int, pd.DataFrame]:
    folder = pathlib.Path(folder)
    files = sorted(folder.glob("*.csv")) if folder.is_dir() else []
    if not files:
        raise SpectraMissing(HOW_TO.format(path=folder))
    keys = set(graphs["new_key"])
    out = {}
    for f in files:
        if f.stem.isdigit() and int(f.stem) in keys:
            out[int(f.stem)] = pd.read_csv(f, header=None, names=["wavenumber", "absorbance"])
    if not out:
        raise SpectraMissing(HOW_TO.format(path=folder) + " (no file name matched a new_key)")
    return out


def polymer_mean_spectra(spectra: dict[int, pd.DataFrame], graphs: pd.DataFrame, n_grid: int = 1000):
    """Linear interpolation on the overlap range of all spectra, then one mean spectrum per polymer
    (one vote per polymer, whatever its number of spectra)."""
    lo = max(s["wavenumber"].min() for s in spectra.values())
    hi = min(s["wavenumber"].max() for s in spectra.values())
    grid = np.linspace(lo, hi, n_grid)
    rows = {}
    for k, s in spectra.items():
        s = s.sort_values("wavenumber")
        rows[k] = np.interp(grid, s["wavenumber"], s["absorbance"])
    m = pd.DataFrame.from_dict(rows, orient="index", columns=grid)
    item = graphs.set_index("new_key")["Item"]
    return m.groupby(item.reindex(m.index).to_numpy()).mean(), grid


def pls_grouped_cv(X: pd.DataFrame, y: pd.Series, groups, n_components=(2, 4, 6, 8), seed=0):
    """PLS on polymer-mean spectra under the same grouped 5-fold as S1. Returns out-of-fold predictions."""
    pred = pd.Series(np.nan, index=X.index)
    for tr, te in GroupKFold(5, shuffle=True, random_state=seed).split(X, y, groups):
        best, best_err = None, np.inf
        inner = GroupKFold(3, shuffle=True, random_state=seed)
        for nc in n_components:
            err = 0.0
            for itr, ite in inner.split(X.iloc[tr], y.iloc[tr], np.asarray(groups)[tr]):
                p = PLSRegression(nc).fit(X.iloc[tr].iloc[itr], y.iloc[tr].iloc[itr])
                err += np.abs(p.predict(X.iloc[tr].iloc[ite]).ravel() - y.iloc[tr].iloc[ite]).sum()
            if err < best_err:
                best, best_err = nc, err
        pred.iloc[te] = PLSRegression(best).fit(X.iloc[tr], y.iloc[tr]).predict(X.iloc[te]).ravel()
    return pred
