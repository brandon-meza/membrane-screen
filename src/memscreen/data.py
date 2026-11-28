"""Load Dataset.csv and graphs.csv, and compute the per-polymer quality flags used by the protocol.

Every flag is a rule on the file contents. No SMILES is corrected by hand: a polymer whose structure fails a
check is excluded from the main analysis (see docs/PROTOCOL.md) and kept in the sensitivity analysis only if it
still parses.
"""
from __future__ import annotations

import pathlib
import re

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

GASES = ["He (Barrer)", "H2", "CO2", "N2", "O2", "CH4"]
TARGET = "CO2"
# Columns that are never model inputs: identifiers, names, the unreliable Atoms column, every gas value.
EXCLUDED_FROM_FEATURES = ["Item", "Polymer", "Polyinfo name", "Atoms", "SMILES"] + GASES


def load_dataset(raw_dir: pathlib.Path) -> pd.DataFrame:
    d = pd.read_csv(raw_dir / "Dataset.csv", encoding="utf-8")
    d["Category"] = d["Category"].str.strip()  # two values carry a trailing space
    d["SMILES"] = d["SMILES"].fillna("").astype(str).str.strip()
    return d


def load_graphs(raw_dir: pathlib.Path) -> pd.DataFrame:
    g = pd.read_csv(raw_dir / "graphs.csv", header=None, names=["new_key", "Item"])
    return g.astype(int)


def _elements_in_smiles(mol) -> set[str]:
    return {a.GetSymbol() for a in mol.GetAtoms() if a.GetAtomicNum() > 0}


def _atoms_column(s: str) -> set[str]:
    return {x.strip() for x in str(s).split(",") if x.strip()}


def quality_flags(d: pd.DataFrame) -> pd.DataFrame:
    """One row per polymer (Item) with boolean flags and the canonical SMILES (None if it does not parse)."""
    out = pd.DataFrame({"Item": d["Item"], "Polymer": d["Polymer"]})
    mols = [Chem.MolFromSmiles(s) if s else None for s in d["SMILES"]]
    out["smiles_empty"] = d["SMILES"].eq("")
    out["smiles_unparseable"] = [(m is None) and bool(s) for m, s in zip(mols, d["SMILES"])]
    out["canonical_smiles"] = [Chem.MolToSmiles(m) if m is not None else None for m in mols]
    # A repeat unit has exactly two attachment points '*'.
    out["not_repeat_unit"] = [s.count("*") != 2 for s in d["SMILES"]]
    # Chlorine lost: the name says chloro/chloride but the SMILES has no Cl (the string "Cl" is absent from the file).
    out["chlorine_missing"] = [bool(re.search(r"chlor", n, re.I)) and ("Cl" not in s)
                               for n, s in zip(d["Polymer"], d["SMILES"])]
    # Empty branch "()" is where an atom was deleted.
    out["empty_branch"] = d["SMILES"].str.contains(r"\(\)", regex=True)
    # Atoms column disagrees with the heavy elements of the parsed SMILES (H ignored).
    mism = []
    for m, a in zip(mols, d["Atoms"]):
        if m is None:
            mism.append(True)
        else:
            mism.append(_elements_in_smiles(m) - {"H"} != _atoms_column(a) - {"H"})
    out["atoms_column_mismatch"] = mism
    # The same canonical SMILES given to polymers with different names: at least one of them is wrong,
    # and the rule cannot tell which, so all members are flagged.
    can = out["canonical_smiles"]
    counts = can.value_counts()
    out["shared_smiles"] = can.map(lambda c: not pd.isna(c) and counts.get(c, 0) > 1).astype(bool)
    co2 = d[TARGET]
    same_val = []
    for i, c in enumerate(can):
        if pd.isna(c) or counts.get(c, 0) < 2:
            same_val.append(False)
            continue
        others = co2[(can == c) & (out.index != i)]
        same_val.append(bool(np.isclose(others, co2.iloc[i]).any()))
    out["shared_smiles_same_co2"] = same_val
    out["structure_ok"] = ~(out.smiles_empty | out.smiles_unparseable | out.not_repeat_unit
                            | out.chlorine_missing | out.shared_smiles)
    # Grouping key for every split: canonical SMILES when it parses, otherwise the Item id.
    # (pd.isna, not `is None`: a str-dtype column stores a missing SMILES as NaN)
    out["group"] = [f"item:{i}" if pd.isna(c) else c for c, i in zip(can, d["Item"])]
    return out
