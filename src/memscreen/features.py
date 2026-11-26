"""Pre-measurement features (docs/PROTOCOL.md, section Features)."""
from __future__ import annotations

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors

from . import data as D

ELEMENTS = ["F", "Cl", "Br", "N", "O", "S", "Si"]
STRUCT_COLS = (["heavy_atoms", "mol_wt"] + [f"n_{e}" for e in ELEMENTS]
               + ["hbd", "hba", "rot_bonds", "rings", "arom_rings", "frac_csp3", "tpsa", "logp", "mr"])
META_NUM = ["Tg", "semicrystalline"]
META_CAT = ["family"]
TM_COLS = ["Tm", "Tm_missing"]
FEATURE_SETS = {
    "F1": META_NUM + META_CAT,
    "F2": STRUCT_COLS,
    "F3": META_NUM + META_CAT + STRUCT_COLS,
    "F3+Tm": META_NUM + META_CAT + STRUCT_COLS + TM_COLS,
}


def descriptors(smiles: str) -> dict:
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        raise ValueError(f"unparseable SMILES: {smiles!r}")
    sym = [a.GetSymbol() for a in m.GetAtoms()]
    out = {"heavy_atoms": m.GetNumHeavyAtoms(), "mol_wt": Descriptors.MolWt(m)}  # dummy '*' atoms weigh 0
    for e in ELEMENTS:
        out[f"n_{e}"] = sym.count(e)
    out.update({
        "hbd": Lipinski.NumHDonors(m), "hba": Lipinski.NumHAcceptors(m),
        "rot_bonds": rdMolDescriptors.CalcNumRotatableBonds(m), "rings": rdMolDescriptors.CalcNumRings(m),
        "arom_rings": rdMolDescriptors.CalcNumAromaticRings(m), "frac_csp3": rdMolDescriptors.CalcFractionCSP3(m),
        "tpsa": rdMolDescriptors.CalcTPSA(m), "logp": Crippen.MolLogP(m), "mr": Crippen.MolMR(m),
    })
    return out


def analysis_table(d: pd.DataFrame, flags: pd.DataFrame, which: str) -> pd.DataFrame:
    """which = 'main' (structure_ok only) or 'sensitivity' (every parseable SMILES). One row per polymer."""
    f = flags.set_index("Item")
    if which == "main":
        keep = f.index[f["structure_ok"]]
    elif which == "sensitivity":
        keep = f.index[~(f["smiles_empty"] | f["smiles_unparseable"])]
    else:
        raise ValueError(which)
    dd = d.set_index("Item").loc[keep]
    t = pd.DataFrame(index=dd.index)
    t["group"] = f.loc[keep, "group"]
    t["family"] = dd["Chemical Family"].astype(str)
    t["Tg"] = dd["Tg (K)"].astype(float)
    t["semicrystalline"] = (dd["Category"] == "Semi-crystalline").astype(float)
    t["Tm"] = dd["Tm (K)"].astype(float)
    t["Tm_missing"] = t["Tm"].isna().astype(float)
    desc = pd.DataFrame([descriptors(s) for s in dd["SMILES"]], index=dd.index)
    t = t.join(desc)
    t["y"] = np.log10(dd[D.TARGET].astype(float))
    return t.reset_index()
