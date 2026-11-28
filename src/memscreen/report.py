"""Tables and figures from results/ only. Writes results/results_table.md and figures/*.png, and fills the README
block between <!-- BEGIN RESULTS --> and <!-- END RESULTS -->."""
from __future__ import annotations

import json
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from .metrics import repeat_avg
from .models import MAIN

LABEL = {"baseline": "Median baseline", "ridge_F1": "Ridge, metadata", "ridge_F3": "Ridge, metadata + structure",
         "rf_F1": "Random forest, metadata", "rf_F2": "Random forest, structure",
         "rf_F3": "Random forest, metadata + structure (main)", "rf_F3+Tm": "Random forest, + Tm (ablation)",
         "shuffled": "Main model, shuffled labels (control)"}
ORDER = ["baseline", "ridge_F1", "ridge_F3", "rf_F1", "rf_F2", "rf_F3", "rf_F3+Tm", "shuffled"]


def _f(x, n=2):
    if x is None or x != x:  # None or nan
        return "—"
    return f"{x:.{n}f}"


def _ci(c, n=2):
    return "" if c is None else f" [{_f(c[0], n)}, {_f(c[1], n)}]"


def tables(m: dict, audit: dict, sel: pd.DataFrame) -> str:
    L = []
    for st, title in (("main", "Main set"), ("sensitivity", "Sensitivity set (structure flags ignored)")):
        s1 = {k.split("/")[2]: v for k, v in m["metrics"].items() if k.startswith(f"{st}/S1/")}
        s2 = {k.split("/")[2]: v for k, v in m["metrics"].items() if k.startswith(f"{st}/S2/")}
        if not s1:
            continue
        n1 = next(iter(s1.values()))["repeat_avg"]["n"]
        nr = next(iter(s1.values()))["n_repeats"]
        L += [f"### {title}: {n1} polymers", "",
              f"S1 values are the mean over {nr} repeats (± sd across repeats); the 95% CI is a bootstrap of "
              "polymers on the repeat-averaged predictions (docs/PROTOCOL.md).", "",
              "| Model | S1 MAE (log10 Barrer) ± sd [95% CI] | S1 Spearman ± sd [95% CI] | S2 MAE, named families | S2 Spearman, named families |",
              "|---|---|---|---|---|"]
        for c in ORDER:
            if c not in s1:
                continue
            a, pm, sd = s1[c]["repeat_avg"], s1[c]["per_repeat_mean"], s1[c]["per_repeat_sd"]
            row = (f"| {LABEL[c]} | {_f(pm['mae'])} ± {_f(sd['mae'])}{_ci(a['mae_ci'])} | "
                   f"{_f(pm['spearman'])} ± {_f(sd['spearman'])}{_ci(a['spearman_ci'])} | ")
            if c in s2:
                b = s2[c]["named_families"]
                row += f"{_f(b['mae'])}{_ci(b['mae_ci'])} | {_f(b['spearman'])}{_ci(b['spearman_ci'])} |"
            else:
                row += "— | — |"
            L.append(row)
        L.append("")
        if MAIN in s2:
            fams = [k for k in s2[MAIN] if k != "named_families"]
            L += ["Held-out family (S2), MAE / Spearman / n:", "",
                  "| Family held out | " + " | ".join(LABEL[c] for c in ORDER if c in s2) + " |",
                  "|---|" + "---|" * sum(c in s2 for c in ORDER)]
            for fam in fams:
                cells = [f"{_f(s2[c][fam]['mae'])} / {_f(s2[c][fam]['spearman'])} / {s2[c][fam]['n']}"
                         for c in ORDER if c in s2]
                L.append(f"| {fam}{' (mixed pool)' if fam == 'Other' else ''} | " + " | ".join(cells) + " |")
            L.append("")
    L += ["### Paired differences (MAE of main model minus comparison; negative = main model better)", "",
          "| Set / scheme / comparison | MAE difference [95% CI] | n |", "|---|---|---|"]
    for k, v in m["paired"].items():
        L.append(f"| {k} | {_f(v['mae_diff'], 3)} [{_f(v['ci'][0], 3)}, {_f(v['ci'][1], 3)}] | {v['n']} |")
    L += ["", "### Five-to-measure selection test", "",
          "S2 rows cover the named families; the mixed \"Other\" pool is in the per-family table below.", "",
          "| Set / scheme / model | Pools | Median percentile vs random 5-subsets | Pools above random median | Mean picks in top fifth (chance) |",
          "|---|---|---|---|---|"]
    for k, v in m["selection_summary"].items():
        L.append(f"| {k} | {v['n_pools']} | {_f(v['median_percentile'], 1)} | {_f(100 * v['share_pools_above_median_random'], 0)}% | "
                 f"{_f(v['mean_hits_top_fifth'])} ({_f(v['mean_expected_hits'])}) |")
    s2sel = sel[(sel["set"] == "main") & (sel["scheme"] == "S2") & (sel["config"] == MAIN)]
    if len(s2sel):
        L += ["", "Per held-out family (main set, main model):", "",
              "| Family | Pool size | Percentile | Picks in top fifth (chance) |", "|---|---|---|---|"]
        for _, r in s2sel.iterrows():
            L.append(f"| {r['pool']} | {r['n_pool']} | {_f(r['percentile'], 1)} | {r['hits_top_fifth']} ({_f(r['expected_hits'])}) |")
    L += ["", "### Prediction intervals (split conformal, 90% nominal)", "", "| Set / scheme | Coverage | Median width (log10) | n |",
          "|---|---|---|---|"]
    for k, v in m["conformal"].items():
        L.append(f"| {k} | {_f(100 * v['coverage'], 0)}% | {_f(v['median_width'])} | {v['n']} |")
    sh = m.get("shrinkage")
    if sh:
        L += ["", "### Shrinkage toward the middle (S1, main model)", "",
              f"A line fitted to (observed, predicted) has slope {_f(sh['slope_pred_on_observed'])}; a perfect model "
              f"would give 1.0. Of the {sh['n_observed_below_minus1']} polymers below -1 log10 Barrer, "
              f"{sh['of_those_over_predicted']} are predicted too high; of the {sh['n_observed_above_2']} above "
              f"2 log10 Barrer, {sh['of_those_under_predicted']} are predicted too low.", ""]
    c = m["controls"]
    if c:
        L += ["", f"Shuffled-label control (S1, main model): mean Spearman {_f(c['shuffled_labels_S1_spearman_mean'])}."]
    fc = m.get("failure_case")
    if fc:
        line = (f"Largest error (S1, main model): Item {fc['Item']} ({fc['family']}), observed "
                f"{_f(fc['y_log10'])}, predicted {_f(fc['pred_log10'])} log10 Barrer.")
        if fc["Item"] == audit.get("co2_min_item"):
            line += (f" It is {audit['co2_min_polymer']}, the lowest CO2 value in the table, "
                     f"{_f(audit['co2_log10_gap_lowest_to_next'], 1)} orders of magnitude below the next lowest.")
        L += [line]
    return "\n".join(L) + "\n"


def audit_block(a: dict) -> str:
    f = a["flags"]
    rows = [("Polymers in Dataset.csv", a["n_polymers"]), ("With a CO2 value", a["labels_present"]["CO2"]),
            ("FTIR spectrum keys in graphs.csv / polymers they cover", f"{a['spectra_rows']} / {a['polymers_with_spectra']}"),
            ("FTIR spectrum files in the deposit", a["spectra_files_in_archive"]),
            ("Chlorine missing from the SMILES (with an empty `()` left)", f"{f['chlorine_missing']} ({a['chlorine_missing_with_empty_branch']})"),
            ("Polymers sharing one SMILES with a differently named polymer (groups)", f"{f['shared_smiles']} ({a['shared_smiles_groups']})"),
            ("SMILES empty / not parseable / not a two-ended repeat unit", f"{f['smiles_empty']} / {f['smiles_unparseable']} / {f['not_repeat_unit']}"),
            ("`Atoms` column disagrees with the SMILES", f["atoms_column_mismatch"]),
            ("Mapping rows pointing to ids not in the table", a["spectra_rows_for_missing_items"]),
            ("Polymers passing every structure check (main set)", a["structure_ok"])]
    return "\n| Audit item | Count |\n|---|---|\n" + "\n".join(f"| {k} | {v} |" for k, v in rows) + "\n\n"


def figures(oof: pd.DataFrame, m: dict, sel: pd.DataFrame, fig_dir: pathlib.Path) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    g = oof[(oof["set"] == "main") & (oof["scheme"] == "S1") & (oof["config"] == MAIN)]
    a = repeat_avg(g)
    fig, ax = plt.subplots(figsize=(5.5, 5))
    cmap = plt.get_cmap("tab20")
    for j, (fam, gf) in enumerate(a.groupby("family")):
        ax.scatter(gf["y"], gf["pred"], s=16, label=fam, alpha=0.85, color=cmap(j % 20))
    lo, hi = min(a["y"].min(), a["pred"].min()) - 0.3, max(a["y"].max(), a["pred"].max()) + 0.3
    ax.plot([lo, hi], [lo, hi], "k--", lw=1)
    ax.set(xlim=(lo, hi), ylim=(lo, hi), xlabel="Observed log10 CO2 permeability (Barrer)",
           ylabel="Predicted (out of fold, mean of repeats)", title="Unseen polymers (S1), main model")
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout(); fig.savefig(fig_dir / "parity_S1.png", dpi=150); plt.close(fig)

    s2 = {k.split("/")[2]: v for k, v in m["metrics"].items() if k.startswith("main/S2/")}
    if s2:
        fams = [k for k in s2[MAIN] if k != "named_families"]
        cfgs = [c for c in ORDER if c in s2]
        fig, ax = plt.subplots(figsize=(7, 4))
        w = 0.8 / len(cfgs)
        for i, c in enumerate(cfgs):
            ax.bar([j + i * w for j in range(len(fams))], [s2[c][f]["mae"] for f in fams], w, label=LABEL[c])
        ax.set_xticks([j + 0.4 - w / 2 for j in range(len(fams))], fams)
        ax.set(ylabel="MAE, log10 Barrer", title="Unseen family (S2): error per held-out family")
        ax.legend(fontsize=7)
        fig.tight_layout(); fig.savefig(fig_dir / "family_holdout_S2.png", dpi=150); plt.close(fig)

    s = sel[(sel["set"] == "main") & (sel["scheme"] == "S1") & (sel["config"] == MAIN)]
    if len(s):
        fig, ax = plt.subplots(figsize=(5.5, 3.5))
        ax.hist(s["percentile"], bins=20, range=(0, 100))
        ax.axvline(50, color="k", ls="--", lw=1)
        ax.set(xlabel="Percentile of the model's 5 picks among random 5-subsets",
               ylabel="Pools", title="Five-to-measure test, unseen polymers (S1)")
        fig.tight_layout(); fig.savefig(fig_dir / "selection_S1.png", dpi=150); plt.close(fig)


def make_report(results_dir: pathlib.Path, fig_dir: pathlib.Path, root: pathlib.Path, tag: str = "") -> None:
    m = json.loads((results_dir / f"metrics{tag}.json").read_text())
    audit = json.loads((results_dir / "audit.json").read_text())
    oof = pd.read_csv(results_dir / f"oof_predictions{tag}.csv", dtype={"fold": str})
    sel = pd.read_csv(results_dir / f"selection{tag}.csv")
    md = tables(m, audit, sel)
    (results_dir / f"results_table{tag}.md").write_text(md)
    figures(oof, m, sel, fig_dir if not tag else fig_dir / tag.strip("_"))
    readme = root / "README.md"
    if not tag and readme.exists():
        t = readme.read_text()
        a, b = "<!-- BEGIN RESULTS -->", "<!-- END RESULTS -->"
        if a in t and b in t:
            t = t.split(a)[0] + a + "\n" + md + b + t.split(b)[1]
        a2, b2 = "<!-- BEGIN AUDIT -->", "<!-- END AUDIT -->"
        if a2 in t and b2 in t:
            t = t.split(a2)[0] + a2 + "\n" + audit_block(audit) + b2 + t.split(b2)[1]
        readme.write_text(t)
