#!/usr/bin/env python3
# extra checks we added after the main results
# run order, mass calibration, the LOWESS tables, zero heights in the QC RSD, and QC drift

import argparse
import os
import sys
import warnings

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mc_common import MODES
from qc_filters import RSD_MAX, filter_mode, representatives

SEARCHES = ["identity_search", "identity_search_with_rt", "fuzzy_search"]


def blocks(study):
    # runs of one subgroup in injection order, with the QCs skipped
    s = study.sort_values("injection_order")
    out, cur, first, last = [], None, None, None
    for sub, o in zip(s["subgroup"], s["injection_order"]):
        if sub != cur:
            if cur is not None:
                out.append(f"{cur} {first}-{last}")
            cur, first = sub, o
        last = o
    out.append(f"{cur} {first}-{last}")
    return "; ".join(out)


def level2(search, sim, peaks, ppm, centre):
    # the same test as level_of() in annotate.py, but with the 10 ppm window centred on centre instead of 0
    # the tables round similarity to 4 decimals, so >= keeps what level_of passed at 0.70004
    return (search == "identity_search") & (sim >= 0.7) & (peaks >= 3) & ppm.notna() & ((ppm - centre).abs() <= 10)


def control_passes(ann, hits, first, det, study, centre):
    # the positive control as qc_filters.py runs it, with the levels from the centred window
    lv = np.where(level2(ann["search_mode"], ann["similarity"], ann["matched_peak_number"], ann["precursor_ppm"], centre), 2,
                  np.where(ann["search_mode"].isin(SEARCHES), 3, 4))
    # the GNPS drug spectra were searched by identity only
    hl = pd.Series(np.where(level2("identity_search", hits["similarity"], hits["matched_peak_number"], hits["precursor_ppm"], centre), 2, 3),
                   index=hits["feature_ID"])
    by_db = ann["InChIKey"].astype(str).str.split("-").str[0].map(first)
    f = pd.DataFrame({"feature_ID": ann["feature_ID"],
                      "drug": by_db.where(by_db.notna(), ann["feature_ID"].map(hits.set_index("feature_ID")["drug"])),
                      "level": np.where(by_db.notna(), lv, ann["feature_ID"].map(hl))})
    f = f[f["drug"].notna() & (f["level"] <= 3)]
    plwh = list(study.loc[study["group"] == "PLWH", "sample_name"])
    hc = list(study.loc[study["group"] == "HC", "sample_name"])
    passing = []
    for drug, g in f.groupby("drug"):
        best = int(g["level"].min())
        hit = det.loc[g.loc[g["level"] == best, "feature_ID"]].max(axis=0)
        if best == 2 and hit[plwh].sum() >= 0.5 * len(plwh) and hit[hc].sum() <= 1:
            passing.append(drug)
    return passing


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    a = ap.parse_args()
    res = os.path.join(a.root, "results")
    # nanstd in filter_mode warns on features with only one value, and they fail the filter anyway
    warnings.filterwarnings("ignore", "Degrees of freedom", RuntimeWarning)
    drugs = pd.read_csv(os.path.join(a.root, "config", "antiretrovirals.tsv"), sep="\t")
    first = {k.split("-")[0]: d for k, d in zip(drugs["inchikey"], drugs["drug"]) if isinstance(k, str) and k != "NA"}
    rows = []

    def add(mode, check, value, note=""):
        rows.append({"mode": mode, "check": check, "value": value, "note": note})

    for tag, mode in MODES.items():
        order = pd.read_csv(os.path.join(res, f"{tag}_run_order.tsv"), sep="\t")
        samples = pd.read_csv(os.path.join(res, f"{tag}_samples.tsv"), sep="\t")
        study = order[~order["is_qc"].astype(bool)]
        inc = samples[~samples["excluded"].astype(bool)]

        ################## run order ##################
        add(mode, "study injections in run order", blocks(study), "subgroup and first-last injection of each unbroken run; QCs in between are skipped")
        hc = study.loc[study["group"] == "HC", "injection_order"]
        inside = study[(study["group"] == "PLWH") & study["injection_order"].between(hc.min(), hc.max())]
        add(mode, "PLWH injected between the first and the last HC", len(inside), "0 means injection order alone separates the groups")
        ir = study.loc[study["subgroup"] == "IR", "injection_order"]
        inr = study.loc[study["subgroup"] == "INR", "injection_order"]
        add(mode, "INR against IR injection order, Mann-Whitney p", f"{stats.mannwhitneyu(inr, ir, alternative='two-sided').pvalue:.2g}",
            "study injections; the exploratory INR against IR test is read with this in mind")
        per_batch = order.groupby("batch_id")["group"].value_counts().unstack(fill_value=0)
        add(mode, "injections per MassCube batch",
            "; ".join(f"batch {b}: " + ", ".join(f"{int(r.get(g, 0))} {g}" for g in ("PLWH", "HC", "QC")) for b, r in per_batch.iterrows()),
            "MassCube's label_batch_id on the acquisition times")

        # how much of the group the order covariate of 09_statistics.R can explain
        o = inc["injection_order"].to_numpy(float)
        z = (o - o.mean()) / o.std(ddof=1)
        x = np.column_stack([np.ones_like(z), z, z**2])
        y = (inc["group"] == "PLWH").to_numpy(float)
        fit = x @ np.linalg.lstsq(x, y, rcond=None)[0]
        r2 = 1 - np.sum((y - fit) ** 2) / np.sum((y - y.mean()) ** 2)
        add(mode, "R2 of group on injection order and its square", round(r2, 3),
            f"included samples; the group coefficient's variance is inflated {1 / (1 - r2):.1f} times when order is in the model")

        ################## mass calibration ##################
        # the internal standard needs no annotation, so it sets the offset
        ann = pd.read_csv(os.path.join(res, f"{tag}_annotation.tsv.gz"), sep="\t")
        hits = pd.read_csv(os.path.join(res, f"{tag}_drug_hits.tsv"), sep="\t")
        detected = pd.read_csv(os.path.join(res, f"{tag}_detected.tsv.gz"), sep="\t")
        inj = pd.read_csv(os.path.join(res, f"{tag}_injection_metrics.tsv"), sep="\t")
        found = inj["is_detected"].astype(bool)
        offset = float(inj.loc[found, "is_ppm"].median())
        add(mode, "internal standard mass error, median ppm", round(offset, 2), f"{int(found.sum())} of {len(inj)} injections")
        ident = ann[(ann["search_mode"] == "identity_search") & (ann["similarity"] >= 0.7) & (ann["matched_peak_number"] >= 3)
                    & ann["precursor_ppm"].notna()]
        add(mode, "library identity matches, median precursor ppm", round(float(ident["precursor_ppm"].median()), 2),
            f"{len(ident)} identity hits passing the similarity and peak rules, before the 10 ppm window")
        for label, centre in (("centred on 0, as run", 0.0), ("centred on the internal standard offset", offset)):
            n2 = int(level2(ann["search_mode"], ann["similarity"], ann["matched_peak_number"], ann["precursor_ppm"], centre).sum())
            add(mode, f"level 2 features, 10 ppm window {label}", n2, "" if centre == 0 else "not used anywhere")
            passing = control_passes(ann, hits, first, detected.set_index("feature_ID"), study, centre)
            add(mode, f"antiretrovirals passing the control rule, window {label}", len(passing), ", ".join(passing) or "none")

        ################## LOWESS tables ##################
        # these tables feed one sensitivity analysis only
        # here we look at how far the LOWESS fit pushes the heights
        lw_path = os.path.join(res, f"{tag}_height_normalised_with_lowess.tsv.gz")
        if os.path.exists(lw_path):
            lw = pd.read_csv(lw_path, sep="\t").set_index("feature_ID")
            raw = pd.read_csv(os.path.join(res, f"{tag}_height_raw.tsv.gz"), sep="\t").set_index("feature_ID").loc[lw.index, lw.columns]
            ratio = (lw.max(axis=1) / raw.max(axis=1).replace(0, np.nan)).dropna()
            add(mode, "features whose LOWESS-corrected maximum exceeds 10 times their raw maximum", int((ratio > 10).sum()),
                f"{int((ratio > 100).sum())} exceed 100 times; {len(ratio)} features compared")

        ################## zero heights in the QC RSD ##################
        # rsd() in qc_filters.py counts a zero as a value, while everything else treats it as missing
        height = pd.read_csv(os.path.join(res, f"{tag}_height_normalised.tsv.gz"), sep="\t")
        qcs = list(order.loc[order["is_qc"].astype(bool) & ~order["conditioning_qc"].astype(bool), "sample_name"])
        cols = list(inc["sample_name"])
        for label, h in (("as run", height), ("zeros read as missing", height.replace(0, np.nan))):
            q, _ = filter_mode(res, tag, inc, qcs, h, detected, RSD_MAX)
            add(mode, f"features passing the filters, QC RSD with {label}", int(q["passes"].sum()))
            add(mode, f"representatives, QC RSD with {label}", len(representatives(ann, q, height, cols)))

        ################## QC drift against the group difference ##################
        # do the QCs run outside the HC stretch differ from those inside it in the same way PLWH differ from HC?
        lim = pd.read_csv(os.path.join(res, f"{tag}_limma.tsv.gz"), sep="\t")
        qo = order[order["sample_name"].isin(qcs)]
        q_in = list(qo.loc[qo["injection_order"].between(hc.min(), hc.max()), "sample_name"])
        q_out = [n for n in qcs if n not in q_in]
        lq = np.log2(height.set_index("feature_ID").loc[lim["feature_ID"], qcs].replace(0, np.nan))
        drift = (lq[q_out].mean(axis=1) - lq[q_in].mean(axis=1)).to_numpy()
        ok = np.isfinite(drift)
        called = ok & (lim["q"] < 0.05).to_numpy()
        lfc = lim["logFC"].to_numpy()
        add(mode, "QCs inside the HC stretch", ", ".join(q_in), f"against {len(q_out)} usable QCs outside it")
        add(mode, "QC drift against PLWH/HC log2 fold change, Spearman rho, all tested", round(stats.spearmanr(drift[ok], lfc[ok])[0], 3),
            f"{int(ok.sum())} features; drift = mean log2 QC outside the HC stretch minus inside")
        add(mode, "same, features called at q < 0.05", round(stats.spearmanr(drift[called], lfc[called])[0], 3), f"{int(called.sum())} features")
        add(mode, "called features whose drift has the sign of their fold change, per cent",
            round(100 * float(np.mean(np.sign(drift[called]) == np.sign(lfc[called]))), 1), "50 is what no relation gives")

    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(res, "post_hoc_checks.tsv"), sep="\t", index=False)
    print(f"wrote results/post_hoc_checks.tsv, {len(out)} rows")


if __name__ == "__main__":
    main()
