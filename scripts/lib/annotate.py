#!/usr/bin/env python3
# annotate both modes against the MassCube MS/MS database and the GNPS antiretroviral spectra
# then run LOWESS (if stage 06 switched it on) and PQN normalisation

import argparse
import copy
import gzip
import os
import pickle
import shutil
import sys
import time

import numpy as np
import pandas as pd
import psutil

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from disk_usage import tree_bytes
from fetch import download
from mc_common import MODES, mode_params, read_conf

GNPS_RECORD = "17232042"
GNPS_SPECTRA = "GNPS_Drug_Library_Spectra_Drugs_and_Metabolites.mgf"
GNPS_META = "GNPS_Drug_Library_Metadata_Drugs.csv"
# adducts as (label, molecules, mass added)
# we work out the adduct from the mass, because the adduct names in the library cannot be trusted
# some records named "M+H" really sit at [2M+Na]+
ADDUCTS = [("[M+H]+", 1, 1.007276), ("[M+Na]+", 1, 22.989218), ("[M+NH4]+", 1, 18.033823), ("[M+K]+", 1, 38.963158),
           ("[M+H-H2O]+", 1, -17.003289), ("[2M+H]+", 2, 1.007276), ("[2M+Na]+", 2, 22.989218),
           ("[M-H]-", 1, -1.007276), ("[M+Cl]-", 1, 34.969402), ("[M+FA-H]-", 1, 44.998201), ("[2M-H]-", 2, -1.007276)]
SLIM_DROP = ["MS2", "matched_MS2", "peak_shape", "isotopes"]


def check_space(root, conf, incoming):
    used, free = tree_bytes(root), shutil.disk_usage(root).free
    if used + incoming > float(conf["DISK_CEILING_GB"]) * 1024**3 or free - incoming < float(conf["FREE_FLOOR_GB"]) * 1024**3:
        sys.exit(f"disk check: the project is {used / 1024**3:.2f} GB, the drive has {free / 1024**3:.2f} GB free, "
                 f"and the next download needs {incoming / 1024**3:.2f} GB, so we stop here")


def fetch_database(root, conf):
    from record_versions import newest_database
    db = newest_database()
    recorded = pd.read_csv(os.path.join(root, "config", "tool_versions.tsv"), sep="\t").set_index("tool").loc["MassCube MS/MS database"]
    pd.DataFrame([{**db, "recorded_at_install": recorded["checksum"],
                   "same_as_recorded": recorded["checksum"] == "md5:" + db["md5"]}]).to_csv(
        os.path.join(root, "results", "database_version.tsv"), sep="\t", index=False)
    dest = os.path.join(root, "data", "db", db["file"])
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    if not os.path.exists(dest):
        check_space(root, conf, int(db["size"]))
    download(f"https://zenodo.org/api/records/{db['record']}/files/{db['file']}/content", dest,
             size=int(db["size"]), md5=db["md5"], connections=4)
    return dest


def drug_library(root, conf):
    # we write the drug spectra as an MSP, because MassCube 1.2.22 has no index_msp_to_pkl
    # load_ms2_db indexes an MSP in memory with the same unweighted entropy as the main database
    # the MGF has no INCHIKEY, ADDUCT or FORMULA field, only INCHI and SMILES (often N/A) and a free-text NAME
    # so the InChIKey comes from the record's metadata CSV, where gnps_libid is the SPECTRUMID of the MGF
    from pyteomics import mgf
    from record_versions import fetch_json

    drugs = pd.read_csv(os.path.join(root, "config", "antiretrovirals.tsv"), sep="\t")
    first = {k.split("-")[0]: d for k, d in zip(drugs["inchikey"], drugs["drug"]) if isinstance(k, str) and k != "NA"}
    info = drugs.set_index("drug")
    rec = fetch_json(f"https://zenodo.org/api/records/{GNPS_RECORD}")
    files = {x["key"]: x for x in rec["files"]}
    local = {}
    for name in (GNPS_SPECTRA, GNPS_META):
        dest = os.path.join(root, "data", "db", name)
        if not os.path.exists(dest):
            check_space(root, conf, int(files[name]["size"]))
        download(f"https://zenodo.org/api/records/{GNPS_RECORD}/files/{name}/content", dest,
                 size=int(files[name]["size"]), md5=files[name]["checksum"].split(":", 1)[1], connections=4)
        local[name] = dest
    meta = pd.read_csv(local[GNPS_META], usecols=["gnps_libid", "inchikey"], dtype=str).dropna()
    key_of = dict(zip(meta["gnps_libid"], meta["inchikey"]))

    out = os.path.join(root, "data", "db", "antiretrovirals_gnps.msp")
    kept = []
    with mgf.read(local[GNPS_SPECTRA], use_index=False, convert_arrays=1) as reader, \
            open(out, "w", encoding="utf-8", newline="\n") as msp:
        for s in reader:
            p = {k.lower(): v for k, v in s["params"].items()}
            sid = str(p.get("spectrumid", ""))
            key = key_of.get(sid, "")
            drug = first.get(key.split("-")[0].upper())
            if drug is None:
                continue
            mode = str(p.get("ionmode", "")).capitalize()
            prec = float(p["pepmass"][0] if isinstance(p.get("pepmass"), tuple) else p["pepmass"])
            mass = float(info.loc[drug, "monoisotopic_mass"])
            adduct = next((a for a, n, d in ADDUCTS if abs(prec - n * mass - d) < 0.02), "")
            msp.write(f"NAME: {drug}\nPRECURSORMZ: {prec}\nPRECURSORTYPE: {adduct}\n"
                      f"IONMODE: {mode}\nINCHIKEY: {key}\nFORMULA: {info.loc[drug, 'formula']}\n"
                      f"COMMENT: GNPS Drug Library {sid}\n"
                      f"Num Peaks: {len(s['m/z array'])}\n")
            for mz, it in zip(s["m/z array"], s["intensity array"]):
                msp.write(f"{mz:.5f}\t{it:.1f}\n")
            msp.write("\n")
            kept.append({"drug": drug, "ion_mode": mode, "adduct": adduct, "precursor_mz": prec})
    for path in local.values():
        os.remove(path)  # 338 + 22 MB, and we only need the subset
    summary = (pd.DataFrame(kept, columns=["drug", "ion_mode", "adduct", "precursor_mz"])
               .groupby(["drug", "ion_mode"]).size().rename("spectra").reset_index())
    summary = drugs[["drug", "class"]].merge(summary, on="drug", how="left").fillna({"spectra": 0})
    summary.to_csv(os.path.join(root, "results", "drug_library_subset.tsv"), sep="\t", index=False)
    return out, summary


def level_of(f):
    # level 2 needs an identity search, similarity over 0.7, at least 3 matched peaks
    # and the precursor within 10 ppm of the library's
    mode = f.search_mode or ""
    if mode == "identity_search" and f.similarity is not None and f.similarity > 0.7 \
            and (f.matched_peak_number or 0) >= 3 and f.matched_precursor_mz:
        ppm = abs(f.mz - float(f.matched_precursor_mz)) / float(f.matched_precursor_mz) * 1e6
        if ppm <= 10:
            return 2
    if mode in ("identity_search", "identity_search_with_rt", "fuzzy_search"):
        return 3
    return 4


def annotate_mode(root, tag, library, drug_msp, out, work_files):
    from masscube.alignment import convert_features_to_df, output_feature_table, output_feature_to_msp
    from masscube.annotation import annotate_aligned_features
    from masscube.visualization import plot_ms2_matching_from_feature_table

    mode = MODES[tag]
    params = mode_params(root, tag)
    params.project_file_dir = work_files
    with gzip.open(os.path.join(work_files, "aligned_features_grouped.pkl.gz"), "rb") as fh:
        features = pickle.load(fh)
    with open(os.path.join(work_files, "sample_metadata.pkl"), "rb") as fh:
        meta = pickle.load(fh).reset_index(drop=True)
    params.sample_metadata = meta
    names = list(meta.iloc[:, 0])

    ################## drug spectra ##################
    # on copies of the features and with identity search only, so the main annotation below starts clean
    drug_rows = []
    if drug_msp:
        p_drug = copy.copy(params)
        p_drug.ms2_library_path = drug_msp
        p_drug.fuzzy_search = False
        with_ms2 = [copy.deepcopy(f) for f in features if len(f.ms2_seq)]
        for f in annotate_aligned_features(with_ms2, p_drug):
            if f.annotation is not None:
                ppm = (f.mz - float(f.matched_precursor_mz)) / float(f.matched_precursor_mz) * 1e6 if f.matched_precursor_mz else np.nan
                drug_rows.append({"feature_ID": f.id, "m/z": round(f.mz, 4), "RT": round(f.rt, 3), "drug": f.annotation,
                                  "similarity": round(float(f.similarity), 4), "matched_peak_number": f.matched_peak_number,
                                  "precursor_ppm": round(ppm, 2), "adduct": f.matched_adduct_type, "level": level_of(f)})
    pd.DataFrame(drug_rows, columns=["feature_ID", "m/z", "RT", "drug", "similarity", "matched_peak_number",
                                     "precursor_ppm", "adduct", "level"]).to_csv(os.path.join(out, f"{tag}_drug_hits.tsv"), sep="\t", index=False)

    ################## MassCube MS/MS database ##################
    params.ms2_library_path = library
    t0 = time.monotonic()
    features = annotate_aligned_features(features, params)
    t_annot = time.monotonic() - t0
    with gzip.open(os.path.join(work_files, "aligned_features_annotated.pkl.gz"), "wb", compresslevel=6) as fh:
        pickle.dump(features, fh)

    ft = convert_features_to_df(features=features, sample_names=names, quant_method="peak_height")
    output_feature_table(ft, os.path.join(params.project_dir, "aligned_feature_table.txt"))
    output_feature_to_msp(ft, os.path.join(work_files, "features.msp"))
    if params.plot_ms2:
        plot_ms2_matching_from_feature_table(ft, params)

    ################## tables for the next stages ##################
    levels = {f.id: level_of(f) for f in features}
    ann = pd.DataFrame([{
        "feature_ID": f.id, "group_ID": f.feature_group_id, "m/z": round(f.mz, 4), "RT": round(f.rt, 3),
        "adduct": f.adduct_type, "is_isotope": f.is_isotope, "is_in_source_fragment": f.is_in_source_fragment,
        "search_mode": f.search_mode, "annotation": f.annotation, "formula": f.formula, "InChIKey": f.inchikey,
        "similarity": None if f.similarity is None else round(float(f.similarity), 4),
        "matched_peak_number": f.matched_peak_number, "matched_precursor_mz": f.matched_precursor_mz,
        "precursor_ppm": (round((f.mz - float(f.matched_precursor_mz)) / float(f.matched_precursor_mz) * 1e6, 2)
                          if f.matched_precursor_mz else None),
        "level": levels[f.id], "database": f.database} for f in features])
    ann.to_csv(os.path.join(out, f"{tag}_annotation.tsv.gz"), sep="\t", index=False)

    # detected before gap filling, which is what the detection filters in stage 08 count
    det = pd.DataFrame(np.array([f.feature_id_arr != -1 for f in features], dtype=np.int8), columns=names)
    det.insert(0, "feature_ID", [f.id for f in features])
    det.to_csv(os.path.join(out, f"{tag}_detected.tsv.gz"), sep="\t", index=False)

    ft.drop(columns=[c for c in SLIM_DROP if c in ft.columns] + names).to_csv(os.path.join(out, f"{tag}_features.tsv.gz"), sep="\t", index=False)
    msp = os.path.join(work_files, "features.msp")
    with open(msp, "rb") as src, gzip.open(os.path.join(out, f"{tag}_features.msp.gz"), "wb") as dst:
        shutil.copyfileobj(src, dst)
    if os.path.getsize(os.path.join(out, f"{tag}_features.msp.gz")) > 20 * 1024**2:
        os.remove(os.path.join(out, f"{tag}_features.msp.gz"))  # too big to track, it stays in work/

    for quant in ("height", "area"):
        t = convert_features_to_df(features=features, sample_names=names, quant_method=f"peak_{quant}")
        t[["feature_ID"] + names].to_csv(os.path.join(out, f"{tag}_{quant}_raw.tsv.gz"), sep="\t", index=False)
    write_normalised(tag, params, meta, out)
    print(f"{mode}: {len(features)} features annotated in {t_annot:.0f} s, level 2: {sum(v == 2 for v in levels.values())}, "
          f"level 3: {sum(v == 3 for v in levels.values())}, drug hits: {len(drug_rows)}, "
          f"LOWESS {'on' if params.signal_normalization else 'off'}")


def pqn(t, meta, method):
    # MassCube's sample_normalization, without its blank test
    # MassCube 1.2.22 runs that test even when there are no blanks
    # the blank mean over no columns is NaN, so every feature fails the test and every factor comes out NaN
    # then the int64 cast turns every value into -2**63, which is what our first run wrote
    from masscube.normalization import find_normalization_factors, high_quality_feature_selection, sample_normalization_by_factors
    cols = list(meta.iloc[:, 0])
    data = t[cols].to_numpy(copy=True)
    v = find_normalization_factors(high_quality_feature_selection(data, is_qc=meta["is_qc"].to_numpy(bool)), method=method)
    if not np.all(np.isfinite(v)):
        sys.exit(f"PQN factor not finite for {', '.join(c for c, x in zip(cols, v) if not np.isfinite(x))}")
    t[cols] = sample_normalization_by_factors(data, v)
    return t


def write_normalised(tag, params, meta, out):
    # this works from the raw tables on disk (MassCube writes whole numbers), so --tables-only gives the same values
    from masscube.normalization import signal_normalization
    meta_n = meta[~meta["conditioning_qc"].astype(bool)].reset_index(drop=True)  # conditioning QCs left out
    cols = ["feature_ID"] + list(meta_n.iloc[:, 0])

    def normalise(quant, lowess):
        t = pd.read_csv(os.path.join(out, f"{tag}_{quant}_raw.tsv.gz"), sep="\t")[cols]
        if lowess:
            t = signal_normalization(t, meta_n, params.signal_norm_method)
        if params.sample_normalization:
            t = pqn(t, meta_n, params.sample_norm_method)
        return t

    for quant in ("height", "area"):
        normalise(quant, params.signal_normalization).to_csv(os.path.join(out, f"{tag}_{quant}_normalised.tsv.gz"), sep="\t", index=False)
    # write the other LOWESS choice as well, for the sensitivity analysis
    # LOWESS will not run on fewer than 3 QCs
    if int(meta_n["is_qc"].sum()) >= 3:
        normalise("height", not params.signal_normalization).to_csv(
            os.path.join(out, f"{tag}_height_normalised_{'without' if params.signal_normalization else 'with'}_lowess.tsv.gz"),
            sep="\t", index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--test", action="store_true", help="positive mode into work/pos/test/ against --library, no downloads")
    ap.add_argument("--library", help="local MSP or pickle used instead of the downloads (--test)")
    ap.add_argument("--tables-only", action="store_true", help="redo LOWESS and PQN from the raw tables, without the database")
    a = ap.parse_args()
    root = a.root
    conf = read_conf(root)

    if a.tables_only:
        for tag in MODES:
            with open(os.path.join(root, "work", tag, "project_files", "sample_metadata.pkl"), "rb") as fh:
                meta = pickle.load(fh).reset_index(drop=True)
            write_normalised(tag, mode_params(root, tag), meta, os.path.join(root, "results"))
            print(f"{MODES[tag]}: normalised tables written again from the raw ones")
        return

    import masscube.annotation as mca

    if a.test:
        library, drug_msp, tags = a.library, a.library, ["pos"]
    else:
        for tag in MODES:
            if not os.path.exists(os.path.join(root, "logs", f"06_align_{tag}.done")):
                sys.exit(f"{MODES[tag]} mode is not aligned yet, and the database is only downloaded once both modes are")
        library = fetch_database(root, conf)
        drug_msp, _ = drug_library(root, conf)
        tags = list(MODES)

    me = psutil.Process()
    rss0, t0 = me.memory_info().rss, time.monotonic()
    loaded = {library: mca.load_ms2_db(library)}
    load_s, rss1 = time.monotonic() - t0, me.memory_info().rss
    if not a.test:
        # the database is 3.3 GB, and load_once below keeps it in memory for both modes
        # so we delete the file before writing anything, and a rerun downloads it again
        os.remove(library)
    es = loaded[library]
    from importlib.metadata import version
    pd.DataFrame([{"database": os.path.basename(library), "spectra": len(es.precursor_mz_array), "load_s": round(load_s, 1),
                   "rss_before_mb": round(rss0 / 1024**2), "rss_after_mb": round(rss1 / 1024**2),
                   "rss_increase_mb": round((rss1 - rss0) / 1024**2), "ms_entropy": version("ms_entropy")}]).to_csv(
        os.path.join(root, "work", "pos", "test", "database_load.tsv") if a.test else os.path.join(root, "results", "database_load.tsv"),
        sep="\t", index=False)

    original = mca.load_ms2_db

    def load_once(path):
        # annotate_aligned_features loads the library again on every call, so we keep the one copy in memory
        if path not in loaded:
            loaded[path] = original(path)
        return loaded[path]

    mca.load_ms2_db = load_once
    for tag in tags:
        work_files = os.path.join(root, "work", tag, "test" if a.test else "project_files")
        out = work_files if a.test else os.path.join(root, "results")
        annotate_mode(root, tag, library, drug_msp, out, work_files)


if __name__ == "__main__":
    main()
