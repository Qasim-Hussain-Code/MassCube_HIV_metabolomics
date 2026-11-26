# small helpers that the MassCube stages share
# every stage builds MassCube's Params object with mode_params(), so 04, 06 and 07 use the same folders and parameter file

import csv
import datetime
import os
import re

import numpy as np
import pandas as pd

MODES = {"pos": "positive", "neg": "negative"}

# the internal standard is 2-amino-3-(2-chlorophenyl)propionic acid (C9H10ClNO2)
# the ISA protocol says it was added to every extract at 4 ppm
# we work out its mass from the element masses
_MASS = {"C": 12.0, "H": 1.00782503207, "Cl": 34.96885268, "N": 14.0030740048, "O": 15.99491461956}
PROTON = 1.007276466812
IS_NEUTRAL = 9 * _MASS["C"] + 10 * _MASS["H"] + _MASS["Cl"] + _MASS["N"] + 2 * _MASS["O"]
IS_ION = {"positive": IS_NEUTRAL + PROTON, "negative": IS_NEUTRAL - PROTON}


def read_conf(root):
    conf = {}
    with open(os.path.join(root, "project.conf"), encoding="utf-8") as fh:
        for line in fh:
            m = re.match(r'^([A-Z_]+)=("?)(.*)\2\s*$', line.strip())
            if m:
                conf[m.group(1)] = m.group(3)
    return conf


def native(path):
    # project.conf has Git Bash paths like /c/Users/..., but Windows Python needs C:/Users/...
    m = re.match(r"^/([a-zA-Z])/(.*)$", path)
    return f"{m.group(1).upper()}:/{m.group(2)}" if (m and os.name == "nt") else path


def mode_params(root, tag):
    # set up the same folders as MassCube's own workflow
    # but without needing every mzML of the mode in data/ at the same time
    from masscube.params import Params

    work = os.path.join(root, "work", tag)
    params = Params()
    params.project_dir = work
    params.sample_dir = os.path.join(work, "data")
    params.single_file_dir = os.path.join(work, "single_files")
    params.tmp_file_dir = os.path.join(work, "tmp")
    params.ms2_matching_dir = os.path.join(work, "ms2_matching")
    params.bpc_dir = os.path.join(work, "chromatograms")
    params.project_file_dir = os.path.join(work, "project_files")
    params.statistics_dir = os.path.join(work, "statistical_analysis")
    params.normalization_dir = os.path.join(work, "normalization_results")
    for d in (params.sample_dir, params.single_file_dir, params.tmp_file_dir, params.ms2_matching_dir,
              params.bpc_dir, params.project_file_dir, params.statistics_dir, params.normalization_dir):
        os.makedirs(d, exist_ok=True)
    # copy the parameter file, so work/<mode>/parameters.csv shows exactly what the run used
    src = os.path.join(root, "config", f"masscube_parameters_{tag}.csv")
    dst = os.path.join(work, "parameters.csv")
    with open(src, encoding="utf-8") as a, open(dst, "w", encoding="utf-8", newline="\n") as b:
        b.write(a.read())
    params.read_parameters_from_csv(dst)
    params.output_single_file = True
    params.output_ms1_scans = True
    params.output_aligned_file = True
    return params


def set_parameter(root, tag, name, value):
    path = os.path.join(root, "config", f"masscube_parameters_{tag}.csv")
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.reader(fh))
    hit = [r for r in rows if r and r[0] == name]
    if len(hit) != 1:
        raise KeyError(f"{name} appears {len(hit)} times in {path}")
    hit[0][1] = value
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        csv.writer(fh, lineterminator="\n").writerows(rows)


def read_manifest(root, mode):
    m = pd.read_csv(os.path.join(root, "results", "conversion_manifest.tsv"), sep="\t", dtype=str)
    m = m[m["mode"] == mode].copy()
    m["sample_name"] = m["file"].str.replace(r"\.raw$", "", regex=True)
    m["run_start"] = pd.to_datetime(m["run_start"], utc=True)
    return m


def read_single(path):
    # stage 06 gzips these tables once a mode is aligned
    if not os.path.exists(path) and os.path.exists(path + ".gz"):
        path = path + ".gz"
    return pd.read_csv(path, sep="\t", low_memory=False, usecols=["m/z", "RT", "peak_height"])


def internal_standard(table, mode, ppm=10.0):
    target = IS_ION[mode]
    hit = table[(table["m/z"] - target).abs() <= target * ppm * 1e-6]
    if hit.empty:
        return {"is_detected": False, "is_mz": np.nan, "is_ppm": np.nan, "is_rt": np.nan, "is_height": np.nan}
    best = hit.loc[hit["peak_height"].idxmax()]
    return {"is_detected": True, "is_mz": best["m/z"], "is_ppm": (best["m/z"] - target) / target * 1e6,
            "is_rt": best["RT"], "is_height": best["peak_height"]}


def match_top_features(tables, top=200, mz_tol=0.02, rt_tol=0.5):
    # the reference file is the one in the middle by total height (index n // 2)
    # which is how MassCube picks its retention time anchor
    # we only return features found in every file
    names = list(tables)
    totals = np.array([tables[n]["peak_height"].sum() for n in names])
    ref = names[np.argsort(totals)[len(names) // 2]]
    ref_top = tables[ref].nlargest(top, "peak_height").reset_index(drop=True)
    rows = []
    for i, f in ref_top.iterrows():
        found = {ref: (f["m/z"], f["RT"])}
        for n in names:
            if n == ref:
                continue
            t = tables[n]
            c = t[((t["m/z"] - f["m/z"]).abs() <= mz_tol) & ((t["RT"] - f["RT"]).abs() <= rt_tol)]
            if c.empty:
                break
            best = c.iloc[(c["m/z"] - f["m/z"]).abs().argmin()]
            found[n] = (best["m/z"], best["RT"])
        if len(found) == len(names):
            rows += [{"feature": i, "file": n, "mz": mz, "rt": rt} for n, (mz, rt) in found.items()]
    return ref, pd.DataFrame(rows, columns=["feature", "file", "mz", "rt"])


def run_order(root, tag):
    # MassCube's own run ordering, but with our start times
    # its reader gives None for the seven fractional digits ThermoRawFileParser writes (2022-10-13T20:05:39.4620643Z)
    # so we take the start times from the manifest
    from masscube.params import Params
    from masscube.utils_functions import label_batch_id

    mode = MODES[tag]
    p = Params()
    p.read_sample_metadata(os.path.join(root, "config", f"sample_table_{tag}.csv"))
    meta = p.sample_metadata
    man = read_manifest(root, mode).set_index("sample_name")
    meta["time"] = [man["run_start"].get(n, pd.NaT) for n in meta.iloc[:, 0]]
    meta["last_scan_min"] = [float(man["last_scan_min"].get(n, "nan")) for n in meta.iloc[:, 0]]
    meta = meta[meta["time"].notna()].sort_values(by=["time"]).reset_index(drop=True)
    meta["analytical_order"] = np.arange(len(meta))
    # label_batch_id needs numbers, so we give it the seconds since the first file, which keeps its gap test working
    meta["time"] = (meta["time"] - meta["time"].min()).dt.total_seconds()
    meta = label_batch_id(meta)
    meta.index = np.arange(len(meta))
    study = ~meta["is_qc"] & ~meta["is_blank"]
    first_study = meta.index[study].min() if study.any() else len(meta)
    early_qc = meta.index[meta["is_qc"] & (meta.index < first_study)]
    # QCs before the first study sample are conditioning runs (Broadhurst 2018)
    # all but the last of them stay out of the QC RSD and the drift correction
    meta["conditioning_qc"] = meta.index.isin(early_qc[:-1])
    return meta
