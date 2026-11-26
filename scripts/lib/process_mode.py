#!/usr/bin/env python3
# process the raw files one at a time
# download, check the checksum, convert to mzML, check the mzML, run MassCube, then delete the raw file and the mzML
# MassCube's own workflow wants all mzML files of a mode on disk together, which takes far too much space

import argparse
import copy
import csv
import datetime
import json
import os
import random
import re
import shutil
import subprocess
import sys
import time

import psutil

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from disk_usage import tree_bytes
from fetch import download, file_hash
from mc_common import MODES, mode_params, native, read_conf

BASE = "https://ftp.ebi.ac.uk/pub/databases/metabolights/studies/public/MTBLS9264/FILES"
MANIFEST_FIELDS = [
    "file", "mode", "subgroup", "raw_bytes", "raw_sha256", "mzml_bytes", "mzml_sha256",
    "ms1_scans", "ms2_scans", "all_centroid", "polarity", "instrument_model", "instrument_serial",
    "mass_resolution", "expected_runtime", "method_file", "vial", "creation_date",
    "run_start", "first_scan_min", "last_scan_min", "masscube_ms_type", "masscube_ion_mode",
    "masscube_start_time", "features", "single_file_bytes", "mzpkl_bytes",
    "download_s", "convert_s", "masscube_s", "rss_after_mb", "peak_rss_so_far_mb",
    "project_bytes_after", "processed",
]


def check_space(root, conf, incoming):
    used = tree_bytes(root)
    free = shutil.disk_usage(root).free
    ceiling = float(conf["DISK_CEILING_GB"]) * 1024**3
    floor = float(conf["FREE_FLOOR_GB"]) * 1024**3
    if used + incoming > ceiling:
        sys.exit(f"disk check: the project is {used / 1024**3:.2f} GB and the next file needs "
                 f"{incoming / 1024**3:.2f} GB more, which goes over the {conf['DISK_CEILING_GB']} GB limit, so we stop here")
    if free - incoming < floor:
        sys.exit(f"disk check: the drive has {free / 1024**3:.2f} GB free and the next file needs "
                 f"{incoming / 1024**3:.2f} GB, which would leave less than {conf['FREE_FLOOR_GB']} GB, so we stop here")


def inspect_mzml(path):
    # ThermoRawFileParser writes one element per line, so we never need to decode a binary array
    out = {"ms1": 0, "ms2": 0, "centroid": 0, "profile": 0, "pos": 0, "neg": 0,
           "first": None, "last": None, "start": None, "spectra": 0}
    # count each term once per spectrum and only inside <spectrum>
    # because the header and the chromatograms carry the same terms
    inside = False
    seen = set()
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if "<binary>" in line:
                continue
            if out["start"] is None and "startTimeStamp=" in line:
                m = re.search(r'startTimeStamp="([^"]+)"', line)
                out["start"] = m.group(1) if m else None
            if "<spectrum " in line:
                out["spectra"] += 1
                inside = True
                seen = set()
                continue
            if "</spectrum>" in line:
                inside = False
                continue
            if not inside:
                continue
            for acc, key in (("MS:1000127", "centroid"), ("MS:1000128", "profile"),
                             ("MS:1000130", "pos"), ("MS:1000129", "neg")):
                if f'accession="{acc}"' in line and key not in seen:
                    out[key] += 1
                    seen.add(key)
            if 'accession="MS:1000511"' in line:  # ms level
                level = int(re.search(r'value="(\d+)"', line).group(1))
                out["ms1" if level == 1 else "ms2"] += 1
            elif 'accession="MS:1000016"' in line:  # scan start time
                v = float(re.search(r'value="([^"]+)"', line).group(1))
                if 'unitName="second"' in line:
                    v /= 60
                out["first"] = v if out["first"] is None else min(out["first"], v)
                out["last"] = v if out["last"] is None else max(out["last"], v)
    return out


def parse_start(stamp):
    # ThermoRawFileParser writes times like 2022-10-13T20:05:39.4620643Z, with seven digits after the second
    # Python's %f stops at six, which is why MassCube's get_start_time returns None for these files
    # and its workflow would then quietly order the files by the sample table instead
    m = re.fullmatch(r"(\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2})(?:\.(\d+))?(Z|[+-]\d{2}:?\d{2})?", stamp)
    if not m:
        raise ValueError(f"unreadable startTimeStamp {stamp!r}")
    base, frac, tz = m.groups()
    t = datetime.datetime.strptime(base, "%Y-%m-%dT%H:%M:%S")
    if frac:
        t = t.replace(microsecond=int(frac[:6].ljust(6, "0")))
    if tz in (None, "Z"):
        return t.replace(tzinfo=datetime.timezone.utc)
    offset = datetime.datetime.strptime(tz.replace(":", ""), "%z").tzinfo
    return t.replace(tzinfo=offset)


# terms in the ThermoRawFileParser 1.4.5 metadata JSON, and the manifest column each one goes to
# mass_resolution reads 0.5 on these files, which is not the resolving power, so we leave that column empty
TRFP_TERMS = {
    "MS:1000494": "instrument_model",
    "MS:1000529": "instrument_serial",
    "MS:1000011": "mass_resolution",
    "NCIT:C69199": "creation_date",
    "expected runtime": "expected_runtime",
    "NCIT:C41275": "vial",
    "AFR:0002045": "method_file",
}


def trfp_metadata(path):
    # the capitalisation of the JSON keys is not documented anywhere, so we lower-case them
    with open(path, encoding="utf-8") as fh:
        meta = json.load(fh)
    out = {col: "" for col in TRFP_TERMS.values()}
    for section in meta.values():
        if not isinstance(section, list):
            continue
        for term in section:
            t = {str(k).lower(): v for k, v in term.items()}
            for key in (t.get("accession") or "", str(t.get("name") or "").lower()):
                if key in TRFP_TERMS and not out[TRFP_TERMS[key]]:
                    out[TRFP_TERMS[key]] = str(t.get("value", "")).replace("\t", " ").strip()
    return out


def pilot_files(table, seed):
    # the first and the last QC, then 2 HC, 1 INR and 1 IR drawn with the seed
    qcs = sorted((r for r in table if r["is_qc"] == "yes"), key=lambda r: int(re.sub(r"\D", "", r["sample_name"])))
    rng = random.Random(seed)
    pick = [qcs[0]["sample_name"], qcs[-1]["sample_name"]]
    for sub, k in (("HC", 2), ("INR", 1), ("IR", 1)):
        pool = sorted(r["sample_name"] for r in table if r["subgroup"] == sub)
        pick += rng.sample(pool, k)
    return pick


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--mode", required=True, choices=sorted(MODES))
    ap.add_argument("--pilot", action="store_true")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--connections", type=int, default=8)
    a = ap.parse_args()

    from masscube.raw_data_utils import find_raw_data_info
    from masscube.utils_functions import get_start_time
    from masscube.workflows import process_single_file

    root = a.root
    conf = read_conf(root)
    mode = MODES[a.mode]
    trfp = native(conf["TRFP"])
    work = os.path.join(root, "work", a.mode)
    raw_dir = os.path.join(root, "data", "raw", a.mode)
    mzml_dir = os.path.join(work, "data")
    meta_dir = os.path.join(work, "trfp_metadata")
    for d in (raw_dir, mzml_dir, meta_dir):
        os.makedirs(d, exist_ok=True)

    with open(os.path.join(root, "config", f"sample_table_{a.mode}.csv"), encoding="utf-8") as fh:
        table = list(csv.DictReader(fh))
    with open(os.path.join(root, "results", "mtbls9264_files.tsv"), encoding="utf-8") as fh:
        listing = {os.path.splitext(r["file"])[0]: r for r in csv.DictReader(fh, delimiter="\t")}

    params = mode_params(root, a.mode)

    names = [r["sample_name"] for r in table]
    if a.pilot:
        names = pilot_files(table, int(conf["SEED"]))
    sub_of = {r["sample_name"]: r["subgroup"] for r in table}

    manifest = os.path.join(root, "results", "conversion_manifest.tsv")
    done = set()
    if os.path.exists(manifest):
        with open(manifest, encoding="utf-8") as fh:
            done = {r["file"] for r in csv.DictReader(fh, delimiter="\t") if r["mode"] == mode}
    else:
        with open(manifest, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("\t".join(MANIFEST_FIELDS) + "\n")

    me = psutil.Process()
    processed = 0
    for name in names:
        raw_name = name + ".raw"
        txt = os.path.join(params.single_file_dir, name + ".txt")
        mzpkl = os.path.join(params.tmp_file_dir, name + ".mzpkl")
        if raw_name in done and os.path.exists(txt) and os.path.exists(mzpkl):
            print(f"{name}: already processed, skipping")
            continue
        if a.limit and processed >= a.limit:
            break
        entry = listing[name]
        size = int(entry["size_bytes"])
        # make sure there is room for the raw file, the mzML and MassCube's outputs, with some to spare
        # (for QC1, the 335 MB raw file gave a 154 MB mzML)
        check_space(root, conf, size * 4)

        ################## download and check the checksum ##################
        raw = os.path.join(raw_dir, raw_name)
        t0 = time.monotonic()
        got = download(f"{BASE}/{raw_name}", raw, size=size, sha256=entry["sha256_published"], connections=a.connections)
        t_download = time.monotonic() - t0
        # a raw file left over from an interrupted run is only checked again, not downloaded
        # so its download time is written as NA
        verb = "already present" if got.get("resumed") else f"downloaded in {t_download:.0f} s"
        print(f"{name}: {size / 1024**2:.0f} MB {verb}, sha256 verified")

        ################## convert to mzML ##################
        t0 = time.monotonic()
        cmd = [trfp, "-i", raw, "-o", mzml_dir, "-f", "1", "-m", "0", "-z", "-l", "3"]
        res = subprocess.run(cmd, capture_output=True, text=True)
        t_convert = time.monotonic() - t0
        mzml = os.path.join(mzml_dir, name + ".mzML")
        if res.returncode != 0 or not os.path.exists(mzml):
            sys.exit(f"{name}: ThermoRawFileParser failed (exit {res.returncode}): {res.stdout[-2000:]} {res.stderr[-2000:]}")
        meta_json = os.path.join(mzml_dir, name + "-metadata.json")
        if not os.path.exists(meta_json):
            sys.exit(f"{name}: ThermoRawFileParser wrote no metadata JSON")
        acq = trfp_metadata(meta_json)
        shutil.move(meta_json, os.path.join(meta_dir, name + "-metadata.json"))

        ################## check the mzML ##################
        info = inspect_mzml(mzml)
        ms_type, mc_mode, mc_centroid, _ = find_raw_data_info(mzml)
        mc_start = get_start_time(mzml)
        problems = []
        if info["ms1"] == 0:
            problems.append("no MS1 scans")
        if info["profile"] or info["centroid"] != info["spectra"]:
            problems.append(f"{info['centroid']} of {info['spectra']} spectra flagged centroid")
        want_pos = mode == "positive"
        if (info["pos"] if want_pos else info["neg"]) != info["spectra"]:
            problems.append(f"polarity: {info['pos']} positive and {info['neg']} negative of {info['spectra']} spectra")
        if mc_mode != mode:
            problems.append(f"MassCube reads the ion mode as {mc_mode}")
        if not mc_centroid:
            problems.append("MassCube does not read the file as centroid")
        if ms_type != "orbitrap":
            problems.append(f"MassCube reads the instrument type as {ms_type}")
        if info["start"] is None:
            problems.append("no startTimeStamp")
        else:
            try:
                run_start = parse_start(info["start"])
            except ValueError as e:
                problems.append(str(e))
        if problems:
            sys.exit(f"{name}: mzML check failed: " + "; ".join(problems))

        ################## MassCube ##################
        t0 = time.monotonic()
        process_single_file(mzml, copy.deepcopy(params), return_data=False)
        t_masscube = time.monotonic() - t0
        # when it fails, process_single_file prints and returns None, so we look for its files instead
        if not (os.path.exists(txt) and os.path.exists(mzpkl)):
            sys.exit(f"{name}: MassCube single-file processing left no output (see the console log)")
        with open(txt, encoding="utf-8") as fh:
            n_features = sum(1 for _ in fh) - 1

        ################## manifest row, then delete the raw file and the mzML ##################
        row = {
            "file": raw_name, "mode": mode, "subgroup": sub_of[name], "raw_bytes": got["size"], "raw_sha256": entry["sha256_published"],
            "mzml_bytes": os.path.getsize(mzml), "mzml_sha256": file_hash(mzml),
            "ms1_scans": info["ms1"], "ms2_scans": info["ms2"], "all_centroid": "yes", "polarity": mode,
            **acq,
            "run_start": run_start.isoformat(), "first_scan_min": f"{info['first']:.4f}", "last_scan_min": f"{info['last']:.4f}",
            # what MassCube itself reads from the header, kept to show where it misses the start time
            "masscube_ms_type": ms_type, "masscube_ion_mode": mc_mode, "masscube_start_time": mc_start.isoformat() if mc_start else "None",
            "features": n_features, "single_file_bytes": os.path.getsize(txt), "mzpkl_bytes": os.path.getsize(mzpkl),
            "download_s": "NA" if got.get("resumed") else f"{t_download:.0f}", "convert_s": f"{t_convert:.0f}", "masscube_s": f"{t_masscube:.0f}",
            "rss_after_mb": f"{me.memory_info().rss / 1024**2:.0f}",
            "peak_rss_so_far_mb": f"{getattr(me.memory_info(), 'peak_wset', me.memory_info().rss) / 1024**2:.0f}",
            "project_bytes_after": "", "processed": datetime.datetime.now().astimezone().strftime("%Y-%m-%dT%H:%M:%S%z"),
        }
        # what stays is the feature table, the .mzpkl that gap filling reads later, and the manifest row
        # the pilot keeps its raw files until the m/z tolerance is settled, in case it has to run again
        if not a.pilot:
            os.remove(raw)
        os.remove(mzml)
        row["project_bytes_after"] = tree_bytes(root)
        with open(manifest, "a", encoding="utf-8", newline="\n") as fh:
            fh.write("\t".join(str(row[k]) for k in MANIFEST_FIELDS) + "\n")
        processed += 1
        print(f"{name}: {info['ms1']} MS1 and {info['ms2']} MS2 scans to {info['last']:.2f} min, {acq['instrument_model']}, "
              f"{n_features} features, mzML {row['mzml_bytes'] / 1024**2:.0f} MB, mzpkl {row['mzpkl_bytes'] / 1024**2:.0f} MB, "
              f"convert {t_convert:.0f} s, MassCube {t_masscube:.0f} s")

    if a.pilot:
        # from the manifest, so that a pilot that was resumed still lists all six files
        with open(manifest, encoding="utf-8") as fh:
            rows = {r["file"]: r for r in csv.DictReader(fh, delimiter="\t") if r["mode"] == mode}
        pilot = [rows[n + ".raw"] for n in names if n + ".raw" in rows]
        out = os.path.join(root, "results", f"{a.mode}_pilot.tsv")
        with open(out, "w", encoding="utf-8", newline="\n") as fh:
            w = csv.DictWriter(fh, fieldnames=MANIFEST_FIELDS, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(pilot)
        print(f"wrote {out}: {len(pilot)} of {len(names)} pilot files processed")


if __name__ == "__main__":
    main()
