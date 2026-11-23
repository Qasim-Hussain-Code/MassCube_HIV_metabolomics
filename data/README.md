# data

Nothing in this folder is tracked by git except this file. The pipeline downloads everything here again and checks it against the checksums the sources publish, so a fresh clone gets the same files. The exceptions are the two checksum lists themselves and the MetaboLights study record, which have no published checksum; the sha256 of the study record when we downloaded it is in `results/mtbls9264_metadata_files.tsv`.

| folder | written by | what is in it | checked against |
|---|---|---|---|
| `metadata/` | `scripts/02_download_metadata.sh` | the MTBLS9264 ISA-Tab (`i_`, `s_` and the two `a_` files), the two metabolite assignment files (`m_..._maf.tsv`, which the analysis does not use), the checksum lists and the MetaboLights study record | sha256 in `HASHES/metadata_sha256.json` |
| `raw/pos/`, `raw/neg/` | `scripts/04_process_mode.sh` | one Thermo `.raw` file at a time, deleted as soon as it is converted and processed; the six pilot files of a mode stay until the m/z rule (prereg section 7) is applied, in case the pilot has to run again | sha256 in `HASHES/data_sha256.json` |
| `db/` | `scripts/07_annotate.sh` | the MassCube MS/MS database from Zenodo (3.3 GB, deleted as soon as it is loaded into memory) and the antiretroviral part of the GNPS Drug Library as an MSP file, written from the library's spectra and metadata files, which are deleted after | md5 in each file's Zenodo record; the database's md5 is also in `config/tool_versions.tsv` |

The raw files are about 300 MB each and 72,715,682,516 bytes together (`results/mtbls9264_study.tsv`), far more than the 10 GB this project allows itself. So they never pile up here. Each one is downloaded, checked, converted to mzML, processed by MassCube and deleted before the next one comes, apart from the pilot files above. The mzML files stay in `work/` for a short time and are deleted the same way. What is left for each file is a row in `results/conversion_manifest.tsv` with the raw and mzML sha256, the sizes, scan counts, polarity, instrument and acquisition time, which is enough to repeat and check every conversion.

MetaboLights distributes the data under the EMBL-EBI Terms of Use (the study's licence field, revision 2 of 8 September 2025).
