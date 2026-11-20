# data/

Nothing in this directory is tracked by git except this file. Every file
here is fetched again by the pipeline, or written from what it fetches, and
everything fetched is checked against a checksum that the data source
publishes, so a fresh clone recreates it exactly. The exceptions are the
two checksum lists themselves and the MetaboLights study record, for which
none is published; the record's sha256 at retrieval is in
`results/mtbls9264_metadata_files.tsv`.

| path | written by | what it holds | checked against |
|---|---|---|---|
| `metadata/` | `scripts/02_download_metadata.sh` | the MTBLS9264 ISA-Tab (`i_`, `s_` and two `a_` files), the two metabolite assignment files (`m_..._maf.tsv`, not used by the analysis), the published checksum lists and the MetaboLights study record | sha256 in `HASHES/metadata_sha256.json` |
| `raw/pos/`, `raw/neg/` | `scripts/04_process_mode.sh` | one Thermo `.raw` file at a time, deleted as soon as it has been converted and processed; the six pilot files of a mode are kept until the m/z rule (`preregistration.md`, section 7) has been applied, in case the pilot has to be processed again | sha256 in `HASHES/data_sha256.json` |
| `db/` | `scripts/07_annotate.sh` | the MassCube MS/MS database pickle from Zenodo (3.3 GB, deleted as soon as it has been loaded into memory), and the antiretroviral subset of the GNPS Drug Library as an MSP, written from the library's spectra and metadata files, which are deleted once it is written | md5 in each file's Zenodo record; the database's is also in `config/tool_versions.tsv` |

The raw files are about 300 MB each and 72,715,682,516 bytes in all
(`results/mtbls9264_study.tsv`), more than the 10 GB this project allows
itself, which is why they never accumulate here: each one is downloaded,
verified, converted to mzML, processed by MassCube and deleted before the
next is fetched, the pilot files above aside. The converted mzML files
live briefly under `work/` and are deleted the same way. What stays is
listed per file in `results/conversion_manifest.tsv`: the raw and mzML
sha256, sizes, scan counts, polarity, instrument and acquisition time,
which are enough to reproduce and check each conversion.

The data are distributed by MetaboLights under the EMBL-EBI Terms of Use
(the study's licence field, revision 2 of 8 September 2025).
