# MassCube_HIV_metabolomics

An analysis of MetaboLights MTBLS9264, untargeted LC-MS of stool from people living with HIV and healthy controls, processed from the raw spectra with MassCube.

All 229 raw files were processed under rules fixed before any spectrum was downloaded, in [`preregistration.md`](preregistration.md) (git tag `preregistration`). Of the features that passed quality control, 1,225 of 3,898 tested in positive mode and 563 of 2,190 in negative mode differ between people living with HIV (PLWH) and healthy controls (HC) at q < 0.05. Two results limit what those numbers mean. Each group was injected as a block, so the differences cannot be told apart from injection order: with order in the model, 93 and 285 of them remain. The pre-registered positive control also failed, since no antiretroviral drug was detected at level 2 in at least half of the PLWH and in at most one HC.

## Results

### The positive control failed

The rule, fixed in advance, asked for one antiretroviral detected at level 2, before gap filling, in at least 50% of PLWH and in at most one HC (`results/antiretroviral_control_verdict.tsv`). Several drugs are detected far more often in PLWH, but every one that reaches half of the PLWH is also detected in several HC. The counts below include the six negative-mode injections excluded later (`results/antiretroviral_control.tsv`):

| mode | drug, level 2 | PLWH | HC |
|---|---|---|---|
| positive | efavirenz | 52 of 70 | 7 of 34 |
| positive | lopinavir | 55 of 70 | 7 of 34 |
| positive | ritonavir | 18 of 70 | 0 of 34 |
| negative | tenofovir | 61 of 70 | 7 of 34 |
| negative | efavirenz | 70 of 70 | 34 of 34 |

The data cannot say whether the HC detections come from carry-over between injections, from labelling, or from other compounds with drug-like spectra. Linking files to participants through the positive assay table's Sample Name column, which disagrees with every other identifier column (see [Data](#data)), puts the drugs in more HC (dolutegravir in 10 instead of 3, lopinavir in 14 instead of 7), so the analysis went on with the Extract Name link as the pre-registration says. The control still fails with the level 2 mass window centred on the calibration offset described below (`results/post_hoc_checks.tsv`).

**Antiretrovirals are found mostly in PLWH but also in several HC; level 3 matches, drawn separately, are not names.**

![Antiretroviral detection by group, level 2 and level 3 matches in separate panels](figures/fig4_antiretrovirals.png)

### Group is confounded with injection order

Positive mode injected the HC at positions 1 to 35, the immune responders (IR) at 36 to 81 and the immune non-responders (INR) at 82 to 113. Negative mode injected IR at 3 to 22, INR at 23 to 55, HC at 62 to 96 and IR again at 97 to 114. In neither mode was a PLWH sample injected between the first and the last HC, so injection order alone separates the groups (`results/post_hoc_checks.tsv`, from `results/<mode>_run_order.tsv`). The pre-registered test of order against group gives p = 1.7 × 10<sup>-16</sup> in positive and 6.3 × 10<sup>-5</sup> in negative mode (`results/run_order_test.tsv`), which under section 5 of the plan puts the order-adjusted analysis into the main result. MassCube's batch labelling also splits negative mode in two at a 3.3 h pause before injection 59: the first batch holds 52 PLWH and no HC, the second all 34 HC and 18 PLWH.

**In positive mode the first principal component follows injection order (Spearman rho = -0.60, p = 1.1 × 10<sup>-11</sup>; negative mode 0.23).**

![Summed height by injection order and PCA by group and by injection order, both ion modes](figures/fig1_qc_overview.png)

### Differences between PLWH and HC

limma on log2 peak heights of one representative feature per MassCube feature group, Benjamini-Hochberg within each mode (`results/test_counts.tsv`):

| mode | PLWH, HC | representatives | tested | q < 0.05 | higher in PLWH | lower in PLWH |
|---|---|---|---|---|---|---|
| positive | 70, 34 | 3,963 | 3,898 | 1,225 | 530 | 695 |
| negative | 68, 30 | 2,304 | 2,190 | 563 | 210 | 353 |

Six negative-mode injections failed the pre-registered injection checks, all on MassCube's maximum-height test (nINR58, nHC7, nHC25, nHC26, nHC33, nIR84; `results/injection_qc.tsv`); none failed in positive mode. At these group sizes the smallest standardised difference detectable with 80% power is d = 0.59 in positive and 0.62 in negative mode at alpha 0.05, and 1.14 and 1.17 at a Bonferroni alpha (`results/power.tsv`).

The pre-registered sensitivity analyses (`results/sensitivity_summary.tsv`):

| analysis | positive, called | of 1,225 kept | negative, called | of 563 kept |
|---|---|---|---|---|
| Welch t-test | 1,264 | 1,159 | 634 | 545 |
| Wilcoxon rank-sum test | 1,253 | 1,141 | 601 | 531 |
| half-minimum imputation | 1,882 | 1,130 | 1,064 | 523 |
| excluded injections put back | 1,225 | 1,225 | 556 | 521 |
| peak area instead of height | 1,350 | 766 | 558 | 337 |
| QC RSD at most 20% | 937 | 931 | 393 | 393 |
| LOWESS drift correction | 1,314 | 962 | 601 | 453 |
| without QC11 | 1,200 | 1,160 | | |
| injection order in the model | 109 | 93 | 335 | 285 |

Every analysis keeps most of the primary hits except the last, and that one cannot settle the question either. Injection order and its square explain R<sup>2</sup> = 0.80 of group in positive mode and 0.37 in negative, which inflates the variance of the group coefficient 4.9 and 1.6 times (post hoc, `results/post_hoc_checks.tsv`). The data cannot separate a difference between the groups from an effect of run order. The pooled QCs show little of the group difference as drift: per feature, the difference between QCs run outside and inside the HC stretch correlates with the PLWH/HC fold change at Spearman rho = 0.12 in positive and 0.05 in negative mode. Each HC stretch holds a single QC (QC1, nQC4), so this check is weak.

**More features are lower than higher in PLWH in both modes.**

![Volcano plots for both ion modes, coloured by annotation level](figures/fig3_volcano.png)

### Exploratory analyses

INR against IR: 424 of 3,953 features differ in positive mode and 116 of 2,296 in negative mode at q < 0.05 (`results/test_counts.tsv`). Every positive-mode INR was injected after every IR (Mann-Whitney p = 7.9 × 10<sup>-13</sup>, post hoc), so this comparison is confounded the same way.

PERMANOVA gives R<sup>2</sup> = 0.083 in positive and 0.092 in negative mode, both at p = 0.0001, the smallest p that 9,999 permutations allow (`results/permanova.tsv`). An elastic-net classifier on both modes, 104 participants under repeated nested cross-validation, reaches AUC 0.999 (95% CI 0.995 to 1.000) with drug-derived features left out and the same with them in, and 0.501 (0.379 to 0.624) with the labels permuted (`results/classifier.tsv`). Since injection order separates the groups on its own, neither this AUC nor the PERMANOVA is evidence of a biological difference.

KEGG over-representation, after Wieder et al. (2021): of 234 endogenous level 2 compounds, 76 have a KEGG identifier and 26 of those are called. One pathway passes, Bile secretion (map04976), with all 7 of its members called, q = 0.0087 among human pathways and 0.014 among all reference maps (`results/pathway_ora_hsa.tsv`, `results/pathway_ora_reference.tsv`). All seven are positive-mode features, and none is called once injection order is in the model (q 0.29 to 0.95, `results/pos_sensitivity.tsv.gz`).

### Further post hoc checks

None of these was pre-registered, and none changed the analysis. All are in `results/post_hoc_checks.tsv`, written by `scripts/lib/post_hoc.py`.

Positive-mode masses read low. The internal standard's median error is -7.41 ppm across the 115 injections and level 2 library matches sit at a median of -7.37 ppm, while in negative mode the standard is at -0.66 ppm. The ±10 ppm level 2 window therefore left about 2.6 ppm on the low side in positive mode. Centred on the offset it would give 2,024 level 2 features instead of 1,910, and the positive control would still fail.

The QC RSD filter counts a height that is still 0 after gap filling as a value of 0, while the D-ratio, the choice of representative and the tests treat it as missing. Read as missing in the RSD too, 6,834 positive and 3,721 negative features would pass instead of 6,640 and 3,509, giving 4,084 and 2,465 representatives instead of 3,963 and 2,304. The filter was left as it ran.

The LOWESS-corrected tables behind one sensitivity analysis contain extreme values: in 2,011 positive-mode and 1,507 negative-mode features the corrected maximum is more than ten times the raw maximum. That row of the sensitivity table says little.

## Data

| | |
|---|---|
| Accession | MetaboLights MTBLS9264, revision 2 of 8 September 2025 |
| Material | stool, one sample per person |
| Groups | 70 PLWH (32 INR, 38 IR) and 34 HC; per the deposit's protocol, every PLWH had been on antiretroviral therapy for two years with undetectable viral load |
| Instrument, from the raw files | Thermo Q Exactive HF-X Orbitrap, 16.5 min reverse-phase runs, positive and negative electrospray as separate injections |
| Raw files | 229 (115 positive, 114 negative), 72,715,682,516 bytes |
| Pooled QCs | 11 positive (QC11 included), 10 negative; no blanks |
| Per-sample covariates | none deposited: no age, sex, regimen, CD4 count or viral load |

Counts come from `results/mtbls9264_study.tsv`, `results/sample_counts.tsv` and `results/conversion_manifest.tsv`. Two things in the deposit needed a decision before any spectrum was read. In the positive assay table, Sample Name is out of step with Extract Name, MS Assay Name, Derived Spectral Data File and Normalization Name in all 114 rows and would move 40 files to the wrong group, so files are linked to participants by Extract Name (`results/isa_assay_consistency.tsv`). `QC11.raw` is on the FTP server with a published checksum but in no assay table; all its scans are positive, so it is the eleventh positive-mode QC, and one sensitivity analysis leaves it out. The deposit's protocol also names a Q Exactive and a 12 min gradient, which the raw files contradict, and the study record reports 87,675,355,136 bytes against 72,715,682,516 for the files on the server.

## Methods

The deposit is far larger than the 10 GB this project allowed itself, so each raw file was downloaded, checked against its published sha256, converted with ThermoRawFileParser 1.4.5 (Hulstaert et al. 2020; vendor centroiding on, zlib off), checked for centroiding, polarity, instrument type and start time, processed with MassCube 1.2.22 (Yu et al. 2025) and deleted before the next one came. A pilot of six files per mode applied the pre-registered m/z rule, which widened the MS1 and alignment tolerances from 0.01 to 0.015 Da in both modes. The pooled QCs switched retention time correction on in both modes and left LOWESS drift correction off, since neither mode had QCs before and after the study samples with no stretch of more than 20 samples between them (`results/<mode>_mz_rule.tsv`, `_rt_rule.tsv`, `_drift_rule.tsv`).

Features were aligned with gap filling and grouped into isotopes, adducts and in-source fragments, then annotated against the MassCube MS/MS database (2,706,405 spectra) and, for the drugs, against 406 spectra of the GNPS Drug Library (Zhao et al. 2025) for 19 of the 20 antiretrovirals in `config/antiretrovirals.tsv`. Confidence levels follow Sumner et al. (2007) and Schymanski et al. (2014): level 2 needs an identity match above 0.7 entropy similarity, at least 3 matched peaks and the precursor within 10 ppm, and only level 2 features are named. Heights were normalised by PQN through MassCube and log2-transformed; zeros stayed missing and nothing was imputed for the primary test. Injections were excluded by MassCube's maximum-height check and three further rules. A feature was kept if detected before gap filling in at least half of one group and in more than 70% of the QCs, with QC RSD at most 30% and D-ratio at most 50% (Broadhurst et al. 2018), and one representative per feature group was tested with limma 3.68.5 in R 4.6.2. The exploratory analyses used vegan 2.7-6 and scikit-learn 1.9.1.

| stage | script | does |
|---|---|---|
| 00 | `scripts/00_configure.sh` | threads, RAM and disk budget into `project.conf` |
| 01 | `scripts/01_install.sh` | conda environment in `env/`, ThermoRawFileParser, R packages; versions into `config/` |
| 02 | `scripts/02_download_metadata.sh` | ISA-Tab and checksum lists; raw files sized, not downloaded |
| 03 | `scripts/03_sample_table.sh` | MassCube sample tables, files linked by Extract Name |
| 04 | `scripts/04_process_mode.sh` | per raw file: download, verify, convert, check, MassCube, delete |
| 05 | `scripts/05_pilot_rules.sh` | the pilot's m/z rule and a projection of the full mode |
| 06 | `scripts/06_align_mode.sh` | run order, retention time and drift rules, alignment, grouping |
| 07 | `scripts/07_annotate.sh` | MS/MS annotation, drug spectra, normalised tables |
| 08 | `scripts/08_qc_filters.sh` | failed injections, filters, representatives, positive control, PCA |
| 09 | `scripts/09_statistics.R` | limma, sensitivity analyses, INR against IR, power |
| 10 | `scripts/lib/pathways.py`, `scripts/lib/classifier.py`, `scripts/10_permanova.R` | exploratory analyses |
| 11 | `scripts/11_figures.R` | figures |
| 12 | `scripts/lib/post_hoc.py` | post hoc checks, not pre-registered |

## Deviations from the pre-registration

1. 9 November 2026. Start times are parsed by the driver from each mzML's `startTimeStamp`, six of its seven fractional digits kept, because MassCube's `get_start_time` returned no time for 208 of the 229 files. For the other 21 the two agree to the microsecond (`results/conversion_manifest.tsv`).
2. 12 November 2026. Feature grouping runs at the end of alignment, before the scan caches are deleted, not after annotation: it reads the caches and silently skips features without them. A library match therefore cannot supply a feature's adduct for grouping.
3. 12 November 2026. MassCube 1.2.22 has no `index_msp_to_pkl`; the drug spectra are written as an MSP that `load_ms2_db` indexes in memory.
4. 12 November 2026. KEGG's `conv` service maps PubChem substance identifiers, not compounds, so KEGG identifiers come from PubChem synonyms confirmed in KEGG, with an exact KEGG name match as the fallback: of 234 compounds, 67 by synonym, 9 by name, 1 refused by KEGG and 157 without one (`config/kegg_compound_ids.tsv`). MassCube copies no KEGG identifier from a matched record, so that route in section 12 never applied.
5. 12 November 2026. The per-file feature tables are gzipped at the end of alignment, after the per-injection metrics are taken from them.
6. 17 November 2026. Aligned features are saved once, gzipped, after grouping, and the 3.3 GB database is deleted as soon as it is loaded. The negative pilot had projected 10.38 GB against the 9.5 GB ceiling (`results/neg_pilot_projection.tsv`), and fallback 14.2, scan caches with their MS2 peaks removed, had never been connected to that projection. Positive mode, aligned before these changes, peaked at 9.40 GB (`results/pos_alignment_summary.tsv`); with them, negative mode and the annotation stayed under the ceiling.
7. 18 November 2026. The GNPS drug spectra are chosen by InChIKey from the record's metadata file, since the spectra file has no InChIKey, adduct or formula field, and each adduct is worked out from the precursor m/z: 406 spectra for 19 of the 20 drugs, none for ainuovirine (`results/drug_library_subset.tsv`).
8. 18 November 2026. PQN runs through MassCube's own functions without its blank test, which with no blanks returned NaN factors and wrote every normalised value as -2<sup>63</sup> in the first run.
9. 18 November 2026. In KEGG name searches an HTTP 400 answer counts as no match; the one name KEGG refused with HTTP 403 is recorded as such.
10. 19 November 2026. The pre-registration was edited after the analysis had run, and the `preregistration` tag was moved to the edited commit. The edit removed a planned comparison with results published earlier from these data, the statement that those results had been read before this plan was written, and the sentence saying the file would not be edited after tagging; sections 13 to 17 became 12 to 16. Every removed passage concerned the published results or that comparison, and no rule of the analysis reported here changed. The author decided that the repository should report only its own analysis.

Choices the plan left open were made as follows. The PCA uses representatives complete across the included injections (729 positive, 379 negative). PERMANOVA uses half-minimum imputation, for that analysis only. The classifier tunes with scikit-learn's `LogisticRegressionCV` over the pre-registered grid and joins the two modes per participant; the six participants whose negative injection was excluded (4 HC, 2 PLWH) have every negative feature filled with the training-fold minimum minus 1 on the log2 scale. Drug-derived features are matches to the 20 listed antiretrovirals only, so the pathway compound list still holds procaine and valsartan, and procaine (KEGG C07375) is in the test's background. The positive control counts every study injection, the six excluded ones included, and power uses the number of features tested. ThermoRawFileParser also ran with `-l 3`, which sets only its log level.

## Limitations

The deposit compares two groups at one time point, one stool sample per person, with no age, sex, diet, regimen, CD4 count or viral load to adjust for. Every PLWH was on antiretroviral therapy, so drug exposure and HIV cannot be separated. Without blanks, contaminants and carry-over cannot be filtered. Names are level 2 at best, and isomers with similar spectra, several bile acids among them, cannot be told apart. Above all, group is confounded with injection order in both modes and with batch in negative mode, and the positive control failed.

## Reproducing the analysis

The run was made on Windows 11 with Git Bash. The scripts also have Linux branches (ThermoRawFileParser from bioconda, for one), which this run did not exercise. The pipeline needs conda (Miniforge is installed into the project if none is found) and room for a 10 GB project with 2 GB left free on the drive; the deposit is 73 GB, but only one raw file is on disk at a time.

```bash
git clone https://github.com/Qasim-Hussain-Code/MassCube_HIV_metabolomics.git
cd MassCube_HIV_metabolomics
bash scripts/00_configure.sh --disk 10 --yes
bash run_all.sh
```

`run_all.sh` resumes after the last finished stage; `--from NN` restarts at a stage and `--force` redoes finished ones. Without `--disk`, `00_configure.sh` takes the drive's free space as the budget, which decides only when a stage stops, never a result. On the build machine (Windows 11, 16 threads, 16 GB RAM) the run took about 41 hours, most of it in per-file processing (9.8 h negative and 5.0 h positive, downloads included), annotation (7.3 h) and the classifier (11.9 h), with a peak of 5.9 GB of memory (`logs/resources_all.tsv`). `bash scripts/lib/final_checks.sh` runs the release checks, and `bash scripts/lib/in_env.sh Rscript scripts/lib/readme_numbers.R` prints every table this README takes a number from.

| path | holds |
|---|---|
| `preregistration.md` | the analysis plan |
| `run_all.sh`, `scripts/` | the pipeline; `scripts/lib/` has the shared Python, R and shell code |
| `config/` | sample tables, MassCube parameters, environment and recorded versions, drug list, KEGG caches (`config/README.md`) |
| `results/` | every table cited here |
| `figures/` | figures 1 to 5 and 48 MS2 mirror plots of the level 2 drug features |
| `logs/` | time, memory and disk measured per stage |
| `data/`, `work/`, `env/` | downloads, MassCube working files and the environment, not tracked (`data/README.md`) |

## Data availability and licences

The code is under the MIT licence (`LICENSE`). The inputs are public and are not redistributed here: MetaboLights MTBLS9264 under the EMBL-EBI Terms of Use; MassCube 1.2.22, installed from PyPI, under CC BY-NC 4.0, free for non-commercial use; the MassCube MS/MS database (Zenodo record 19121645, <https://doi.org/10.5281/zenodo.19121645>) and the GNPS Drug Library spectra and metadata (Zenodo record 17232042, <https://doi.org/10.5281/zenodo.17232042>), both under CC BY 4.0. The tables in `results/` and the figures are derived from these inputs and keep their terms; compound names in the annotation tables and the library spectra in the mirror plots come from the two libraries. The pipeline downloads every input again and checks it against the published checksums (`data/README.md`).

## References

- Broadhurst D, Goodacre R, Reinke SN, Kuligowski J, Wilson ID, Lewis MR, Dunn WB. Guidelines and considerations for the use of system suitability and quality control samples in mass spectrometry assays applied in untargeted clinical metabolomic studies. Metabolomics 2018, 14(6):72. DOI 10.1007/s11306-018-1367-3.
- Hulstaert N, Shofstahl J, Sachsenberg T, Walzer M, Barsnes H, Martens L, Perez-Riverol Y. ThermoRawFileParser: modular, scalable, and cross-platform RAW file conversion. Journal of Proteome Research 2020, 19(1):537-542. DOI 10.1021/acs.jproteome.9b00328.
- Schymanski EL, Jeon J, Gulde R, Fenner K, Ruff M, Singer HP, Hollender J. Identifying small molecules via high resolution mass spectrometry: communicating confidence. Environmental Science & Technology 2014, 48(4):2097-2098. DOI 10.1021/es5002105.
- Sumner LW, Amberg A, Barrett D, Beale MH, Beger R, Daykin CA, Fan TWM, Fiehn O, et al. Proposed minimum reporting standards for chemical analysis. Metabolomics 2007, 3(3):211-221. DOI 10.1007/s11306-007-0082-2.
- Wieder C, Frainay C, Poupin N, Rodríguez-Mier P, Vinson F, Cooke J, Lai RP, Bundy JG, et al. Pathway analysis in metabolomics: recommendations for the use of over-representation analysis. PLOS Computational Biology 2021, 17(9):e1009105. DOI 10.1371/journal.pcbi.1009105.
- Yu H, Ding J, Shen T, Liu M, Li Y, Fiehn O. MassCube improves accuracy for metabolomics data processing from raw files to phenotype classifiers. Nature Communications 2025, 16:5487. DOI 10.1038/s41467-025-60640-5.
- Zhao HN, Kvitne KE, Brungs C, Mohan S, Charron-Lamoureux V, Bittremieux W, Tang R, Schmid R, et al. A resource to empirically establish drug exposure records directly from untargeted metabolomics data. Nature Communications 2025, 16:10600. DOI 10.1038/s41467-025-65993-5.

Each DOI was resolved through Crossref and Europe PMC by `scripts/lib/check_dois.py` on 23 November 2026 (`results/doi_check.tsv`).
