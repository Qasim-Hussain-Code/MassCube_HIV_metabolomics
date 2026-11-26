# MassCube_HIV_metabolomics

An analysis of MetaboLights MTBLS9264, untargeted LC-MS of stool from people living with HIV and healthy controls, processed from the raw spectra with MassCube.

I processed all 229 raw files and compared 70 people living with HIV (PLWH) with 34 healthy controls (HC). Of the features that passed quality control, 1,225 of 3,898 in positive mode and 563 of 2,190 in negative mode differ between the groups at q < 0.05. Two things limit what that means. The samples were run group by group, so the differences cannot be separated from injection order: with order in the model, 93 and 285 of them remain. And antiretroviral drugs, which every PLWH was taking, also turned up in several healthy controls, so the drug check I used as a positive control is limited.

## Results

### The drug check failed

Every PLWH in the cohort was on antiretroviral therapy. A drug found at level 2 in at least half of the PLWH and in no more than one HC would have shown that the pipeline picks up a real difference, and no drug met that (`results/antiretroviral_control_verdict.tsv`). Several are far more common in PLWH, but each one that reaches half of them also turns up in several HC (`results/antiretroviral_control.tsv`):

| mode | drug, level 2 | PLWH | HC |
|---|---|---|---|
| positive | efavirenz | 52 of 70 | 7 of 34 |
| positive | lopinavir | 55 of 70 | 7 of 34 |
| positive | ritonavir | 18 of 70 | 0 of 34 |
| negative | tenofovir | 61 of 70 | 7 of 34 |
| negative | efavirenz | 70 of 70 | 34 of 34 |

These data cannot tell whether the HC detections come from carry-over between injections, from labelling, or from other compounds with similar spectra. The positive assay table has a Sample Name column that disagrees with all its other identifier columns; linking files to people through it puts the drugs in even more HC (dolutegravir in 10 instead of 3), so I used Extract Name throughout.

**Antiretrovirals are found mostly in PLWH but also in several HC.**

![Antiretroviral detection by group, level 2 and level 3 matches in separate panels](figures/fig4_antiretrovirals.png)

**A level 2 drug match: efavirenz in positive mode, measured spectrum above and library spectrum below (entropy similarity 0.93).** The other 47 mirror plots are in `figures/supplementary/`.

![MS/MS mirror plot of efavirenz, positive mode feature 115](figures/supplementary/ms2_pos_115.png)

### Group and injection order are confounded

In positive mode the HC were injected first (positions 1 to 35), then the immune responders (IR, 36 to 81) and the immune non-responders (INR, 82 to 113). In negative mode the order was IR, INR, HC and then IR again. In neither mode was a PLWH sample run between the first and the last HC, so injection order alone separates the groups (`results/post_hoc_checks.tsv`; order against group, Mann-Whitney p = 1.7 × 10<sup>-16</sup> and 6.3 × 10<sup>-5</sup>, `results/run_order_test.tsv`). Negative mode also had a 3.3 h pause before injection 59, which MassCube treats as a new batch, and the first batch holds no HC at all.

**In positive mode the first principal component follows injection order (Spearman rho = -0.60).**

![Summed height by injection order and PCA by group and by injection order, both ion modes](figures/fig1_qc_overview.png)

### Differences between PLWH and HC

limma on log2 peak heights, one feature per MassCube feature group, Benjamini-Hochberg within each mode (`results/test_counts.tsv`):

| mode | PLWH, HC | tested | q < 0.05 | higher in PLWH | lower in PLWH |
|---|---|---|---|---|---|
| positive | 70, 34 | 3,898 | 1,225 | 530 | 695 |
| negative | 68, 30 | 2,190 | 563 | 210 | 353 |

Six negative-mode injections failed MassCube's quality check, four of them HC (`results/injection_qc.tsv`). With these group sizes the smallest standardised difference detectable with 80% power is d = 0.59 in positive and 0.62 in negative mode (`results/power.tsv`).

| variant | positive, called | of 1,225 kept | negative, called | of 563 kept |
|---|---|---|---|---|
| Welch t-test | 1,264 | 1,159 | 634 | 545 |
| Wilcoxon rank-sum test | 1,253 | 1,141 | 601 | 531 |
| missing values filled with half the minimum | 1,882 | 1,130 | 1,064 | 523 |
| excluded injections put back | 1,225 | 1,225 | 556 | 521 |
| peak area instead of height | 1,350 | 766 | 558 | 337 |
| QC RSD at most 20% | 937 | 931 | 393 | 393 |
| LOWESS drift correction | 1,314 | 962 | 601 | 453 |
| without QC11 | 1,200 | 1,160 | | |
| injection order in the model | 109 | 93 | 335 | 285 |

Every variant keeps most of the hits except the last one (`results/sensitivity_summary.tsv`), and that one cannot settle the question either. Injection order and its square explain 80% of the variance in group membership in positive mode and 37% in negative, which leaves the model little to separate the two with (`results/post_hoc_checks.tsv`). The pooled QCs show little drift that looks like the group difference (Spearman rho 0.12 in positive and 0.05 in negative mode), but each HC stretch holds only one QC.

**More features are lower than higher in PLWH in both modes.**

![Volcano plots for both ion modes, coloured by annotation level](figures/fig3_volcano.png)

### Exploratory analyses

- INR against IR: 424 features differ in positive mode and 116 in negative mode at q < 0.05 (`results/test_counts.tsv`). Every positive-mode INR was run after every IR, so this comparison has the same problem.
- PERMANOVA: group explains R<sup>2</sup> = 0.083 of the variation in positive and 0.092 in negative mode, p = 0.0001 (`results/permanova.tsv`).
- An elastic-net classifier on both modes reaches AUC 0.999 (95% CI 0.995 to 1.000), and 0.501 with shuffled labels (`results/classifier.tsv`). Since injection order alone separates the groups, neither this nor the PERMANOVA shows a biological difference.
- Bile secretion is the only KEGG pathway enriched among the called compounds, 7 of 7 members, q = 0.0087 (`results/pathway_ora_hsa.tsv`). All seven are positive-mode features, and none stays significant with injection order in the model.

**Bile secretion is the only pathway below q = 0.05 (dashed line).**

![The 15 KEGG pathways with the lowest q, with called and background compounds per pathway](figures/fig5_pathways.png)

### Other checks

I added these after the main results (`results/post_hoc_checks.tsv`).

- Positive-mode masses read about 7.4 ppm low: the internal standard is at -7.41 ppm and the library matches at -7.37 ppm, while in negative mode the standard is at -0.66 ppm. A level 2 window centred on that offset would give 2,024 level 2 features instead of 1,910, and the drug check would still fail.
- The QC RSD filter counts a height of 0 as a value, while the rest of the analysis treats it as missing. Treated as missing there too, the filters would leave 4,084 positive and 2,465 negative representative features instead of 3,963 and 2,304. I kept the filter as it ran.
- The LOWESS-corrected tables contain extreme values (in 2,011 positive and 1,507 negative features the maximum is over ten times the raw one), so the LOWESS row above says little.

**Without drift correction, the median QC RSD of the features found in more than 70% of the QCs is 18.1% in positive and 23.7% in negative mode.** The LOWESS curves come from the same QCs the drift fit passes through, so they are not an independent measure of precision.

![Cumulative QC RSD with and without LOWESS drift correction, both ion modes](figures/fig2_qc_rsd.png)

## Data

| | |
|---|---|
| Accession | MetaboLights MTBLS9264, revision 2 of 8 September 2025 |
| Material | stool, one sample per person |
| Groups | 70 PLWH (32 INR, 38 IR), all on antiretroviral therapy for two years with undetectable viral load, and 34 HC |
| Instrument, from the raw files | Thermo Q Exactive HF-X Orbitrap, 16.5 min reverse-phase runs, positive and negative mode injected separately |
| Raw files | 229 (115 positive, 114 negative), 72,715,682,516 bytes |
| Pooled QCs | 11 positive, 10 negative; no blanks |
| Covariates | none deposited: no age, sex, regimen, CD4 count or viral load |

`QC11.raw` is on the server but in no assay table. All its scans are positive, so I used it as a positive-mode QC. The deposit's protocol describes a Q Exactive and a 12 min gradient, but every raw file comes from a Q Exactive HF-X running a 16.5 min method (`results/conversion_manifest.tsv`).

## Methods

I converted each raw file to mzML with ThermoRawFileParser 1.4.5 (Hulstaert et al. 2020) and processed it with MassCube 1.2.22 (Yu et al. 2025), with a mass tolerance of 0.015 Da and MassCube's retention time correction, and without LOWESS drift correction. Features were aligned across files, gaps were filled, and isotopes, adducts and in-source fragments were grouped. I annotated them against the MassCube MS/MS database and, for the drugs, against 406 spectra from the GNPS Drug Library (Zhao et al. 2025). Confidence levels follow Sumner et al. (2007) and Schymanski et al. (2014), and only level 2 features (an identity match above 0.7 entropy similarity, at least 3 matched fragments, precursor within 10 ppm) are named. Heights were normalised with PQN and log2-transformed, and missing values were left missing. I kept features detected in at least half of one group and in more than 70% of the QCs, with QC RSD at most 30% and D-ratio at most 50% (Broadhurst et al. 2018), and tested one feature per group with limma. The PCA uses features without missing values, PERMANOVA fills missing values with half the feature's minimum, the classifier is an elastic net under repeated nested cross-validation, and the pathway test follows Wieder et al. (2021).

## Limitations

The deposit compares two groups at one time point, with no age, sex, diet, regimen or CD4 count to adjust for. Every PLWH was on antiretroviral therapy, so drug exposure and HIV cannot be separated, and only the 20 antiretrovirals were treated as drugs, so other medicines remain among the compounds. Without blanks, contaminants and carry-over cannot be filtered out. Names are level 2 at best, and isomers with similar spectra, several bile acids among them, cannot be told apart. Above all, group is confounded with injection order in both modes and with batch in negative mode.

## Reproducing the analysis

```bash
git clone https://github.com/Qasim-Hussain-Code/MassCube_HIV_metabolomics.git
cd MassCube_HIV_metabolomics
bash scripts/00_configure.sh --disk 10 --yes
bash run_all.sh
```

The pipeline needs conda (it installs Miniforge into the project if there is none) and downloads everything else itself, one raw file at a time, so the 73 GB deposit never has to be on disk at once. `--disk 10` keeps the project under 10 GB, which is how I ran it; without it, the free space on the drive is the limit. `run_all.sh` picks up after the last finished stage, `--from NN` restarts at a stage and `--force` redoes finished ones. I ran it on a Windows 11 laptop with 16 threads and 16 GB of RAM, where it took about 41 hours, most of it in per-file processing (5.0 h positive, 9.8 h negative), annotation (7.3 h) and the classifier (11.9 h) (`logs/resources_all.tsv`). The scripts also have Linux branches, which I have not tested.

| stage | script | does |
|---|---|---|
| 00, 01 | `scripts/00_configure.sh`, `scripts/01_install.sh` | settings, conda environment in `env/`, ThermoRawFileParser, R packages |
| 02, 03 | `scripts/02_download_metadata.sh`, `scripts/03_sample_table.sh` | study metadata, checksums, sample tables |
| 04 to 06 | `scripts/04_process_mode.sh`, `scripts/05_pilot_rules.sh`, `scripts/06_align_mode.sh` | raw files one at a time, pilot, alignment |
| 07, 08 | `scripts/07_annotate.sh`, `scripts/08_qc_filters.sh` | annotation, normalisation, injection checks, filters, drug check |
| 09, 10 | `scripts/09_statistics.R`, `scripts/10_permanova.R`, `scripts/lib/pathways.py`, `scripts/lib/classifier.py` | limma, sensitivity analyses, exploratory analyses |
| 11, 12 | `scripts/11_figures.R`, `scripts/lib/post_hoc.py` | figures, post hoc checks |

`results/` holds every table cited here, `figures/` the figures and 48 MS2 mirror plots of the level 2 drug features, and `logs/` the time, memory and disk of each stage. `data/`, `work/` and `env/` are not tracked (`data/README.md`).

## Data availability and licences

The code is under the MIT licence (`LICENSE`). The inputs are public and are not redistributed here: MetaboLights MTBLS9264 under the EMBL-EBI Terms of Use; MassCube 1.2.22 under CC BY-NC 4.0, free for non-commercial use; the MassCube MS/MS database (Zenodo record 19121645, <https://doi.org/10.5281/zenodo.19121645>) and the GNPS Drug Library spectra and metadata (Zenodo record 17232042, <https://doi.org/10.5281/zenodo.17232042>), both under CC BY 4.0. The tables in `results/` and the figures are derived from these inputs and keep their terms.

## References

- Broadhurst D, Goodacre R, Reinke SN, Kuligowski J, Wilson ID, Lewis MR, Dunn WB. Guidelines and considerations for the use of system suitability and quality control samples in mass spectrometry assays applied in untargeted clinical metabolomic studies. Metabolomics 2018, 14(6):72. DOI 10.1007/s11306-018-1367-3.
- Hulstaert N, Shofstahl J, Sachsenberg T, Walzer M, Barsnes H, Martens L, Perez-Riverol Y. ThermoRawFileParser: modular, scalable, and cross-platform RAW file conversion. Journal of Proteome Research 2020, 19(1):537-542. DOI 10.1021/acs.jproteome.9b00328.
- Schymanski EL, Jeon J, Gulde R, Fenner K, Ruff M, Singer HP, Hollender J. Identifying small molecules via high resolution mass spectrometry: communicating confidence. Environmental Science & Technology 2014, 48(4):2097-2098. DOI 10.1021/es5002105.
- Sumner LW, Amberg A, Barrett D, Beale MH, Beger R, Daykin CA, Fan TWM, Fiehn O, et al. Proposed minimum reporting standards for chemical analysis. Metabolomics 2007, 3(3):211-221. DOI 10.1007/s11306-007-0082-2.
- Wieder C, Frainay C, Poupin N, Rodríguez-Mier P, Vinson F, Cooke J, Lai RP, Bundy JG, et al. Pathway analysis in metabolomics: recommendations for the use of over-representation analysis. PLOS Computational Biology 2021, 17(9):e1009105. DOI 10.1371/journal.pcbi.1009105.
- Yu H, Ding J, Shen T, Liu M, Li Y, Fiehn O. MassCube improves accuracy for metabolomics data processing from raw files to phenotype classifiers. Nature Communications 2025, 16:5487. DOI 10.1038/s41467-025-60640-5.
- Zhao HN, Kvitne KE, Brungs C, Mohan S, Charron-Lamoureux V, Bittremieux W, Tang R, Schmid R, et al. A resource to empirically establish drug exposure records directly from untargeted metabolomics data. Nature Communications 2025, 16:10600. DOI 10.1038/s41467-025-65993-5.
