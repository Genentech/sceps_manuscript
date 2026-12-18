# ROSMAP and PsychAD single-nucleus RNA-seq: how the two datasets were generated

A comparison of the two dorsolateral prefrontal cortex (DLPFC) snRNA-seq cohorts used in the scEPS Alzheimer's
disease analyses. It covers donor recruitment, phenotyping, tissue, nuclei isolation, library preparation and data
processing. Everything here comes from the published papers listed at the end. Each statement names its source, and
the key numbers are quoted from the Methods.

- **ROSMAP**: the DLPFC atlas of Green et al. 2024 [1] (Synapse syn31512863). The same libraries were reused for
  cell-type eQTLs by Fujita et al. 2024 [2]. The cohort design is described by Bennett et al. [3–6].
- **PsychAD**: the cross-disorder DLPFC atlas described by the data descriptor of Fullard et al. 2025 [7], with
  analyses in Lee et al. 2026 [8] and He et al. 2026 [9]. The scEPS analyses use its Mount Sinai (MSSM) subset, so
  MSSM is reported separately where it differs. The brain bank is described by Haroutunian et al., Katsel et al. and
  Wang et al. [10–12].

Gaps that neither set of papers fills are listed in the last section. Where two papers on the same cohort disagree,
both versions are given.

## Summary table

| | ROSMAP (Green 2024) | PsychAD (Fullard 2025, Lee 2026); MSSM where different |
|---|---|---|
| Donors profiled | 465 selected; 437 analysed [1] (424 with WGS in the eQTL set [2]) | 1,494 from three brain banks; MSSM 1,042 [7] |
| Recruitment | Prospective community cohorts; enrolled without known dementia; organ donation a condition of entry [3] | Brain bank autopsies; MSSM donors from nursing homes, assisted living and the community; next-of-kin consent [10, 11] |
| Selection for snRNA-seq | Blinded to phenotype; frozen DLPFC available; RIN > 5 and PMI < 24 h [1] (PMI < 48 h in [2]) | Not described |
| Age at death | Mean 89.1 years [1] | 0–108 years overall; 89% of MSSM donors over 60 [7] |
| Sex | 67.3% women [1] | 771 women and 723 men overall [7] |
| Ancestry | European ancestry for the eQTL set [2]; 94.8% non-Latino White among cohort autopsies [3] | More than 79% European in MSSM, 50% in HBCC, 18% in RADC [7] |
| Dementia measure | Final consensus clinical diagnosis from annual evaluations, blinded to pathology [3] | MSSM: Clinical Dementia Rating (CDR, 0–5), a consensus on the last 6 months of life [11]; RADC: cogdx |
| AD definition | NIA-Reagan, CERAD, Braak and final clinical diagnosis used as traits [1] | CERAD ≥ 2, Braak ≥ 3 and CDR ≥ 1 (MSSM) or cogdx ≥ 4 (RADC) [7, 8] |
| Region | DLPFC, BA9, grey matter; white matter and meninges removed [1] | DLPFC; Brodmann area not stated; grey matter by bank practice [11, 12] |
| Tissue amount | 50–100 mg [1] | 25 mg [7, 8] |
| Nuclei isolation | NP40 lysis, Dounce, filtering; no sorting [1] | Sucrose-gradient ultracentrifugation, hashing antibody, FANS of 7-AAD+ nuclei [7, 8] |
| Pooling | 8 donors per pool (one pool of 7); 5,000 nuclei each; two 10x channels per pool [1] | 6 donors per pool; 10,000 nuclei each; two reactions per pool as technical replicates [8] |
| Chemistry | 10x Chromium 3′ v3 [1] | 10x Chromium 3′ v3.1 with TotalSeq-A hashtags [8] |
| Libraries | 127 pooled libraries [1] | 561 pools [7]; 2,924 single-cell libraries [8] |
| Sequencing | Illumina HiSeq X (Broad); libraries of batches B10–B63 resequenced on NovaSeq 6000 (NYGC) [1] | NovaSeq at NYGC [8] |
| Alignment | CellRanger 6.0.0, GRCh38-2020-A with introns [2]; CellBender [1] | STARsolo, hg38 [7]; CellBender used to check ambient RNA [8] |
| Demultiplexing | Genotype-based: demuxlet against WGS (freemuxlet where genotypes were missing) [1, 2] | Genotype-based: cellSNP and vireo, clusters matched with QTLtools-mbv [7] |
| Doublets | demuxlet (between donors) and a modified DoubletFinder (within donors) [1] | Scrublet [7] |
| Nuclei after QC | 1,649,672 over 465 donors [1] | 6,320,459 of 8,898,978 [7] |
| Cell taxonomy | 8 major types; 95 subpopulations (91 analysed) [1] | 8 classes, 27 subclasses, 65–67 subtypes [7, 8] |
| Genotypes | WGS [2] | Arrays and WGS, imputed; 92% of donors [7] |

## Similarities

1. **Same region and assay.** Both profile frozen post-mortem DLPFC with 10x Chromium 3′ chemistry, and both align
   to GRCh38 counting intronic reads.
2. **Donors are pooled within libraries.** Both studies mix several donors in each library and demultiplex them by
   genotype. So in both, technical batch (the pool) and donor are crossed, not nested within a single library.
3. **Both demultiplex from genotypes.** ROSMAP uses demuxlet against WGS. PsychAD carries hashtags but assigns
   nuclei with vireo and genotype matching, which it also used to correct sample swaps [7].
4. **Both report pool balance.** Green et al. write that batches were randomly assigned yet balanced for clinical
   and pathological diagnosis and sex [1]. Lee et al. write that specimens were randomised and processed in batches
   of six [8].
5. **Similar neuropathology.** Both use CERAD and Braak staging, and both define AD from pathology plus a measure
   of clinical dementia.
6. **Similar sequencing and processing.** Both sequenced at least partly on NovaSeq at the New York Genome Center,
   and both used CellBender in some form.
7. **The cohorts overlap at Rush.** PsychAD includes 152 donors from Rush Alzheimer's Disease Center cohorts [7],
   the centre that runs ROS and MAP. These are excluded from the MSSM-only analyses but could overlap with ROSMAP.

## Differences

### Who the donors are
- **Recruitment.**
  - ROSMAP enrols living volunteers without known dementia and follows them with annual clinical and cognitive
    evaluations until death. Brain donation is a condition of entry [3].
  - The MSSM bank receives brains from nursing home, assisted living and community decedents [10, 11].
  - So ROSMAP clinical status comes from up to 25 years of prospective testing [1]. The MSSM dementia rating is a
    consensus based on cognitive and functional status in the last 6 months of life [11]. PsychAD papers do not say
    whether it was obtained before or after death.
- **Age.** ROSMAP donors are old (mean 89.1 years at death [1]). PsychAD spans childhood to 108 years, and its
  controls die younger in parts of the cohort, so its authors recommend a minimum age of 60 for neurodegenerative
  analyses [7].
- **Sex.** ROSMAP is about two-thirds women [1]. PsychAD is close to balanced [7].
- **Ancestry.** The ROSMAP sample is almost entirely of European ancestry [2, 3]. MSSM is more than 79% European,
  and PsychAD overall has more than 30% non-European donors [7, 8].
- **Disease mix.** Green et al. selected donors blind to phenotype and call the sample relatively representative of
  the cohort [1]. PsychAD is built around many disorders: MSSM includes schizophrenia, diffuse Lewy body disease and
  vascular dementia cases, and 21% of donors have two or more diagnoses [7, 8]. PsychAD does not say how donors were
  chosen for sequencing.

### How AD and controls are defined
- **ROSMAP** uses the final consensus clinical diagnosis together with NIA-Reagan, CERAD and Braak [1, 3].
- **PsychAD** defines AD as CERAD ≥ 2, Braak ≥ 3 and CDR ≥ 1 (MSSM) or cogdx ≥ 4 (RADC) [7, 8].
  - Controls for this contrast have CERAD 1 and Braak ≤ 3, with no secondary diagnosis except MCI [8].
  - Donors with tau pathology but no impairment form a separate "tauopathy" group [7, 8].
- **Clinical ratings differ.** The two cohorts' clinical measures are different instruments (consensus diagnosis
  versus CDR), and the RADC donors in PsychAD use cogdx like ROSMAP.

### Tissue
- **Selection on quality.** ROSMAP selected donors with RIN > 5 and PMI < 24 h [1] (Fujita et al. give < 48 h [2]).
  PsychAD reports PMI and uses it as a covariate, but reports neither RIN nor pH [7].
- **Amount and dissection.** ROSMAP used 50–100 mg of BA9 grey matter, with white matter and meninges removed [1].
  PsychAD used 25 mg of DLPFC [7, 8].
- **Hemisphere.** In ROSMAP, Aβ and tau were quantified in the fixed opposite hemisphere [1]. The PsychAD papers
  do not describe which hemisphere was used.

### Nuclei and libraries
- **Sorting.** ROSMAP nuclei were not sorted [1]. PsychAD nuclei went through sucrose-gradient ultracentrifugation
  and FANS [7, 8], which removes debris and may change cell-type proportions.
- **Pool size.** ROSMAP pools 8 donors at 5,000 nuclei each [1]; PsychAD pools 6 donors at 10,000 nuclei each [8].
- **Chemistry.** ROSMAP used 10x 3′ v3; PsychAD used v3.1 with hashtag oligos.
- **Technical replicates.** PsychAD processes every pool in two independent reactions as a technical replicate
  [8]. ROSMAP loads each pool into two channels [1].
- **Sequencing centres.** ROSMAP libraries were sequenced first at the Broad on HiSeq X, and batches B10–B63 were
  resequenced at NYGC [1]. PsychAD was sequenced at NYGC [8].

### Processing
- **Alignment.** CellRanger with CellBender (ROSMAP [1, 2]) versus STARsolo (PsychAD [7]).
- **Quality filters.**
  - ROSMAP uses cell-type-specific UMI and gene thresholds learned from hand-curated libraries, plus a 10%
    mitochondrial filter at subclustering [1].
  - PsychAD uses global thresholds. Fullard et al. give 1,500–110,000 UMIs, 1,100–12,500 genes and mitochondrial
    fraction < 5% [7]. Lee et al. give MAD-based lower bounds and different caps [8].
- **Doublets.** DoubletFinder and demuxlet (ROSMAP) versus Scrublet (PsychAD).
- **Cell taxonomy.** ROSMAP defines 8 major types by a classifier trained on an earlier atlas, then subpopulations
  by subclustering [1]. PsychAD builds an 8-class, 27-subclass hierarchy by iterative clustering matched to primate
  DLPFC and human M1 references [7, 8]. The two taxonomies are independent, so comparisons across cohorts need
  either a mapping between them or labels transferred from one reference.

## What these differences may mean for cross-cohort comparisons

These are hypotheses suggested by the study designs, not findings:

- **Prospective versus end-of-life phenotyping.** ROSMAP's prospective diagnosis and MSSM's end-of-life CDR measure
  dementia differently, so "case" and "control" may not select the same people even under matched pathology rules.
- **Older ROSMAP donors.** ROSMAP's donors are older and mostly women. With age at death correlated with disease
  status, age adjustment matters more there.
- **Mixed pathology.** Both cohorts carry co-pathologies, and PsychAD selects on them by design, so controls in
  either cohort can include donors with other neurodegenerative changes.
- **Technical differences.** Sorting, tissue amount, chemistry version, alignment and QC thresholds all differ.
  These can shift per-cell quality metrics and cell-type proportions between cohorts, which is one reason to
  analyse each cohort with its own batch handling and to compare results by cell type rather than pooling cells.
- **Pooling.** Both designs pool donors and report balance between pools and diagnosis, which supports
  correcting the donor × pool structure, for example by empirical Bayes shrinkage of pool effects.

## Notes from our checks of the released data (2026-12-17)

Unlike the rest of this document, this section reports our own checks of the released files. It gives aggregate
counts only, and no donor-, library- or cell-level data.

**Which ROSMAP release.**
- The ROSMAP counts file used in the scEPS analyses has 1,249,227 nuclei from 437 donors in 127 libraries.
- Its counts are identical to the per-library count matrices of the Synapse release (syn31512863).
- But it is a subset of the 1,603,197 annotated nuclei of those donors: it has only 14 of 337,094
  oligodendrocytes, none of 3,455 fibroblasts, and 90–100% of the other cell types.
- The Synapse matrices contain 98.2% of the annotated nuclei, so a complete counts file can be rebuilt from them.
- A DatasetDB copy of the atlas has the same 1,649,672 nuclei and labels as the Synapse full-atlas annotation,
  oligodendrocytes included. It stores SCTransform-corrected counts for about 20,000 genes, and exact ages at death.
- Its raw totals (`nCount_RNA`) are a few percent below those of the Synapse matrices. This is a gene filter, not
  a further ambient correction: the raw assay of the published Seurat objects keeps about 18,700 genes, and on those
  genes its counts equal the Synapse matrices. Whether the Synapse matrices are themselves CellBender output is not
  recorded in the files.
- FASTQs on our cluster cover only 30 of the 127 libraries.

**Ambient RNA.** We counted marker genes of each cell type in nuclei of the other types, with the same PsychAD
labels in both cohorts (ROSMAP 437 donors; PsychAD MSSM 441 donors).
- **Neuronal transcripts in glial and vascular nuclei are 3–6 times higher in ROSMAP.** The median share of UMIs is
  0.15–0.26% in ROSMAP against 0.03–0.06% in PsychAD (Mann–Whitney p < 1e-4 for each class). The excess is largest
  for abundant neuronal transcripts such as NRGN, SLC17A7, VSNL1, NEFL and SNAP25.
- **Oligodendrocyte markers in other cell types are only 1.0–1.6 times higher** (2.3 times in OPCs).
- **Mitochondrial reads are about 10 times higher in ROSMAP** (0.5–2.4% of UMIs against 0.06–0.19%).
- **The pool explains 87–96% of donor-to-donor variation** in ROSMAP's neuronal-marker share in glia, against about
  15% expected by chance. That is the signature of ambient RNA shared within a pool.

All of this fits ROSMAP's unsorted nuclei preparation against PsychAD's sucrose gradient and FANS. ROSMAP glial
profiles carry a pool-specific neuronal background that a per-library batch correction removes only in part.

## Gaps and inconsistencies in the published descriptions

**ROSMAP**
- The papers do not describe the per-donor distributions of PMI and RIN, the split between ROS and MAP, or the age
  range; these are in Supplementary Table 1 of [1], not read here.
- How ages above 90 are reported in released metadata.
- Reads per nucleus. Green et al. state "a target coverage of around 1 million reads per channel" [1].
- How the released `cell.type` and `state` labels and the released nucleus count relate to the 95 published
  subpopulations and 1,649,672 nuclei.
- **Inconsistencies between the two papers:**
  - PMI cut-off: < 24 h in [1], < 48 h in [2].
  - Batch design: "random assignment … balanced" in [1], batches "designed to balance" in [2].

**PsychAD**
- How MSSM donors were chosen for sequencing, and which variables the pool randomisation balanced.
- Whether the CDR was rated before or after death.
- How the neuropsychiatric symptoms were ascertained.
- Brodmann area, grey versus white matter, pH and RIN.
- Sequencing depth, and any reference sample shared across pools.
- Whether age is top-coded in the release.
- Lewy body, TDP-43 and vascular scores; these are given only as diagnoses.
- **Inconsistencies between the papers:**
  - Number of subtypes: 67 in [7] and the Methods of [8]; 65 in the Results of [8] and in [9].
  - MSSM genotyping array: Global Screening Array in [7], Psych Chip in [8].
  - Cell quality thresholds: [7] and [8] give different values.
  - Pool count: 561 pools [7] is more than 1,494 donors at 6 per pool would need.

## References

1. Green GS, et al. Cellular communities reveal trajectories of brain ageing and Alzheimer's disease. *Nature*
   2024;633:634–645. doi:10.1038/s41586-024-07871-6
2. Fujita M, et al. Cell subtype-specific effects of genetic variation in the Alzheimer's disease brain. *Nat
   Genet* 2024;56:605–614. doi:10.1038/s41588-024-01685-y
3. Bennett DA, et al. Religious Orders Study and Rush Memory and Aging Project. *J Alzheimers Dis*
   2018;64:S161–S189. doi:10.3233/JAD-179939
4. Bennett DA, et al. Overview and findings from the Religious Orders Study. *Curr Alzheimer Res* 2012;9:628–645.
   doi:10.2174/156720512801322573
5. Bennett DA, et al. Overview and findings from the Rush Memory and Aging Project. *Curr Alzheimer Res*
   2012;9:646–663. doi:10.2174/156720512801322663
6. Bennett DA, et al. Decision rules guiding the clinical diagnosis of Alzheimer's disease in two community-based
   cohort studies compared to standard practice in a clinic-based cohort study. *Neuroepidemiology*
   2006;27:169–176. doi:10.1159/000096129
7. Fullard JF, et al. Population-scale cross-disorder atlas of the human prefrontal cortex at single-cell
   resolution. *Sci Data* 2025;12:954. doi:10.1038/s41597-025-04687-5
8. Lee D, et al. Single-cell atlas of transcriptomic vulnerability across brain disorders. *Nature* 2026.
   doi:10.1038/s41586-025-09573-z
9. He C, et al. AI-based characterization of Alzheimer's disease phenotypes from population-scale single-cell
   data. *Nat Med* 2026. doi:10.1038/s41591-025-04128-1
10. Haroutunian V, et al. Regional distribution of neuritic plaques in the nondemented elderly and subjects with
    very mild Alzheimer disease. *Arch Neurol* 1998;55:1185–1191. doi:10.1001/archneur.55.9.1185
11. Katsel P, Tan W, Haroutunian V. Gain in brain immunity in the oldest-old differentiates cognitively normal
    from demented individuals. *PLoS One* 2009;4:e7642. doi:10.1371/journal.pone.0007642
12. Wang M, et al. The Mount Sinai cohort of large-scale genomic, transcriptomic and proteomic data in Alzheimer's
    disease. *Sci Data* 2018;5:180185. doi:10.1038/sdata.2018.185

Other PsychAD sources cited by the papers: Fromer M, et al. *Nat Neurosci* 2016 (CommonMind),
doi:10.1038/nn.4399. Not used for ROSMAP: Mathys H, et al. *Cell* 2023, doi:10.1016/j.cell.2023.08.039, a
different ROSMAP prefrontal cortex dataset (427 donors, MIT).
