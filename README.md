# Salmon gut microbiome and Adult Salmon Enteritis

Code for the manuscript *Deciphering the microbiome: Connecting the dots between
Adult Salmon Enteritis and prespawn mortality in spring Chinook salmon*
(Black, Polley, Couch, Löhr, Carpenter, Little, Schuster, Kent and Arnold; in
preparation for *mSystems*).

The study pairs new 16S rRNA gene (V4) sequence data from the guts of 63 adult
spring Chinook Salmon broodstock from six hatcheries with histopathology scores
(epithelial integrity, enteritis score, *Ceratonova shasta* and
*Enterocytozoon schreckii* load) from a companion study (Polley et al. 2026).

## Data

Raw reads: NCBI SRA, BioProject XXX (to be added). The scripts expect two
input files that are not stored in this repository:

| File | Made by | Used by |
|---|---|---|
| `5_ps_Salmon_prefilter.rds` | `02_BioinformaticProcessingFiltering/01_decontamination.R` | `02_phyloseq.R` (read from `~/`) |
| `metadata_full_EL.txt` (79 samples) | sample metadata | `02_phyloseq.R` (read from `~/`) |

`00_Dada2.R` and `01_decontamination.R` contain absolute paths on the OSU CQLS
servers; edit `input_path`/`output_path` and `path_rds`/`path_output` before
running them elsewhere.

## How to run

Steps 1–3 run once on the server. Everything from step 4 on runs in one R
session: `02_phyloseq.R` creates `ps.tax.filtered` (180 ASVs x 63 fish) and
`ps_rarefied` (12,359 reads per fish), and later scripts use those objects.
If the repository is not at `~/salmon_microbiome`, set
`Sys.setenv(SALMON_REPO = "/path/to/salmon_microbiome")` first. Figures are
written to `figures/` (panels as .png/.svg/.rds in `figures/panels/`), and
MaAsLin3 output to `06_MAASLIN3/`; both folders are git-ignored.

| Step | Script | Manuscript output |
|---|---|---|
| 1 | `01_DataQC/00_QA.sh` | FastQC/MultiQC report on the raw run (Methods) |
| 2 | `02_BioinformaticProcessingFiltering/00_Dada2.R` | ASV table: Cutadapt, DADA2, SILVA 138.2 (Methods) |
| 3 | `02_BioinformaticProcessingFiltering/01_decontamination.R` | Joint-run cross-host/index-hopping QC; `5_ps_Salmon_prefilter.rds`; diagnostics for SI Text S6 and Figure S6 |
| 4 | `02_BioinformaticProcessingFiltering/02_phyloseq.R` | Rare-taxa filter, depth filter, outlier checks, rarefaction (Methods; SI Text S7) |
| 5 | `00_AttributeData/00_Visualization.R` | Figure 1b–f panels (the Figure 1a map is made outside R) |
| 6 | `00_AttributeData/01_Statistics.R` | Results 1 statistics; within-ASE-positive correlation in Results 5 |
| 7 | `03_CommunityProfiling/01_CoreMicrobiome.R` | Figure 2a, b panels |
| 8 | `03_CommunityProfiling/02_HatcheryDepth.R` | Figure S1a panel; read depth by hatchery (Kruskal–Wallis) |
| 9 | `03_CommunityProfiling/04_CommunityBarplots.R` | Figure 2c panel; Figure S1 (run step 8 first) |
| 10 | `03_CommunityProfiling/09_Figure2.R` | Figure 2 |
| 11 | `03_CommunityProfiling/05_Alpha.R` | Figure 3a, d panels; alpha-diversity tests |
| 12 | `03_CommunityProfiling/06_Beta.R` | Figure 3b, c, e, f panels; PERMANOVA and betadisper (Aitchison) |
| 13 | `03_CommunityProfiling/08_Figure3.R` | Figure 3 |
| 14 | `03_CommunityProfiling/03_UnevenDepthOrdinations.R` | Figure S2; rarefied Jaccard and Bray–Curtis sensitivity analyses |
| 15 | `03_CommunityProfiling/07_Sex.R` | Figure S3; host-sex PERMANOVA |
| 16 | `04_Parasite_Load/01_Parasite_es_cshasta_beta.R` | Figure S4; parasite PERMANOVA, betadisper and within-hatchery dispersion (`within_hatchery_dispersion.csv`) |
| 17 | `05_dbRDA/01_dbRDA_severity.R` | Figure 4; partial dbRDA of ASE severity |
| 18 | `06_DifferentialAbundance/01_MaAsLin3_models.R` | MaAsLin3 ASE-status and severity models (genus by default; set `FEATURE_LEVEL <- "ASV"` first for ASVs) |
| 19 | `06_DifferentialAbundance/02_MaAsLin3_severity_followup.R` | Prevalence sweep, single-predictor models, dbRDA1 comparison; Figure S5 (re-runs step 18 for genus and ASV) |
| 20 | `06_DifferentialAbundance/03_MaAsLin3_figures_tables.R` | Figures 5 and 6; Table 1; Tables S1 and S2 (needs the genus output of step 18) |

`plot_helpers.R` holds the shared colours, labels, theme and `save_fig()`.

## Main software

R 4.5; phyloseq 1.52.0; vegan 2.7-6; microbiome 1.26; microViz 0.13; MaAsLin3
1.0.2; lme4; rstatix 0.7.2; DADA2 1.30.0; Cutadapt 5.2; FastQC 0.12.1; MultiQC
1.33; SILVA 138.2. Exact versions for the MaAsLin3 runs are written to
`06_MAASLIN3/*/sessionInfo.txt`.

## Other folders

- `review_for_delete/` — code that nothing in the manuscript uses: retired
  analyses (ANOSIM, earlier nf-core/ampliseq processing, earlier GLM, parasite
  and core-microbiome analyses; formerly `OLD/`) and code removed in the
  December 2026 clean-up (bwa host-read removal, exploratory beta-regression
  and CLMM models, top-phyla summary). Delete once confirmed.
