# =============================================================================
# SALMON MICROBIOME PIPELINE
# Manuscript: Results 6 and Methods (Differential abundance). The genus-level
# output feeds 03_MaAsLin3_figures_tables.R (Figures 5-6, Table 1, Tables S1-S2);
# 02_MaAsLin3_severity_followup.R re-runs this script for genus and ASV.
# MaAsLin3 — ASE severity (ASE-positive fish) and ASE status (all fish), plus
#          a targeted severity test of the ASE-associated taxa
# =============================================================================
# Purpose:
#   Model 1 — Among ASE-positive fish, identify taxa whose abundance or
#             prevalence tracks disease severity (E. schreckii load, epithelial
#             integrity, enteritis score, C. shasta load), with hatchery as a
#             fixed effect so facility differences are not mistaken for
#             severity effects.
#   Model 2 — Across all hatcheries, identify taxa that differ between
#             ASE-positive and ASE-negative fish, with a hatchery random
#             intercept so ASE is tested against between-hatchery variation.
#   Targeted — For taxa significant in Model 2, their Model 1 severity
#             coefficients, BH-corrected as a set (Table S1; Figure 6).
#   Hatchery is a fixed effect in Model 1 because a random intercept was
#   singular with four hatcheries (Methods).
#
# Inputs:
#   ps.tax.filtered — filtered phyloseq object already in the R environment
#   (sample_data must contain: ASE, hatchery, es, cshasta, enteritis,
#    percent_epithelium)
#
# Outputs (under dir_out):
#   maaslin3_severity/, maaslin3_ASE/   — full MaAsLin3 output folders
#   tables/feature_taxonomy_key.csv     — feature ID -> taxonomy
#   tables/sig_severity.csv, tables/sig_ASE.csv
#   tables/ASE_taxa_severity_targeted.csv — targeted severity tests (Table S1)
#
# Notes:
#   - Epithelial integrity (percent epithelium remaining) is entered as-is, so
#     LOWER integrity = more severe; the other severity predictors are oriented
#     HIGHER = SICKER. When asking whether a taxon's ASE effect and its severity
#     effect point the same way (section 5), the sign of the integrity
#     coefficient is flipped (SEV_SIGN).
#   - es, cshasta and enteritis are entered as numeric ordinal scores (one
#     slope each) to conserve degrees of freedom in a small sample.
#   - Significance uses the per-model (individual) q-value from MaAsLin3, and
#     excludes model fits that returned an error/warning (e.g. singular
#     random-effect fits).
# =============================================================================

# =============================================================================
# 0. SETUP
# =============================================================================
library(phyloseq)
library(maaslin3)
library(dplyr)
library(tidyr)
library(tibble)
library(readr)

set.seed(123)

# --- Parameters ---
if (!exists("FEATURE_LEVEL")) FEATURE_LEVEL <- "genus" # "ASV" or "genus"; set before sourcing to override
Q_SIG         <- 0.1     # MaAsLin3 default max_significance
MIN_PREV      <- 0.1

SEVERITY_VARS <- c("es", "epithelial_integrity", "enteritis_score", "cshasta")
# Direction multiplier so that positive = sicker (used only for concordance checks)
SEV_SIGN <- c(es = 1, epithelial_integrity = -1, enteritis_score = 1, cshasta = 1)

# --- Paths ---
dir_out  <- file.path(Sys.getenv("SALMON_REPO", "~/salmon_microbiome"), "06_MAASLIN3", FEATURE_LEVEL)
dir_tbl  <- file.path(dir_out, "tables")
dir_m1   <- file.path(dir_out, "maaslin3_severity")
dir_m2   <- file.path(dir_out, "maaslin3_ASE")
for (d in c(dir_tbl)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

# Samples x features matrix, regardless of phyloseq orientation
get_otu_samples_x_taxa <- function(ps) {
  m <- as(otu_table(ps), "matrix")
  if (taxa_are_rows(ps)) m <- t(m)
  m
}

# Finest resolved taxonomic label for each feature
best_tax_label <- function(tax_df) {
  ranks <- intersect(c("Species", "Genus", "Family", "Order", "Class",
                       "Phylum", "Kingdom", "Domain"), colnames(tax_df))
  apply(tax_df[, ranks, drop = FALSE], 1, function(x) {
    x <- x[!is.na(x) & x != ""]
    if (length(x) == 0) "Unclassified" else x[1]
  })
}

# Read MaAsLin3 all_results.tsv and return significant rows for chosen predictors
get_sig <- function(maaslin_dir, predictors, q = Q_SIG) {
  res <- read.delim(file.path(maaslin_dir, "all_results.tsv"),
                    stringsAsFactors = FALSE)
  res %>%
    filter(metadata %in% predictors,
           is.na(error),
           !is.na(qval_individual),
           qval_individual <= q)
}


# =============================================================================
# 1. PREPARE FEATURE TABLE AND METADATA
# =============================================================================
stopifnot(exists("ps.tax.filtered"))
ps <- ps.tax.filtered

# Optional genus-level agglomeration (NArm = FALSE keeps unclassified genera)
if (FEATURE_LEVEL == "genus") {
  ps <- tax_glom(ps, taxrank = "Genus", NArm = FALSE)
}

# Key mapping feature IDs (ASV_1, ASV_2, ...) to taxonomy for plot labels
tax_df  <- as.data.frame(as(tax_table(ps), "matrix"), stringsAsFactors = FALSE)
tax_key <- tibble(
  feature = taxa_names(ps),
  label   = make.unique(best_tax_label(tax_df), sep = "_")
) %>% bind_cols(as_tibble(tax_df))
write_csv(tax_key, file.path(dir_tbl, "feature_taxonomy_key.csv"))

feat_tab <- as.data.frame(get_otu_samples_x_taxa(ps))   # samples x features

# --- Metadata: coerce types ---
meta <- data.frame(sample_data(ps), check.names = FALSE, stringsAsFactors = FALSE)
meta <- meta %>%
  mutate(
    ASE                = factor(as.character(ASE), levels = c("negative", "positive")),
    hatchery           = factor(as.character(hatchery)),
    es                 = as.numeric(as.character(es)),
    cshasta            = as.numeric(as.character(cshasta)),
    enteritis_score    = as.numeric(gsub("E", "", as.character(enteritis))),  # "E2" -> 2
    percent_epithelium = as.numeric(as.character(percent_epithelium)),
    epithelial_integrity = percent_epithelium
  )
meta <- meta[rownames(feat_tab), , drop = FALSE]
stopifnot(identical(rownames(meta), rownames(feat_tab)))

# --- Design checks ---
cat("\nFish per hatchery x ASE status:\n")
print(table(meta$hatchery, meta$ASE, useNA = "ifany"))

ase_mixed <- meta %>%
  filter(!is.na(ASE)) %>%
  group_by(hatchery) %>%
  summarise(n_status = n_distinct(ASE), .groups = "drop")
if (all(ase_mixed$n_status == 1)) {
  message("NOTE: ASE status is constant within every hatchery. In Model 2, ",
          "ASE is a between-hatchery contrast with only ", nrow(ase_mixed),
          " hatcheries; interpret with caution.")
}

# =============================================================================
# 2. MODEL 1 — SEVERITY WITHIN ASE-POSITIVE FISH
# =============================================================================
meta_ase <- meta %>%
  filter(ASE == "positive") %>%
  filter(if_all(all_of(c(SEVERITY_VARS, "hatchery")), ~ !is.na(.x))) %>%
  droplevels()
feat_ase <- feat_tab[rownames(meta_ase), , drop = FALSE]

cat("\nModel 1: n =", nrow(meta_ase), "ASE-positive fish across",
    nlevels(meta_ase$hatchery), "hatcheries\n")
print(table(meta_ase$hatchery))
cat("Enteritis scores present:", sort(unique(meta_ase$enteritis_score)), "\n")

fit1 <- maaslin3(
  input_data     = feat_ase,
  input_metadata = meta_ase,
  output         = dir_m1,
  # hatchery as a fixed effect: a random intercept was singular with 4 hatcheries (v1)
  formula        = "~ es + epithelial_integrity + enteritis_score + cshasta + hatchery",
  normalization  = "TSS",
  transform      = "LOG",
  min_prevalence = MIN_PREV,
  correction     = "BH",
  standardize    = TRUE,
  max_significance = Q_SIG
)

# =============================================================================
# 3. MODEL 2 — ASE STATUS ACROSS ALL FISH
# =============================================================================
meta_all <- meta %>%
  filter(!is.na(ASE), !is.na(hatchery)) %>%
  droplevels()
feat_all <- feat_tab[rownames(meta_all), , drop = FALSE]

cat("\nModel 2: n =", nrow(meta_all), "fish across",
    nlevels(meta_all$hatchery), "hatcheries\n")

fit2 <- maaslin3(
  input_data     = feat_all,
  input_metadata = meta_all,
  output         = dir_m2,
  formula        = "~ ASE + (1 | hatchery)",   # 'negative' is the reference level
  normalization  = "TSS",
  transform      = "LOG",
  min_prevalence = MIN_PREV,
  correction     = "BH",
  standardize    = TRUE,
  max_significance = Q_SIG
)

# =============================================================================
# 4. SIGNIFICANT RESULTS
# =============================================================================
sig_sev <- get_sig(dir_m1, SEVERITY_VARS) %>% left_join(tax_key[, c("feature", "label")], by = "feature")
sig_ase <- get_sig(dir_m2, "ASE")         %>% left_join(tax_key[, c("feature", "label")], by = "feature")
write_csv(sig_sev, file.path(dir_tbl, "sig_severity.csv"))
write_csv(sig_ase, file.path(dir_tbl, "sig_ASE.csv"))

cat("\nSignificant severity associations (q <=", Q_SIG, "):\n")
print(sig_sev %>% count(metadata, model))
cat("\nSignificant ASE associations (q <=", Q_SIG, "):\n")
print(sig_ase %>% count(model))

# How many fits failed/flagged (singular random effects are common at small n)?
for (d in c(dir_m1, dir_m2)) {
  r <- read.delim(file.path(d, "all_results.tsv"))
  cat("\n", basename(d), ": ", sum(!is.na(r$error)), " of ", nrow(r),
      " model fits returned an error/warning\n", sep = "")
}

sig2 <- unique(sig_ase$feature)   # taxa significant in the ASE model

# =============================================================================
# 5. TARGETED TEST — DO ASE-ASSOCIATED TAXA SCALE WITH SEVERITY?
# =============================================================================
# For each taxon significant in Model 2, pull its Model 1 coefficients for the
# four severity predictors (abundance and prevalence) and apply BH correction
# across only these tests. 'concordant' = severity effect points the same way
# as the taxon's ASE effect (in the same model type), with integrity
# coefficients sign-flipped (SEV_SIGN) because lower integrity = sicker.
if (length(sig2) > 0) {
  ase_dir <- sig_ase %>%
    select(feature, model, ase_coef = coef)
  
  targeted <- read.delim(file.path(dir_m1, "all_results.tsv"), stringsAsFactors = FALSE) %>%
    filter(feature %in% sig2, metadata %in% SEVERITY_VARS, is.na(error)) %>%
    mutate(q_targeted = p.adjust(pval_individual, method = "BH")) %>%
    left_join(tax_key[, c("feature", "label")], by = "feature") %>%
    left_join(ase_dir, by = c("feature", "model")) %>%
    mutate(concordant = ifelse(is.na(ase_coef), NA, sign(coef * SEV_SIGN[metadata]) == sign(ase_coef))) %>%
    select(label, feature, severity_var = metadata, model, coef, stderr,
           pval_individual, q_targeted, ase_coef, concordant) %>%
    arrange(pval_individual)
  
  write_csv(targeted, file.path(dir_tbl, "ASE_taxa_severity_targeted.csv"))
  cat("\nTargeted severity tests for ASE-associated taxa (",
      nrow(targeted), " tests):\n", sep = "")
  print(targeted)
  
} else {
  message("No ASE-associated taxa; targeted severity test skipped.")
}

# =============================================================================
# SESSION INFO
# =============================================================================
writeLines(capture.output(sessionInfo()), file.path(dir_out, "sessionInfo.txt"))
