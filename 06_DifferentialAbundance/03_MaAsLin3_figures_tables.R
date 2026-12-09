# =============================================================================
# Purpose:  Draw main-text Figures 5 and 6 and write Table 1 and SI Tables S1-S2
#           from the genus-level MaAsLin3 output of 01_MaAsLin3_models.R.
#   Figure 5  (a) ASE-status abundance coefficients (+/- 95% CI) for the genera
#                 significant in the ASE model; dashed line = median coefficient
#                 (the MaAsLin3 abundance null)
#             (b) per-fish relative abundance of those genera by ASE status
#                 (detected fish only), labelled with detections / fish
#   Figure 6  Severity coefficients (abundance and prevalence, +/- 95% CI) for the
#             same genera in the ASE-positive severity model; black dashed ticks =
#             abundance null (median coefficient for each severity measure); grey
#             dashed line = prevalence null (0)
#   Table 1   ASE-associated genera                 -> tables/Table_1_ASE_genera.csv
#   Table S1  Targeted severity tests for them      -> tables/Table_S1_targeted_severity.csv
#   Table S2  Significant hatchery terms, severity model -> tables/Table_S2_severity_hatchery_terms.csv
# Inputs:   ps.tax.filtered (02_phyloseq.R) and 06_MAASLIN3/genus/ written by
#           01_MaAsLin3_models.R with FEATURE_LEVEL = "genus"
# Outputs:  figures/Figure_5.(png|svg), figures/Figure_6.(png|svg); tables above
#           (under 06_MAASLIN3/genus/tables/)
# Note:     The October 2026 versions of Figures 5 and 6 were drawn outside this
#           repository; this script reproduces them in R from the same output.
# =============================================================================

library(phyloseq)
library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(patchwork)
source(file.path(Sys.getenv("SALMON_REPO", "~/salmon_microbiome"), "plot_helpers.R"))
stopifnot(exists("ps.tax.filtered"))

Q_SIG   <- 0.1
dir_g   <- file.path(REPO_DIR, "06_MAASLIN3", "genus")
dir_tbl <- file.path(dir_g, "tables")
key     <- read_csv(file.path(dir_tbl, "feature_taxonomy_key.csv"), show_col_types = FALSE)
res_ase <- read.delim(file.path(dir_g, "maaslin3_ASE", "all_results.tsv"), stringsAsFactors = FALSE)
res_sev <- read.delim(file.path(dir_g, "maaslin3_severity", "all_results.tsv"), stringsAsFactors = FALSE)

# plotmath label: genus names in italics, higher-rank labels (unclassified genus) upright
plot_label <- function(feature) {
  lab <- key$label[match(feature, key$feature)]
  gen <- key$Genus[match(feature, key$feature)]
  ifelse(!is.na(gen) & gen == lab, sprintf("italic('%s')", lab), sprintf("'%s'", lab))
}

# --- Table 1: genera that differ between ASE-positive and ASE-negative fish ---
tab1 <- res_ase %>%
  filter(metadata == "ASE", is.na(error), qval_individual <= Q_SIG) %>%
  left_join(select(key, feature, label, Family, Genus), by = "feature") %>%
  select(label, feature, Family, model, coef, stderr, null_hypothesis,
         pval_individual, qval_individual, N_not_zero, N) %>%
  arrange(coef)
write_csv(tab1, file.path(dir_tbl, "Table_1_ASE_genera.csv"))
print(as.data.frame(tab1))

# --- Figure 5a: ASE coefficients ---
f5a <- tab1 %>%
  filter(model == "abundance") %>%
  mutate(lab  = plot_label(feature),
         lo   = coef - 1.96 * stderr,
         hi   = coef + 1.96 * stderr,
         qlab = paste0("q = ", signif(qval_individual, 2)))
f5a$lab <- factor(f5a$lab, levels = f5a$lab[order(-f5a$coef)])   # most negative at top
null_ase <- f5a$null_hypothesis[1]

p5a <- ggplot(f5a, aes(coef, lab)) +
  geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.3) +
  geom_vline(xintercept = null_ase, linetype = "dashed", colour = "grey40") +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.6) +
  geom_point(size = 2.4, colour = ASE_COLS[["ASE-positive"]]) +
  geom_text(aes(x = hi, label = qlab), hjust = -0.15, size = 2.8, colour = "grey40") +
  annotate("text", x = null_ase, y = Inf, label = "median coefficient\n(null for abundance)",
           hjust = -0.05, vjust = 1, size = 2.6, colour = "grey40") +
  scale_y_discrete(labels = function(x) parse(text = x)) +
  coord_cartesian(clip = "off") +
  labs(x = expression("MaAsLin3 abundance coefficient, ASE-positive vs ASE-negative (" * log[2] * " scale, \u00b1 95% CI)"),
       y = NULL) +
  theme_ms()

# --- Figure 5b: per-fish relative abundance (same genus agglomeration as the models) ---
ps_g <- tax_glom(ps.tax.filtered, taxrank = "Genus", NArm = FALSE)
rel  <- transform_sample_counts(ps_g, function(x) x / sum(x))
X    <- as(otu_table(rel), "matrix"); if (!taxa_are_rows(rel)) X <- t(X)
feats <- as.character(f5a$feature)
stopifnot(all(feats %in% rownames(X)))   # feature IDs must match the MaAsLin3 run

meta <- data.frame(sample_data(rel)); meta$sample <- rownames(meta); meta <- label_meta(meta)
facet_levels <- rev(levels(f5a$lab))
ab <- as.data.frame(t(X[feats, , drop = FALSE])) %>%
  mutate(sample = colnames(X)) %>%
  pivot_longer(-sample, names_to = "feature", values_to = "relab") %>%
  left_join(meta[, c("sample", "ASE")], by = "sample") %>%
  mutate(lab = factor(plot_label(feature), levels = facet_levels))
det <- ab %>% group_by(lab, ASE) %>% summarise(n_det = sum(relab > 0), n = n(), .groups = "drop")
# Median relative abundance by ASE status (Results 6: Mycoplasma 56.8% vs 0.21%)
print(ab %>% group_by(lab, ASE) %>% summarise(median_pct = round(100 * median(relab), 2), .groups = "drop"))

p5b <- ggplot(filter(ab, relab > 0), aes(ASE, log10(relab), fill = ASE)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.3, alpha = 0.3, key_glyph = "point") +
  geom_jitter(width = 0.15, height = 0, shape = 21, size = 1.6, stroke = 0.2, colour = "white") +
  geom_text(data = det, aes(ASE, Inf, label = paste0(n_det, "/", n)), inherit.aes = FALSE,
            vjust = -0.4, size = 2.6, colour = "grey40") +
  facet_wrap(~ lab, nrow = 1, scales = "free_y", labeller = label_parsed) +
  scale_fill_manual(values = ASE_COLS, name = "ASE status") +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = expression(log[10] ~ "relative abundance")) +
  fill_guide() +
  theme_ms() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        strip.text = element_text(face = "plain", margin = margin(b = 12)))

fig5 <- p5a / p5b + plot_layout(heights = c(1, 1.2)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
save_fig(fig5, "Figure_5", 10, 6.5)

# --- Figure 6: severity coefficients for the ASE-associated genera ---
sev_lab <- c(es                 = "italic('E. schreckii')~'load'",
             epithelial_integrity = "'Epithelial integrity'",
             enteritis_score    = "'Enteritis score'",
             cshasta            = "italic('C. shasta')~'load'")
f6 <- res_sev %>%
  filter(feature %in% feats, metadata %in% names(sev_lab), is.na(error)) %>%
  mutate(lab   = factor(plot_label(feature), levels = facet_levels),
         var   = factor(sev_lab[metadata], levels = rev(sev_lab)),
         model = factor(model, levels = c("abundance", "prevalence"),
                        labels = c("Abundance", "Prevalence")),
         lo    = coef - 1.96 * stderr,
         hi    = coef + 1.96 * stderr,
         y     = as.numeric(var) + ifelse(model == "Abundance", 0.13, -0.13))
nulls <- res_sev %>%
  filter(metadata %in% names(sev_lab), model == "abundance", !is.na(null_hypothesis)) %>%
  distinct(metadata, null_hypothesis) %>%
  mutate(y = as.numeric(factor(sev_lab[metadata], levels = rev(sev_lab))))

p6 <- ggplot(f6, aes(coef, y, colour = model, shape = model)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +   # prevalence null (0)
  geom_segment(data = nulls, aes(x = null_hypothesis, xend = null_hypothesis, y = y - 0.3, yend = y + 0.3),
               inherit.aes = FALSE, colour = "black", linetype = "dashed", linewidth = 0.5) +   # abundance null (median)
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.6) +
  geom_point(size = 2) +
  facet_wrap(~ lab, nrow = 1, labeller = label_parsed) +
  scale_y_continuous(breaks = seq_along(sev_lab), labels = parse(text = rev(sev_lab))) +
  scale_colour_manual(values = c(Abundance = "grey15", Prevalence = "grey60"), name = NULL) +
  scale_shape_manual(values = c(Abundance = 16, Prevalence = 17), name = NULL) +
  labs(x = "MaAsLin3 coefficient per SD of severity measure (\u00b1 95% CI)", y = NULL) +
  theme_ms() +
  theme(legend.position = "top", strip.text = element_text(face = "plain"))
save_fig(p6, "Figure_6", 10, 4)

# --- Table S1: targeted severity tests (written by 01_MaAsLin3_models.R, section 6) ---
tabS1 <- read_csv(file.path(dir_tbl, "ASE_taxa_severity_targeted.csv"), show_col_types = FALSE)
write_csv(tabS1, file.path(dir_tbl, "Table_S1_targeted_severity.csv"))

# --- Table S2: significant hatchery terms in the severity model ---
tabS2 <- res_sev %>%
  filter(metadata == "hatchery", is.na(error), qval_individual <= Q_SIG) %>%
  left_join(select(key, feature, label, Family), by = "feature") %>%
  select(label, feature, Family, value, model, coef, stderr, pval_individual, qval_individual) %>%
  arrange(qval_individual)
write_csv(tabS2, file.path(dir_tbl, "Table_S2_severity_hatchery_terms.csv"))
print(as.data.frame(tabS2))
