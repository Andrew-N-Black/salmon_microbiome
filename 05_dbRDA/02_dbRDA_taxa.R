# =============================================================================
# Purpose:  Which taxa drive the severity axis of the partial dbRDA (Figure 4)?
#           Ranks ASVs by their Spearman correlation (CLR abundance) with the
#           dbRDA1 site scores and plots the top N as a lollipop chart
#           (positive = more abundant in fish with enteritis score 3).
# Inputs:   ordcap, X, X_clr, metadata_ase from 05_dbRDA/01_dbRDA_severity.R
#           (run that first); ps.tax.filtered for taxonomy
# Outputs:  figures/Figure_4_taxa.(png|svg)  — taxa panel on its own
#           figures/Figure_4_with_taxa.(png|svg) — Figure 4 ordination (a) above taxa (b)
#           05_dbRDA/dbRDA1_taxa_correlations.csv — all ASVs, ranked
# Key parameters:
#   N_TOP    = number of ASVs shown (Holly: "top X"); change here
#   MIN_PREV = ASVs must be present in at least this fraction of ASE-positive
#              fish, so that a few fish carrying a rare ASV cannot top the list
#              (same rule as the dbRDA1 ranking in 02_MaAsLin3_severity_followup.R)
# =============================================================================

library(phyloseq)
library(ggplot2)
library(dplyr)
library(patchwork)
source(file.path(Sys.getenv("SALMON_REPO", "~/salmon_microbiome"), "plot_helpers.R"))

N_TOP    <- 15
MIN_PREV <- 0.25

stopifnot(exists("ordcap"), exists("X_clr"), exists("X"), exists("metadata_ase"))

# --- dbRDA1 scores, oriented so that positive = enteritis score 3 ------------
s1 <- vegan::scores(ordcap, display = "sites", choices = 1)[, 1]
flip <- mean(s1[metadata_ase[names(s1), "enteritis"] == "3"]) <
        mean(s1[metadata_ase[names(s1), "enteritis"] == "2"])
if (flip) s1 <- -s1

# --- Spearman correlation of each ASV's CLR abundance with dbRDA1 ------------
Xc <- X_clr[names(s1), , drop = FALSE]
prev <- colMeans(X[names(s1), colnames(Xc), drop = FALSE] > 0)
tax <- as.data.frame(as(tax_table(ps.tax.filtered), "matrix"))
tax$feature <- rownames(tax)

taxa_cor <- tibble(feature    = colnames(Xc),
                   rho        = apply(Xc, 2, function(x) suppressWarnings(cor(x, s1, method = "spearman"))),
                   prevalence = prev) %>%
  filter(!is.na(rho), prevalence > 0) %>%   # ASVs absent from every fish carry no signal
  left_join(tax, by = "feature") %>%
  arrange(desc(abs(rho)))
write.csv(taxa_cor, file.path(REPO_DIR, "05_dbRDA", "dbRDA1_taxa_correlations.csv"), row.names = FALSE)

# --- Plot ---------------------------------------------------------------------
# Label = the two finest named ranks, coarser | finer, with single-letter rank
# prefixes (P, C, O, F, G) and the ASV number, e.g. "F: Mycoplasmataceae | G: Mycoplasma (ASV1)".
# Taxon names are italic at every rank (ASM style); prefixes and ASV numbers upright.
RANKS <- c(Phylum = "P", Class = "C", Order = "O", Family = "F", Genus = "G")
taxon_label <- function(row) {
  have <- names(RANKS)[names(RANKS) %in% names(row)]
  have <- have[vapply(have, function(r) !is.na(row[[r]]) && row[[r]] != "", logical(1))]
  two <- tail(have, 2)
  part <- function(r) paste0("'", RANKS[[r]], ":'~", taxon_plotmath(row[[r]]))
  paste0(paste(vapply(two, part, character(1)), collapse = "~'|'~"),
         "~'('*'", row[["feature"]], "'*')'")
}

dbrda_taxa_plot <- function(df, n_top = N_TOP, min_prev = MIN_PREV) {
  top <- df %>% filter(prevalence >= min_prev) %>% slice_max(abs(rho), n = n_top, with_ties = FALSE) %>%
    mutate(direction = factor(ifelse(rho > 0, "Enteritis score 3", "Enteritis score 2"),
                              levels = c("Enteritis score 3", "Enteritis score 2"))) %>%
    arrange(rho)
  labs_expr <- parse(text = vapply(seq_len(nrow(top)), function(i) taxon_label(as.list(top[i, ])), character(1)))
  top$feature <- factor(top$feature, levels = top$feature)
  lim <- max(0.6, ceiling(max(abs(top$rho)) * 10) / 10)
  ggplot(top, aes(rho, feature, colour = direction)) +
    geom_vline(xintercept = 0, colour = "grey60", linetype = "dashed", linewidth = 0.3) +
    geom_segment(aes(x = 0, xend = rho, yend = feature), linewidth = 0.6) +
    geom_point(size = 2.2) +
    scale_colour_manual(values = c("Enteritis score 3" = unname(ENT_COLS["3"]),
                                   "Enteritis score 2" = "grey55"),
                        name = "More abundant at") +
    guides(colour = guide_legend(title.position = "left", nrow = 2)) +
    scale_y_discrete(labels = labs_expr) +
    scale_x_continuous(limits = c(-lim, lim)) +
    labs(x = expression("Correlation with dbRDA1 (" * rho * ")"), y = NULL) +
    theme_ms() +
    theme(legend.position = "bottom",
          axis.text.y = element_text(size = 8, colour = "black"))
}

p_taxa <- dbrda_taxa_plot(taxa_cor)
save_fig(p_taxa, "Figure_4_taxa", 6.5, 4.8)

# --- Combined with the Figure 4 ordination ------------------------------------
# p4 comes from 01_dbRDA_severity.R; mirror its x-axis if dbRDA1 was flipped so
# that both panels put enteritis score 3 on the right
if (exists("p4")) {
  p4o <- p4
  if (flip) p4o <- p4o + scale_x_reverse()
  # stacked: full page width for the taxon labels. wrap_elements() keeps panel (a)
  # at its own width instead of aligning its plot area with the long labels of (b)
  # Panel tags are set on each plot (labs(tag)) rather than by plot_annotation, so
  # ggplot reserves space for them and "(a)" does not sit on the dbRDA2 axis labels
  fig4_taxa <- (wrap_elements(full = p4o + labs(tag = "(a)")) / (p_taxa + labs(tag = "(b)"))) +
    plot_layout(heights = c(1, 1.25))
  save_fig(fig4_taxa, "Figure_4_with_taxa", 7.5, 9.5)
}
