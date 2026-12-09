# =============================================================================
# Purpose:  Partial distance-based redundancy analysis (dbRDA) of ASE severity
#           among ASE-positive fish (n = 42; Results 5; Figure 4).
# Inputs:   ps.tax.filtered — filtered phyloseq (02_phyloseq.R)
# Model:    Aitchison distance ~ epithelial integrity (percent_epithelium) + enteritis score +
#           Condition(C. shasta + E. schreckii + hatchery); significance from
#           999 permutations restricted within hatchery (overall, by margin, by axis)
# Outputs:  figures/Figure_4.(png|svg); console ANOVA tables (recorded below)
# The dbRDA1 scores are recomputed in 06_DifferentialAbundance/02_MaAsLin3_severity_followup.R.
# =============================================================================

library(phyloseq)
library(ggplot2)
library(dplyr)
library(vegan)
library(permute)

ps_subset_filtered <- subset_samples(ps.tax.filtered, hatchery != "minter_creek" & hatchery != "white_river")

X <- as(otu_table(ps_subset_filtered), "matrix")
if (taxa_are_rows(ps_subset_filtered)) X <- t(X)  # samples x taxa

X_clr <- vegan::decostand(X, method = "clr", pseudocount = 1)
D_aitch <- dist(X_clr, method = "euclidean")  # Euclidean distance on CLR = Aitchison distance

metadata_ase <- data.frame(sample_data(ps_subset_filtered))
metadata_ase <- metadata_ase[labels(D_aitch), , drop = FALSE]
metadata_ase$enteritis <- factor(metadata_ase$enteritis, levels = c(2, 3))

metadata_ase$cshasta  <- factor(metadata_ase$cshasta,  levels = c(0, 1, 2, 3))
# E. schreckii collapsed to absent (0) / present (1+): only one fish scored 2
metadata_ase$es       <- factor(ifelse(as.numeric(as.character(metadata_ase$es)) >= 1, "1+", "0"),
                                 levels = c("0", "1+"))
metadata_ase$hatchery <- factor(metadata_ase$hatchery)

table(metadata_ase$cshasta, useNA = "ifany")  # check for empty levels or NAs
table(metadata_ase$es,      useNA = "ifany")

metadata_ase <- droplevels(metadata_ase)      # drop levels with no fish


ordcap =dbrda(formula = D_aitch ~ percent_epithelium + enteritis +Condition(cshasta + es + hatchery), data = metadata_ase)


#Permutations were restricted within hatchery to account for heterogeneous dispersion among hatcheries.
perm <- how(blocks = metadata_ase$hatchery, nperm = 999)
set.seed(123)

anova.cca(ordcap, permutations = perm)                 # overall model
# Results (E. schreckii 0/1+; rerun 2026-10-16):
#         Df Variance      F Pr(>F)  
#Model     2    50.16 1.3751  0.039 *
#Residual 32   583.69         

set.seed(123)
anova.cca(ordcap, permutations = perm, by = "margin")  # each term after the other
 #                  Df Variance      F Pr(>F)   
#percent_epithelium  1    16.81 0.9216  0.692
#enteritis           1    34.07 1.8676  0.006 **
#Residual           32   583.69    

set.seed(123)
anova.cca(ordcap, permutations = perm, by = "axis")    # constrained axes
#         Df Variance      F Pr(>F)  
#dbRDA1    1    34.26 1.8783  0.016 *
#dbRDA2    1    15.90 0.8991  0.578
#Residual 32   583.69        



# =============================================================================
# Figure 4 — publication version of the partial dbRDA
# =============================================================================
source(file.path(Sys.getenv("SALMON_REPO", "~/salmon_microbiome"), "plot_helpers.R"))

sc   <- vegan::scores(ordcap, display = "sites", choices = 1:2)
prop <- 100 * ordcap$CCA$eig[1:2] / (ordcap$CCA$tot.chi + ordcap$CA$tot.chi)  # % of conditional variation
fig4_df <- cbind(metadata_ase[rownames(sc), c("percent_epithelium", "enteritis")], sc)

p4 <- ggplot(fig4_df, aes(dbRDA1, dbRDA2)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_point(aes(fill = percent_epithelium, shape = enteritis), colour = "black",
             size = 2.6, stroke = 0.3) +
  scale_fill_distiller(palette = "BrBG", direction = 1, limits = c(0, 100),
                       name = "Epithelial\nintegrity (%)") +
  scale_shape_manual(values = c("2" = 21, "3" = 24), name = "Enteritis score") +
  labs(x = sprintf("dbRDA1 (%.1f%%)", prop[1]), y = sprintf("dbRDA2 (%.1f%%)", prop[2])) +
  theme_ms()
save_fig(p4, "Figure_4", 5, 3.8)
