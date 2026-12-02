# =============================================================================
# Purpose:  Statistical tests on the host pathology data. Supports Results
#           section 1 (Figure 1b-f) and the within-ASE-positive correlation in
#           Results section 5.
# Inputs:   ps.tax.filtered — filtered phyloseq (02_BioinformaticProcessingFiltering/02_phyloseq.R)
# Outputs:  Console only; results recorded as comments below each test
# Tests:    Kruskal-Wallis (rstatix) among the six hatcheries and by parasite
#           load; Spearman correlation between epithelial integrity and
#           enteritis score (all fish, then ASE-positive fish only)
# Exploratory beta-regression and CLMM models that are not reported in the
# manuscript were moved to review_for_delete/01_Statistics_unused_models.R.
# Read depth by hatchery is tested in 03_CommunityProfiling/02_HatcheryDepth.R.
# =============================================================================

library(phyloseq)
library(rstatix)
library(dplyr)

meta <- data.frame(sample_data(ps.tax.filtered))
meta$enteritis_score <- as.numeric(gsub("E", "", as.character(meta$enteritis)))  # "E2" -> 2

# --- Kruskal-Wallis: pathology variables by hatchery (Results 1; Figure 1b, c) ---
meta %>% kruskal_test(percent_epithelium ~ hatchery)
#1 percent_epithelium    63      52.1     5 5.05e-10 Kruskal-Wallis

meta %>% kruskal_test(enteritis_score ~ hatchery)
#enteritis_score    63      49.7     5 0.00000000162 Kruskal-Wallis

# --- Spearman: epithelial integrity vs enteritis score, all fish (Results 1; Figure 1d) ---
cor.test(meta$percent_epithelium, meta$enteritis_score, method = "spearman", exact = FALSE)
#S = 74904, p-value = 4.984e-15; rho = -0.7978016

# --- Kruskal-Wallis: parasite load by hatchery (Figure 1e) ---
# NOTE: these two tests compare parasite load AMONG HATCHERIES. The manuscript
# (Results 1, draft of 2026-11-25) reports H = 38.7 and 24.6 as differences in
# enteritis score with parasite load; that sentence should be reworded, or use
# the enteritis-by-parasite tests below.
meta %>% kruskal_test(es ~ hatchery)
#1 es       63      24.6     5 0.000164 Kruskal-Wallis
meta %>% kruskal_test(cshasta ~ hatchery)
#1 cshasta    63      38.7     5 0.000000272 Kruskal-Wallis

# --- Kruskal-Wallis: enteritis score by parasite load (Figure 1f) ---
# Added 2026-12-02 so that the Figure 1f comparison has its own test. Run and
# record the results here.
meta %>% kruskal_test(enteritis_score ~ cshasta)
#enteritis_score    63      34.2     3 0.000000177 Kruskal-Wallis
meta %>% kruskal_test(enteritis_score ~ es)
#enteritis_score    63      4.24     2 0.120 Kruskal-Wallis
# --- Spearman: epithelial integrity vs enteritis score, ASE-positive fish (Results 5) ---
# Manuscript reports rho = -0.32, p = 0.041 (n = 42). Added 2026-12-02 so the
# value is reproduced by a script; run and confirm.
meta_pos <- filter(meta, ASE == "positive")
cor.test(meta_pos$percent_epithelium, meta_pos$enteritis_score, method = "spearman", exact = FALSE)
#	Spearman's rank correlation rho

#data:  meta_pos$percent_epithelium and meta_pos$enteritis_score
#S = 16256, p-value = 0.04064
#alternative hypothesis: true rho is not equal to 0
#sample estimates:
#       rho 
#-0.3172505 
