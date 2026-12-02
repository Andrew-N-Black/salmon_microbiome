# Moved from 03_CommunityProfiling/01_CoreMicrobiome.R (2026-12-02): mean
# relative abundance of the top five phyla. Not reported in the manuscript.

##Look at the top five UNIQUE taxa,according to prevelance:

ps_rel <- transform_sample_counts(ps.tax.filtered, function(x) x / sum(x))

# Merge all ASVs into their phylum-level groups
ps_phylum <- tax_glom(ps_rel, taxrank = "Phylum")

# Mean relative abundance per phylum across samples
phylum_abund <- taxa_sums(ps_phylum) / nsamples(ps_phylum)
names(phylum_abund) <- as.vector(tax_table(ps_phylum)[, "Phylum"])

# Top 5 unique phyla
top5_phyla <- sort(phylum_abund, decreasing = TRUE)[1:5]
top5_phyla

#                                                 Bacillota          Pseudomonadota          Actinomycetota 
#              0.45224172              0.41737790              0.04362841 
#            Bacteroidota Thermodesulfobacteriota 
#              0.03156802              0.02563561 
