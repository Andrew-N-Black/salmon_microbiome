# =============================================================================
# 01_decontamination.R
# JOINT-RUN 16S QC PIPELINE -- CROSS-HOST VARIANT
# Salmon + two different mammal amplicons sequenced together on one NextSeq run,
# starting from a phyloseq object straight off the dada2 pipeline.
# =============================================================================
# PIPELINE
# Follows 00_dada2.R from Emma Little on 20260731.
# Precedes 02_phyloseq.R
# INPUT:  path_rds    -- consensus-chimera phyloseq from 00_Dada2.R
# OUTPUT: path_output -- 5_ps_Salmon_prefilter.rds (input to 02_phyloseq.R; copy to ~/),
#         plus the QC tables behind SI Text S6-S7 and Figure S6
#
# PURPOSE
# -------
# Remove reagent contaminants and cross-host index hopping from a pooled
# multi-host 16S run, validated against host-restricted indicator taxa. Reagent
# contaminants are identified with the decontam frequency test (Stage A), not with
# the extraction blank: the only extraction blank belongs to the human batch,
# which was extracted in a different laboratory from a separate kit purchase, and
# contamination profiles are lot- and lab-specific. Thermus is removed from all hosts on ecological grounds (see Step 1.2). The
# approach exploits that the three gut communities are near-disjoint, so the
# OTHER hosts behave like "blanks" for any focal host: an ASV that appears
# across hosts is either a reagent contaminant, an index-hopping shadow, or
# (rarely) a genuine generalist.
#
# PER-ASV FLAGS (Step 2)
#   (1) CROSS-HOST PREVALENCE: present in >= min_hosts_for_crosshost hosts, plus a
#       decontam PREVALENCE pass using other-host samples as pseudo-blanks (each
#       host in turn). Catches "appears where it should not."
#   (2) LIKELY-HOPPING SCORE (0-1): high abundance & prevalence in ONE home host
#       with a FAINT (low leak ratio), CONSISTENT (low variance), but PREVALENT
#       shadow in the other hosts -- the index-hopping signature. Distinguishes a
#       hopping shadow from a genuinely shared taxon (which is not faint).
#   (3) DECONTAM FREQUENCY: abundance vs input DNA concentration (reagent
#       contaminant). Orthogonal to (1)/(2): a contaminant in a single host is
#       missed by the cross-host flags but caught here.
#
# MEASURED HOPPING RATE: host-disjoint tracer ASVs give a data-derived hopping
# rate r_hat (with a bootstrap CI); a foreign read of a one-host tracer is a
# hopped read. This rate gates Stage C removal.
#
# STAGED REMOVAL (each stage at its biologically appropriate scope)
#   Stage A  decontam-frequency  -> WHOLE ASV, all hosts (a true contaminant is
#            present in every host including its apparent home).
#   Stage B  cross-host prevalence -> FOREIGN-host occurrences only (keep the home
#            signal; only the wrong-host appearances are removed).
#   Stage C  likely-hopping       -> FOREIGN-host occurrences, gated on the measured
#            rate: remove an occurrence only if it is <= r_hat * the ASV's max
#            abundance (i.e. faint enough to be hopping); keep larger occurrences.
#
# VALIDATION: host-restricted markers (Photobacterium/Aliivibrio in salmon;
# Dubosiella in mammals) are held out of rate estimation; the Step 2.6 sweep reports
# how many of their wrong-host occurrences are flagged at each threshold.
#
# DATA NOTES: Illumina NextSeq 2000 (patterned flow cell, ExAmp), SINGLE-indexed
# (high-hopping configuration). Salmon libraries carry a large sample-specific
# chloroplast fraction, so non-target removal (Step 1) defines the bacterial
# denominator for all cross-host and decontam statistics.
#
# METHOD BASIS: decontam (Davis et al. 2018, Microbiome#); tag-jump background
# (Schnell et al. 2015, Mol. Ecol. Resour.#); ExAmp/UDI cross-talk (Costello et al.
# 2018, BMC Genomics#). The cross-host prevalence step uses other hosts as PSEUDO-
# blanks -- they contain real biology, so a flag means "not focal-host biology",
# not strictly "reagent contaminant"; trust the multi-method intersection most.
#
# A note on read depth: NO biological sample is dropped on read depth before
# building the phyloseq objects. (The kit blank and water CONTROL samples are
# dropped in Step 1.2, but that is control-sample handling, not depth-based
# exclusion of biology.) Depth-based rarefaction/exclusion is applied ONLY inside
# the beta-diversity visualizations (presence/absence ordination), never to the
# objects carried into Steps 3-7 or saved to disk. This allows the users
# downstream to make decisions on each phyloseq independent of removal of 
# index hopping and suspected contaminants.
#
# PIPELINE ORDER (each step supports SI Text S6/S7 and Figure S6)
#   Section 0    Load object
#   Section 0b   DNA concentration crosswalk (for the decontam frequency test)
#   Step 1       Remove non-target lineages (chloroplast, mitochondria, eukaryote,
#                unassigned); defines the bacterial denominator
#   Step 1.2     Control audit; ecological removal of Thermus from all hosts;
#                controls dropped; samples with > 5% Thermus flagged
#   Step 2       Cross-host flags (decontam frequency, decontam prevalence with
#                other hosts as pseudo-blanks, hopping score), measured hopping
#                rate from tracers (bootstrap CI), staged removal A-C
#   Step 2.5     Per-sample removal by stage; samples losing > 10% flagged
#   Step 2.6     Hopping-score threshold sensitivity sweep
#   Step 4       Split into per-study objects
#   Step 5       Save per-host objects (5_ps_Salmon_prefilter.rds -> 02_phyloseq.R)
#   Step 6a      Figure S6 (Bray-Curtis before/after PCoA) and Procrustes tests
#   End          Samples-of-concern report
# =============================================================================
##
suppressMessages({
  library(phyloseq)
  library(dplyr)
  library(tibble)
})


# =============================================================================
# CONFIGURATION
# =============================================================================

# --- Paths ------------------------------------------------------------------
path_rds    <- "data/20260731_from Emma_Little_phyloseq_preprocessing/ps_ALab_0006_consensus_raw_240175.rds"
path_output <- "results/00B_remove_index_hopping_20260805/"
dir.create(path_output, showWarnings = FALSE, recursive = TRUE)

# --- Sample metadata --------------------------------------------------------
study_column        <- "SPECIES"     # the host/study column in sample_data
samples_to_drop     <- character(0)  # control samples (kit blank, water) are now
# handled together in Step 1.2: the kit blank is
# used as the contaminant reference and then dropped,
# and the water control (a gut-taxa index-hopping
# sink, not a reagent blank) is dropped there too.
# Add other non-biological samples here to drop up front.
salmon_study_labels <- c("Salmon")   # which study_column value(s) are salmon
# (used only to orient the sanity check)

# --- DNA concentration spreadsheet (Section 0b) -----------------------------
path_concentration_xlsx   <- "data/DNA_Concentrations_All_Samples.xlsx"
xlsx_sheet                <- 1
xlsx_sample_name_column   <- "Sample"
xlsx_concentration_column <- "Concentration (ng/uL)"

# --- Step 1: non-target lineages --------------------------------------------
remove_chloroplast_mito_euk <- TRUE
remove_domain_unassigned    <- TRUE
remove_archaea              <- FALSE

# --- Step 1.2: control inspection (audit only) + ecological removal ----------
# The only extraction blank belongs to the HUMAN batch, extracted in a different
# laboratory from a separate kit purchase than the salmon and mouse batches.
# Reagent contamination profiles are lot- and laboratory-specific, so this blank
# is inspected and reported but NOT used to filter salmon or mouse data. The
# salmon PCR no-template control yielded no reads.
#

run_kitblank_screen      <- FALSE   # audit only; no blank-based removal
kitblank_sample_pattern  <- "KitBlank"
water_sample_pattern     <- "water"

# Ecological removal, ALL hosts, independent of any control. We suspect
# thermus to be a contaminant from experimental step, so we remove it 
# here (E.g. Taq polymerase.)
ecological_removal_genera <- c("Thermus")
concern_ecological_pct = 5

# --- Step 2: cross-host flagging + staged removal ---------------------------
# Step 2 computes three independent per-ASV flags, measures the index-hopping
# rate from tracers, then removes in three sequential STAGES (each at its proper
# scope -- see the STAGED REMOVAL block). The three flags are:
#   (1) cross-host prevalence: present in >= min_hosts_for_crosshost hosts, plus a
#       decontam prevalence pass using other hosts as pseudo-blanks.
#   (2) likely-hopping score: the "high home abundance + faint, consistent,
#       prevalent foreign shadow" signature -> high-probability hop.
#   (3) decontam frequency: abundance vs DNA concentration (reagent contaminant).
# The full flag table is written to disk before any removal, so the flags can be
# reviewed independently of what the staged removal acts on.
min_hosts_for_crosshost     <- 2      # present in >= this many hosts -> cross-host flag

# Likely-hopping score thresholds (per ASV with a clear home host):
hop_min_home_fraction       <- 0.90   # >= this share of reads in the home host
hop_max_leak_ratio          <- 0.02   # PER-SAMPLE leak ratio must be <= this (2%):
# (mean foreign reads/foreign sample) / (mean
# home reads/home sample). Size-invariant -- does
# NOT grow with the number of foreign samples, so
# small-home hosts (e.g. the 8-sample human pilot)
# are not penalized for faint leakage into many samples.
hop_max_foreign_cv          <- 0.75   # (no longer used in the score; foreign_relab_cv
#  is still reported in the flag table as a diagnostic)
hop_min_foreign_prevalence  <- 0.25   # but present in >= this fraction of foreign samples
hop_score_flag_threshold    <- 0.5    # composite score >= this -> "likely hopping" flag

# MEASURED hopping-rate calibration (tracers) -> gates Stage C foreign removal.
tracer_min_total_reads      <- 1000   # tracer must be well-powered
tracer_min_home_fraction    <- 0.90   # tracer overwhelmingly host-specific
tracer_min_home_prevalence  <- 0.25   # present in >= this fraction of home-host samples
bootstrap_iterations        <- 1000   # for the rate CI
hopping_rate_source         <- "upper_ci"  # "upper_ci" | "point" | "fixed" (conservative=upper_ci)
hopping_rate_fixed          <- 0.01   # used only if source=="fixed" or too few tracers
hopping_rate_safety         <- 1.0    # multiply the gate by this for extra margin
# Stage C removes a foreign occurrence only if it is <= t * (that ASV's max
# abundance), where t = measured rate -- i.e. quantitatively consistent with hopping.
gate_stageC_on_measured_rate <- TRUE

# Cross-host pseudo-blank decontam (prevalence; others-as-blanks, each host in turn)
run_crosshost_prevalence    <- TRUE
crosshost_prev_threshold    <- 0.1
# (staged-removal toggles remove_decontam_freq_stage / remove_crosshost_prev /
#  remove_likely_hopping are defined together at the STAGED REMOVAL block below.)


# --- decontam configuration (Step 2 frequency flag, acted on by Stage A) ----
concentration_column_name    <- "DNA_conc"  # sample_data column holding input DNA concentration
decontam_threshold           <- 0.1         # decontam probability cutoff for calling a contaminant


# --- Step 5: standard rare-taxa filter (per study) --------------------------
min_relative_abundance  <- 0.005   # keep if peak relab >= this (1%) in >= 1 sample
min_reads_to_be_present <- 1
min_prevalence_samples  <- 2


# --- Sample-of-concern flags (collected across sections, summarized at the end) ---
# A sample is flagged if it trips any of these thresholds at the relevant section.
# The end-of-pipeline "samples of concern" report lists each flagged sample and
# every reason it was flagged. Tune these to taste; they only affect the report,
# not any removal.
concern_kitblank_pct  <- 5     # Step 1.2: > this % of the sample removed as kit contaminant
concern_hopping_pct   <- 10    # Step 2:   > this % of the sample removed by staged removal
concern_min_depth     <- 10000 # End:      final read depth < this = low-confidence composition
# Initialize the flag store: a growing data.frame of (sample, section, reason, value).
sample_concern_flags <- data.frame(
  sample  = character(0), section = character(0),
  reason  = character(0), value   = numeric(0),
  stringsAsFactors = FALSE)

# helper: append one or more concern flags (called from each section)
flag_samples_of_concern <- function(samples, section, reason, values) {
  if (length(samples) == 0) return(invisible())
  sample_concern_flags <<- rbind(sample_concern_flags, data.frame(
    sample = samples, section = section, reason = reason, value = round(values, 3),
    stringsAsFactors = FALSE))
}

# --- VALID host-specific taxa: SANITY CHECK ONLY (held out from detection) ---
# Reduced to only the taxa that survived literature scrutiny as genuinely
# host-restricted. Everything else (Turicibacter, Muribaculaceae, NK4A136,
# Akkermansia, Roseburia, the Mycoplasma/Mesomycoplasma/Malacoplasma genus
# labels, Carnobacterium, Vagococcus, and the soft mammalian Clostridiales) was
# dropped as fish-occurring or taxonomically ambiguous at genus level.
valid_salmon_genera <- c("Photobacterium", "Aliivibrio")  # salmon/marine; absent from mammal gut
valid_mammal_genera <- c("Dubosiella")                    # murine-restricted Erysipelotrichaceae
valid_mammal_families <- character(0)
# NOTE: coverage is intentionally thin (especially for human, which has no clean
# genus marker here). That is acceptable because detection no longer depends on
# these -- they are an independent confirmation, not the mechanism.


# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

# OTU table as a samples-x-ASVs matrix, regardless of internal orientation.
get_sample_by_asv_matrix <- function(physeq) {
  m <- as(otu_table(physeq), "matrix")
  if (taxa_are_rows(physeq)) m <- t(m)
  m
}

remove_rank_prefix <- function(x) sub("^[kpcofgs]__", "", as.character(x))
as_percent  <- function(fraction) sprintf("%.3f%%", 100 * fraction)
percent_of  <- function(part, whole) if (whole > 0) sprintf("%.2f%%", 100 * part / whole) else "NA"
or_else     <- function(value, placeholder) ifelse(is.na(value) | value == "", placeholder, value)

# TRUE for any ASV whose taxonomy contains `target` at ANY rank.
taxonomy_contains <- function(taxonomy_table, target) {
  apply(taxonomy_table, 1, function(one_row) any(remove_rank_prefix(one_row) == target, na.rm = TRUE))
}

# science_summary.txt accumulator.
summary_lines <- character(0)
add_summary_line       <- function(...) summary_lines <<- c(summary_lines, sprintf(...))
add_blank_summary_line <- function(text = "") summary_lines <<- c(summary_lines, text)

# <.,.>..

# =============================================================================
# SECTION 0  Load the phyloseq object
# -----------------------------------------------------------------------------
# Loads the raw object and optionally drops any samples listed in
# samples_to_drop. By default that list is EMPTY: the control samples (kit blank,
# water) are intentionally kept here and handled together in Step 1.2 (the kit
# blank is used as the contaminant reference, then both controls are dropped).
# Use samples_to_drop only for samples you want gone before anything else runs.
# =============================================================================
cat("Loading phyloseq object:", path_rds, "\n")
physeq <- readRDS(path_rds)
if (!study_column %in% colnames(sample_data(physeq))) {
  stop("The study column '", study_column, "' is not present in sample_data.")
}
if (length(samples_to_drop) > 0) {
  missing_names <- setdiff(samples_to_drop, sample_names(physeq))
  if (length(missing_names) > 0) {
    warning("samples_to_drop not found and ignored: ", paste(missing_names, collapse = ", "))
  }
  physeq <- prune_samples(setdiff(sample_names(physeq), samples_to_drop), physeq)
}
cat("Loaded object:", nsamples(physeq), "samples and", ntaxa(physeq), "ASVs.\n")

# <.,.>.,
sample_data(physeq)[,"SPECIES"]
table(as.vector(sample_data(physeq)[,"SPECIES"]))

# =============================================================================
# SECTION 0b  DNA concentration crosswalk (FLATTENED for line-by-line inspection)
# -----------------------------------------------------------------------------
# Runs top to bottom so every intermediate object can be inspected at the prompt.
# The only guard is the stop() below: if no spreadsheet is available the section
# halts loudly rather than silently skipping. The single place to edit when names
# don't match is normalize_sample_name() (0b.1); the setdiff() block (0b.3b) shows
# exactly which keys still fail and why.
# =============================================================================
cat("\n========== Section 0b: DNA concentration crosswalk ==========\n")
spreadsheet_is_available <-
  nzchar(path_concentration_xlsx) && file.exists(path_concentration_xlsx) &&
  requireNamespace("readxl", quietly = TRUE)
if (!spreadsheet_is_available)
  stop("No spreadsheet available (path empty/missing, or 'readxl' not installed). ",
       "Set path_concentration_xlsx, or comment out Section 0b to run without concentrations.")

# --- 0b.1  Name normalization: ONE editable place, one transformation per line.
normalize_sample_name <- function(x) {
  x %>%
    as.character() %>%
    trimws() %>%                      # drop leading/trailing whitespace
    tolower() %>%                     # makes ChS / CHS identical
    sub("_s[0-9]+$", "", .) %>%       # drop the Illumina "_S<number>" suffix
    gsub("[[:space:]]+", "", .) %>%   # drop internal spaces ("SSH - 1" -> "ssh-1")
    gsub("[-_]+", "_", .) %>%         # unify "-" and "_" to a single "_"
    #   (spreadsheet "chs-mc-f23-1" vs phyloseq "chs_mc_f23_1")
    # --- human samples: meet both sides at "ts045x_<subject>" ---
    # 1) strip the plate-well tail: everything from "_p<digit>" onward. Anchored to
    #    "_p[0-9]" so it only fires on the human "_P3.." tails, NOT mouse p24l/pp24l.
    sub("_p[0-9].*$", "", .) %>%
    # 2) spreadsheet stores human subjects as bare numbers ("6037") and controls as
    #    bare tokens ("NoNum","KitBlank"); phyloseq carries "ts045x_6037"/"ts045x_nonum".
    #    Rebuild the prefix for both so they match.
    ifelse(grepl("^[0-9]+$", .) | . %in% c("nonum", "kitblank", "water"),
           paste0("ts045x_", .), .)
}

# Every biological sample matches. The kit blank and water controls have no
# spreadsheet concentration row (they show up as NA here, with a warning) and are
# dropped in Step 1.2 -- the water after being confirmed a hopping sink, the kit
# blank after being used as the contaminant reference. Their NA concentrations are
# harmless because both are removed before Step 2's decontam-frequency pass.

# --- 0b.2  Phyloseq metadata -> tibble (one row per sample, object order), keyed.
phyloseq_metadata <- sample_data(physeq) %>%
  as("data.frame") %>%
  rownames_to_column("sample_id") %>%
  as_tibble() %>%
  mutate(join_key = normalize_sample_name(sample_id))
phyloseq_metadata

print(phyloseq_metadata, n = Inf)        # INSPECT: phyloseq keys

if (any(duplicated(phyloseq_metadata$join_key))) {
  collided <- phyloseq_metadata$join_key[duplicated(phyloseq_metadata$join_key)]
  warning("Two or more phyloseq samples share a join key after normalization: ",
          paste(unique(collided), collapse = ", "),
          ". normalize_sample_name() may be too aggressive.")
}

# --- 0b.3  Spreadsheet -> tibble, keyed, one row per key (first non-NA conc).
spreadsheet_raw <- readxl::read_excel(path_concentration_xlsx, sheet = xlsx_sheet) %>% as_tibble()

print(spreadsheet_raw, n = Inf)          # INSPECT: raw spreadsheet, exactly as read

required_columns <- c(xlsx_sample_name_column, xlsx_concentration_column)
if (!all(required_columns %in% colnames(spreadsheet_raw))) {
  stop("Expected columns not found.\n  Present: ",
       paste(colnames(spreadsheet_raw), collapse = ", "),
       "\n  Set xlsx_sample_name_column / xlsx_concentration_column to match.")
}

spreadsheet_keyed <- spreadsheet_raw %>%
  transmute(
    spreadsheet_sample = .data[[xlsx_sample_name_column]],
    experiment         = if ("Experiment" %in% names(spreadsheet_raw)) .data[["Experiment"]] else NA,
    concentration      = suppressWarnings(as.numeric(.data[[xlsx_concentration_column]])),
    join_key           = normalize_sample_name(.data[[xlsx_sample_name_column]])
  ) %>%
  group_by(join_key) %>%
  summarise(
    spreadsheet_sample = first(spreadsheet_sample),
    experiment         = first(experiment),
    concentration      = concentration[which(!is.na(concentration))[1]],  # first non-NA, else NA
    n_spreadsheet_rows = n(),
    .groups = "drop"
  )
if (any(spreadsheet_keyed$n_spreadsheet_rows > 1))
  warning("Some spreadsheet keys appear in multiple rows; the first value was kept.")

print(spreadsheet_keyed, n = Inf)        # INSPECT: spreadsheet keys + raw sample names

# --- 0b.3b  DIAGNOSTIC: compare the two key sets to see what (if anything) misses.
phyloseq_keys_only    <- sort(phyloseq_metadata$join_key)
spreadsheet_keys_only <- sort(spreadsheet_keyed$join_key)

cat("\n--- keys in PHYLOSEQ but NOT in spreadsheet (these become NA) ---\n")
print(setdiff(phyloseq_keys_only, spreadsheet_keys_only))

cat("\n--- keys in SPREADSHEET but NOT in phyloseq ---\n")
print(setdiff(spreadsheet_keys_only, phyloseq_keys_only))
# ^ For any near-miss, line up the phyloseq key against its spreadsheet twin; the
#   difference is the normalization rule still needed in normalize_sample_name().

# Addition chs_mc_f23_1 was removed during dada2 processing for suspected sample failure
# Sample was full of polyGs with the primer located throughout the region where
# V4 was suspected.

# --- 0b.4  Join (phyloseq on the left so object rows are preserved), inspect.
crosswalk <- phyloseq_metadata %>%
  left_join(spreadsheet_keyed, by = "join_key") %>%
  arrange(match(sample_id, sample_names(physeq)))   # keep object order for readability

matched_count   <- sum(!is.na(crosswalk$concentration))
unmatched_table <- crosswalk %>% filter(is.na(concentration))

cat(sprintf("\nMatched %d of %d samples to a concentration.\n", matched_count, nrow(crosswalk)))
print(crosswalk %>% select(sample_id, join_key, experiment, concentration), n = Inf)
write.csv(crosswalk, file.path(path_output, "0b_concentration_crosswalk.csv"), row.names = FALSE)
cat("Wrote concentration_crosswalk.csv\n")

if (nrow(unmatched_table) > 0) {
  cat("\nUNMATCHED phyloseq samples (decontam will skip if any remain):\n  ",
      paste(unmatched_table$sample_id, collapse = "\n  "), "\n", sep = "")
  cat("Spreadsheet keys that matched no sample:",
      sum(!(spreadsheet_keyed$join_key %in% crosswalk$join_key)), "\n")
}

# --- 0b.5  Write back onto the object, aligned to sample order by NAME (not row order).
sample_data(physeq)[[concentration_column_name]] <-
  crosswalk$concentration[match(sample_names(physeq), crosswalk$sample_id)]

# Carry Experiment across too, if present -- lets you cross-check it against SPECIES
# (a disagreement is a prime suspect for a physical sample swap).
if (!all(is.na(crosswalk$experiment))) {
  sample_data(physeq)[["Experiment"]] <-
    crosswalk$experiment[match(sample_names(physeq), crosswalk$sample_id)]
}


# -----------------------------------------------------------------------------
# Stable per-ASV handles + taxonomy/sequence lookups (built on the raw object).
# -----------------------------------------------------------------------------
all_asv_ids <- taxa_names(physeq)
asv_label_by_id <- setNames(sprintf("ASV%0*d", max(4, nchar(length(all_asv_ids))),
                                    seq_along(all_asv_ids)), all_asv_ids)
reference_sequences <- tryCatch(refseq(physeq), error = function(e) NULL)
sequence_by_id <- if (!is.null(reference_sequences)) {
  setNames(as.character(reference_sequences)[all_asv_ids], all_asv_ids)
} else setNames(all_asv_ids, all_asv_ids)

raw_taxonomy_table <- as.data.frame(tax_table(physeq))
domain_column_name <- intersect(c("Kingdom", "Domain", "domain", "kingdom"),
                                colnames(raw_taxonomy_table))[1]
if (is.na(domain_column_name)) stop("No Kingdom/Domain column in tax_table.")
domain_by_id <- setNames(remove_rank_prefix(raw_taxonomy_table[[domain_column_name]]),
                         rownames(raw_taxonomy_table))
genus_by_id  <- setNames(if ("Genus"  %in% colnames(raw_taxonomy_table)) remove_rank_prefix(raw_taxonomy_table$Genus)  else NA,
                         rownames(raw_taxonomy_table))
family_by_id <- setNames(if ("Family" %in% colnames(raw_taxonomy_table)) remove_rank_prefix(raw_taxonomy_table$Family) else NA,
                         rownames(raw_taxonomy_table))

raw_asv_count  <- ntaxa(physeq)
raw_read_count <- sum(get_sample_by_asv_matrix(physeq))

# Write a list of ASV ids into the summary as "label | domain/genus | note | sequence".

#<.>..
# =============================================================================
# STEP 1  Remove non-target lineages and report them
# =============================================================================
cat("\n========== Step 1: non-target lineages ==========\n")
domain_per_asv <- domain_by_id[taxa_names(physeq)]
is_eukaryote         <- domain_per_asv %in% "Eukaryota"
is_archaeon          <- domain_per_asv %in% "Archaea"
is_domain_unassigned <- is.na(domain_per_asv) | domain_per_asv %in% c("", "NA", "Unassigned", "unassigned")
is_chloroplast       <- taxonomy_contains(raw_taxonomy_table, "Chloroplast")
is_mitochondrion     <- taxonomy_contains(raw_taxonomy_table, "Mitochondria")

removal_reason <- rep(NA_character_, ntaxa(physeq)); names(removal_reason) <- taxa_names(physeq)
removal_reason[is_archaeon]          <- "Archaea (kept)"
removal_reason[is_mitochondrion]     <- "Mitochondria"
removal_reason[is_chloroplast]       <- "Chloroplast"
removal_reason[is_eukaryote]         <- "Eukaryota"
removal_reason[is_domain_unassigned] <- "domain-unassigned"
is_flagged_nontarget <- !is.na(removal_reason)

count_matrix     <- get_sample_by_asv_matrix(physeq)
study_per_sample <- as.character(sample_data(physeq)[[study_column]]); names(study_per_sample) <- sample_names(physeq)
study_per_sample <- study_per_sample[rownames(count_matrix)]
reads_per_asv      <- colSums(count_matrix)
prevalence_per_asv <- colSums(count_matrix > 0)

if (any(is_flagged_nontarget)) {
  nontarget_report <- data.frame(
    asv = taxa_names(physeq)[is_flagged_nontarget],
    label = asv_label_by_id[taxa_names(physeq)[is_flagged_nontarget]],
    reason = removal_reason[is_flagged_nontarget], domain = domain_per_asv[is_flagged_nontarget],
    Genus = genus_by_id[taxa_names(physeq)[is_flagged_nontarget]],
    total_reads = reads_per_asv[is_flagged_nontarget], prevalence = prevalence_per_asv[is_flagged_nontarget],
    sequence = sequence_by_id[taxa_names(physeq)[is_flagged_nontarget]], stringsAsFactors = FALSE)
  nontarget_report <- nontarget_report[order(nontarget_report$reason, -nontarget_report$total_reads), ]
  write.csv(nontarget_report, file.path(path_output, "1_nontarget_report.csv"), row.names = FALSE)
  nontarget_breakdown <- nontarget_report %>% group_by(reason) %>%
    summarise(ASVs = n(), reads = sum(total_reads), .groups = "drop") %>% as.data.frame()
  cat("Non-target lineages found:\n"); print(nontarget_breakdown, row.names = FALSE)
} else {
  nontarget_breakdown <- data.frame(reason = character(), ASVs = integer(), reads = numeric())
  cat("No non-target lineages detected.\n")
}

should_remove <- rep(FALSE, ntaxa(physeq)); names(should_remove) <- taxa_names(physeq)
if (remove_chloroplast_mito_euk) should_remove <- should_remove | is_eukaryote | is_chloroplast | is_mitochondrion
if (remove_domain_unassigned)    should_remove <- should_remove | is_domain_unassigned
if (remove_archaea)              should_remove <- should_remove | is_archaeon
removed_nontarget_ids <- taxa_names(physeq)[should_remove]


physeq_target <- prune_taxa(taxa_names(physeq)[!should_remove], physeq)
emptied_samples <- sample_names(physeq_target)[sample_sums(physeq_target) == 0]
if (length(emptied_samples) > 0) physeq_target <- prune_samples(sample_sums(physeq_target) > 0, physeq_target)
asv_count_after_step1  <- ntaxa(physeq_target)
read_count_after_step1 <- sum(get_sample_by_asv_matrix(physeq_target))

sum(is_chloroplast)
sum(is_eukaryote)
sum(is_mitochondrion)
sum(is_domain_unassigned)
sum(taxa_sums(physeq))
sum(taxa_sums(physeq_target))
sum(taxa_sums(physeq_target))/sum(taxa_sums(physeq))

# per-sample depth snapshots for the Step 6a per-step reads-filtered stacked bar.
# (raw depth, and depth after organelle removal but BEFORE the kit-blank screen)
depth_per_sample_raw          <- rowSums(get_sample_by_asv_matrix(physeq))
depth_per_sample_after_step1  <- rowSums(get_sample_by_asv_matrix(physeq_target))
# Snapshot the POST-ORGANELLE count matrix (organelles removed, but kit blank,
# water, and all contaminants still present). Step 6a uses this as the "before"
# in its before/after ordinations, so those plots isolate the effect of the QC
# steps (kit-blank screen, staged removal, rare filter) rather than being swamped
# by the much larger organelle removal. physeq_target is mutated by Step 1.2, so
# we must capture this here, before that happens.
counts_after_organelle <- get_sample_by_asv_matrix(physeq_target)   # samples x ASVs
cat(sprintf("Removed %d non-target ASVs. Remaining: %d samples, %d ASVs.\n",
            length(removed_nontarget_ids), nsamples(physeq_target), ntaxa(physeq_target)))
# =============================================================================
# STEP 1.2  Control audit + ecological removal
# -----------------------------------------------------------------------------
# NO blank-based removal is performed. The only extraction blank belongs to the
# HUMAN batch, which was extracted in a different laboratory from a separate kit
# purchase than the salmon and mouse batches; reagent contamination profiles are
# lot- and laboratory-specific, so that blank is not evidence about salmon or
# mouse reagents. It is inspected and written to disk as an audit only.
#
# The blank also sits on the same flow cell as every library and therefore
# receives index-hopped reads. Expressing each blank ASV's reads as ppm of that
# ASV's reads in real samples separates the two sources.
#
# The salmon PCR no-template control yielded no reads. Extraction-level reagent
# contamination is UNCONTROLLED for the salmon and mouse batches; this is stated
# as a limitation rather than corrected by cross-batch inference.
#
# Thermus is removed from all hosts on ecological grounds alone: every validly
# described Thermus species is a thermophile (growth minima ~35-45 C, optima
# ~65-70 C), so the genus cannot inhabit a cold-water salmonid or murine gut.
# Commercial polymerase preparations are a documented source of bacterial 16S
# and a plausible route, though studies sequencing Taq contaminants have not
# consistently identified them as T. aquaticus -- so the ecological argument,
# not the Taq attribution, is what justifies removal.
# Deinococcus is NOT removed: despite sharing the Deinococcus-Thermus phylum the
# genus is predominantly mesophilic (D. radiodurans optimum ~30 C). No other
# Salter et al. 2014 contaminant genera are removed by name -- they are mesophiles
# that occur genuinely in aquatic and gut environments.
#
# Outputs: 1.2_control_kitblank_asvs.csv, 1.2_control_water_asvs.csv,
#          1.2_control_ppm_diagnostic.csv, 1.2_ecological_removal.csv,
#          1.2_ecological_removal_per_sample.csv, 1.2_plot_ecological_*.png
# =============================================================================

# -----------------------------------------------------------------------------
# CONTROL INSPECTION (read-only). Runs on the POST-ORGANELLE object, before the
# controls are dropped, so it uses the same bacterial denominator as downstream
# steps. Changes nothing.
#   reads_in_ctrl = reads in that control sample
#   reads_in_real = reads for that same ASV summed across all real samples
#   ppm           = 1e6 * reads_in_ctrl / reads_in_real. Under index hopping this
#                   ratio is a constant set by the run and independent of the
#                   ASV's abundance; a reagent contaminant has no such coupling.
# -----------------------------------------------------------------------------
cat("\n========== Step 1.2a: control inspection (audit only) ==========\n")
ci_mat   <- get_sample_by_asv_matrix(physeq_target)          # samples x ASVs
ci_kb    <- grep(kitblank_sample_pattern, rownames(ci_mat), ignore.case = TRUE, value = TRUE)
ci_water <- grep(water_sample_pattern,    rownames(ci_mat), ignore.case = TRUE, value = TRUE)
ci_controls <- c(ci_kb, ci_water)
ci_real     <- setdiff(rownames(ci_mat), ci_controls)        # real (biological) samples
ci_realrd   <- colSums(ci_mat[ci_real, , drop = FALSE])

print_control <- function(samp, title, outfile) {
  if (length(samp) == 0) {
    cat(sprintf("\n== %s: not found in physeq_target ==\n", title)); return(invisible(NULL)) }
  reads <- ci_mat[samp, ]
  ids   <- names(reads)[reads > 0]
  if (length(ids) == 0) {
    cat(sprintf("\n== %s (%s): no ASVs with reads ==\n", title, samp)); return(invisible(NULL)) }
  
  # rank of this ASV within its genus, by reads in real samples (hopping delivers
  # preferentially from the most abundant sequence, so rank 1 is a hopping cue)
  rank_in_genus <- vapply(ids, function(j) {
    g <- genus_by_id[j]
    if (is.na(g) || g == "") return(NA_integer_)
    same <- intersect(names(genus_by_id)[genus_by_id %in% g], colnames(ci_mat))
    as.integer(match(j, names(sort(ci_realrd[same], decreasing = TRUE))))
  }, integer(1))
  
  df <- data.frame(
    control       = samp,
    label         = asv_label_by_id[ids],
    genus         = ifelse(is.na(genus_by_id[ids]), "unclassified", genus_by_id[ids]),
    reads_in_ctrl = as.integer(reads[ids]),
    reads_in_real = as.integer(ci_realrd[ids]),
    ppm           = round(1e6 * reads[ids] / pmax(ci_realrd[ids], 1), 1),
    rank_in_genus = rank_in_genus,
    row.names     = NULL)
  df <- df[order(df$ppm), ]
  cat(sprintf("\n== %s: %s (%d ASVs, %d reads) ==\n", title, samp, length(ids), sum(reads)))
  print(df[, c("label", "genus", "reads_in_ctrl", "reads_in_real", "ppm", "rank_in_genus")],
        row.names = FALSE)
  write.csv(df, file.path(path_output, outfile), row.names = FALSE)
  cat(sprintf("  wrote %s\n", outfile))
  invisible(df)
}

ppm_kb    <- print_control(ci_kb,    "KIT BLANK (human batch)", "1.2_control_kitblank_asvs.csv")
ppm_water <- print_control(ci_water, "WATER",                   "1.2_control_water_asvs.csv")

ppm_all <- do.call(rbind, Filter(Negate(is.null), list(ppm_kb, ppm_water)))
if (!is.null(ppm_all)) {
  write.csv(ppm_all, file.path(path_output, "1.2_control_ppm_diagnostic.csv"), row.names = FALSE)
  # ASVs seen in BOTH controls: do the two agree on the ratio?
  if (!is.null(ppm_kb) && !is.null(ppm_water)) {
    shared <- intersect(ppm_kb$label, ppm_water$label)
    if (length(shared)) {
      cat("\n  ASVs detected in BOTH controls (ppm should agree if hopping-driven):\n")
      print(merge(ppm_kb[ppm_kb$label %in% shared,   c("label","genus","ppm")],
                  ppm_water[ppm_water$label %in% shared, c("label","ppm")],
                  by = "label", suffixes = c("_kitblank", "_water")), row.names = FALSE)
    } else {
      cat("\n  No ASVs shared between the two controls.\n")
    }
  }
}

# -----------------------------------------------------------------------------
# ECOLOGICAL REMOVAL (all hosts; requires no control) + drop the controls
# -----------------------------------------------------------------------------
cat("\n========== Step 1.2b: ecological removal ==========\n")
cat("  Blank-based removal disabled: the only extraction blank is from the human\n")
cat("  batch (different laboratory, separate kit purchase). See header note.\n")

eco_ids <- taxa_names(physeq_target)[
  genus_by_id[taxa_names(physeq_target)] %in% ecological_removal_genera]

if (length(eco_ids)) {
  m_eco     <- get_sample_by_asv_matrix(physeq_target)   # controls still present here
  eco_reads <- sum(m_eco[, eco_ids, drop = FALSE])
  
  # ---- per-ASV report ----
  eco_report <- data.frame(
    label     = asv_label_by_id[eco_ids],
    genus     = genus_by_id[eco_ids],
    reads     = as.integer(colSums(m_eco[, eco_ids, drop = FALSE])),
    n_samples = as.integer(colSums(m_eco[, eco_ids, drop = FALSE] > 0)),
    row.names = NULL)
  eco_report <- eco_report[order(-eco_report$reads), ]
  write.csv(eco_report, file.path(path_output, "1.2_ecological_removal.csv"), row.names = FALSE)
  
  # ---- per-sample report (controls excluded from the table and figures) ----
  eco_per_sample <- data.frame(
    sample    = rownames(m_eco),
    host      = as.character(sample_data(physeq_target)[[study_column]])[
      match(rownames(m_eco), sample_names(physeq_target))],
    depth     = as.integer(rowSums(m_eco)),
    eco_reads = as.integer(rowSums(m_eco[, eco_ids, drop = FALSE])),
    eco_asvs  = as.integer(rowSums(m_eco[, eco_ids, drop = FALSE] > 0)),
    row.names = NULL)
  eco_per_sample$pct_of_sample <- round(100 * eco_per_sample$eco_reads /
                                          pmax(eco_per_sample$depth, 1), 4)
  eco_per_sample <- eco_per_sample[!eco_per_sample$sample %in% ci_controls, ]
  eco_per_sample <- eco_per_sample[order(-eco_per_sample$eco_reads), ]
  write.csv(eco_per_sample, file.path(path_output, "1.2_ecological_removal_per_sample.csv"),
            row.names = FALSE)
  
  # ---- FLAG samples carrying a high proportion of the removed genus ----
  # Advisory only. A reagent contaminant enters at a roughly fixed absolute
  # amount per reaction, so a high proportion is a symptom of low template.
  hi <- eco_per_sample$pct_of_sample > concern_ecological_pct
  if (any(hi)) {
    flag_samples_of_concern(
      samples = eco_per_sample$sample[hi],
      section = "Step 1.2 ecological",
      reason  = sprintf("%s > %g%% of sample",
                        paste(ecological_removal_genera, collapse = "/"), concern_ecological_pct),
      values  = eco_per_sample$pct_of_sample[hi])
    cat(sprintf("  FLAGGED %d sample(s) with > %g%% %s.\n", sum(hi),
                concern_ecological_pct, paste(ecological_removal_genera, collapse = "/")))
  }
  
  # ---- PLOTS ----
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    suppressMessages(library(ggplot2))
    lab       <- paste(ecological_removal_genera, collapse = ", ")
    host_fill <- c(Salmon = "#2e7d32", Mouse = "#c62828", Human = "#1565c0")
    
    d <- eco_per_sample
    d$sample <- factor(d$sample, levels = d$sample[order(-d$eco_reads)])
    
    # (a) absolute reads removed per sample, faceted by host
    p_eco_abs <- ggplot(d, aes(sample, eco_reads, fill = host)) +
      geom_col() +
      facet_wrap(~ host, scales = "free_x") +
      scale_fill_manual(values = host_fill, guide = "none") +
      labs(title = sprintf("Step 1.2: %s reads removed per sample", lab),
           subtitle = "Removed on ecological grounds (obligate thermophile); no control used",
           x = "Sample (ordered by reads removed)", y = "Reads removed") +
      theme_bw(base_size = 10) +
      theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
            panel.grid.major.x = element_blank())
    ggsave(file.path(path_output, "1.2_plot_ecological_reads_per_sample.png"),
           p_eco_abs, width = 10, height = 4.5, dpi = 150)
    
    # (b) as % of the sample, vs depth -- a reagent contaminant enters at a fixed
    #     absolute amount and so hits shallow samples proportionally harder
    p_eco_pct <- ggplot(d[d$eco_reads > 0, ], aes(depth, pct_of_sample, color = host)) +
      geom_point(size = 1.9, alpha = 0.85) +
      scale_x_log10() + scale_color_manual(values = host_fill, name = "Host") +
      labs(title = sprintf("Step 1.2: %s as %% of sample vs read depth", lab),
           subtitle = "Rising trend at low depth = reagent-contaminant signature",
           x = "Sample read depth (log10)", y = "% of sample reads removed") +
      theme_bw(base_size = 10)
    p_eco_pct
    ggsave(file.path(path_output, "1.2_plot_ecological_pct_vs_depth.png"),
           p_eco_pct, width = 7, height = 4.5, dpi = 150)
    
    cat(sprintf("  %s present in %d/%d samples; median %.3f%% of sample, max %.2f%%.\n",
                lab, sum(d$eco_reads > 0), nrow(d),
                median(d$pct_of_sample), max(d$pct_of_sample)))
  }
  
  # ---- APPLY the removal ----
  physeq_target <- prune_taxa(setdiff(taxa_names(physeq_target), eco_ids), physeq_target)
  cat(sprintf("  Removed %s: %d ASVs, %.0f reads (%s of post-step1). %d ASVs remain.\n",
              paste(ecological_removal_genera, collapse = ", "), length(eco_ids),
              eco_reads, percent_of(eco_reads, read_count_after_step1), ntaxa(physeq_target)))
  
} else {
  eco_ids <- character(0); eco_reads <- 0
  cat("  Ecological removal: no ASVs matched.\n")
}

# ---- drop the kit blank and water control from all downstream analyses ----
drop_controls <- ci_controls[ci_controls %in% sample_names(physeq_target)]
if (length(drop_controls)) {
  physeq_target <- prune_samples(setdiff(sample_names(physeq_target), drop_controls), physeq_target)
  physeq_target <- prune_taxa(taxa_sums(physeq_target) > 0, physeq_target)
  cat(sprintf("  Dropped %d control sample(s) (%s). Downstream: %d samples, %d ASVs.\n",
              length(drop_controls), paste(drop_controls, collapse = ", "),
              nsamples(physeq_target), ntaxa(physeq_target)))
}

# per-sample depth after Step 1.2 (Thermus removed, controls dropped)
depth_per_sample_after_step1_2 <- rowSums(get_sample_by_asv_matrix(physeq_target))
# END
# <..>,,
# =============================================================================
# STEP 2  Cross-host flagging, measured hopping rate, and staged removal
# -----------------------------------------------------------------------------
# Computes, per ASV:
#   2.1  per-host read totals, home host, home fraction, and foreign-shadow stats.
#   2.2  cross-host prevalence flag (present in >= min_hosts_for_crosshost hosts).
#   2.3  likely-hopping score: high home abundance + faint, low-variance, prevalent
#        foreign shadow -> "high-probability hopped read" flag.
#   2.3b measured index-hopping rate r_hat from host-disjoint tracers (+ bootstrap CI).
#   2.4  decontam frequency flag (DNA concentration) + optional cross-host
#        prevalence pseudo-blank decontam (others-as-blanks, each host in turn).
# The FULL flag table (2_flag_table.csv) is written before any removal. Then the
# STAGED REMOVAL block removes in three scope-appropriate stages (A whole-ASV for
# decontam contaminants; B and C foreign-occurrence-only for cross-host signals),
# producing physeq_flagged. A pre-removal snapshot is kept for the Step 6 check.
# =============================================================================
#<.>#..
cat("\n========== Step 2: cross-host flagging + staged removal ==========\n")

counts        <- get_sample_by_asv_matrix(physeq_target)         # samples x ASVs
study_vec     <- as.character(sample_data(physeq_target)[[study_column]])
names(study_vec) <- sample_names(physeq_target); study_vec <- study_vec[rownames(counts)]
host_labels   <- sort(unique(study_vec))
library_sizes <- rowSums(counts)
asv_total_reads <- colSums(counts)

# 2.1 per-host totals, home host, home fraction --------------------------------
reads_per_host <- sapply(host_labels, function(h) colSums(counts[study_vec == h, , drop = FALSE]))
if (is.null(dim(reads_per_host)))
  reads_per_host <- matrix(reads_per_host, ncol = length(host_labels),
                           dimnames = list(colnames(counts), host_labels))
home_host_index <- max.col(reads_per_host, ties.method = "first")
home_host       <- host_labels[home_host_index]; names(home_host) <- colnames(counts)
home_reads      <- reads_per_host[cbind(seq_len(nrow(reads_per_host)), home_host_index)]
names(home_reads) <- rownames(reads_per_host)
home_fraction   <- home_reads / asv_total_reads

# per-host PRESENCE (how many samples of each host the ASV is in)
prevalence_by_host <- sapply(host_labels, function(h)
  colSums(counts[study_vec == h, , drop = FALSE] > 0))
if (is.null(dim(prevalence_by_host)))
  prevalence_by_host <- matrix(prevalence_by_host, ncol = length(host_labels),
                               dimnames = list(colnames(counts), host_labels))
samples_per_host <- table(study_vec)[host_labels]
n_hosts_present  <- rowSums(prevalence_by_host > 0)

# 2.2 cross-host prevalence flag ----------------------------------------------
is_crosshost <- n_hosts_present >= min_hosts_for_crosshost
sum(is_crosshost)

# 2.3 likely-hopping score -----------------------------------------------------
# For each ASV: look at its FOREIGN-host occurrences (samples not in its home host)
# and measure the shadow's faintness and prevalence. Hopping looks like:
# home_fraction high; foreign shadow faint (low PER-SAMPLE leak ratio); foreign
# prevalence high (present in many foreign samples). Each sub-signal in [0,1]; the
# score is their average.
# KEY: faintness is the PER-SAMPLE LEAK RATIO -- (mean foreign reads per foreign
# sample) / (mean home reads per home sample) -- NOT standalone foreign relative
# abundance, and NOT the raw summed total. Hopping is faint RELATIVE TO ITS SOURCE
# per sample: a salmon ASV with high per-sample home abundance leaking ~1% leaves
# a faint trace in each foreign sample. Using standalone relab wrongly calls
# abundant cross-host taxa "faint"; using the summed total wrongly penalizes a
# small-home host that leaks into many foreign samples. The per-sample leak ratio
# is size-invariant and distinguishes a hopping shadow from a genuine cross-host
# organism regardless of how many samples each host has.
relab <- counts / library_sizes                                  # samples x ASVs, per-sample relab
clamp01 <- function(x) pmin(1, pmax(0, x))

# Per-host sample counts, used to make the leak ratio PER-SAMPLE (size-invariant).
# The summed leak ratio (total foreign reads / total home reads) scales with the
# NUMBER of foreign samples, so a small-home host (e.g. an 8-sample human pilot)
# leaking faintly into ~113 foreign samples accumulates a foreign total that trips
# the gate even though each foreign occurrence is tiny. Normalizing per-sample --
# (mean foreign reads per foreign sample) / (mean home reads per home sample) --
# removes that host-size dependence so the faintness signal is comparable across
# hosts of very different sample counts.
samples_per_host_n <- table(study_vec)
n_home_samp    <- as.integer(samples_per_host_n[home_host]); names(n_home_samp) <- colnames(counts)
n_foreign_samp <- nrow(counts) - n_home_samp

hop_score   <- rep(0, ncol(counts)); names(hop_score) <- colnames(counts)
foreign_relab_mean <- rep(NA_real_, ncol(counts)); names(foreign_relab_mean) <- colnames(counts)
foreign_relab_cv   <- rep(NA_real_, ncol(counts)); names(foreign_relab_cv)   <- colnames(counts)
foreign_prev_frac  <- rep(NA_real_, ncol(counts)); names(foreign_prev_frac)  <- colnames(counts)
leak_ratio         <- rep(NA_real_, ncol(counts)); names(leak_ratio)         <- colnames(counts)  # PER-SAMPLE (gates the score)
leak_ratio_summed  <- rep(NA_real_, ncol(counts)); names(leak_ratio_summed)  <- colnames(counts)  # TOTAL foreign/home (diagnostic only)

for (j in seq_len(ncol(counts))) {
  hh        <- home_host[j]
  foreign   <- study_vec != hh
  fr        <- relab[foreign, j]
  present   <- fr > 0
  n_foreign <- sum(foreign)
  foreign_prev_frac[j]  <- if (n_foreign > 0) mean(present) else 0
  # LEAK RATIO -- two definitions, both computed:
  #   leak_ratio        = PER-SAMPLE (size-invariant): (mean foreign reads/foreign sample)
  #                       / (mean home reads/home sample). This one GATES the score.
  #   leak_ratio_summed = TOTAL foreign reads / total home reads. Diagnostic only;
  #                       kept so we can flag where the two disagree (size-imbalanced ASVs).
  foreign_reads_j       <- sum(counts[foreign, j])
  leak_ratio_summed[j]  <- if (home_reads[j] > 0) foreign_reads_j / home_reads[j] else NA_real_
  mean_foreign_per_samp <- if (n_foreign_samp[j] > 0) foreign_reads_j / n_foreign_samp[j] else 0
  mean_home_per_samp    <- if (n_home_samp[j]    > 0) home_reads[j]    / n_home_samp[j]    else NA_real_
  leak_ratio[j]         <- if (!is.na(mean_home_per_samp) && mean_home_per_samp > 0)
    mean_foreign_per_samp / mean_home_per_samp else NA_real_
  if (any(present)) {
    fr_pos <- fr[present]
    foreign_relab_mean[j] <- mean(fr_pos)
    foreign_relab_cv[j]   <- if (mean(fr_pos) > 0) stats::sd(fr_pos) / mean(fr_pos) else 0
  } else {
    foreign_relab_mean[j] <- 0; foreign_relab_cv[j] <- 0
  }
  # sub-signals (each 1 = hopping-like). s_consist (low foreign-CV) was removed:
  # index hopping's observed shadow magnitude varies with recipient depth, so a
  # consistency term is confounded by depth and adds little discriminative value.
  s_home    <- clamp01((home_fraction[j] - hop_min_home_fraction) / (1 - hop_min_home_fraction))
  s_faint   <- clamp01(1 - leak_ratio[j] / hop_max_leak_ratio)             # smaller leak -> higher
  s_prev    <- clamp01(foreign_prev_frac[j] / hop_min_foreign_prevalence)  # more prevalent -> higher
  # HARD GATE: only a hopping candidate if it has a clear home, a foreign shadow,
  # AND the leak ratio is small (foreign reads are a small fraction of the source).
  is_candidate <- foreign_prev_frac[j] > 0 &&
    home_fraction[j] >= hop_min_home_fraction &&
    !is.na(leak_ratio[j]) && leak_ratio[j] <= hop_max_leak_ratio
  hop_score[j] <- if (is_candidate) {
    sc <- mean(c(s_home, s_faint, s_prev), na.rm = TRUE)
    if (is.nan(sc)) 0 else sc
  } else 0
}
hop_score[is.na(hop_score)] <- 0                  # no NA scores
is_likely_hopping <- hop_score >= hop_score_flag_threshold
is_likely_hopping[is.na(is_likely_hopping)] <- FALSE   # no NA flags

# DIAGNOSTIC: where do the per-sample and summed leak ratios DISAGREE about faintness?
# TRUE when the two metrics fall on opposite sides of hop_max_leak_ratio -- i.e. the
# size-imbalanced ASVs (small-home hosts leaking widely, or large-home hosts leaking
# to few samples). These are the ASVs the metric choice actually affects; review them.
# The score is GATED on the per-sample ratio only; this flag is reported, not acted on.
pass_persample <- !is.na(leak_ratio)        & leak_ratio        <= hop_max_leak_ratio
pass_summed    <- !is.na(leak_ratio_summed) & leak_ratio_summed <= hop_max_leak_ratio
leak_metric_disagree <- pass_persample != pass_summed
names(leak_metric_disagree) <- colnames(counts)
cat(sprintf("Leak-ratio metric disagreement: %d ASVs (per-sample passes/summed fails: %d; summed passes/per-sample fails: %d)\n",
            sum(leak_metric_disagree),
            sum(pass_persample & !pass_summed),
            sum(pass_summed & !pass_persample)))

cat(sprintf("Cross-host ASVs (present in >=%d hosts): %d\n", min_hosts_for_crosshost, sum(is_crosshost)))
cat(sprintf("Likely-hopping ASVs (score >= %.2f, leak<=%.1f%%): %d\n",
            hop_score_flag_threshold, 100 * hop_max_leak_ratio, sum(is_likely_hopping)))

# 2.3b  MEASURE the run's index-hopping rate from host-disjoint TRACERS, so the
# foreign-occurrence removal (Stage C) can be gated on a data-derived rate rather
# than the binary score alone. Tracers = abundant, overwhelmingly host-specific
# ASVs; a tracer read in a foreign host is, by construction, a hopped read. The
# rate r_hat = foreign tracer reads / total tracer reads; a bootstrap gives a CI.
# VALID indicator genera are EXCLUDED so the Step 6 check stays independent.
home_prevalence_fraction <- sapply(seq_len(ncol(counts)), function(j) {
  hh <- home_host[j]; sh <- study_vec == hh
  if (sum(sh) == 0) 0 else mean(counts[sh, j] > 0)
})
names(home_prevalence_fraction) <- colnames(counts)
is_valid_indicator_asv <- (genus_by_id[colnames(counts)] %in%
                             c(valid_salmon_genera, valid_mammal_genera)) |
  (family_by_id[colnames(counts)] %in% valid_mammal_families)
is_tracer <- asv_total_reads >= tracer_min_total_reads &
  home_fraction    >= tracer_min_home_fraction &
  home_prevalence_fraction >= tracer_min_home_prevalence &
  !(is_valid_indicator_asv %in% TRUE)
tracer_ids <- colnames(counts)[is_tracer]
if (length(tracer_ids) >= 5) {
  tracer_total   <- asv_total_reads[tracer_ids]
  tracer_foreign <- tracer_total - home_reads[tracer_ids]
  hopping_rate   <- sum(tracer_foreign) / sum(tracer_total)
  boot <- replicate(bootstrap_iterations, {
    d <- sample(tracer_ids, replace = TRUE)
    sum(asv_total_reads[d] - home_reads[d]) / sum(asv_total_reads[d])
  })
  hopping_rate_ci <- quantile(boot, c(0.025, 0.975), na.rm = TRUE)
  hopping_rate_used <- if (hopping_rate_source == "upper_ci") hopping_rate_ci[2]
  else if (hopping_rate_source == "point") hopping_rate
  else hopping_rate_fixed
  hopping_rate_used <- hopping_rate_used * hopping_rate_safety
  cat(sprintf("Measured hopping rate r_hat = %.3f%% (95%% CI %.3f-%.3f%%) from %d tracers; gate t = %.3f%%\n",
              100 * hopping_rate, 100 * hopping_rate_ci[1], 100 * hopping_rate_ci[2],
              length(tracer_ids), 100 * hopping_rate_used))
} else {
  hopping_rate <- NA_real_; hopping_rate_ci <- c(NA, NA)
  hopping_rate_used <- hopping_rate_fixed * hopping_rate_safety
  cat(sprintf("Too few tracers (%d) for a measured rate; Stage C gate falls back to t = %.3f%%\n",
              length(tracer_ids), 100 * hopping_rate_used))
}

# 2.4a decontam FREQUENCY flag (DNA concentration) ----------------------------
is_decontam_freq <- rep(FALSE, ncol(counts)); names(is_decontam_freq) <- colnames(counts)
decontam_freq_p  <- rep(NA_real_, ncol(counts)); names(decontam_freq_p) <- colnames(counts)
conc_vec <- if (concentration_column_name %in% colnames(sample_data(physeq_target)))
  as.numeric(sample_data(physeq_target)[[concentration_column_name]]) else NULL
if (requireNamespace("decontam", quietly = TRUE) && !is.null(conc_vec) &&
    !any(is.na(conc_vec) | conc_vec <= 0)) {
  dc <- decontam::isContaminant(physeq_target, method = "frequency", conc = conc_vec,
                                batch = study_vec, threshold = decontam_threshold)
  is_decontam_freq[rownames(dc)] <- dc$contaminant %in% TRUE
  decontam_freq_p[rownames(dc)]  <- dc$p
  cat(sprintf("decontam frequency flagged: %d ASVs\n", sum(is_decontam_freq)))
} else {
  cat("decontam frequency skipped (need 'decontam' + positive concentrations).\n")
}

# 2.4b cross-host pseudo-blank decontam (prevalence; each host in turn) --------
is_crosshost_prev <- rep(FALSE, ncol(counts)); names(is_crosshost_prev) <- colnames(counts)
if (run_crosshost_prevalence && requireNamespace("decontam", quietly = TRUE)) {
  for (focal in host_labels) {
    neg <- study_vec != focal
    if (sum(!neg) < 4) next
    pc <- decontam::isContaminant(physeq_target, method = "prevalence",
                                  neg = neg, threshold = crosshost_prev_threshold)
    hit <- pc$contaminant %in% TRUE
    # only count it for ASVs actually present in the focal host
    present_focal <- prevalence_by_host[, focal] > 0
    is_crosshost_prev[rownames(pc)[hit & present_focal[rownames(pc)]]] <- TRUE
  }
  cat(sprintf("cross-host prevalence flagged (others-as-blanks): %d ASVs\n", sum(is_crosshost_prev)))
}

# --- assemble the master FLAG TABLE ------------------------------------------
flag_table <- data.frame(
  asv               = colnames(counts),
  label             = asv_label_by_id[colnames(counts)],
  genus             = genus_by_id[colnames(counts)],
  home_host         = home_host,
  total_reads       = round(asv_total_reads),
  home_fraction     = round(home_fraction, 4),
  n_hosts_present   = n_hosts_present,
  foreign_relab_mean = round(foreign_relab_mean, 5),
  foreign_relab_cv  = round(foreign_relab_cv, 3),
  foreign_prev_frac = round(foreign_prev_frac, 3),
  leak_ratio_persample = round(leak_ratio, 5),
  leak_ratio_summed    = round(leak_ratio_summed, 5),
  leak_metric_disagree = leak_metric_disagree,
  hop_score         = round(hop_score, 3),
  flag_crosshost        = is_crosshost,
  flag_likely_hopping   = is_likely_hopping,
  flag_decontam_freq    = is_decontam_freq,
  flag_crosshost_prev   = is_crosshost_prev,
  stringsAsFactors = FALSE)
flag_table <- flag_table[order(-flag_table$hop_score, -flag_table$total_reads), ]
write.csv(flag_table, file.path(path_output, "2_flag_table.csv"), row.names = FALSE)
cat("Wrote 2_flag_table.csv (all ASVs, all flags -- written before any removal).\n")

# carry the full table forward, optionally REMOVING cross-host-flagged foreign cells
# =============================================================================
# STAGED REMOVAL (sequential; each stage quantified). Scopes match the biology:
#   Stage A  decontam_freq   -> remove the WHOLE ASV everywhere (a reagent
#            contaminant is contamination in every host, including its apparent home).
#   Stage B  crosshost_prev  -> remove only FOREIGN-host occurrences (keep home).
#   Stage C  likely_hopping  -> remove only FOREIGN-host occurrences (the shadow).
# Toggle each with remove_*; all default TRUE here per the staged plan.
# =============================================================================
#<.>#..
remove_decontam_freq_stage <- TRUE   # Stage A: whole-ASV removal
remove_crosshost_prev      <- TRUE   # Stage B: foreign-only
remove_likely_hopping      <- TRUE   # Stage C: foreign-only

foreign_mask <- outer(study_vec, home_host, FUN = function(a, b) a != b)  # samples x ASVs
dimnames(foreign_mask) <- list(rownames(counts), colnames(counts))
col_in <- function(ids) matrix(colnames(counts) %in% ids, nrow(counts), ncol(counts), byrow = TRUE)


counts_cleaned <- counts
removal_log <- list()
log_stage <- function(name, mask, scope) {
  # reads removed by this stage (sum of the cells the mask zeroes), how many ASVs
  # are touched, and the per-host breakdown -- recorded before we zero the cells.
  reads <- sum(counts_cleaned[mask])
  asvs_touched <- length(unique(colnames(counts)[which(mask, arr.ind = TRUE)[, 2]]))
  per_host <- sapply(host_labels, function(h)
    sum(counts_cleaned[study_vec == h, ][mask[study_vec == h, , drop = FALSE]]))
  counts_cleaned[mask] <<- 0                       # apply the removal in place
  removal_log[[name]] <<- data.frame(stage = name, scope = scope,
                                     asvs_touched = asvs_touched, reads_removed = reads,
                                     pct_of_step1 = 100 * reads / read_count_after_step1,
                                     t(setNames(per_host, paste0("reads_", host_labels))), row.names = NULL)
  cat(sprintf("Stage %-14s (%s): zeroed %.0f reads (%s of post-step1), touched %d ASVs.\n",
              name, scope, reads, percent_of(reads, read_count_after_step1), asvs_touched))
  for (h in host_labels) cat(sprintf("    %-8s: %s of host reads\n", h, percent_of(per_host[h], sum(counts[study_vec == h, ]))))
}

# Stage A: decontam_freq -> whole ASV (all hosts)
if (remove_decontam_freq_stage && any(is_decontam_freq)) {
  maskA <- col_in(colnames(counts)[is_decontam_freq]) & (counts_cleaned > 0)
  log_stage("decontam_freq", maskA, "whole-ASV")
}
# Stage B: crosshost_prev -> foreign-host occurrences only
if (remove_crosshost_prev && any(is_crosshost_prev)) {
  maskB <- foreign_mask & col_in(colnames(counts)[is_crosshost_prev]) & (counts_cleaned > 0)
  log_stage("crosshost_prev", maskB, "foreign-only")
}
# Stage C: likely_hopping -> foreign-host occurrences, GATED on the measured rate.
# A foreign cell is removed only if (a) its ASV is likely-hopping AND (b) its value
# is <= hopping_rate_used * (that ASV's max abundance) -- i.e. quantitatively
# consistent with the measured hop rate. Foreign occurrences ABOVE the gate are
# kept (genuine residency or a swap, not faint hopping). Set
# gate_stageC_on_measured_rate <- FALSE to remove all foreign cells of hopping ASVs.
if (remove_likely_hopping && any(is_likely_hopping)) {
  asv_max_ab <- apply(counts, 2, max)
  hop_col    <- col_in(colnames(counts)[is_likely_hopping])
  maskC <- foreign_mask & hop_col & (counts_cleaned > 0)
  if (gate_stageC_on_measured_rate && !is.na(hopping_rate_used)) {
    gate_ceiling <- matrix(hopping_rate_used * asv_max_ab, nrow(counts), ncol(counts), byrow = TRUE)
    maskC <- maskC & (counts <= gate_ceiling)        # only cells at/below the measured-rate ceiling
    kept_above <- sum(foreign_mask & hop_col & (counts_cleaned > 0) & (counts > gate_ceiling))
    cat(sprintf("Stage C gate: kept %d foreign occurrences ABOVE %.3f%% x ASV-max (too big for hopping).\n",
                kept_above, 100 * hopping_rate_used))
  }
  log_stage("likely_hopping", maskC, "foreign+rate-gated")
}

removal_summary <- if (length(removal_log) > 0) do.call(rbind, removal_log) else
  data.frame(stage = character(0))
if (nrow(removal_summary) > 0) {
  write.csv(removal_summary, file.path(path_output, "2_staged_removal.csv"), row.names = FALSE)
  total_removed <- read_count_after_step1 - sum(counts_cleaned)
  cat(sprintf("TOTAL staged removal: %.0f reads (%s of post-step1).\n",
              total_removed, percent_of(total_removed, read_count_after_step1)))
}

#<.>#..

# rebuild the object in place so taxonomy / sample_data / ids survive
physeq_flagged <- prune_samples(rownames(counts), physeq_target)
otu_table(physeq_flagged) <- otu_table(t(counts_cleaned), taxa_are_rows = TRUE)
physeq_flagged <- prune_taxa(taxa_sums(physeq_flagged) > 0, physeq_flagged)
saveRDS(physeq_flagged, file.path(path_output, "2_ps_flagged.rds"))

# visualize per-stage read removal by host (stacked bars)
if (nrow(removal_summary) > 0) {
  host_read_cols <- paste0("reads_", host_labels)
  stage_host <- as.matrix(removal_summary[, host_read_cols, drop = FALSE])
  rownames(stage_host) <- removal_summary$stage
  png(file.path(path_output, "2_staged_removal_by_host.png"), width = 800, height = 550, res = 120)
  par(mar = c(6, 4.5, 3, 7))
  barplot(t(stage_host), beside = TRUE, las = 2,
          col = c("#2e7d32", "#c62828", "#1565c0")[seq_along(host_labels)],
          ylab = "Reads removed", main = "Reads removed per stage, by host")
  legend("topright", inset = c(-0.18, 0), xpd = TRUE, bty = "n",
         fill = c("#2e7d32", "#c62828", "#1565c0")[seq_along(host_labels)], legend = host_labels)
  dev.off()
  cat("Wrote 2_staged_removal.csv and 2_staged_removal_by_host.png\n")
}
#<.>#..

# ensure all three stage masks exist (a stage may have been off or had 0 flags)
empty_mask <- matrix(FALSE, nrow(counts), ncol(counts), dimnames = dimnames(counts))
if (!exists("maskA")) maskA <- empty_mask
if (!exists("maskB")) maskB <- empty_mask
if (!exists("maskC")) maskC <- empty_mask
#<.>#..

# =============================================================================
# STEP 2.5  Per-sample removal by stage, and flags for samples that lost > 10% of
#           reads to staged removal (SI Text S7). Uses the stage masks (maskA/B/C).
# =============================================================================
cat("\n========== Step 2.5: staged-removal diagnostics ==========\n")
suppressMessages({ library(ggplot2); library(tidyr) })
stage_names  <- c("A_decontam_freq", "B_crosshost_prev", "C_likely_hopping")
stage_masks  <- list(A_decontam_freq = maskA, B_crosshost_prev = maskB, C_likely_hopping = maskC)
depth_before <- rowSums(counts)

# per-sample reads & ASVs removed, by stage
reads_removed_mat <- sapply(stage_masks, function(mk) rowSums(counts * mk))
asvs_removed_mat  <- sapply(stage_masks, function(mk) rowSums(mk & (counts > 0)))
rownames(reads_removed_mat) <- rownames(counts); rownames(asvs_removed_mat) <- rownames(counts)

per_sample_removal <- data.frame(
  sample = rownames(counts), host = study_vec[rownames(counts)], depth = depth_before,
  reads_removed_mat, asvs_removed_mat, check.names = FALSE)
colnames(per_sample_removal)[4:6] <- paste0("reads_", stage_names)
colnames(per_sample_removal)[7:9] <- paste0("asvs_",  stage_names)
write.csv(per_sample_removal, file.path(path_output, "2_per_sample_removal_by_stage.csv"), row.names = FALSE)

# FLAG samples where staged removal (A+B+C combined) took a large fraction of reads.
# NOTE: depth_before here is the depth ENTERING Step 2 (i.e. after Step 1 organelle
# removal and Step 1.2 kit-blank removal), so this % and the Step 1.2 % use different
# denominators and are not directly additive -- each is "fraction removed at that stage".
total_reads_removed_per_sample <- rowSums(reads_removed_mat)
pct_removed_per_sample <- 100 * total_reads_removed_per_sample / pmax(depth_before, 1)
high_removal_samples <- names(pct_removed_per_sample)[pct_removed_per_sample > concern_hopping_pct]
if (length(high_removal_samples) > 0) {
  flag_samples_of_concern(
    samples = high_removal_samples,
    section = "Step 2 staged removal",
    reason  = sprintf("staged removal > %g%% of sample", concern_hopping_pct),
    values  = pct_removed_per_sample[high_removal_samples])
  cat(sprintf("FLAGGED %d sample(s) with > %g%% removed by staged removal.\n",
              length(high_removal_samples), concern_hopping_pct))
}
#<.>#..
# =============================================================================
# STEP 2.6  Hopping-score threshold sensitivity sweep (SI Text S6: moving the 0.5
#           threshold between 0.4 and 0.6 changes the number of flagged ASVs little)
# =============================================================================
cat("\n========== Step 2.6: hopping-score threshold sweep ==========\n")

# --- (3) threshold sensitivity sweep -----------------------------------------
# Re-threshold the (already computed) hop_score and leak_ratio across a grid, and
# for each value report: # likely-hopping ASVs, Stage-C reads removed (rate-gated),
# and whether the foreign-VALID markers are still caught. Stable outputs across a
# reasonable range = robust to threshold choice (the reviewer-facing point).
sweep_scores <- c(0.3, 0.4, 0.5, 0.6, 0.7)
asv_max_ab_sw <- apply(counts, 2, max)
valid_ids_all <- colnames(counts)[(genus_by_id[colnames(counts)] %in%
                                     c(valid_salmon_genera, valid_mammal_genera)) |
                                    (family_by_id[colnames(counts)] %in% valid_mammal_families)]
sweep_rows <- list()
for (thr in sweep_scores) {
  flag_t <- (hop_score >= thr)
  flag_t[is.na(flag_t)] <- FALSE
  hop_col_t <- col_in(colnames(counts)[flag_t])
  gate_ceiling <- matrix(ifelse(is.na(hopping_rate_used), hopping_rate_fixed, hopping_rate_used) *
                           asv_max_ab_sw, nrow(counts), ncol(counts), byrow = TRUE)
  maskC_t <- foreign_mask & hop_col_t & (counts > 0) & (counts <= gate_ceiling)
  # which foreign-VALID occurrences would this remove?
  valid_foreign <- foreign_mask[, intersect(valid_ids_all, colnames(counts)), drop = FALSE] &
    (counts[, intersect(valid_ids_all, colnames(counts)), drop = FALSE] > 0)
  valid_caught <- sum(flag_t[intersect(valid_ids_all, colnames(counts))] %in% TRUE)
  sweep_rows[[as.character(thr)]] <- data.frame(
    hop_score_threshold = thr,
    likely_hopping_asvs = sum(flag_t),
    stageC_reads_removed = sum(counts[maskC_t]),
    stageC_pct = round(100 * sum(counts[maskC_t]) / sum(counts), 3),
    valid_markers_flagged = valid_caught,
    valid_markers_total = length(intersect(valid_ids_all, colnames(counts))))
}
threshold_sweep <- do.call(rbind, sweep_rows)
write.csv(threshold_sweep, file.path(path_output, "2_threshold_sweep.csv"), row.names = FALSE)
cat("Threshold sensitivity sweep (hop_score_flag_threshold):\n"); print(threshold_sweep, row.names = FALSE)
png(file.path(path_output, "2_threshold_sweep.png"), width = 800, height = 550, res = 120)
par(mar = c(4.5, 4.5, 3, 4.5))
plot(threshold_sweep$hop_score_threshold, threshold_sweep$stageC_pct, type = "b", pch = 19,
     col = "#7570b3", xlab = "hop_score_flag_threshold", ylab = "Stage C reads removed (%)",
     main = "Threshold sensitivity: removal vs threshold")
par(new = TRUE)
plot(threshold_sweep$hop_score_threshold, threshold_sweep$likely_hopping_asvs, type = "b",
     pch = 1, col = "#d95f02", axes = FALSE, xlab = "", ylab = "")
axis(4); mtext("Likely-hopping ASVs", side = 4, line = 3, col = "#d95f02")
legend("topright", bty = "n", pch = c(19, 1), col = c("#7570b3", "#d95f02"),
       legend = c("Stage C % removed", "# ASVs flagged"))
dev.off()
cat("Wrote 2_threshold_sweep.csv + .png (flat region = robust to threshold).\n")

# =============================================================================
# STEP 4  Split into per-study objects
# =============================================================================
cat("\n========== Step 4: split by study ==========\n")
all_study_labels <- sort(unique(as.character(sample_data(physeq_flagged)[[study_column]])))
physeq_by_study  <- list()
for (one_study in all_study_labels) {
  these <- sample_names(physeq_flagged)[sample_data(physeq_flagged)[[study_column]] == one_study]
  obj   <- prune_taxa(taxa_sums(prune_samples(these, physeq_flagged)) > 0, prune_samples(these, physeq_flagged))
  physeq_by_study[[one_study]] <- obj
  cat(sprintf("  %-10s: %d samples, %d ASVs\n", one_study, nsamples(obj), ntaxa(obj)))
}

#<.>#..

# =============================================================================
# STEP 5  Save the per-host objects. 5_ps_Salmon_prefilter.rds is the input to
#         02_phyloseq.R (which applies the manuscript's rare-taxa filter). The
#         Step 5 rare-taxa-filtered objects are used only as Procrustes targets in
#         Step 6a.
# =============================================================================
cat("\n========== Step 5: rare-taxa filter (per study) ==========\n")
filter_rare_taxa_in_one_study <- function(one_study_object) {
  counts <- get_sample_by_asv_matrix(one_study_object)
  depths <- rowSums(counts)
  if (any(depths == 0)) { counts <- counts[depths > 0, , drop = FALSE]; depths <- depths[depths > 0] }
  relative_abundance      <- counts / depths
  peak_relative_abundance <- apply(relative_abundance, 2, max)
  prevalence              <- colSums(counts >= min_reads_to_be_present)
  keep <- (peak_relative_abundance >= min_relative_abundance) & (prevalence >= min_prevalence_samples)
  decision_table <- data.frame(asv = colnames(counts), label = asv_label_by_id[colnames(counts)],
                               Genus = genus_by_id[colnames(counts)], Family = family_by_id[colnames(counts)],
                               peak_relative_abundance = round(peak_relative_abundance, 5), prevalence = prevalence,
                               decision = ifelse(keep, "keep", "remove"), stringsAsFactors = FALSE)
  list(filtered_object = prune_taxa(colnames(counts)[keep], one_study_object), decision_table = decision_table)
}
filtered_physeq_by_study <- list()
for (one_study in all_study_labels) {
  outcome <- filter_rare_taxa_in_one_study(physeq_by_study[[one_study]])
  filtered_physeq_by_study[[one_study]] <- outcome$filtered_object
  stub <- gsub("[^A-Za-z0-9]+", "_", one_study)
  # Save BOTH the pre-rare-filter and post-rare-filter per-study objects, so each
  # host has a matched before/after pair on disk:
  #   ps_<Study>_prefilter.rds = per-study, cross-host cleaned, BEFORE rare filter
  #   ps_<Study>_filtered.rds  = same object AFTER the Step 5 rare-taxa filter
  saveRDS(physeq_by_study[[one_study]],  file.path(path_output, paste0("5_ps_", stub, "_prefilter.rds")))
  saveRDS(outcome$filtered_object,       file.path(path_output, paste0("5_ps_", stub, "_filtered.rds")))
  write.csv(outcome$decision_table, file.path(path_output, paste0("5_rare_filter_", stub, ".csv")), row.names = FALSE)
  before <- ntaxa(physeq_by_study[[one_study]]); after <- ntaxa(outcome$filtered_object)
  cat(sprintf("  %-10s: %d -> %d ASVs (removed %d, %s); saved 5_ps_%s_prefilter.rds + 5_ps_%s_filtered.rds\n",
              one_study, before, after, before - after, percent_of(before - after, before), stub, stub))
}

#<.>#..
# =============================================================================
# STEP 6a  DOWNSTREAM-READINESS SANITY CHECKS  (diagnostic only -- changes nothing)
# -----------------------------------------------------------------------------
# Checks that filtering preserved community structure (SI Text S6; Figure S6).
# It does NOT modify or save any pipeline object. For each host it:
#   1. reports the ASV / sample / depth situation;
#   2. applies a LENIENT sanity-check filter (>= sanity_min_relab in >= 1 sample AND
#      present in >= sanity_min_prev samples) -- FOR THE CHECK ONLY, not saved;
#   3. plots a Bray-Curtis PCoA of BEFORE (post-organelle) vs AFTER (sanity-filtered)
#      samples (Figure S6);
#   4. runs Procrustes/PROTEST tests (Bray-Curtis, Aitchison, Jaccard) comparing the
#      raw input with the cleaned per-host objects saved in Step 5.
# "before" = POST-ORGANELLE counts restricted to this host's samples. Using post-
#   organelle (rather than raw) isolates the effect of the QC steps (kit-blank
#   screen, staged removal, rare filter) instead of being dominated by the much
#   larger organelle removal.
# "after"  = the lenient-sanity-filtered version of the final QC object.
# =============================================================================
cat("\n========== Step 6a: downstream-readiness sanity checks ==========\n")

# lenient sanity-check filter thresholds (NOT the production Step 5 filter)
sanity_min_relab      <- 0.0005   # >= 0.05% relative abundance in >= 1 sample
sanity_min_prev       <- 2        # present in >= 2 samples
sanity_min_asvs_ok    <- 30       # fewer surviving ASVs than this -> flag as thin


have_vegan   <- requireNamespace("vegan", quietly = TRUE)
have_ggplot  <- requireNamespace("ggplot2", quietly = TRUE)
if (have_ggplot) source(file.path(Sys.getenv("SALMON_REPO", "~/salmon_microbiome"), "plot_helpers.R"))  # theme_ms, save_fig
if (have_ggplot) suppressMessages(library(ggplot2))

# helper: lenient sanity filter on a samples x ASVs matrix (returns kept ASV ids)
sanity_filter_keep <- function(cm) {
  if (nrow(cm) == 0 || ncol(cm) == 0) return(character(0))
  depths <- rowSums(cm)
  relab  <- cm / pmax(depths, 1)
  peak   <- apply(relab, 2, max)             # max relative abundance across samples
  prev   <- colSums(cm > 0)                  # number of samples present
  colnames(cm)[peak >= sanity_min_relab & prev >= sanity_min_prev]
}

# helper: CLR transform (pseudocount 1) of a samples x ASVs matrix
clr_transform <- function(cm, pseudocount = 1) {
  x <- cm + pseudocount
  log(x) - rowMeans(log(x))
}

# raw study assignment (from the untouched input object)
# raw study assignment (from the untouched input object) -- used to assign each
# sample (including controls) to a host for the before/after ordinations.
raw_study_vec <- as.character(sample_data(physeq)[[study_column]])
names(raw_study_vec) <- sample_names(physeq)

sanity_summary_rows <- list()
protest_rows <- list()   # accumulates Procrustes/PROTEST results across hosts

for (one_study in all_study_labels) {
  cat(sprintf("\n--- %s ---\n", one_study))
  final_obj <- filtered_physeq_by_study[[one_study]]
  if (ntaxa(final_obj) == 0 || nsamples(final_obj) == 0) {
    cat("  Empty final object; skipping sanity checks for this host.\n")
    next
  }
  
  final_cm     <- get_sample_by_asv_matrix(final_obj)   # final QC samples x ASVs
  final_depth  <- rowSums(final_cm)
  min_depth    <- min(final_depth)
  
  # ---- (1) ASV / sample / depth situation + thin-dataset flag ----
  n_asv_final  <- ncol(final_cm)
  cat(sprintf("  Final QC: %d samples, %d ASVs, depth min=%d median=%d max=%d\n",
              nrow(final_cm), n_asv_final, round(min_depth),
              round(median(final_depth)), round(max(final_depth))))
  
  # ---- (3) lenient sanity-check filter (for reporting only) ----
  keep_ids     <- sanity_filter_keep(final_cm)
  sanity_cm    <- final_cm[, keep_ids, drop = FALSE]
  n_asv_sanity <- length(keep_ids)
  sanity_depth <- rowSums(sanity_cm)
  cat(sprintf("  After lenient sanity filter (>= %.3f%% in >=1 sample AND >=%d samples): %d ASVs remain.\n",
              100 * sanity_min_relab, sanity_min_prev, n_asv_sanity))
  cat(sprintf("  Per-sample reads AFTER sanity filter: min=%d median=%d max=%d\n",
              round(min(sanity_depth)), round(median(sanity_depth)), round(max(sanity_depth))))
  if (n_asv_sanity < sanity_min_asvs_ok) {
    cat(sprintf("  !! THIN: only %d ASVs survive the lenient filter (< %d). Downstream power may be limited.\n",
                n_asv_sanity, sanity_min_asvs_ok))
  }
  
  sanity_summary_rows[[one_study]] <- data.frame(
    study = one_study, n_samples = nrow(final_cm),
    n_asv_final = n_asv_final, n_asv_sanity = n_asv_sanity,
    min_depth = round(min_depth), median_depth = round(median(final_depth)),
    thin = n_asv_sanity < sanity_min_asvs_ok, stringsAsFactors = FALSE)
  
  # write per-sample reads after the sanity filter
  write.csv(data.frame(sample = names(sanity_depth), reads_after_sanity = sanity_depth),
            file.path(path_output, sprintf("6a_%s_sanity_per_sample_reads.csv", one_study)),
            row.names = FALSE)
  
  stub <- gsub("[^A-Za-z0-9]+", "_", one_study)
  
  
  
  # ---- before/after Bray-Curtis ordination (SI Figure S6) and Procrustes tests
  # (SI Text S6: Bray-Curtis, Aitchison and Jaccard) ----
  # AFTER = the lenient-sanity-filtered final object.
  if (have_vegan && have_ggplot && n_asv_sanity >= 2) {
    # BEFORE = post-organelle counts for this host's samples (organelles removed,
    # but kit blank / water / contaminants still present). This isolates the effect
    # of the QC steps rather than the organelle removal. Controls are assigned to a
    # host via the raw SPECIES column, so whichever host-set a control belongs to,
    # it appears in that host's "before".
    before_samples_here <- intersect(names(raw_study_vec)[raw_study_vec == one_study],
                                     rownames(counts_after_organelle))
    raw_cm_here <- counts_after_organelle[before_samples_here, , drop = FALSE]
    raw_cm_here <- raw_cm_here[, colSums(raw_cm_here) > 0, drop = FALSE]
    
    ordinate_pair <- function(before_cm, after_cm, metric) {
      # union of ASV columns, zero-filled, so both sets live in the same space
      au <- union(colnames(before_cm), colnames(after_cm))
      bz <- matrix(0, nrow(before_cm), length(au), dimnames = list(rownames(before_cm), au))
      az <- matrix(0, nrow(after_cm),  length(au), dimnames = list(rownames(after_cm),  au))
      bz[, colnames(before_cm)] <- before_cm
      az[, colnames(after_cm)]  <- after_cm
      rownames(bz) <- paste0(rownames(before_cm), "__before")
      rownames(az) <- paste0(rownames(after_cm),  "__after")
      if (metric == "Jaccard") {
        d <- vegan::vegdist(rbind(bz, az), method = "jaccard", binary = TRUE)
      } else if (metric == "Bray-Curtis") {
        d <- vegan::vegdist(rbind(bz, az), method = "bray")     # abundance-weighted, raw counts
      } else {
        d <- dist(rbind(clr_transform(bz), clr_transform(az)))   # CLR + Euclidean = Aitchison
      }
      pc_fit <- cmdscale(d, k = 2, eig = TRUE)
      pc <- pc_fit$points
      var_expl <- 100 * pc_fit$eig[1:2] / sum(pc_fit$eig[pc_fit$eig > 0])
      out <- data.frame(
        sample = c(rownames(before_cm), rownames(after_cm)),
        stage  = rep(c("before (post-organelle)", "after (filtered)"), c(nrow(before_cm), nrow(after_cm))),
        Axis1  = pc[, 1], Axis2 = pc[, 2], metric = metric, stringsAsFactors = FALSE)
      attr(out, "var_expl") <- var_expl
      out
    }
    
    # Figure S6: Bray-Curtis PCoA of salmon samples before vs after filtering
    bray_df <- ordinate_pair(raw_cm_here, sanity_cm, "Bray-Curtis")
    
    
    # Each fish is drawn twice (before = open circle, after = filled black
    # circle) joined by a line. Neutral grey/black avoids the ASE, hatchery and
    # enteritis colours used in the other figures and is colour-vision safe.
    plot_before_after <- function(df, metric, file) {
      if (is.null(df)) return(invisible())
      ve <- attr(df, "var_expl")
      write.csv(cbind(df, var_axis1 = ve[1], var_axis2 = ve[2]),
                file.path(path_output, sub("\\.png$", "_coords.csv", file)), row.names = FALSE)
      df$stage <- factor(df$stage, levels = c("before (post-organelle)", "after (filtered)"),
                         labels = c("Before filtering", "After filtering"))
      p <- ggplot(df, aes(Axis1, Axis2)) +
        geom_line(aes(group = sample), colour = "grey75", linewidth = 0.3) +
        geom_point(aes(shape = stage, fill = stage), colour = "black", size = 2, stroke = 0.4) +
        scale_shape_manual(values = c("Before filtering" = 21, "After filtering" = 21), name = NULL) +
        scale_fill_manual(values = c("Before filtering" = "white", "After filtering" = "black"), name = NULL) +
        labs(x = sprintf("PCoA 1 (%.1f%%)", ve[1]), y = sprintf("PCoA 2 (%.1f%%)", ve[2])) +
        theme_ms()
      ggsave(file.path(path_output, file), p, width = 5, height = 3.8, dpi = 300, bg = "white")
      if (one_study %in% salmon_study_labels) save_fig(p, "Figure_S6", 5, 3.8)   # SI Figure S6
    }
    plot_before_after(bray_df, "Bray-Curtis", sprintf("6a_%s_bray_before_after.png", stub))
    
    # ---- PROCRUSTES: raw vs the two on-disk per-host objects (prefilter, filtered) ----
    # Reference = raw input (physeq) restricted to this host. Targets = the objects
    # written to disk in Step 5: 5_ps_<host>_prefilter.rds (QC-cleaned, pre-rare-filter)
    # and 5_ps_<host>_filtered.rds (final). Tested under three metrics. Each test aligns
    # the two PCoA configurations on their shared samples and permutation-tests the fit.
    run_protest_on <- function(before_cm, after_cm, metric, comparison) {
      common <- intersect(rownames(before_cm), rownames(after_cm))
      if (length(common) < 4) return(NULL)                 # need enough points to test
      bcm <- before_cm[common, , drop = FALSE]
      acm <- after_cm[common, , drop = FALSE]
      # keep ASV columns with signal on each side (avoids all-zero columns in dist)
      bcm <- bcm[, colSums(bcm) > 0, drop = FALSE]
      acm <- acm[, colSums(acm) > 0, drop = FALSE]
      # distance for each side (metric-matched)
      if (metric == "Jaccard") {
        db <- vegan::vegdist(bcm, method = "jaccard", binary = TRUE)
        da <- vegan::vegdist(acm, method = "jaccard", binary = TRUE)
      } else if (metric == "Bray-Curtis") {
        db <- vegan::vegdist(bcm, method = "bray")
        da <- vegan::vegdist(acm, method = "bray")
      } else {  # Aitchison
        db <- dist(clr_transform(bcm))
        da <- dist(clr_transform(acm))
      }
      # PCoA configurations, then symmetric Procrustes with a permutation test
      cb <- cmdscale(db, k = 2)
      ca <- cmdscale(da, k = 2)
      pt <- vegan::protest(cb, ca, permutations = 999)
      pro_corr <- if (!is.null(pt$t0)) pt$t0 else sqrt(max(0, 1 - pt$ss))
      data.frame(study = one_study, comparison = comparison, metric = metric,
                 n_samples = length(common),
                 procrustes_corr = round(pro_corr, 4),       # correlation sqrt(1 - m2)
                 procrustes_ss   = round(pt$ss, 5),          # Procrustes sum of squares (m2)
                 p_value = pt$signif, stringsAsFactors = FALSE)
    }
    
    if (requireNamespace("vegan", quietly = TRUE)) {
      # RAW reference = the untouched input object, restricted to this host's samples.
      raw_host_samples <- intersect(names(raw_study_vec)[raw_study_vec == one_study],
                                    sample_names(physeq))
      raw_full_cm <- get_sample_by_asv_matrix(prune_samples(raw_host_samples, physeq))
      raw_full_cm <- raw_full_cm[, colSums(raw_full_cm) > 0, drop = FALSE]
      
      # TARGET 1 = prefilter object on disk (physeq_by_study = 5_ps_<host>_prefilter.rds)
      prefilter_cm <- if (!is.null(physeq_by_study[[one_study]]) &&
                          ntaxa(physeq_by_study[[one_study]]) > 0)
        get_sample_by_asv_matrix(physeq_by_study[[one_study]]) else NULL
      # TARGET 2 = filtered object on disk (filtered_physeq_by_study = 5_ps_<host>_filtered.rds)
      filtered_cm <- if (!is.null(filtered_physeq_by_study[[one_study]]) &&
                         ntaxa(filtered_physeq_by_study[[one_study]]) > 0)
        get_sample_by_asv_matrix(filtered_physeq_by_study[[one_study]]) else NULL
      
      # run all metric x comparison combinations
      for (metric in c("Aitchison", "Jaccard", "Bray-Curtis")) {
        combos <- list(
          list(target = prefilter_cm, label = "raw_vs_prefilter"),
          list(target = filtered_cm,  label = "raw_vs_filtered"))
        for (cc in combos) {
          if (is.null(cc$target)) next
          pr <- tryCatch(run_protest_on(raw_full_cm, cc$target, metric, cc$label),
                         error = function(e) NULL)
          if (is.null(pr)) next
          protest_rows[[length(protest_rows) + 1]] <- pr
          verdict <- if (pr$p_value <= 0.05 && pr$procrustes_corr >= 0.8)
            "structure PRESERVED (strong, significant alignment)"
          else if (pr$p_value <= 0.05)
            "significant alignment but moderate correlation (some change)"
          else "NOT significantly aligned (structure altered)"
          cat(sprintf("  Procrustes (%s, %-16s, %s): corr=%.3f, p=%.3f, n=%d -> %s\n",
                      one_study, pr$comparison, pr$metric,
                      pr$procrustes_corr, pr$p_value, pr$n_samples, verdict))
        }
      }
    }
    cat(sprintf("  Wrote Bray-Curtis before/after ordination (Figure S6) and Procrustes tests for %s.\n",
                one_study))
  } else {
    cat(sprintf("  (Ordinations skipped for %s: need vegan+ggplot2 and >=2 surviving ASVs.)\n", one_study))
  }
  
}

# consolidated sanity summary table + science-summary section
if (length(sanity_summary_rows) > 0) {
  sanity_summary <- do.call(rbind, sanity_summary_rows)
  write.csv(sanity_summary, file.path(path_output, "6a_downstream_readiness_summary.csv"), row.names = FALSE)
  cat("\nDownstream-readiness summary:\n"); print(sanity_summary, row.names = FALSE)
  
  # consolidated PROCRUSTES results
  if (length(protest_rows) > 0) {
    protest_summary <- do.call(rbind, protest_rows)
    write.csv(protest_summary, file.path(path_output, "6a_procrustes_raw_vs_objects.csv"), row.names = FALSE)
    cat("\nProcrustes (raw vs on-disk prefilter/filtered objects):\n")
    print(protest_summary, row.names = FALSE)
    cat("  Hosts in table:", paste(unique(protest_summary$study), collapse = ", "), "\n")
  } else {
    cat("\nNo Procrustes rows collected (all hosts skipped).\n")
  }
  
  add_blank_summary_line("-------- STEP 6a: DOWNSTREAM-READINESS SANITY CHECKS --------")
  add_blank_summary_line("Lenient check filter (diagnostic only, not applied): >= 0.05% in >=1 sample AND >=2 samples.")
  for (i in seq_len(nrow(sanity_summary))) with(sanity_summary[i, ],
                                                add_summary_line("  %-10s: %d samples | %d final ASVs | %d survive lenient filter | min depth %d%s",
                                                                 study, n_samples, n_asv_final, n_asv_sanity, min_depth,
                                                                 ifelse(thin, "  [THIN]", "")))
  add_blank_summary_line()
}

# consolidated PROCRUSTES results: does contaminant/rare filtering preserve structure?
if (length(protest_rows) > 0) {
  protest_summary <- do.call(rbind, protest_rows)
  write.csv(protest_summary, file.path(path_output, "6a_procrustes_before_after.csv"), row.names = FALSE)
  cat("\nProcrustes (before post-organelle vs after filtering):\n")
  print(protest_summary, row.names = FALSE)
  
  add_blank_summary_line("-------- STEP 6a: PROCRUSTES TEST (structure preserved by filtering?) --------")
  add_blank_summary_line("PROTEST null = 'the before and after ordinations are unrelated'. A LOW p with")
  add_blank_summary_line("HIGH correlation means before and after are strongly aligned => filtering did")
  add_blank_summary_line("NOT distort community structure (the desired result). corr ~1 = near-identical.")
  for (i in seq_len(nrow(protest_summary))) with(protest_summary[i, ],
                                                 add_summary_line("  %-10s %-10s: corr=%.3f, p=%.3f (n=%d) -> %s",
                                                                  study, metric, procrustes_corr, p_value, n_samples,
                                                                  ifelse(p_value <= 0.05 & procrustes_corr >= 0.8, "structure preserved",
                                                                         ifelse(p_value <= 0.05, "aligned, some change", "structure altered"))))
  add_blank_summary_line()
}
#<.>#..
# =============================================================================
# SAMPLES-OF-CONCERN REPORT
# -----------------------------------------------------------------------------
# Consolidates every per-sample flag raised across the pipeline (kit-contaminant
# load in Step 1.2, staged-removal load in Step 2, low final depth at the End)
# into one report: a per-flag long table, and a per-sample wide summary listing
# how many flags each sample tripped and the reasons. Purely advisory -- nothing
# is removed here; this is a checklist for the analyst to review.
# =============================================================================
cat("\n========== Samples-of-concern report ==========\n")
if (nrow(sample_concern_flags) > 0) {
  # long form: one row per (sample, flag)
  concern_long <- sample_concern_flags[order(sample_concern_flags$sample,
                                             sample_concern_flags$section), ]
  write.csv(concern_long, file.path(path_output, "7_samples_of_concern_long.csv"), row.names = FALSE)
  
  # wide summary: one row per flagged sample, with flag count and concatenated reasons
  concern_summary_rows <- list()
  for (s in unique(concern_long$sample)) {
    rows_for_sample <- concern_long[concern_long$sample == s, ]
    concern_summary_rows[[s]] <- data.frame(
      sample     = s,
      n_flags    = nrow(rows_for_sample),
      sections   = paste(rows_for_sample$section, collapse = "; "),
      reasons    = paste(sprintf("%s (%.2f)", rows_for_sample$reason, rows_for_sample$value),
                         collapse = "; "),
      stringsAsFactors = FALSE)
  }
  concern_summary <- do.call(rbind, concern_summary_rows)
  concern_summary <- concern_summary[order(-concern_summary$n_flags, concern_summary$sample), ]
  write.csv(concern_summary, file.path(path_output, "7_samples_of_concern_summary.csv"), row.names = FALSE)
  
  cat(sprintf("%d sample(s) flagged across the pipeline (see samples_of_concern_summary.csv):\n",
              nrow(concern_summary)))
  print(concern_summary, row.names = FALSE)
  
  # add to the science summary
  add_blank_summary_line("-------- SAMPLES OF CONCERN (advisory; nothing removed here) --------")
  add_summary_line("%d sample(s) tripped one or more per-sample flags:", nrow(concern_summary))
  for (i in seq_len(nrow(concern_summary))) with(concern_summary[i, ],
                                                 add_summary_line("  %-28s : %d flag(s) | %s", sample, n_flags, reasons))
  add_blank_summary_line()
} else {
  cat("No samples flagged by any per-sample concern threshold. (Clean.)\n")
  add_blank_summary_line("-------- SAMPLES OF CONCERN --------")
  add_summary_line("None: no sample tripped a per-sample concern threshold.")
  add_blank_summary_line()
}

# closing footer (kept last so it always sits at the true end of the summary)
add_blank_summary_line("================================================================================")

writeLines(summary_lines, file.path(path_output, "science_summary.txt"))
cat("\nWrote science_summary.txt\nQuality control complete.\n")

