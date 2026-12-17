###############################################################################
# xMSannotator CLUES Multi-Database SLURM Run Script
# Uses: CLUES.xMSannotator::advanced_annotation()
# Date: 2026-12-16 (CLUES.xMSannotator 1.9.7)
# Note: Designed for SLURM array jobs with database mapfile support
#       Run via: run_CLUES_xMSannotator.sh
# Output: <output_dir>/<mode>/7-<mode>_<study>_xMSannotator/
#           <mode>-<study>_xMSannotator_README.md         (written by every task, same content)
#           <File_name_out>/<mode>-<study>_<File_name_out>_CLUES_Annotation.xlsx
#           <File_name_out>/DATA_DICTIONARY.md             (copied from the METADATA file's folder, when it has one)
#           <File_name_out>/run_info.txt                   (inputs, versions, settings, counts)
#           <File_name_out>/intermediate/Stage*.txt.gz     (advanced_annotation() Stage files)
###############################################################################

run_start <- Sys.time()

# =============================================================================
# Section 1: Load Packages
# =============================================================================

library(CLUES.xMSannotator)
library(readxl)
library(writexl)
library(dplyr)
library(data.table)


# =============================================================================
# Section 2: Configuration
# =============================================================================

# --- Debug/default configuration (used when no CLI args provided) ---
debug_config <- list(
  array_index        = 1,
  lc_column          = "C18",
  output_base_loc    = "/clues/CLU0046.1_STUDY/2-Data_Extraction/C18/",
  study_id           = "CLU0046.1",
  sample_mapfile_dir = "/clues/CLU0046.1_STUDY/1-mzML/C18/",
  batch_correction   = "Unadjusted",
  fc_threshold       = 5,
  n_cores            = 10,
  db_mapfile_path    = "/clues/.../Compound_Database_Mapfile_v3.xlsx",
  blank_names        = "Water,Blank",
  rt_esi_prediction_dir = ""          # optional: predictions/<release>/xmsannotator_<bundle>/ of the reference library
)

# --- Parse configuration from CLI args or debug_config ---
parse_config <- function(input) {
  if (is.list(input)) {
    cfg <- input
  } else {
    cfg <- list(
      array_index        = as.numeric(input[1]),
      lc_column          = input[2],
      output_base_loc    = input[3],
      study_id           = input[4],
      sample_mapfile_dir = input[5],
      batch_correction   = input[6],
      fc_threshold       = as.numeric(input[7]),
      n_cores            = as.numeric(input[8]),
      db_mapfile_path    = input[9],
      blank_names        = input[10],
      rt_esi_prediction_dir = if (length(input) >= 11) input[11] else ""   # optional (1.4.0)
    )
  }
  cfg
}

# --- Determine config source: CLI args or debug config ---
cli_args <- commandArgs(trailingOnly = TRUE)
if (length(cli_args) > 0) {
  cat("Using command-line arguments for configuration\n")
  config <- parse_config(cli_args)
} else {
  cat("No CLI arguments provided - using debug configuration\n")
  config <- parse_config(debug_config)
}

print(sessionInfo())
print(config)

# --- Read database mapfile to determine number of databases ---
db_ls <- read_xlsx(config$db_mapfile_path)
n_databases <- nrow(db_ls)

# --- Mode + DB index logic ---
# Array IDs 1..N = positive mode; Array IDs (N+1)..2N = negative mode
if (config$array_index <= n_databases) {
  charge_type <- "pos"
  ii <- config$array_index
} else {
  charge_type <- "neg"
  ii <- config$array_index - n_databases
}

# --- Study & mode settings ---
study_id <- config$study_id
lc_column <- config$lc_column
lc_mode <- paste0(lc_column, charge_type)

# --- File paths ---
# Sample mapfile: find {lc_mode}_sample_mapfile.txt in the mapfile directory
ls_mapfiles <- list.files(config$sample_mapfile_dir, pattern = ".txt", full.names = TRUE)
mapfile_path <- ls_mapfiles[grep(paste0(lc_mode, "_sample_mapfile.txt"), ls_mapfiles)]
cat(sprintf("Sample mapfile: %s\n", mapfile_path))

# Feature table: navigate batch correction directory structure
outloc_base <- paste0(config$output_base_loc, "/", lc_mode, "/")
bc_outloc <- paste0(outloc_base, "2-", lc_mode, "_", study_id, "_BatchCorrection/")
# The Unadjusted folder also holds the injection QC flags (*_Injection_QC_Flags.txt, Step 1 v1.3.2+),
# so match the feature table by name
ft_loc <- list.dirs(bc_outloc, full.names = TRUE)[grep("Unadjusted", list.dirs(bc_outloc, full.names = FALSE))] %>%
  list.files(pattern = "_Untargeted_RAW_Feature_Table_.*\\.txt$", full.names = TRUE)
if (length(ft_loc) != 1) {
  stop("Expected one *_Untargeted_RAW_Feature_Table_*.txt in the Unadjusted folder of ", bc_outloc,
       ", found ", length(ft_loc), ": ", paste(basename(ft_loc), collapse = ", "))
}
feature_table_path <- ft_loc
cat(sprintf("Feature table:  %s\n", feature_table_path))

# Feature groups from Step 1 Stage 3 (v1.7.0+). When present they define the feature set and replace
# xMSannotator's own WGCNA clustering; without them (older Step 1 output) WGCNA runs as before.
feature_groups_path <- paste0(outloc_base, "3-", lc_mode, "_", study_id, "_Feature_Grouping/",
                              lc_mode, "-", study_id, "_Feature_Groups.txt")
use_feature_groups <- file.exists(feature_groups_path)
cat(sprintf("Feature groups: %s\n", if (use_feature_groups) feature_groups_path else
  paste("none (", feature_groups_path, "not found): WGCNA clustering")))

# Blank sample names (comma-separated arg)
blank_names <- unlist(strsplit(config$blank_names, ","))

# Fold-change filter threshold
fc_threshold <- config$fc_threshold

# Number of parallel workers
n_workers <- config$n_cores

# Feature ID column name
feature_id_column <- "feature_id"

# Step 1 Stage 4 MS2 features (v1.8.5+): one row per feature with matched DDA MS2 scans. Joined to the Stage 4b rows
# (Section 8); without the file (no DDA data, older Step 1) the MS2 columns are NA.
ms2_features_path <- file.path(outloc_base, paste0("4-", lc_mode, "_", study_id, "_MS2_Extraction"),
                               paste0(lc_mode, "-", study_id, "_MS2_Features.txt"))
use_ms2 <- file.exists(ms2_features_path)
cat(sprintf("MS2 features:   %s\n", if (use_ms2) ms2_features_path else paste("none (", ms2_features_path, "not found): MS2 columns NA")))

# RT and ionization-mode predictions for the database bundle (reference-library predictions/<release>/xmsannotator_<bundle>/,
# built by 7-Data_Annotation/RT_ESI_Prediction/predict_rt_esi_bundle.R). Optional: without it the prediction columns are NA.
rt_esi_dir <- config$rt_esi_prediction_dir
use_rt_esi <- length(rt_esi_dir) == 1 && !is.na(rt_esi_dir) && nzchar(rt_esi_dir)
rt_esi_file <- NA_character_; rt_window95 <- NA_real_; rt_void <- NA_real_
if (use_rt_esi) {
  rt_esi_file <- file.path(rt_esi_dir, sprintf("xmsannotator_rt_esi_predictions_%s.csv", lc_mode))
  ms_file <- file.path(rt_esi_dir, "model_summary.csv")
  if (!file.exists(rt_esi_file) || !file.exists(ms_file)) {
    stop("rt_esi_prediction_dir is set but ", basename(rt_esi_file), " or model_summary.csv is missing in ", rt_esi_dir)
  }
  rt_ms <- read.csv(ms_file)
  if (!lc_mode %in% rt_ms$lc_mode) stop("model_summary.csv in ", rt_esi_dir, " has no row for ", lc_mode)
  rt_window95 <- rt_ms$window95_sec[rt_ms$lc_mode == lc_mode]; rt_void <- rt_ms$void_sec[rt_ms$lc_mode == lc_mode]
}
cat(sprintf("RT / ESI pred.: %s\n", if (use_rt_esi) sprintf("%s (window95 %.2f s, void %s s)", rt_esi_file, rt_window95, rt_void) else
  "none (rt_esi_prediction_dir not set): prediction columns NA"))


# =============================================================================
# Section 3: Load and Format Feature Table
# =============================================================================

# Read feature table
feature_table <- data.table::fread(feature_table_path, data.table = FALSE)

# Feature set: the Step 1 Stage 3 features (blank fold-change filter already applied there,
# YAML feature_grouping: blank_fc_threshold), or else the fold-change filter below
feature_groups <- NULL
fc_col <- grep("_fc$", colnames(feature_table), ignore.case = TRUE, value = TRUE)
if (use_feature_groups) {
  feature_groups <- data.table::fread(feature_groups_path, data.table = FALSE,
                                      colClasses = list(character = "feature_id"))
  feature_groups <- data.frame(feature_id = feature_groups$feature_id, group = feature_groups$feature_group)
  missing_ids <- setdiff(feature_groups$feature_id, feature_table$feature_id)
  if (length(missing_ids) > 0) {
    stop(length(missing_ids), " feature_id values in ", feature_groups_path, " are not in the feature table")
  }
  feature_table <- feature_table[feature_table$feature_id %in% feature_groups$feature_id, ]
  cat(sprintf("Feature set from Step 1 Stage 3: %d features in %d groups (fc_threshold argument not applied)\n",
              nrow(feature_table), length(unique(feature_groups$group))))
} else if (length(fc_col) == 1) {
  feature_table <- feature_table[feature_table[[fc_col]] >= fc_threshold, ]
  cat(sprintf("Filtered by %s >= %d: %d features retained\n", fc_col, fc_threshold, nrow(feature_table)))
} else if (length(fc_col) > 1) {
  warning("Multiple fold-change columns found: ", paste(fc_col, collapse = ", "), ". Skipping filter.")
}

# Identify sample intensity columns from mapfile
mapfile <- read.table(mapfile_path, sep = "\t", header = TRUE)
mapfile$File.Name <- gsub("-", ".", mapfile$File.Name)

# Remove blank samples (column 4 is sample type)
blank_idx <- which(mapfile[, 4] %in% blank_names)
if (length(blank_idx) > 0) {
  sample_names <- mapfile$File.Name[-blank_idx]
} else {
  sample_names <- mapfile$File.Name
}

# Intersect with feature table columns (some mapfile entries may not be present)
sample_cols <- intersect(sample_names, colnames(feature_table))
missing_samples <- setdiff(sample_names, colnames(feature_table))
if (length(missing_samples) > 0) {
  cat(sprintf("Note: %d mapfile samples not found in feature table:\n", length(missing_samples)))
  cat(paste(" ", missing_samples, collapse = "\n"), "\n")
}

# Build peak table: feature_id, mz, rt, and sample intensity columns
# Rename 'time' -> 'rt' (new API expects 'rt')
time_col <- if ("time" %in% colnames(feature_table)) "time" else "rt"
id_cols <- c("mz", time_col, sample_cols)
if (!is.null(feature_id_column) && feature_id_column %in% colnames(feature_table)) {
  id_cols <- c(feature_id_column, id_cols)
}
peak_table <- feature_table[, id_cols]
if (time_col == "time") {
  peak_table <- rename(peak_table, rt = time)
}

# Remove duplicate rows
peak_table <- unique(peak_table)

cat(sprintf("Peak table: %d features x %d samples\n", nrow(peak_table), length(sample_cols)))


# =============================================================================
# Section 4: Load Compound Database
# =============================================================================

# Read compound database from mapfile entry
db_base_dir <- dirname(config$db_mapfile_path)
compound_db_path <- file.path(db_base_dir, db_ls[[ii, "DB_name"]])
cat(sprintf("Compound DB:    %s\n", compound_db_path))
compound_table <- read_xlsx(compound_db_path)

# Ensure expected column names
expected_cols <- c("compound_id", "name", "molecular_formula", "monoisotopic_mass")
if (!all(expected_cols %in% colnames(compound_table))) {
  # Try renaming from common alternatives
  colnames(compound_table)[1:4] <- expected_cols
}

# If the database carries a `charge` column, keep only compounds observable in
# this polarity: neutrals plus permanent ions of the matching sign. Done here so
# the adduct weights built below do not cover the opposite polarity's bare ions.
# No-op for a database without a `charge` column.
compound_table <- filter_compounds_by_polarity(compound_table, charge_type)

cat(sprintf("Compound database: %d compounds (%s mode)\n",
            nrow(compound_table), charge_type))

# Load metadata file for post-processing
db_metafile_path <- file.path(db_base_dir, db_ls[[ii, "Meta_File"]])
cat(sprintf("DB metadata:    %s\n", db_metafile_path))
db_metafile <- read_xlsx(db_metafile_path)
names(db_metafile)[names(db_metafile) == "Formula_ID"] <- "compound_id"


# =============================================================================
# Section 5: Configure Adducts
# =============================================================================

# Load the package's built-in adduct table
adduct_table <- get_default_adduct_table()

# Select adducts based on ionization mode.
# "M" is deliberately absent: it is a zero mass shift, i.e. the neutral mass,
# which is not an observable species. Permanently charged compounds are handled
# separately through the bare-ion pseudo-adducts below.
#
# *** CHANGED 2026-10-22: filter_by is "M+H" / "M-H" again (NULL since 2026-08-14), ***
# *** with weight 5 on M+H / M-H (was 1) and tighter tolerances (Section 6).           ***
#
# `filter_by` names the "primary ion(s)". Setting it ACTIVATES a stricter
# confidence regime (`filter_is_active` in multilevelannotationstep4): the
# Stage 3 correlation check is centred on the primary-ion row, a compound with
# no primary-ion row skips the Stage 4 decision tree (Confidence 0, or 1 when
# its score is >= 10), and the later evidence upgrade gives at most
# Confidence 2. Compounds with the primary ion can still reach Confidence 3.
# The adduct weight multiplies the score by 10^weight of the compound's
# highest-weight adduct, so weight 5 mainly decides which compound ranks first
# on a feature.
#
# Measured on CLU0127 (C18pos, checked on C18neg from the same samples) against
# the CLUES confirmed library as compound database (2,906 compounds), with the
# Step 1 Stage 3 feature groups (5-Test_Output/34-Stage3_Grouping_Eval):
#   - filter_by alone (5 ppm): precision of confident (Confidence >= 2)
#     annotations 0.33 -> 0.51 (C18pos), 0.36 -> 0.55 (C18neg); confident
#     annotations on another confirmed compound's feature 118 -> 5, 66 -> 2.
#   - weight 5 alone: precision 0.34 / 0.35; true compound ranked first at
#     154 / 189 of 208 / 256 confirmed features (baseline 140 / 163).
#   - both with 1 ppm mass / isotope tolerance and 2.5 s: precision 0.62 / 0.55,
#     ranked first 162 / 195. Cost: correct confident annotations 194 -> 139
#     and 223 -> 168.
# Limits: one study, the two modes come from the same samples, and the
# database was the confirmed library, not the production databases.
#
# Results from the two filter_by settings are NOT comparable: re-run anything
# annotated with filter_by = NULL before comparing confidence levels. Set
# filter_by <- NULL and primary_weight <- 1 to restore the 2026-08-14 settings.
primary_weight <- 5
if (charge_type == "pos") {
  selected_adducts <- c("M+H", "M+2H", "M+NH4", "M+Na", "M+ACN+H", "2M+H", "M+H-H2O")
  filter_by <- "M+H"
} else {
  selected_adducts <- c("M-H", "M-H2O-H", "M+Na-2H", "M+Cl", "M+Hac-H", "2M-H")
  filter_by <- "M-H"
}

# Filter adduct table to selected adducts
adduct_table <- adduct_table[adduct_table$adduct %in% selected_adducts, ]

# If the compound database carries a `charge` column, advanced_annotation() adds
# one bare-ion pseudo-adduct per distinct non-zero charge ("[M]+", "[M]+2", ...)
# so those compounds are searched at monoisotopic_mass / |z|. Add the same rows
# here so the weights built below cover them; the call is a no-op otherwise.
adduct_table <- add_bare_ion_adducts(adduct_table, compound_table)

# Build adduct weights from filtered table (primary ions primary_weight, others 1)
adduct_weights <- data.frame(
  adduct = adduct_table$adduct,
  weight = ifelse(adduct_table$adduct %in% c("M+H", "M-H"), primary_weight, 1)
)

cat(sprintf("Using %d adducts for %s mode\n", nrow(adduct_table), charge_type))


# =============================================================================
# Section 6: Set Annotation Parameters
# =============================================================================

# Core matching tolerances
# *** CHANGED 2026-10-22: mass and isotope tolerance 1.5 ppm (were 5 and 7.5), ***
# *** time_tolerance 2.5 s (was 10).                                           ***
# On CLU0009 (Orbitrap) confirmed compounds sat at a median 0.33 ppm and true
# matches were exhausted by 1 ppm, so the 5f annotations used 1e-6 for both
# mass_tolerance and isotope_mass_tolerance, with time_tolerance 2.5. On
# CLU0127 (run 34, with filter_by and weight 5) precision was 0.61 / 0.60
# (C18pos) and 0.55 / 0.54 (C18neg) at 1 / 2 ppm, against 0.53 / 0.52 at 5 ppm.
# Those runs used time_tolerance 10 and isotope tolerance 7.5 ppm. With 2.5 s and
# isotope tolerance equal to mass tolerance (run 35, Step 1 Stage 3 groups),
# 1.5 ppm against 1 ppm: precision 0.607 vs 0.615 (C18pos) and 0.537 vs 0.547
# (C18neg); correct top-1 at the confirmed feature 165 vs 162 of 208 and
# 198 vs 195 of 256. Measure your own instrument's accuracy before changing these.
mass_tolerance      <- 1.5e-6   # 1.5 ppm (fractional, not integer ppm)
time_tolerance      <- 2.5      # seconds
correlation_threshold <- 0.7    # 0.5-0.9 changed CLU0127 precision by <= 0.01 (run 34, 5 ppm, filter_by NULL)

# Isotope parameters
maximum_isotopes           <- 8
mass_defect_precision      <- 0.01
isotope_mass_tolerance     <- 1.5e-6  # 1.5 ppm (was 7.5e-6); defaults to mass_tolerance when NULL
mass_defect_tolerance      <- 0.02    # Da: how far the charge-corrected spacing may
                                      # sit from a whole isotope step. A cheap prefilter;
                                      # isotope_mass_tolerance does the real work.
                                      # Values >= 0.5 disable the check entirely.
intensity_deviation_tolerance <- 0.3
identify_isotopologues_flag   <- TRUE   # use enviPat to label isotopologues (13C, 15N, etc.)

# Peak and clustering parameters (WGCNA clustering; unused when Step 1 feature groups are read)
peak_rt_width     <- 4
deep_split        <- 2
min_cluster_size  <- 10
network_type      <- "unsigned"

# Annotation quality parameters
MplusH_abundance_ratio_check  <- TRUE
multimer_abundance_check      <- FALSE
redundancy_filtering          <- FALSE  # Stage 4b is the canonical final output; set TRUE to also write Stage 5 (one row per (mz, time), destructive on multi-match evidence)
# Report every retention-time cluster a compound matches, each with its own
# confidence, instead of keeping one. Off by default in advanced_annotation();
# on CLU0009 it raised recall of authentic-standard confirmed features from
# 30 to 55 of 72. Output roughly doubles, almost all as Confidence 0, and the
# n_rt_clusters column records how many candidates each compound had.
# Untested with redundancy_filtering = TRUE.
multi_rt_clusters             <- TRUE
clustering_seed               <- 12345  # pins peak-module clustering; NULL leaves the RNG untouched
min_ions_per_chemical         <- 2
level1_primary_adducts       <- c("M+H", "M-H")  # adducts that qualify for Conf 1 as a single match

# Isomer score (Section 8, 1.5.0): weights of the RT, ionization and reference terms. Run 97 (CLU0162 C18, out-of-fold;
# truth = Level 1 standards, n 775 groups, and Level 2a MS2 matches, n 174): these fixed weights put the true isomer alone
# first 607 / 119 times vs 512 / 90 for the earlier sequential rank; fitted weights gave references 0.54 / 0.46. Both truth
# sets are well-studied compounds, so the reference weight may be too high for obscure ones (see isomer_score_noref).
isomer_score_weights <- c(rt = 1, ion = 1, ref = 0.5)

# Pathway settings
pathway_mode                <- "skip"   # "skip", "HMDB", or "custom"
pathway_data                <- NULL     # required if pathway_mode = "custom"
excluded_pathways           <- NULL     # pathway IDs to exclude from scoring
excluded_pathway_compounds  <- NULL     # compound IDs to exclude from pathway scoring

# Boosted compounds
boosted_compounds    <- NULL            # data.frame with mz (and optionally rt) to boost
boost_match_by       <- c("mz", "rt")   # match boosted compounds by mz, rt, or both
boost_mass_tolerance <- NULL            # defaults to mass_tolerance
boost_time_tolerance <- NULL            # defaults to time_tolerance


# =============================================================================
# Section 7: Run Annotation
# =============================================================================

# Output layout (1.3.0): one step folder per mode, one subfolder per database. Prefix 7- follows the
# Step 1-3 folders (4- MS2 extraction, 5- confirmed compounds, 6- MS2 matching). Before 1.3.0 each
# database had its own 7-<mode>_<study>_<DB>_CLUES_Annotation/ (1.2.2) or 4c-... folder (before 1.2.2).
db_out <- db_ls[[ii, "File_name_out"]]
step_dir <- file.path(sub("/+$", "", config$output_base_loc), lc_mode, paste0("7-", lc_mode, "_", study_id, "_xMSannotator"))
db_dir <- file.path(step_dir, db_out)
outloc <- file.path(db_dir, "intermediate")   # advanced_annotation() writes its Stage files here
dir.create(outloc, recursive = TRUE, showWarnings = FALSE)

# Check if output already exists — skip if so
output_name <- file.path(db_dir, paste0(lc_mode, "-", study_id, "_", db_out, "_CLUES_Annotation.xlsx"))
if (file.exists(output_name)) {
  cat(sprintf("Output already exists, skipping: %s\n", output_name))
  quit(save = "no", status = 0)
}

# --- Run record helpers ---
fmt_setting <- function(x) {
  if (is.null(x)) return("NULL")
  if (is.data.frame(x)) return(paste(trimws(x[[1]]), x[[2]], sep = "=", collapse = ", "))
  if (is.character(x)) return(paste(trimws(x), collapse = ", "))
  paste(format(x, scientific = FALSE, trim = TRUE), collapse = ", ")
}
runscript_path <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
runscript_md5 <- if (length(runscript_path) == 1 && file.exists(runscript_path)) unname(tools::md5sum(runscript_path)) else NA
settings <- list(
  batch_correction = config$batch_correction, blank_names = blank_names,
  feature_groups = if (use_feature_groups) "Step 1 Stage 3 groups (WGCNA not run)" else paste("none: WGCNA; fc_threshold", fc_threshold),
  selected_adducts = selected_adducts, filter_by = filter_by, primary_weight = primary_weight,
  mass_tolerance = mass_tolerance, time_tolerance = time_tolerance, correlation_threshold = correlation_threshold,
  isotope_mass_tolerance = isotope_mass_tolerance, mass_defect_tolerance = mass_defect_tolerance,
  mass_defect_precision = mass_defect_precision, intensity_deviation_tolerance = intensity_deviation_tolerance,
  maximum_isotopes = maximum_isotopes, identify_isotopologues_flag = identify_isotopologues_flag,
  peak_rt_width = peak_rt_width, deep_split = deep_split, min_cluster_size = min_cluster_size, network_type = network_type,
  MplusH_abundance_ratio_check = MplusH_abundance_ratio_check, multimer_abundance_check = multimer_abundance_check,
  redundancy_filtering = redundancy_filtering, multi_rt_clusters = multi_rt_clusters, clustering_seed = clustering_seed,
  min_ions_per_chemical = min_ions_per_chemical, level1_primary_adducts = level1_primary_adducts,
  pathway_mode = pathway_mode, boosted_compounds = if (is.null(boosted_compounds)) NULL else paste(nrow(boosted_compounds), "rows"),
  isomer_score_weights = paste(names(isomer_score_weights), isomer_score_weights, collapse = ", "),
  n_workers = n_workers)
# README settings tables (1.9.5): only the settings that act in this run (run_info.txt keeps every setting). The
# two-column value table keeps the run_info.txt values (read by label by the data delivery report); a second table
# gives unit and meaning.
wgcna_settings <- c("peak_rt_width", "deep_split", "min_cluster_size", "network_type", "clustering_seed")
readme_settings <- settings[setdiff(names(settings), c(if (use_feature_groups) wgcna_settings, "maximum_isotopes"))]
settings_lines <- sprintf("| %s | %s |", names(readme_settings), vapply(readme_settings, fmt_setting, ""))
setting_about <- list(
  batch_correction = c("-", "job argument, recorded as given; the runscript always annotates the uncorrected (Unadjusted) Step 1 table"),
  blank_names = c("-", "sample types (sample mapfile column 4) left out of the injections used for intensity correlation and `mean_int_vec`"),
  feature_groups = c("-", if (use_feature_groups) "Step 1 Stage 3 feature groups used as xMSannotator's modules (one module per group, RT cluster 1); WGCNA clustering not run"
                          else "no Step 1 feature groups: features with blank fold change >= `fc_threshold`, grouped into WGCNA modules and RT clusters"),
  selected_adducts = c("-", "adducts searched in this mode; databases with permanently charged compounds also get bare-ion adducts (run_info.txt `adduct_weights`)"),
  filter_by = c("-", "primary adduct: a compound without it gets at most Confidence 1 (0 when its score is below 10), and the later evidence upgrade at most 2"),
  primary_weight = c("-", "adduct weight of M+H / M-H (other adducts 1); the score is multiplied by 10^(highest adduct weight present)"),
  mass_tolerance = c("fraction of m/z", sprintf("m/z match window for adducts: %s ppm", format(mass_tolerance * 1e6))),
  time_tolerance = c("seconds", "largest RT spread of the features in one RT cluster of a compound; also the RT window for isotope peaks"),
  correlation_threshold = c("Pearson r", "minimum intensity correlation between a compound's hub feature and another of its features for that feature to count as evidence; also sets the minimum score"),
  isotope_mass_tolerance = c("fraction of m/z", if (is.null(isotope_mass_tolerance)) "m/z match window for isotope peaks: NULL = `mass_tolerance`"
                                                else sprintf("m/z match window for isotope peaks: %s ppm", format(isotope_mass_tolerance * 1e6))),
  mass_defect_tolerance = c("Da", "how far the charge-corrected spacing between an isotope candidate and its monoisotopic peak may sit from a whole isotope step (a prefilter before `isotope_mass_tolerance`)"),
  mass_defect_precision = c("Da", "bin width of the mass-defect label (`MD` column)"),
  intensity_deviation_tolerance = c("fraction", "an isotope peak's intensity ratio to the monoisotopic peak may differ from the theoretical abundance by this fraction of it"),
  identify_isotopologues_flag = c("TRUE / FALSE", "TRUE: isotope rows are labelled with their substitution (`isotopologue`, enviPat)"),
  MplusH_abundance_ratio_check = c("TRUE / FALSE", "TRUE: another feature counts as evidence only when it is less intense than the compound's hub feature"),
  multimer_abundance_check = c("TRUE / FALSE", "check of multimer (2M, 3M) rows against the intensity of the monomer in the Stage 4 rules; FALSE = not applied"),
  redundancy_filtering = c("TRUE / FALSE", "FALSE: the xlsx keeps every candidate of a feature (Stage 4b); TRUE: one row per m/z and RT (Stage 5)"),
  multi_rt_clusters = c("TRUE / FALSE", "TRUE: a compound can be annotated at several RTs, each its own annotation (`rt_cluster`)"),
  min_ions_per_chemical = c("rows", "in the Stage 4 decision rules, a compound with fewer rows (adducts and isotope peaks) gets no confidence from those rules"),
  level1_primary_adducts = c("-", "adducts that give Confidence 1 as a single match"),
  pathway_mode = c("-", "pathway step of xMSannotator; `skip` = not run (no pathway term in the score)"),
  boosted_compounds = c("-", "compounds the laboratory confirmed, matched by m/z (and RT) and given Confidence 4; NULL = none"),
  isomer_score_weights = c("-", "weights of the RT, ionization and references terms of `isomer_score`"),
  n_workers = c("threads", "parallel threads for the WGCNA functions of the package; a computing setting"),
  peak_rt_width = c("seconds", "kernel density bandwidth that splits WGCNA modules into RT clusters"),
  deep_split = c("0-4", "WGCNA tree-cutting depth (0 = conservative, 4 = aggressive)"),
  min_cluster_size = c("features", "minimum features per WGCNA module"),
  network_type = c("-", "WGCNA network type"),
  clustering_seed = c("-", "random seed of the WGCNA module clustering"))
settings_about_lines <- vapply(names(readme_settings), function(k) {
  a <- if (is.null(setting_about[[k]])) c("-", "-") else setting_about[[k]]
  sprintf("| %s | %s | %s |", k, a[1], a[2])
}, "")
# adduct_weights depends on the database (bare-ion pseudo-adducts [M]+ ... for charged compounds): run_info.txt only
db_settings <- list(adduct_weights = adduct_weights)

# Feature table QA columns joined to the xlsx (Section 8) and listed in the README. Names from Step 1 v1.6.0+ and from
# earlier versions; intersect() keeps those present in this table.
metadata_cols <- c("feature_id", "rtmin", "rtmax", "n_detected", "n_filled",
                   "rt_range_10_90", "mz_range_ppm", "median_snr_asari",
                   "frac_no_baseline", "median_dppm", "median_width", "median_n_scans",
                   "Water_fc", "Water_status", "Overall_detected_pct",
                   "Overall_nonzero_pct", "Study_Sample_detected_pct",
                   # before Step 1 v1.6.0
                   "peak_quality", "alignment_score", "combined_score", "quality_category",
                   "peak_shape", "passed_filter", "Overall_detect_pct", "Study_Sample_detect_pct")
# Also include any _CV columns (names vary by study, e.g., HRE.p1Std._CV, Study_Sample_CV)
cv_cols <- grep("_CV$", colnames(feature_table), value = TRUE, ignore.case = TRUE)
metadata_cols <- unique(c(metadata_cols, cv_cols))
qa_cols <- setdiff(intersect(metadata_cols, colnames(feature_table)), "feature_id")

# --- Text for readers of a data delivery (1.9.5): no lab paths, no internal notes ---
# Input locations relative to the folder that holds the <lc_mode> folders (the Step 1 output folder at the lab, the top
# folder of a data delivery package); files outside it are named by file name only.
rel_path <- function(p) {
  p <- gsub("/+", "/", p)
  b <- gsub("/+", "/", paste0(config$output_base_loc, "/"))
  if (startsWith(p, b)) substring(p, nchar(b) + 1) else basename(p)
}
not_delivered <- "not part of a data delivery"
# Step 1 writes its detection filter (missing_pct_filter) into the feature table name: ..._<n>pctDetect.txt
detect_pct <- sub("^.*_([0-9.]+)pctDetect\\.txt$", "\\1", basename(feature_table_path))
if (identical(detect_pct, basename(feature_table_path))) detect_pct <- ""
# One line per database of the bundle, from each library's README (bundle v261119); keyed by File_name_out without
# its release tag. A database not listed here is described only by its DATA_DICTIONARY.md.
db_about <- c(
  PesticideDB = "Pesticide actives, metabolites, transformation products and formulation inerts from 20 EPA CompTox lists (downloaded 2026-03); compounds classified as endogenous metabolites by chemsource (column `chemsource_level1`, see `DATA_DICTIONARY.md`) removed",
  PFASDB = "PFAS and other organofluorine compounds from 12 EPA CompTox lists",
  NormanNetworkDB = "Exposure compounds of the NORMAN Suspect List Exchange merged list (SusDat, export 2026-11-06); compounds classified as endogenous metabolites by chemsource (column `chemsource_level1`, see `DATA_DICTIONARY.md`) removed",
  HMDBEndoDB.LipidsByFormula = "Endogenous human metabolites detected or quantified in HMDB 5.0; enumerated lipid species grouped into one row per molecular formula (`HMF_<formula>`)",
  KEGGHumanDB = "KEGG compounds linked to the human metabolism pathway maps (KEGG REST API, downloaded 2026-11-09); the maps also include non-human branches",
  PlastChem = "Chemicals of PlastChem v1.01 (Zenodo 17208791; Wagner, Monclús et al.)",
  FooDB = "Food compounds of FooDB 1.0 (export 2020-04-07) with at least one cited food link",
  PharmMet = "Parent drugs and drug metabolites of PharmMet DB v1.0 (Jeon et al., Drug Metab Dispos 2025, doi:10.1016/j.dmd.2025.100183)",
  BloodExposome = "Chemicals of the Blood Exposome Database v2 (Barupal and Fiehn 2019; Zenodo 10.5281/zenodo.8146024) with BloodPaperCount >= 2",
  RefMetLipidDB = "Blood lipids keyed by molecular formula (`RMF_<formula>`): RefMet lipids reported in human-blood LC-MS studies of the Metabolomics Workbench or in the NIST SRM 1950 interlaboratory exercise (NISTIR 8185)",
  CPDatFunctionalUse = "Substances with a functional use in EPA CPDat v4.0 (Chemicals and Products Database), with their functional-use and product categories")
# 1.9.6: what each database can be used for (one sentence; bundle v261119)
db_use <- c(
  PesticideDB = "Screening for exposure to pesticides and their breakdown products",
  PFASDB = "Screening for PFAS and other fluorinated chemicals",
  NormanNetworkDB = "Broad suspect screening for environmental and industrial chemicals and their transformation products",
  HMDBEndoDB.LipidsByFormula = "Annotating endogenous human metabolites, with lipids at the level of the molecular formula",
  KEGGHumanDB = "Linking features to metabolic pathways (KEGG compound and pathway IDs)",
  PlastChem = "Screening for chemicals used in or released from plastics",
  FooDB = "Annotating diet-derived compounds and food constituents",
  PharmMet = "Screening for drugs and their human metabolites",
  BloodExposome = "Prioritizing chemicals that the literature reports in human blood",
  RefMetLipidDB = "Annotating blood lipids at the level of the molecular formula, with RefMet names",
  CPDatFunctionalUse = "Screening for chemicals of consumer and industrial products, with their reported uses")
db_tagged <- grepl("\\.v[0-9]+$", db_ls$File_name_out)
db_stem <- sub("\\.v[0-9]+$", "", db_ls$File_name_out)
db_desc <- ifelse(db_stem %in% names(db_about), db_about[db_stem], "Described in the folder's `DATA_DICTIONARY.md`")
db_use_txt <- ifelse(db_stem %in% names(db_use), db_use[db_stem], "")
db_release <- ifelse(db_tagged, sub("^.*\\.(v[0-9]+)$", "\\1", db_ls$File_name_out), "")
# RT model codes of the prediction folder's model_summary.csv (`rt_models`, joined by "+": the mean of those models)
rt_model_about <- c(
  retip_xgboost = "Retip 2.0 gradient-boosted trees (xgboost) on CDK descriptors of the SMILES",
  twostep = "the 2-step retention-order model (Kretschmer et al., Nat. Methods 2026; github.com/boecker-lab/2-step), mapped to RT on the standards")
rt_model_txt <- function(code) {
  parts <- strsplit(as.character(code), "+", fixed = TRUE)[[1]]
  d <- ifelse(parts %in% names(rt_model_about), rt_model_about[parts], paste0("`", parts, "`"))
  if (length(d) > 1) paste0("the mean of ", paste(d, collapse = " and of ")) else d
}

# --- README section "xlsx columns" (1.9.4): one row per column with its type, where it comes from, how it is made,
#     its values (blank vs 0) and what it can and cannot be used for. Run values (settings, the prediction folder's
#     model_summary.csv, injections annotated) are filled in here; the text matches the code of this runscript, the
#     package (R/) and the Step 1 / RT_ESI_Prediction READMEs.
final_stage <- if (redundancy_filtering) "Stage5_curated_results" else "Stage4b_confidence_levels"
cr <- function(col, type, from, how, values, use) paste0("| ", col, " | ", type, " | ", from, " | ", how, " | ", values, " | ", use, " |")
ppm_txt <- format(mass_tolerance * 1e6)
fb_txt <- if (length(filter_by)) paste(filter_by, collapse = ", ") else "none"
min_score <- 100 * 2 * correlation_threshold / ((time_tolerance * 0.1) + 1)^3   # get_min_chemscore() in R/chemscore_helpers.R
n_inj <- length(sample_cols)
s1_readme <- function(folder, file) sprintf("`%s-%s_%s_%s/%s-%s_%s_README.md`", substr(folder, 1, 1), lc_mode, study_id,
                                           substring(folder, 3), lc_mode, study_id, file)
bc_readme <- s1_readme("2-BatchCorrection", "BatchCorrection")
ms2_readme <- s1_readme("4-MS2_Extraction", "MS2")
grp_readme <- s1_readme("3-Feature_Grouping", "Feature_Groups")
ms_val <- function(k) NA
model_rel <- "the release named in the prediction folder's `SOURCE.txt`"
if (use_rt_esi) {
  ms_row <- rt_ms[rt_ms$lc_mode == lc_mode, , drop = FALSE]
  ms_val <- function(k) if (k %in% names(ms_row)) ms_row[[k]][1] else NA
  src_file <- file.path(rt_esi_dir, "SOURCE.txt")
  rel_line <- if (file.exists(src_file)) grep("^models:", readLines(src_file, warn = FALSE), value = TRUE)[1] else NA
  if (!is.na(rel_line)) model_rel <- sub("^reference-library ", "", sub(" *\\(.*$", "", sub("^models: *", "", rel_line)))
}
no_pred <- if (use_rt_esi) "" else "**Blank in this run (no predictions).** "
no_ms2 <- if (use_ms2) "" else "**Blank in this run (no Step 1 MS2 features file).** "
clip_txt <- sprintf("clip = max(RT, void time %s s)", if (use_rt_esi) rt_void else "of the model")
w95_txt <- if (use_rt_esi) sprintf("%.2f s", rt_window95) else "the model's window95"

# Step 1 feature table QA columns: definitions as in Step 1 (9_readme_functions.R rd_feature_dict(), v1.11.x).
# Study-dependent names (<blank label>_fc, <Sample_type>_detected_pct, <QC pool>_CV) are matched by pattern.
fc_name <- grep("_fc$", qa_cols, value = TRUE)
fc_label <- if (length(fc_name)) sub("_fc$", "", fc_name[1]) else "<label>"
qa_row <- function(k) {
  step1 <- paste0("Step 1 feature table `", k, "` (by `feature_id`)")
  q <- switch(k,
    rtmin = c("seconds", "earliest apex RT among the detected (not gap-filled) peaks grouped into this feature across the injections (with rtmax, the spread of the apex RT over the grouped injections); not a peak start", "", ""),
    rtmax = c("seconds", "latest apex RT among the detected peaks grouped into this feature across the injections; not a peak end", "", ""),
    n_detected = c("integer", "injections of the Step 1 table (all sample types, blanks included) with a detected peak, not gap-filled", "0 to the injections in the table", ""),
    n_filled = c("integer", "injections given a value by xcms gap filling (no peak detected there)", "", "Many filled values and few detected ones = a weak or sporadic feature"),
    rt_range_10_90 = c("seconds", "90th - 10th percentile of the detected peaks' apex RTs (after RT alignment)", "", "Step 1 quality filter `max_rt_range`; wide = peaks of different compounds or poor alignment"),
    mz_range_ppm = c("ppm", "(max - min) / median m/z of the detected peaks x 1e6", "", "Step 1 quality filter `max_mz_ppm`"),
    median_snr_asari = c("number", "median over the detected peaks of: peak height / mean non-zero signal outside the peak (asari-style S/N)", "", ""),
    frac_no_baseline = c("fraction 0-1", "fraction of the detected peaks whose signal at a peak boundary is > 20 % of the apex (the peak is not resolved to baseline)", "", "High = merged or truncated peaks; areas less reliable"),
    median_dppm = c("ppm", "median xcms CentWave `dppm` of the detected peaks (m/z deviation within the peak, whole ppm steps)", "blank without CentWave `verboseColumns: true`", ""),
    median_width = c("seconds", "median peak width (end - start) of the detected peaks", "", "Step 1 quality filters `min_width`, `max_width`"),
    median_n_scans = c("integer", "median number of scans with signal inside the detected peaks", "", "Few scans = poorly sampled peak"),
    Overall_detected_pct = c("%", "% of the injections of the Step 1 table with a detected (not gap-filled) peak", "0-100",
                             paste0("The Step 1 table annotated here keeps only features that pass the Step 1 detection filter (`missing_pct_filter`",
                                    if (nzchar(detect_pct)) paste0(": ", detect_pct, "%") else "", ")")),
    Overall_nonzero_pct = c("%", "% of the injections with a value > 0, gap-filled values included", "0-100", ""),
    Study_Sample_CV = c("%", "100 x SD / mean of the non-zero intensities of the injections with Sample_type `Study_Sample` (gap-filled values included)", "blank with fewer than 3 non-zero values", "**Uncorrected** intensities: the batch-corrected CVs are in the Step 1 LIMMA table. Includes biological variation"),
    NULL)
  if (is.null(q)) {
    if (k == fc_name[1] && length(fc_name)) {
      q <- c("number", paste0("blank fold change: per batch, max intensity over the sample injections / max(mean intensity over the blank injections, a floor); ",
                              "then the max over batches. Uncorrected, gap-filled values. The sample types, blank types and floor of this study are in the Step 1 README ", bc_readme),
             "blank when no batch has both blank and sample injections",
             if (use_feature_groups) "Every feature annotated here is in a Step 1 Stage 3 group, so it is above the Stage 3 blank threshold or has no blank value" else
               sprintf("This run annotated features with this value >= %s (`fc_threshold`)", fc_threshold))
    } else if (identical(k, paste0(fc_label, "_status"))) {
      q <- c("text", paste0("`Not_in_blank`: no blank injection has signal; `Above_blank`: `", fc_label, "_fc` above the Step 1 threshold (YAML `blank_foldchange`; value in ",
                            bc_readme, "); `Blank_level`: at or below it; `No_blank_injections`"), "the four values", "")
    } else if (grepl("_detected_pct$", k)) {
      q <- c("%", paste0("% of the `", sub("_detected_pct$", "", k), "` injections (a Sample_type with >= 3 injections) with a detected (not gap-filled) peak"), "0-100", "")
    } else if (grepl("_nonzero_pct$", k)) {
      q <- c("%", paste0("% of the `", sub("_nonzero_pct$", "", k), "` injections with a value > 0 (gap-filled included)"), "0-100", "")
    } else if (grepl("_CV$", k)) {
      q <- c("%", paste0("100 x SD / mean of the non-zero intensities of the injections whose Sample.ID matches `", sub("_CV$", "", k),
                         "` (a QC pool, Step 1 `qc_pool_names`, matched as a regular expression)"), "blank with fewer than 3 non-zero values",
             "**Uncorrected** intensities (batch-corrected CVs: Step 1 LIMMA table). A pool CV measures analytical precision of the feature")
    } else if (k %in% c("peak_quality", "alignment_score", "combined_score", "quality_category", "peak_shape", "passed_filter",
                        "Overall_detect_pct", "Study_Sample_detect_pct")) {
      q <- c("as in Step 1", "quality column of Step 1 before v1.6.0", "", "Described in the README of the Step 1 version that made the table")
    } else {
      q <- c("as in Step 1", "Step 1 feature table column", "", paste("Described in", bc_readme))
    }
  }
  cr(paste0("`", k, "`"), q[1], step1, q[2], if (nzchar(q[3])) q[3] else "", q[4])
}

xlsx_columns <- c(
  "## xlsx columns",
  paste0("**Rows.** One row per compound x adduct (or isotope peak) x feature: the `", final_stage, "` rows of xMSannotator,"),
  sprintf("i.e. for each annotation only the rows in its largest module and within %s s (`time_tolerance`), Confidence 0 rows included.", time_tolerance),
  "An annotation is one compound at one retention-time cluster (`compound_id`, `rt_cluster`); a feature can carry",
  "annotations of several compounds (`MatchCategory` `Multiple`), each on its own rows. Each database has its own xlsx;",
  "a feature annotated in several databases appears in each.",
  sprintf("**Features annotated:** %s. **Intensities:** the uncorrected (Unadjusted) Step 1 table (Inputs), %s injections (the sample mapfile without the blank sample types %s).",
          if (use_feature_groups) "those in a Step 1 Stage 3 feature group (features at blank level are in no group and not annotated)"
          else sprintf("those with blank fold change >= %s (`fc_threshold`)", fc_threshold),
          format(n_inj, big.mark = ","), paste(blank_names, collapse = ", ")),
  "**Blank cell** = no value (not 0). Columns in file order; positions of the METADATA columns depend on the database.",
  "**Reading in R:** `readxl::read_excel()` guesses each column's type from the first 1,000 rows; a column that is blank there",
  "(e.g. `rt_esi_no_prediction_reason`) is read as empty. Use `guess_max = 1e6` (or `col_types = \"text\"` for such columns).",
  "**Which columns change Confidence or score:** none of the columns after `n_rt_clusters`; they were added afterwards for information.", "",
  "### xMSannotator annotation (columns 1-23)", "",
  "| Column | Type | From | How it is made | Values | Use and limits |", "|---|---|---|---|---|---|",
  cr("`compound_id`", "text", "database DB file `compound_id`", "the compound row the feature's m/z matched", "one value per compound; the key format of this database is in `DATA_DICTIONARY.md`",
     "Joins the METADATA columns and the RT / ionization predictions"),
  cr("`Confidence`", "integer 0-4", "xMSannotator Stage 4 (`R/multilevelannotationstep4.R`)",
     paste0("decision rules on the rows of one annotation, then limited to the evidence present (`cap_confidence_with_evidence()`): ",
            "**3** isotope rows plus at least one monoisotopic adduct row, all in one module and within `time_tolerance`; **2** two or more distinct adducts, same module and RT; ",
            "**1** a single primary adduct (`level1_primary_adducts`: ", paste(level1_primary_adducts, collapse = ", "), ") on a monoisotopic row; ",
            "**4** only for `boosted_compounds` (this run: ", if (is.null(boosted_compounds)) "none" else "given", "). With `filter_by` (this run: ", fb_txt,
            ") a compound without that adduct gets at most 1 (0 when its score is below 10) and the later evidence upgrade at most 2"),
     "0 None, 1 Low, 2 Medium, 3 High, 4 Confirmed",
     "Uses mass, adducts, isotopes, intensity correlation and co-elution only: no RT prediction, MS2 or authentic standard. Compares candidates within this database only. Several isomers can share the same level (see `isomer_rank`)"),
  cr("`schymanski_level`", "text", "runscript", "from `Confidence`: 4 -> `1`, 3 -> `4a`, 2 -> `4b`, 1 and 0 -> `5` (section \"Schymanski level\")",
     "`1`, `4a`, `4b`, `5`", "Level 4a / 4b = molecular formula supported; the named structure is one candidate for it"),
  cr("`score`", "number >= 0", "xMSannotator Stage 3 (`get_chemscore()`, `R/chemscore_helpers.R`)",
     sprintf(paste0("per compound and RT cluster, from its monoisotopic rows within %s s of the anchor feature, best module kept: (distinct adducts) x (rows with a weighted adduct) x (highest Pearson correlation ",
                    "of the hub feature with the compound's other features, over the %s injections) x 10^(highest adduct weight present: %s for M+H / M-H, 1 for the others); ",
                    "x 1 / (0.1 x RT spread + 1) (power 10 when the spread exceeds %s s); 0 when below the minimum ",
                    "100 x 2 x `correlation_threshold` / (0.1 x `time_tolerance` + 1)^3 = %.1f; x c^c, c = the preliminary confidence (c = 0 gives 0); then x 100 when isotope rows are in the same module. ",
                    "Rows spread wider than `time_tolerance` and single-row groups use a variant with linear weights. Full rules: `docs/xMSannotator_Workflow.md` (Stage 3) of CLUES-xMSannotator (github.com/CLUES-Emory/CLUES-xMSannotator)"),
             time_tolerance, format(n_inj, big.mark = ","), primary_weight, time_tolerance, min_score),
     "0 = no corroborating evidence; values span many orders of magnitude, set mainly by 10^weight and the isotope factor",
     "Ranks the candidates of one feature within this database. Not a probability; not comparable between databases or studies"),
  cr("`Module_RTclust`", "text", "xMSannotator Stage 1.5",
     paste0("`<module>_<RT cluster>` of the feature. ", if (use_feature_groups) "This run: module = the Step 1 Stage 3 feature group (as an integer; equal to `feature_group` for Step 1 groups) and RT cluster always 1 (xMSannotator's WGCNA clustering not run)"
            else "This run: WGCNA module of correlated features, split into RT clusters by kernel density (`peak_rt_width`)"),
     "e.g. `46_1`", "Rows of one annotation must share it (module coherence) to reach Confidence 2 or 3"),
  cr("`mz`", "number", "Step 1 feature table `mz`", "median m/z of the feature's detected peaks (xcms `mzmed`, before gap filling), 5 decimals", "", "The observed value; compare with `theoretical.mz`"),
  cr("`time`", "seconds", "Step 1 feature table `time`", "median apex RT of the feature's detected peaks after RT alignment (xcms `rtmed`), 2 decimals", "", "Observed RT used by `rt_pred_error_sec` and `isomer_rt_term`"),
  cr("`MatchCategory`", "text", "xMSannotator Stage 1 (`compute_multiple_matches()`)",
     sprintf("`Multiple` when the feature's m/z matched more than one compound x adduct of this database within %s ppm (`mass_tolerance`), before any scoring; else `Unique`", ppm_txt),
     "`Unique`, `Multiple`", "`Multiple`: other rows with the same `feature_id` hold the competing candidates of this database"),
  cr("`theoretical.mz`", "number", "xMSannotator Stage 1-2",
     "m/z expected for the compound as this adduct: (n x `MonoisotopicMass` + adduct mass) / charge (n = 2 for 2M adducts); isotope rows: the m/z of that isotope peak", "", ""),
  cr("`delta_ppm`", "ppm >= 0", "xMSannotator Stage 4 (`compute_delta_ppm()`)", "1e6 x abs(`theoretical.mz` - `mz`) / `theoretical.mz`, 2 decimals",
     sprintf("match window %s ppm (`mass_tolerance`; isotope rows `isotope_mass_tolerance`)", ppm_txt),
     "Unsigned; the signed error is `mz` - `theoretical.mz`"),
  cr("`Name`", "text", "database DB file `name`", "copied", "", "Name of the representative entry; merged entries in the METADATA columns (e.g. `member_names`)"),
  cr("`Formula`", "text", "database DB file `molecular_formula`", "copied", "", "Defines the isomer groups (`isomer_group_n`)"),
  cr("`MonoisotopicMass`", "Da", "database DB file `monoisotopic_mass`", "copied; adducts are computed from it",
     "", "For a permanently charged compound (DB `charge` not 0) the mass of the ion (`DATA_DICTIONARY.md`)"),
  cr("`Adduct`", "text", "xMSannotator Stage 1-2",
     paste0("the adduct of the match, from `selected_adducts` (this run: ", paste(selected_adducts, collapse = ", "),
            "); ACN = acetonitrile, Hac = acetic acid. `[M]+`, `[M]+2`, ... (positive mode) / `[M]-`, `[M]-2`, ... (negative mode): a permanently charged compound ",
            "matched as the bare ion of that charge (m/z = `MonoisotopicMass` / abs(charge)). Suffix `_[+n]`: the isotope peak n mass units above that adduct's monoisotopic ion"),
     "", "Monoisotopic rows have no suffix"),
  cr("`mean_int_vec`", "intensity", "xMSannotator", sprintf("arithmetic mean of the feature's intensities over the %s injections annotated (uncorrected, gap-filled values included)", format(n_inj, big.mark = ",")),
     "", "Picks the hub feature (Stage 3) and the row the isomer terms are taken from; not a quantity for statistics"),
  cr("`MD`", "number", "xMSannotator Stage 1 (`compute_mass_defect()`)",
     sprintf("mass-defect bin written as `0.<bin>`, bin = (fractional part of `mz`) / `mass_defect_precision` (%s) rounded up", mass_defect_precision),
     "e.g. m/z 141.0715: bin 8, `0.8`", "A label, not the mass defect: bins 8 and 80 are both `0.8`"),
  cr("`peak`", "integer", "xMSannotator (`lexicographic_rank()`)", "xMSannotator's own feature number: rank of the feature by m/z, then RT, in the annotated table", "one per `feature_id`", "Internal; join on `feature_id`"),
  cr("`isotopologue`", "text", "xMSannotator Stage 4 (enviPat, `identify_isotopologues_flag`)", "the isotope substitution matching an isotope row", "e.g. `13C:1`, `18O:1`; blank on monoisotopic rows", ""),
  cr("`isotopologue_quality`", "text", "xMSannotator Stage 4", "`confirmed`: m/z and intensity ratio fit the expected isotope pattern; `mz_only`: the m/z fits; the intensity ratio does not, or could not be checked (no single monoisotopic row of the compound and adduct in the same module, or its mean intensity is 0)",
     "blank on monoisotopic rows", "`mz_only` isotope rows are weaker evidence"),
  cr("`Confidence_Level`", "text", "xMSannotator", "`Confidence` in words", "None, Low, Medium, High, Confirmed", ""),
  cr("`rt_cluster`", "integer", "xMSannotator Stage 3-4 (`qualify_rt_clusters()`)",
     sprintf("which of the compound's RT clusters the row is in: its matched features grouped so that no cluster spans more than %s s, numbered from the earliest", time_tolerance),
     "1, 2, ...", sprintf("With `multi_rt_clusters` (this run: %s) a compound can be annotated at several RTs, each its own annotation", multi_rt_clusters)),
  cr("`feature_id`", "text", "Step 1 feature table", "`F` + 5-digit xcms feature number", "e.g. `F06317`", "Joins every Step 1 table and the Steps 2-3 CSV files (same column name)"),
  cr("`n_rt_clusters`", "integer", "xMSannotator (`count_rt_clusters()`)",
     sprintf("RT clusters (no wider than %s s) among all of the compound's mass matches (all adducts and isotope peaks) before scoring", time_tolerance),
     ">= 1", "1: the compound matched at one RT only; more: the annotation is the best of several candidate peaks, so a chance match is more likely"),
  "",
  "### RT and ionization-mode predictions (joined by `compound_id`)", "",
  if (use_rt_esi) sprintf(paste0(
    "From `xmsannotator_rt_esi_predictions_%s.csv` (Inputs; %s), predicted from each structure's SMILES with the models of the CLUES ",
    "reference library (%s). The models were trained on CLUES authentic standards measured on this LC method. ",
    "**RT:** %s (model code `%s`); %s standards; cross-validated median absolute error %s s (standards eluting after the void cutoff), ",
    "window90 %s s and window95 %.2f s (90th and 95th percentile of the absolute error over all standards, both RTs clipped at the void cutoff of %s s). ",
    "**Ionization mode:** a random forest (500 trees) on CDK descriptors of the SMILES; %s standards, %s of them detected in %s; cross-validated AUC %s. ",
    "Cross-validation: 5 folds grouped by ring scaffold (Bemis-Murcko), so a held-out standard never shares a ring system with the training standards."),
    lc_mode, not_delivered, model_rel, rt_model_txt(ms_val("rt_models")), ms_val("rt_models"), ms_val("n_rt_standards"), ms_val("cv_median_abs_error_sec"),
    ms_val("window90_sec"), rt_window95, rt_void, ms_val("esi_n"), ms_val("esi_n_detected"), lc_mode, ms_val("esi_cv_auc"))
  else "This run had no prediction file: every column of this block is blank and the isomer score is not computed.", "",
  "| Column | Type | From | How it is made | Values | Use and limits |", "|---|---|---|---|---|---|",
  cr("`rt_pred_sec`", "seconds", "prediction file `rt_pred_sec`",
     paste0(no_pred, "structure rows: RT predicted from the structure's SMILES (CDK descriptors) by the RT model; formula rows (a `compound_id` holding several structures, e.g. HMDB `HMF_<formula>`): median of the member structures' predictions"),
     "blank = no prediction (`rt_esi_no_prediction_reason`)",
     sprintf("About 95%% of standards fall within %s of their prediction in cross-validation; structures unlike the standards are extrapolations", w95_txt)),
  cr("`rt_pred_min_sec`", "seconds", "prediction file", paste0(no_pred, "formula rows: lowest member prediction"), "blank on structure rows", "The spread over isomers, not an error bar"),
  cr("`rt_pred_max_sec`", "seconds", "prediction file", paste0(no_pred, "formula rows: highest member prediction"), "blank on structure rows", "As `rt_pred_min_sec`"),
  cr("`rt_pred_source`", "text", "prediction file", paste0(no_pred, "how `rt_pred_sec` was made"), "`structure`, `formula_members`", ""),
  cr("`p_detected`", "probability 0-1", "prediction file `p_detected`",
     paste0(no_pred, "predicted probability that the compound is detected in ", lc_mode, " on this LC method: a random forest on CDK descriptors of the SMILES, ",
            "trained with label 1 = the standard was confirmed in this polarity in the CLUES reference library, 0 = recorded there as not detected or not applicable. ",
            "Formula rows: the highest member value. 3 decimals"),
     "1 = likely detected, 0 = unlikely; blank = no prediction",
     "Detection, not ionization efficiency or intensity. Ranks standards well (AUC above) but does not separate compounds that have library MS2 spectra (AUC about 0.5): any compound with a spectrum in this polarity ionizes in it. Used in `isomer_ion_term`; a low value lowers a candidate's rank, it does not exclude it"),
  cr("`is_rt_standard`", "TRUE / FALSE", "prediction file", paste0(no_pred, "TRUE: the structure is a training standard of the RT model for this mode (its RT was measured on this method)"),
     "", "Its measured RT (CLUES reference library; Steps 2-3 Level 1 matching) is better evidence than `rt_pred_sec`"),
  cr("`rt_esi_no_prediction_reason`", "text", "prediction file `no_prediction_reason`; runscript",
     paste0(no_pred, "why a prediction is missing: `not_in_prediction_file` (the `compound_id` is not in the file; set by the runscript), `formula_row_no_member_list` (formula row without member structures, e.g. RefMet lipids), ",
            "`no_smiles`, `inchikey_mismatch` (SMILES does not give the row's InChIKey), `parse_failed`, `descriptor_timeout`, `rt_descriptors_failed` (RT only: `p_detected` can still be filled), `esi_descriptors_failed` (ionization only)"),
     "blank = predicted", ""),
  cr("`rt_pred_error_sec`", "seconds", "runscript", paste0(no_pred, "`time` - `rt_pred_sec`, 2 decimals, not clipped; formula rows: against the median"),
     "positive = observed later than predicted", "Late-eluting compounds tend to be predicted too early"),
  cr("`rt_pred_within_w95`", "TRUE / FALSE", "runscript",
     paste0(no_pred, sprintf("TRUE when abs(clip(`time`) - clip(`rt_pred_sec`)) <= window95 (%s), %s as in the model's cross-validation (two unretained compounds count as equal); ", w95_txt, clip_txt),
            "formula rows: clip(`time`) within [clip(min) - window95, clip(max) + window95]"),
     "blank = no prediction", "FALSE does not exclude a candidate: about 5% of standards fall outside window95"),
  "",
  paste0("### MS2 of the feature (joined by `feature_id`)"), "",
  paste0("From Step 1 Stage 4 `", lc_mode, "-", study_id, "_MS2_Features.txt` (DDA injections). How scans are matched, assigned and merged: Step 1 README ", ms2_readme,
         ". The spectra are in the MSP / MGF files of that folder; their library matches are in the Steps 2-3 `6-` folder, not here."), "",
  "| Column | Type | From | How it is made | Values | Use and limits |", "|---|---|---|---|---|---|",
  cr("`ms2_status`", "text", "MS2 features file `ms2_status`",
     paste0(no_ms2, "`acquired`: usable scans matched (a spectrum is written unless no peak is left after cleaning); `isotope_triggered_only`: every matched scan isolated an isotope peak (M+1, M+2); ",
            "`no_survey_signal`: scans assigned, none with survey intensity > 0; `assigned_to_other_feature`: every other scan went to a feature with a nearer apex; `none` (runscript): no MS2 scan matched the feature"),
     "the five values", "Only `acquired` features have a spectrum"),
  cr("`has_ms2`", "TRUE / FALSE", "runscript", paste0(no_ms2, "`ms2_status` = `acquired` and `ms2_n_peaks` > 0"), "", "TRUE = a spectrum of this feature is in the MSP / MGF"),
  cr("`ms2_n_peaks`", "integer", "MS2 features file `n_peaks`",
     paste0(no_ms2, "peaks in the written spectrum, after removing peaks at m/z > precursor - 0.5 and peaks below 1% of the base peak"), "0 for `assigned_to_other_feature` and `isotope_triggered_only`; blank when `ms2_status` is `none`", ""),
  cr("`ms2_n_files`", "integer", "MS2 features file `n_files`", paste0(no_ms2, "DDA files with usable scans of the feature"), "blank when no scan matched", "Not the number of files merged into the spectrum"),
  cr("`ms2_best_purity`", "fraction 0-1", "MS2 features file `best_purity`",
     paste0(no_ms2, "in the MS1 survey scan of the best scan (highest survey intensity): intensity of the feature m/z and its 13C peaks inside the isolation window / all ion intensity in the window"),
     "blank unless `acquired`, or when the window had no signal", "Low purity = other ions were co-isolated; the spectrum can be a mixture"),
  cr("`ms2_spectrum_method`", "text", "MS2 features file `spectrum_method`",
     paste0(no_ms2, "`file_best_consensus`: the best scan of each file merged and peaks kept only when found in enough of those scans (setting `min_files`); `best_scan`: the best scan alone"),
     "blank unless acquired", "Consensus spectra are cleaner; settings in the Step 1 MS2 README"),
  "",
  "### Database METADATA columns (joined by `compound_id`)", "",
  "Every column of the database's METADATA file except `compound_id`, in that file's order (e.g. IDs, InChIKey, SMILES, source labels, `pubmed_count`, `total_references`).",
  "Each is described, with its source and values, in `DATA_DICTIONARY.md` in the database folder. The counts there (Filled, Values)",
  "are over the whole database file, not over the rows of this xlsx.", "",
  "### Isomer score and rank (computed per annotation after the METADATA join)", "",
  "Isomers = annotations of this database with the same `Formula` and exactly the same set of `feature_id`; xMSannotator gives them the same",
  "`Confidence` and `score`, so it cannot order them. Each term below is taken from the annotation's row with the highest `mean_int_vec`, then the",
  "group mean is subtracted (0 = group average; a missing term counts as 0). All rows of an annotation carry the same values.",
  sprintf("Weights (setting `isomer_score_weights`): RT %s, ionization %s, references %s. A larger weight gives that term more influence on the rank.",
          isomer_score_weights[["rt"]], isomer_score_weights[["ion"]], isomer_score_weights[["ref"]]),
  "The references term favours well-studied compounds; `isomer_score_noref` gives the same score without it.",
  sprintf("This run: %s.", if (use_rt_esi) "predictions given, rank and score computed" else "no predictions: only `isomer_group_n` is filled"), "",
  "| Column | Type | From | How it is made | Values | Use and limits |", "|---|---|---|---|---|---|",
  cr("`isomer_group_n`", "integer", "runscript", "annotations in the isomer group", "1 = no isomer (the other isomer columns are then blank, `isomer_rank` 1)", "Large groups = the formula fits many structures in this database"),
  cr("`isomer_rank`", "integer", "runscript", "rank of `isomer_score` in the group, 1 = highest; ties share the lower rank", "1 to `isomer_group_n`; blank without predictions",
     "An order of plausibility, not an identification: the evidence level stays `schymanski_level`"),
  cr("`isomer_score`", "number", "runscript",
     sprintf("%s x `isomer_rt_term` + %s x `isomer_ion_term` + %s x `isomer_ref_term`, 4 decimals", isomer_score_weights[["rt"]], isomer_score_weights[["ion"]], isomer_score_weights[["ref"]]),
     "relative to the group mean", "Compare only within one isomer group"),
  cr("`isomer_score_noref`", "number", "runscript", "as `isomer_score` without the references term", "", "Use where well-known compounds should not be favoured"),
  cr("`isomer_rt_term`", "number", "runscript",
     sprintf("-0.5 x (e / sigma)^2 minus the group mean; e = clip(`time`) - clip(`rt_pred_sec`), %s; formula rows: distance of clip(`time`) outside [clip(min), clip(max)] (0 inside); sigma = window95 / 1.96%s",
             clip_txt, if (use_rt_esi) sprintf(" = %.2f s", rt_window95 / 1.96) else ""),
     "before centring: 0 at the predicted RT, -1.92 at one window95 away", "A missing prediction counts as the group average"),
  cr("`isomer_ion_term`", "number", "runscript", "ln(`p_detected`), p limited to 0.001-0.999, minus the group mean",
     "before centring: 0 at p = 1, -0.69 at 0.5, -2.30 at 0.1", "Matters when the isomers' `p_detected` differ widely; close values move the score little"),
  cr("`isomer_ref_term`", "number", "runscript",
     "ln(`total_references` + 1) minus the group mean; missing when `total_references` is blank or the row sums several structures (METADATA `n_member_structures` > 1)",
     "", "`total_references` (PubMed + patent records, `DATA_DICTIONARY.md`) is a popularity prior, not evidence that the compound is in the sample"),
  "",
  "### Step 1 feature quality (joined by `feature_id`)", "",
  paste0("From the uncorrected (Unadjusted) Step 1 feature table read (Inputs), described in the Step 1 README ", bc_readme,
         ". \"Detected\" = a peak found by xcms peak picking; \"gap-filled\" = a value integrated afterwards where no peak was found."), "",
  "| Column | Type | From | How it is made | Values | Use and limits |", "|---|---|---|---|---|---|",
  if (length(qa_cols)) vapply(qa_cols, qa_row, "") else "| (none in this feature table) | | | | | |",
  if (use_feature_groups) c("",
    "### Step 1 feature group (joined by `feature_id`)", "",
    "| Column | Type | From | How it is made | Values | Use and limits |", "|---|---|---|---|---|---|",
    cr("`feature_group`", "integer", paste0("Step 1 Stage 3 `", lc_mode, "-", study_id, "_Feature_Groups.txt`"),
       paste0("features of one compound (adducts, isotopes, in-source fragments) grouped: pairs of features close in RT and correlated in intensity (RAMClustR similarity) are linked and ",
              "split by Markov clustering. Method and settings: Step 1 README ", grp_readme),
       "1 to the number of groups, numbered by the RT of each group's earliest feature; numbers not comparable between runs or modes",
       "Same as the module in `Module_RTclust`. A group is co-eluting, correlated features, not a confirmed compound")),
  "")

# --- Step-folder README: same content from every task of this mode (no task-specific values or times);
#     written to a temporary file and renamed, so tasks running at the same time never leave a partial file ---
readme_path <- file.path(step_dir, paste0(lc_mode, "-", study_id, "_xMSannotator_README.md"))
readme <- c(
  sprintf("# xMSannotator annotation: %s %s", study_id, lc_mode), "",
  "The Step 1 feature table was annotated with CLUES.xMSannotator (section \"Versions\") against each compound database",
  "listed below, one database at a time. Every database is annotated on its own: scores and confidence levels compare",
  "candidates within one database, not across databases. Nothing is merged.", "",
  "## Layout", "```",
  sprintf("7-%s_%s_xMSannotator/", lc_mode, study_id),
  sprintf("├── %s", basename(readme_path)),
  "└── <File_name_out>/                     one folder per database (table below)",
  sprintf("    ├── %s-%s_<File_name_out>_CLUES_Annotation.xlsx   the result", lc_mode, study_id),
  "    ├── DATA_DICTIONARY.md               the database's columns (compound file and METADATA file)",
  sprintf("    ├── intermediate/                    intermediate stage files (kept at the lab; %s)", not_delivered),
  "    └── run_info.txt                     inputs and md5, versions, settings, counts, run time of this database", "```", "",
  "## Files",
  sprintf("- **xlsx**: `%s` (one row per compound x adduct or isotope x feature) joined with the database METADATA file", final_stage),
  "  (by `compound_id`), the feature table QA columns (by `feature_id`) and the Step 1 `feature_group`. Every column:",
  "  section \"xlsx columns\" below. Method: `docs/xMSannotator_Workflow.md` of CLUES-xMSannotator",
  "  (github.com/CLUES-Emory/CLUES-xMSannotator).",
  "- **DATA_DICTIONARY.md**: every column of the database's two files (the compound file and the METADATA file), provided",
  "  with the database release and copied unchanged. The compound file's `name`, `molecular_formula` and",
  "  `monoisotopic_mass` are `Name`, `Formula` and `MonoisotopicMass` in the xlsx. The other xlsx columns are described",
  "  below. A database released without a dictionary has none in its folder (`run_info.txt`: `data_dictionary: none`).",
  sprintf("- **intermediate/**: intermediate stage files, kept at the lab with the run and %s (tab-separated, gzipped):", not_delivered),
  "  `Stage1_mass_matched` (mass matches), `Stage1_peak_clusters` (feature groups or WGCNA modules; same for every database),",
  "  `Stage2_isotope_detection`, `Stage3_chemical_scores`, `Stage3_pathway_*`, `Stage4_confidence_levels`,",
  "  `Stage4a_confidence_levels` (all rows, including incoherent), `Stage4b_confidence_levels` (coherent rows: the xlsx),",
  "  `Stage5_curated_results` (only with redundancy_filtering = TRUE).",
  "  Fields are quoted; a quote inside a field is written as `\\\"`. `data.table::fread()` reads them; `read.table()` needs",
  "  `\\\"` turned into `\"\"` first.", "",
  "## Databases",
  sprintf("Mapfile `%s` (md5 %s). The database files are %s: each database folder's run_info.txt names its two files", basename(config$db_mapfile_path),
          unname(tools::md5sum(config$db_mapfile_path)), not_delivered),
  "(`DB_name`, `Meta_File`) with md5, and `DATA_DICTIONARY.md` describes their columns. Compound counts: run_info.txt.", "",
  "| Number | Folder | Contents and source | Use for | Library release |", "|---|---|---|---|---|",
  sprintf("| %s | %s | %s | %s | %s |", db_ls$Number, db_ls$File_name_out, db_desc, db_use_txt, db_release), "",
  "Endogenous metabolites were removed only where the table says so; the other databases keep them and label every compound (endogenous or exogenous; chemsource columns, see `DATA_DICTIONARY.md`).", "",
  "## Inputs",
  "Locations are relative to the folder that holds the mode folders: the top folder of a data delivery package, or the",
  "Step 1 output folder at the lab.",
  sprintf("- Feature table (Step 1, uncorrected intensities): `%s`", rel_path(feature_table_path)),
  sprintf("- Feature groups (Step 1 Stage 3): %s", if (use_feature_groups) sprintf("`%s`", rel_path(feature_groups_path)) else "none (WGCNA clustering)"),
  sprintf("- Sample mapfile: `%s` (in a data delivery package: the folder of sample mapfiles); blank sample types left out: %s",
          basename(mapfile_path), paste(blank_names, collapse = ", ")),
  sprintf("- MS2 features (Step 1 Stage 4): %s", if (use_ms2) sprintf("`%s`", rel_path(ms2_features_path)) else "none"),
  sprintf("- Compound databases: section \"Databases\"; %s.", not_delivered),
  sprintf("- RT / ionization-mode predictions: %s", if (use_rt_esi) sprintf("`%s` (md5 %s; window95 %.2f s, void cutoff %s s); %s. Its values are the prediction columns of the xlsx.",
          basename(rt_esi_file), unname(tools::md5sum(rt_esi_file)), rt_window95, rt_void, not_delivered) else "none"), "",
  xlsx_columns,
  "## Schymanski level (column after `Confidence`)",
  "`schymanski_level` restates `Confidence` on a scale adapted from Schymanski et al. 2014 (doi:10.1021/es5002105), which it does not",
  "follow exactly; `Confidence` is unchanged. Their Level 4 is an unequivocal molecular formula and Level 5 an exact mass without a",
  "formula; here 4a / 4b mean a formula supported by isotopes or adducts (other formulas are not excluded), 5 also covers a single-ion",
  "match, and every row names a candidate compound of the database. Level 4 is split by the evidence xMSannotator used; 4a / 4b are",
  "this pipeline's split.",
  "- `4a`: Confidence 3 (isotope rows and an adduct, module and RT coherent).",
  "- `4b`: Confidence 2 (two or more adducts, coherent).",
  "- `5`: Confidence 1 (a single M+H / M-H) and 0 (exact mass only).",
  sprintf("- `1`: Confidence 4 (compounds the laboratory confirmed and listed in the setting `boosted_compounds`; %s).",
          if (is.null(boosted_compounds)) "none in this run" else paste(nrow(boosted_compounds), "listed in this run")),
  "The named structure is one candidate for the formula; isomers are ordered by `isomer_rank`, not given a higher level.",
  "Level 1 (authentic standards, Step 2) and Level 2a (MS2 library matches, Step 3) are not joined here.", "",
  "## Versions",
  sprintf("- CLUES.xMSannotator %s; %s", as.character(packageVersion("CLUES.xMSannotator")), R.version.string),
  sprintf("- Runscript: `%s` (md5 %s), in `inst/scripts` of CLUES-xMSannotator", if (length(runscript_path) == 1) basename(runscript_path) else "unknown", runscript_md5), "",
  sprintf("## Settings (%s mode)", charge_type),
  "Values as recorded in run_info.txt. Adduct weights: primary_weight on M+H / M-H, 1 on the other adducts; databases with",
  "charged compounds also get bare-ion adducts ([M]+, [M]-, ...) with weight 1. Each database's full list is in its run_info.txt.", "",
  "| setting | value |", "|---|---|", settings_lines, "",
  "What each setting means:", "",
  "| setting | unit | meaning |", "|---|---|---|", settings_about_lines, "",
  paste0("Not listed (values in run_info.txt): ",
         if (use_feature_groups) paste0(paste0("`", wgcna_settings, "`", collapse = ", "), " (WGCNA clustering, not run: the Step 1 feature groups replace it); ") else "",
         "`maximum_isotopes` (passed to the package but not used in its calculations)."))
readme_tmp <- paste0(readme_path, ".tmp", Sys.getpid())
writeLines(readme, readme_tmp)
if (!file.rename(readme_tmp, readme_path)) stop("Could not write ", readme_path)

cat("\n")
cat("===========================================================\n")
cat(sprintf(" Starting annotation: %s | %s | %s\n", study_id, lc_mode, charge_type))
cat(sprintf(" Database: %s\n", db_ls[[ii, "DB_name"]]))
cat(sprintf(" Features: %d | Compounds: %d | Adducts: %d\n",
            nrow(peak_table), nrow(compound_table), nrow(adduct_table)))
cat(sprintf(" Output: %s\n", outloc))
cat("===========================================================\n")
cat(format(Sys.time(), "%a %b %d %X %Y"), "\n\n")

system.time(
  annotation <- advanced_annotation(
    peak_table                    = peak_table,
    compound_table                = compound_table,
    adduct_table                  = adduct_table,
    adduct_weights                = adduct_weights,
    mass_tolerance                = mass_tolerance,
    time_tolerance                = time_tolerance,
    correlation_threshold         = correlation_threshold,
    isotope_mass_tolerance        = isotope_mass_tolerance,
    mass_defect_tolerance         = mass_defect_tolerance,
    mass_defect_precision         = mass_defect_precision,
    intensity_deviation_tolerance = intensity_deviation_tolerance,
    peak_rt_width                 = peak_rt_width,
    deep_split                    = deep_split,
    min_cluster_size              = min_cluster_size,
    maximum_isotopes              = maximum_isotopes,
    min_ions_per_chemical         = min_ions_per_chemical,
    filter_by                     = filter_by,
    network_type                  = network_type,
    MplusH_abundance_ratio_check  = MplusH_abundance_ratio_check,
    multimer_abundance_check      = multimer_abundance_check,
    redundancy_filtering          = redundancy_filtering,
    identify_isotopologues_flag   = identify_isotopologues_flag,
    level1_primary_adducts        = level1_primary_adducts,
    charge_type                   = charge_type,
    multi_rt_clusters             = multi_rt_clusters,
    clustering_seed               = clustering_seed,
    pathway_mode                  = pathway_mode,
    pathway_data                  = pathway_data,
    excluded_pathways             = excluded_pathways,
    excluded_pathway_compounds    = excluded_pathway_compounds,
    boosted_compounds             = boosted_compounds,
    boost_match_by                = boost_match_by,
    boost_mass_tolerance          = boost_mass_tolerance,
    boost_time_tolerance          = boost_time_tolerance,
    feature_id_column             = feature_id_column,
    feature_groups                = feature_groups,
    outloc                        = outloc,
    n_workers                     = n_workers
  )
)

cat("\n", format(Sys.time(), "%a %b %d %X %Y"), "\n")


# =============================================================================
# Section 8: Post-Processing & Export
# =============================================================================

# Read the final stage output
if (redundancy_filtering) {
  results_file <- file.path(outloc, "Stage5_curated_results.txt")
} else {
  results_file <- file.path(outloc, "Stage4b_confidence_levels.txt")
}

# The Stage files are written by write.table(), which escapes a double quote inside a field as \".
# read.table() does not read that form back: one compound name with a quote (NormanNetwork,
# 'Myricitrin 2"-O-gallate') merged 12,174 rows into one field (1.2.3). Turning \" into the doubled
# quote "" that read.table accepts reads every row; files without such a quote read as before.
results <- read.table(text = gsub('\\"', '""', readLines(results_file), fixed = TRUE), sep = "\t", header = TRUE)

# --- Columns added to the Stage 4b rows before the metadata joins (1.4.0); rows, confidence and score unchanged ---
n_rows_4b <- nrow(results)
rt_obs <- results[[if ("time.x" %in% names(results)) "time.x" else "time"]]
pred_cols <- c("rt_pred_sec", "rt_pred_min_sec", "rt_pred_max_sec", "rt_pred_source", "p_detected", "is_rt_standard", "rt_esi_no_prediction_reason")
if (use_rt_esi) {
  pr <- data.table::fread(rt_esi_file, colClasses = c(compound_id = "character"), na.strings = "",
                          select = c("compound_id", setdiff(pred_cols, "rt_esi_no_prediction_reason"), "no_prediction_reason"))
  if (anyDuplicated(pr$compound_id)) stop("Duplicated compound_id in ", rt_esi_file)
  data.table::setnames(pr, "no_prediction_reason", "rt_esi_no_prediction_reason")
  results <- left_join(results, as.data.frame(pr), by = "compound_id")
  results$rt_esi_no_prediction_reason[!results$compound_id %in% pr$compound_id] <- "not_in_prediction_file"
  clip <- function(x) pmax(x, rt_void)   # as the cross-validation window: two unretained compounds count as equal
  is_range <- results$rt_pred_source %in% "formula_members"
  results$rt_pred_error_sec <- round(rt_obs - results$rt_pred_sec, 2)
  results$rt_pred_within_w95 <- ifelse(is_range,
    clip(rt_obs) >= clip(results$rt_pred_min_sec) - rt_window95 & clip(rt_obs) <= clip(results$rt_pred_max_sec) + rt_window95,
    abs(clip(rt_obs) - clip(results$rt_pred_sec)) <= rt_window95)
} else {
  for (k in c(pred_cols, "rt_pred_error_sec", "rt_pred_within_w95")) results[[k]] <- NA
}
ms2_cols <- c("ms2_status", "has_ms2", "ms2_n_peaks", "ms2_n_files", "ms2_best_purity", "ms2_spectrum_method")
if (use_ms2) {
  ms2 <- data.table::fread(ms2_features_path, colClasses = c(feature_id = "character"),
                           select = c("feature_id", "ms2_status", "n_peaks", "n_files", "best_purity", "spectrum_method"))
  if (anyDuplicated(ms2$feature_id)) stop("Duplicated feature_id in ", ms2_features_path)
  i <- match(results$feature_id, ms2$feature_id)
  results$ms2_status <- ifelse(is.na(i), "none", ms2$ms2_status[i])   # none: no MS2 scan matched the feature
  results$has_ms2 <- results$ms2_status == "acquired" & !is.na(ms2$n_peaks[i]) & ms2$n_peaks[i] > 0
  results$ms2_n_peaks <- ms2$n_peaks[i]; results$ms2_n_files <- ms2$n_files[i]
  results$ms2_best_purity <- ms2$best_purity[i]; results$ms2_spectrum_method <- ms2$spectrum_method[i]
} else {
  for (k in ms2_cols) results[[k]] <- NA
}
if (nrow(results) != n_rows_4b) stop("Row count changed while adding prediction / MS2 columns: ", n_rows_4b, " -> ", nrow(results))

# Join with compound metadata
results <- left_join(results, db_metafile, by = "compound_id")

# --- Isomer score and rank (1.5.0); rows, confidence and score unchanged ---
# An annotation is one (compound_id, rt_cluster); all its rows (adducts, isotopes) get the same values. Isomers are
# annotations with the same Formula and the same set of features: xMSannotator gives them identical confidence and score.
# Terms, from the annotation's most intense row, each centred on the isomer group's mean (missing = the group mean, 0):
#   RT: -0.5 * (error / sigma)^2, sigma = window95 / 1.96; error after clipping both RTs at the void time; formula rows
#       (member range) use the distance outside [min, max].
#   ionization: log(p_detected), p limited to [0.001, 0.999].
#   references: log(total_references + 1); missing when blank or when the row sums several structures (n_member_structures > 1).
# isomer_score = weighted sum (isomer_score_weights, Section 6); isomer_rank = rank of isomer_score in the group (1 = best,
# ties share the rank). isomer_score_noref leaves the references out. Calibration: run 97 (CLU0162 C18, out-of-fold).
# Without RT / ionization-mode predictions (rt_esi_prediction_dir not set) only isomer_group_n is filled (1.9.0).
n_rows_meta <- nrow(results)
ann_key <- paste(results$compound_id, results$rt_cluster, sep = "\r")
col_or_na <- function(k) if (k %in% names(results)) results[[k]] else rep(NA, nrow(results))
num_col <- function(k) suppressWarnings(as.numeric(col_or_na(k)))
o <- order(ann_key, -results$mean_int_vec)                     # most intense row first within each annotation
top <- o[!duplicated(ann_key[o])]
fset <- tapply(results$feature_id, ann_key, function(f) paste(sort(unique(f)), collapse = ","))
rt_obs_now <- results[[if ("time.x" %in% names(results)) "time.x" else "time"]]   # this table's rows (after the METADATA join)
ann <- data.frame(key = ann_key[top], formula = results$Formula[top], obs = rt_obs_now[top],
                  pred = num_col("rt_pred_sec")[top], pmin_ = num_col("rt_pred_min_sec")[top], pmax_ = num_col("rt_pred_max_sec")[top],
                  range = col_or_na("rt_pred_source")[top] %in% "formula_members",
                  p = num_col("p_detected")[top], refs = num_col("total_references")[top],
                  multi = num_col("n_member_structures")[top] > 1)
ann$multi <- ann$multi %in% TRUE                               # NA (no such column, or blank) = a single structure
grp <- paste(ann$formula, fset[ann$key], sep = "\r")
ann$isomer_group_n <- ave(seq_along(grp), grp, FUN = length)
if (use_rt_esi) {
  vc <- function(x) pmax(x, rt_void)                           # void clip
  rt_err <- ifelse(ann$range, pmax(0, vc(ann$pmin_) - vc(ann$obs), vc(ann$obs) - vc(ann$pmax_)), vc(ann$obs) - vc(ann$pred))
  centre <- function(v) { m <- ave(v, grp, FUN = function(z) if (all(is.na(z))) 0 else mean(z, na.rm = TRUE)); r <- v - m; r[is.na(r)] <- 0; r }
  ann$rt_term <- centre(-0.5 * (rt_err / (rt_window95 / 1.96))^2)
  ann$ion_term <- centre(log(pmin(pmax(ann$p, 0.001), 0.999)))
  ann$ref_term <- centre(ifelse(ann$multi, NA, log(ann$refs + 1)))
  w <- isomer_score_weights
  ann$score <- round(w[["rt"]] * ann$rt_term + w[["ion"]] * ann$ion_term + w[["ref"]] * ann$ref_term, 4)
  ann$score_noref <- round(w[["rt"]] * ann$rt_term + w[["ion"]] * ann$ion_term, 4)
  ann$isomer_rank <- ave(-ann$score, grp, FUN = function(v) rank(v, ties.method = "min"))
  single <- ann$isomer_group_n == 1                            # no isomer: rank 1, score and terms NA
  ann[single, c("score", "score_noref", "rt_term", "ion_term", "ref_term")] <- NA
} else {
  # 1.9.0: no RT / ionization-mode predictions -> no score or rank (both terms would be 0 for every isomer, leaving a
  # references-only order). The columns are kept, empty; isomer_group_n is still filled.
  ann[c("score", "score_noref", "rt_term", "ion_term", "ref_term", "isomer_rank")] <- NA_real_
}
i <- match(ann_key, ann$key)
results$isomer_group_n <- ann$isomer_group_n[i]
results$isomer_rank <- as.integer(ann$isomer_rank[i])
results$isomer_score <- ann$score[i]
results$isomer_score_noref <- ann$score_noref[i]
results$isomer_rt_term <- round(ann$rt_term[i], 4)
results$isomer_ion_term <- round(ann$ion_term[i], 4)
results$isomer_ref_term <- round(ann$ref_term[i], 4)
if (nrow(results) != n_rows_meta || (use_rt_esi && anyNA(results$isomer_rank))) stop("Isomer rank: row count changed or rank missing")

# --- Schymanski level from Confidence (1.6.0); Confidence itself unchanged ---
# Schymanski et al. 2014 (doi:10.1021/es5002105). Level 4 (molecular formula) is split by the evidence xMSannotator used:
# 3 (isotope rows + adduct) -> 4a; 2 (two or more adducts) -> 4b; 1 (single M+H / M-H) and 0 -> 5 (exact mass);
# 4 (boosted_compounds, user-confirmed) -> 1. "4a" / "4b" are this pipeline's split, not part of the 2014 scheme.
schymanski_map <- c("0" = "5", "1" = "5", "2" = "4b", "3" = "4a", "4" = "1")
schymanski_level <- unname(schymanski_map[as.character(results$Confidence)])
if (anyNA(schymanski_level)) stop("Schymanski level: Confidence outside 0-4")
results <- tibble::add_column(results, schymanski_level = schymanski_level, .after = "Confidence")

# Merge feature table QA metadata (metadata_cols: defined before the README, 1.9.2)
feature_metadata <- feature_table[, intersect(metadata_cols, colnames(feature_table))]
feature_metadata <- unique(feature_metadata)
results <- left_join(results, feature_metadata, by = "feature_id")
if (!is.null(feature_groups)) {
  results <- left_join(results, rename(feature_groups, feature_group = group), by = "feature_id")
}

# Export to Excel
write_xlsx(results, output_name)
cat(sprintf("\nResults exported to: %s\n", output_name))
cat(sprintf("Total annotations: %d\n", nrow(results)))

# --- Library data dictionary (1.8.0): copied unchanged from the METADATA file's folder; optional (older bundles have none) ---
dict_src <- file.path(dirname(db_metafile_path), "DATA_DICTIONARY.md")
dict_dst <- file.path(db_dir, "DATA_DICTIONARY.md")
has_dict <- file.exists(dict_src)
if (has_dict && !file.copy(dict_src, dict_dst, overwrite = TRUE)) stop("Could not copy ", dict_src, " to ", db_dir)
cat(sprintf("Data dictionary: %s\n", if (has_dict) dict_dst else paste("none in", dirname(db_metafile_path))))


# =============================================================================
# Section 9: Compress intermediates, write run_info.txt
# =============================================================================

# Row count of Stage 1 before compression (header excluded)
stage1_file <- file.path(outloc, "Stage1_mass_matched.txt")
n_stage1 <- if (file.exists(stage1_file)) length(readLines(stage1_file)) - 1L else NA_integer_

# gzip each Stage file; the original is removed only after the decompressed copy is byte-identical
gzip_verified <- function(f) {
  raw_in <- readBin(f, "raw", file.size(f))
  gz <- paste0(f, ".gz")
  con <- gzfile(gz, "wb"); writeBin(raw_in, con); close(con)
  con <- gzfile(gz, "rb"); raw_back <- readBin(con, "raw", length(raw_in) + 1L); close(con)
  if (!identical(raw_in, raw_back)) stop("gzip check failed for ", f, "; uncompressed file kept")
  file.remove(f)
  gz
}
stage_files <- list.files(outloc, pattern = "^Stage.*\\.txt$", full.names = TRUE)
gz_files <- vapply(stage_files, gzip_verified, "")
cat(sprintf("Compressed %d Stage files in %s\n", length(gz_files), outloc))

conf_tab <- table(factor(results$Confidence, levels = 0:4))
run_info <- c(
  sprintf("run_info: xMSannotator, %s %s, database %s", study_id, lc_mode, db_out),
  sprintf("written: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  sprintf("run_time_min: %.1f", as.numeric(difftime(Sys.time(), run_start, units = "mins"))),
  "",
  "[database]",
  sprintf("array_index: %s (job task number; mapfile Number %s, %s mode)", config$array_index, db_ls[[ii, "Number"]], charge_type),
  sprintf("File_name_out: %s", db_out),
  # database files by their path in the database release (relative to the mapfile's folder); 1.9.5: no lab paths
  sprintf("DB_name: %s (md5 %s; %s)", db_ls[[ii, "DB_name"]], unname(tools::md5sum(compound_db_path)), not_delivered),
  sprintf("Meta_File: %s (md5 %s; %s)", db_ls[[ii, "Meta_File"]], unname(tools::md5sum(db_metafile_path)), not_delivered),
  sprintf("data_dictionary: %s", if (has_dict) sprintf("%s (md5 %s; copied to this folder)", file.path(dirname(db_ls[[ii, "Meta_File"]]), "DATA_DICTIONARY.md"),
                                                       unname(tools::md5sum(dict_src)))
          else "none (no DATA_DICTIONARY.md next to the METADATA file)"),
  sprintf("mapfile: %s (md5 %s; %s)", basename(config$db_mapfile_path), unname(tools::md5sum(config$db_mapfile_path)), not_delivered),
  sprintf("compounds after polarity filter: %d", nrow(compound_table)),
  "",
  "[inputs]",
  "locations: relative to the folder that holds the mode folders (top folder of a data delivery package)",
  sprintf("feature_table: %s", rel_path(feature_table_path)),
  sprintf("feature_groups: %s", if (use_feature_groups) rel_path(feature_groups_path) else "none"),
  sprintf("sample_mapfile: %s (in a data delivery package: the folder of sample mapfiles)", basename(mapfile_path)),
  sprintf("features: %d | samples: %d", nrow(peak_table), length(sample_cols)),
  "",
  "[versions]",
  sprintf("CLUES.xMSannotator: %s", as.character(packageVersion("CLUES.xMSannotator"))),
  sprintf("R: %s", R.version.string),
  sprintf("runscript: %s (md5 %s)", if (length(runscript_path) == 1) basename(runscript_path) else "unknown", runscript_md5),
  "",
  "[settings]",
  sprintf("%s: %s", names(settings), vapply(settings, fmt_setting, "")),
  sprintf("%s: %s", names(db_settings), vapply(db_settings, fmt_setting, "")),
  "",
  "[added columns]",
  sprintf("rt_esi_predictions: %s", if (use_rt_esi) sprintf("%s (md5 %s; %s)", basename(rt_esi_file), unname(tools::md5sum(rt_esi_file)), not_delivered) else "none"),
  sprintf("rt_window95_sec: %s | rt_void_sec: %s", rt_window95, rt_void),
  sprintf("rows with rt_pred_sec: %d (structure %d, formula_members %d) | within window95: %d | not in prediction file: %d",
          sum(!is.na(results$rt_pred_sec)), sum(results$rt_pred_source %in% "structure"), sum(results$rt_pred_source %in% "formula_members"),
          sum(results$rt_pred_within_w95 %in% TRUE), sum(results$rt_esi_no_prediction_reason %in% "not_in_prediction_file")),
  sprintf("isomer_rank: %s", if (use_rt_esi) "computed" else "not computed (no RT / ionization-mode predictions; rank, score and term columns blank)"),
  sprintf("ms2_features: %s", if (use_ms2) sprintf("%s (md5 %s)", rel_path(ms2_features_path), unname(tools::md5sum(ms2_features_path))) else "none"),
  sprintf("rows with has_ms2: %d | features with has_ms2: %d", sum(results$has_ms2 %in% TRUE), length(unique(results$feature_id[results$has_ms2 %in% TRUE]))),
  "",
  "[counts]",
  sprintf("stage1_mass_matches: %s", n_stage1),
  sprintf("xlsx_rows (%s): %d", final_stage, nrow(results)),
  sprintf("annotated_features: %d | compounds: %d", length(unique(results$feature_id)), length(unique(results$compound_id))),
  sprintf("rows_by_confidence: %s", paste(names(conf_tab), conf_tab, sep = "=", collapse = " ")),
  "",
  "[files]",
  sprintf("%s (md5 %s)", basename(output_name), unname(tools::md5sum(output_name))),
  if (has_dict) sprintf("DATA_DICTIONARY.md (md5 %s)", unname(tools::md5sum(dict_dst))),
  sprintf("intermediate files (kept at the lab with the run; %s):", not_delivered),
  sprintf("  intermediate/%s", basename(gz_files)))
writeLines(run_info, file.path(db_dir, "run_info.txt"))
cat(sprintf("Run record: %s\n", file.path(db_dir, "run_info.txt")))
