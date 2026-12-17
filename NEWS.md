# CLUES.xMSannotator 1.9.7

## Stage 3: mean intensities kept when a compound's rows are regrouped by retention time (2026-12-16)

* `group_by_rt_histv2()` (`R/chemscore_helpers.R`) replaced `Module_RTclust` with the retention-time sub-cluster label
  by dropping column 11. Column 11 was `Module_RTclust` until 1.2.3 changed `compute_chemical_score()` to select its
  columns by name; since then column 11 is `mean_int_vec`. Compounds whose monoisotopic rows in one module span more
  than `max_diff_rt` (rounded to whole seconds; the runscript's `time_tolerance`, 2.5 s) take this branch, and the rows it kept lost their
  intensities: `mean_int_vec` was NA in Stage 3 and Stage 4 for those rows and for their isotope rows (re-added with
  the shared columns only), and they carried a second `Module_RTclust` column, which is what the merge warning
  "column name 'Module_RTclust' is duplicated in the result" reported. The column is now dropped by name.
* Found on CLU0158 C18pos (cluster, 1.9.6): PesticideDB, NormanNetworkDB and PharmMet stopped after Stage 4 with
  `missing value where TRUE/FALSE needed` (see below); their Stage 3 tables had 6, 12 and 3 rows with NA intensity,
  all for C8H13N3O isomers in one Step 1 feature group (M+Na 9.96 s, M+H 11.72 s, M+H-H2O 12.98 s). With the fix,
  PesticideDB finishes and, compared with the 1.9.6 output, Stages 1-4 differ only in those 6 intensities.
* A run where no isotope row was affected finished with the NA intensities and no error; the Stage 4 steps that use
  `mean_int_vec` (abundance checks, compound coherence) received NA for those rows (their effect not traced).

## identify_isotopologues(): isotope rows whose intensity ratio is not a number

* The observed isotope / parent mean-intensity ratio went into an `if` unchecked, so an NA ratio (as above) or NaN
  (both means 0) stopped the run, and a parent with mean 0 and an isotope above 0 (ratio Inf) was labelled
  `confirmed` (`Inf <= Inf`). Now an observed or theoretical ratio that is not finite leaves the row `mz_only` (the
  abundance is not checked), and the isotopologue summary in the log gives the number of such rows. Rows with finite
  ratios are labelled as before.
* `isotopologue_quality` descriptions (function documentation, the MultiDB runscript's mode README,
  `docs/Stage5_Output_Reference.md`) say that `mz_only` also covers isotope rows whose ratio could not be checked.

# CLUES.xMSannotator 1.9.6

## MultiDB runscript: README text from a review of the delivery package (2026-12-15)

* Databases table: new column "Use for" (one sentence per database of bundle v261119), and PesticideDB and
  NormanNetworkDB state that compounds classified as endogenous metabolites by chemsource were removed; a line under
  the table says the other databases keep them and label every compound.
* `rtmin` / `rtmax`: the earliest / latest apex RT among the detected peaks grouped into the feature across the
  injections, not a peak start / end.
* `feature_id`: the Steps 2-3 CSV files use the same column name (7-Data_Annotation 0.8.3).
* Schymanski level section: the scale is adapted from Schymanski et al. 2014 and not followed exactly (4a / 4b =
  formula supported, not shown unequivocal; 5 also covers a single-ion match; every row names a candidate compound).
* Layout block: `intermediate/` listed before `run_info.txt`.
* README text only; the xlsx and `run_info.txt` are unchanged.

# CLUES.xMSannotator 1.9.5

## MultiDB runscript: README and run_info.txt written for readers of a data delivery

The README and `run_info.txt` are written for the readers of a data delivery: they give what is needed to interpret
the results and how the results were made, without internal notes.

* Internal notes removed from the mode README: the reference study and median ppm error in the `delta_ppm` row, the
  statement of which data the isomer-score weights were calibrated on (the README now says how the weights act and
  that the references term favours well-studied compounds), the job-scheduler and script names in the introduction,
  the note on unfinished tasks, the code path and private repository of the RT / ionization-mode predictor, "not
  retrained", the references to `MODEL_CARD.md`, and "user-confirmed" for Confidence 4.
* Inputs: each input is given by its location relative to the folder that holds the mode folders
  (`<mode>/2-<mode>_<study>_BatchCorrection/...`, built from `study_id` and `lc_mode`), which is the top folder of a
  data delivery package and the Step 1 output folder at the lab. The sample mapfile is named by file name. The
  compound database files and the RT / ionization-mode prediction file are said to be not part of a data delivery.
  The same locations are used in `run_info.txt` ([database], [inputs], [versions], [added columns]); no lab paths.
* Databases: one line per database (contents, source and release) from each library's README, in place of the
  internal file names; the file names and md5 stay in each `run_info.txt`.
* Settings: the two-column value table (labels and values as in `run_info.txt`) now lists only the settings that act
  in this run; a second table gives the unit and meaning of each. The WGCNA settings (when Step 1 feature groups are
  used) and `maximum_isotopes` (passed to the package but not used in its calculations) are named below the tables.
* RT / ionization-mode predictions: model types and cross-validation are stated in the README from the prediction
  release's files (RT: Retip xgboost and, for C18pos, the 2-step model; ionization mode: random forest).
* Also: ACN and Hac defined and multiply charged bare ions listed in the `Adduct` row; the detection filter of the
  annotated Step 1 table given in the `Overall_detected_pct` row; the method document located in the public
  repository; the `DATA_DICTIONARY.md` counts said to cover the whole database file; intermediate files marked as
  kept at the lab and not part of a data delivery (README layout and files, and `run_info.txt` [files]).
* The xlsx is unchanged (cell values identical, HMDBEndoDB.LipidsByFormula, C18pos and C18neg, 1.9.4 vs 1.9.5).

## Documentation

* `README.md`, `NEWS.md` and `docs/`: study IDs, test-run numbers and lab paths removed. Earlier entries name the
  studies their measurements come from as test study A, B and C; example file names use `CLU0000`. The `AMAP` sample
  type is no longer in the mapfile example. The compiler note of the installation section is now an instruction.

# CLUES.xMSannotator 1.9.4

## MultiDB runscript: the generated README is a full column dictionary

* The mode README section "xlsx columns" now has one row per column (no grouped
  rows) with six fields: type, where the value comes from (file, step,
  function), how it is made, its values (blank vs 0), and its use and limits.
  Grouped by origin: xMSannotator annotation, RT and ionization-mode
  predictions, MS2, database METADATA (still described in
  `DATA_DICTIONARY.md`), isomer score and rank, Step 1 feature quality and
  feature group. The former sections "Columns added to the Stage 4b rows" and
  "Isomer score and rank" are folded into these tables.
* Run values are written in: `time_tolerance`, `mass_tolerance`, adduct
  weight, `filter_by`, the minimum score for these settings, the number of
  injections annotated, and from the prediction folder's `model_summary.csv`
  the RT model, standards, cross-validated errors, window95, void time and
  the ionization model's standards, detected count and AUC.
* New in the text: the `score` formula; the `Confidence` evidence rules and
  the effect of `filter_by`; how `p_detected` was trained (label, model) and
  its limit (it does not separate compounds that have library MS2 spectra);
  every `rt_esi_no_prediction_reason` value; the void-time clipping of
  `rt_pred_within_w95` and `isomer_rt_term`; the MS2 purity and spectrum
  definitions; the Step 1 quality columns written out (were only listed),
  with the `_CV` columns marked as uncorrected.
* The xlsx, Stage files and `run_info.txt` (apart from versions and md5) are
  unchanged (22 tasks, test study A (C18), bundle v261119).

# CLUES.xMSannotator 1.9.3

## MultiDB runscript: no internal test-run number in the generated README

* The isomer-score bullet of the mode README said "Weights from run <number>", a CLUES
  test-run number that means nothing to a recipient of a data delivery. It now
  reads "Weights calibrated on <study> C18 (out-of-fold; ...)". No other change;
  the xlsx is identical (PFAS pos, 1.9.2 vs 1.9.3, 4,045 rows).

# CLUES.xMSannotator 1.9.2

## MultiDB runscript: the generated README describes every xlsx column

* The mode README (`<mode>-<study>_xMSannotator_README.md`) has a new section,
  "xlsx columns": every column of the xlsx in file order, with its source
  (xMSannotator, database, runscript, Step 1) and content. The feature table
  QA columns are listed by name as joined in this run, with the Step 1 README
  that describes them. Before, the README described only the columns the
  runscript adds and pointed to `docs/Stage5_Output_Reference.md`, which is
  not in the delivery package and does not list `peak` or `n_rt_clusters`.
* The "Files" bullets no longer point to the repository docs for the columns,
  and say that the DB file's `name`, `molecular_formula` and
  `monoisotopic_mass` are `Name`, `Formula` and `MonoisotopicMass` in the xlsx.
* The list of joined feature table QA columns is defined once, before the
  README, and used by both. The xlsx, `run_info.txt` contents other than md5s
  and versions, and the Stage files are unchanged.

# CLUES.xMSannotator 1.9.1

## Job script: 64 GB per task (was 128 GB)

* `run_CLUES_xMSannotator.sh`: `#SBATCH --mem=64G`. The largest measured task
  for all databases of a bundle on test study A (C18, 1,058 injections, Step 1
  feature groups, 10 workers) peaked at 16.3 GB (NormanNetwork pos, bundle
  v261117) and 13.4 GB (CPDat pos, v261119), measured on macOS. The 10 workers
  are threads of one R process. 128 GB per array task reserved about 2.8 TB
  for a 22-task bundle. No other change.

# CLUES.xMSannotator 1.9.0

## MultiDB runscript: no isomer rank without RT / ionization-mode predictions

* Without `rt_esi_prediction_dir` the isomer score is not computed. Before,
  the RT and ionization terms were 0 for every isomer, so `isomer_rank`
  ordered isomers by `total_references` alone. Now `isomer_rank`,
  `isomer_score`, `isomer_score_noref`, `isomer_rt_term`, `isomer_ion_term`
  and `isomer_ref_term` are blank (NA). `isomer_group_n` is still filled,
  and the column set is unchanged.
* `run_info.txt` has `isomer_rank: computed` or `not computed (...)` under
  `[added columns]`. The generated README says the columns are blank
  without predictions and which case the run is.
* With `rt_esi_prediction_dir` set, the output is unchanged.
* Docs: `docs/Stage5_Output_Reference.md`, `readme.md` and the
  `rt_esi_prediction_dir` comment in `run_CLUES_xMSannotator.sh`.

# CLUES.xMSannotator 1.8.0

## MultiDB runscript: library data dictionary in the output

* `xMSannotator_CLUES_MultiDB_Runscript.R` copies `DATA_DICTIONARY.md` from
  the folder of the database's METADATA file (the library folder of the
  bundle, e.g. `xMSannotator_Libraries_v261117/9-BloodExposome/`) into the
  database's output folder `<File_name_out>/`, unchanged. It describes the
  database's own columns (DB file and METADATA file). `run_info.txt` records
  its source and md5 (`data_dictionary:` under `[database]`, and under
  `[files]`); the generated README lists it.
* Optional: bundles without the file (v261115 and earlier) give no copy and
  `data_dictionary: none (...)` in `run_info.txt`. Annotation results are
  unchanged.

# CLUES.xMSannotator 1.7.0

## Output: no duplicated mz / time columns

* `advanced_annotation()`: the feature ID is joined by `peak` from a lookup
  that also holds each peak's `mz` and `time` (kept for the (mz, time)
  fallback join). Those copies came through the `peak` join as well, so the
  Stage files and the runscript xlsx had `mz.x` / `mz.y` and `time.x` /
  `time.y` with identical values (test study A: 374,209 of 374,209 rows).
  The `peak` joins (`safe_join_feature_id()`, both Stage 1 files) now take
  only `peak` and the ID column.
  * Stage 2, 3, 4a, 4b, 5 and the xlsx: `mz`, `time` (were `mz.x`, `time.x`;
    `mz.y`, `time.y` removed). Stage 1 files: `mz`, `rt` (the lookup's `time`
    copy, equal to `rt`, removed). Values unchanged.
  * Code reading `mz.x` / `time.x` must read `mz` / `time`. The MultiDB
    runscript already reads `time.x` or else `time`.

# CLUES.xMSannotator 1.6.0

## Runscripts: Schymanski level column (no package code change)

* MultiDB runscript, Section 8: new column `schymanski_level`, placed after
  `Confidence`, restating it on the Schymanski et al. (2014) scale
  (doi:10.1021/es5002105). `Confidence`, scores and rows are unchanged.
  * `4a` = Confidence 3 (isotope rows and an adduct, module and RT coherent);
    `4b` = Confidence 2 (two or more adducts, coherent); `5` = Confidence 1
    (single M+H / M-H) and 0; `1` = Confidence 4 (`boosted_compounds`).
  * 4a / 4b split Level 4 (molecular formula) by the evidence used; the split
    is this pipeline's, not part of the 2014 scheme.
  * On test study A, features whose best annotation is Confidence 3 or 2
    carry one formula at that level in 94.8-98.0% of cases (per feature and
    database); Confidence 1 and 0 in 80.9-92.0%.
  * Level 1 (Step 2 standards) and Level 2a (Step 3 MS2 matches) are not
    joined into this column.

## Documentation

* `docs/Stage5_Output_Reference.md`: new section listing the columns the
  MultiDB runscript adds to the xlsx (1.4.0 prediction and MS2 columns,
  METADATA, 1.5.0 isomer score and rank, 1.6.0 `schymanski_level`), and a
  `schymanski_level` column in the confidence table.
* `readme.md`, `docs/README.md`: Schymanski level note and runscript
  descriptions updated.

# CLUES.xMSannotator 1.5.0

## Runscripts: isomer score and rank (no package code change)

* MultiDB runscript, Section 8: after the METADATA join, seven columns score
  and rank the isomers of each annotation. Rows, confidence and scores are
  unchanged.
  * An annotation is one (`compound_id`, `rt_cluster`). All its rows (adducts,
    isotopes) get the same values, so the rank belongs to the compound, not to
    a feature.
  * Isomers are annotations with the same `Formula` and the same set of
    features. On test study A (20 database runs) xMSannotator gave such
    annotations identical confidence and score in every case, and isomers that
    shared a feature always shared the whole feature set.
  * Terms, from the annotation's most intense row, each centred on the group
    mean (a missing value counts as the group mean):
    * `isomer_rt_term`: -0.5 (RT error / sigma)^2, sigma = window95 / 1.96.
    * `isomer_ion_term`: ln(`p_detected`).
    * `isomer_ref_term`: ln(`total_references` + 1). Blank counts (library
      bundle v261115: no PubChem CID) and formula rows that sum several
      structures count as missing.
  * `isomer_score` = 1 x RT + 1 x ionization + 0.5 x references (new setting
    `isomer_score_weights`, Section 6). `isomer_score_noref` leaves the
    references out. `isomer_rank` is the rank of `isomer_score` in the group
    (1 = best, ties share the rank). `isomer_group_n` counts the group; with no
    isomer the score columns are empty.
  * Calibration (test study A, C18, out-of-fold predictions):
    * The score puts the true isomer alone first 607 / 775 times (Level 1
      standards) and 119 / 174 (Level 2a MS2 matches, not standards).
    * A sequential rank (RT window, then `p_detected`, then references) did
      this 512 and 90 times.
    * Weights fitted by conditional logistic regression gave references 0.54
      and 0.46.
    * Both truth sets are well-studied compounds, so the reference weight may
      be too high for obscure ones.

# CLUES.xMSannotator 1.4.0

## Runscripts: prediction and MS2 columns (no package code change)

* MultiDB runscript, Section 8: before the METADATA and feature joins, the
  Stage 4b rows get these columns. Rows, confidence and scores are unchanged.
  * **RT and ionization-mode predictions, by `compound_id`:** from the
    reference-library folder `predictions/<release>/xmsannotator_<bundle>/`.
    This is a new optional argument 11 (`rt_esi_prediction_dir` in
    `run_CLUES_xMSannotator.sh`). The columns are `rt_pred_sec`,
    `rt_pred_min_sec` / `rt_pred_max_sec` (formula rows: the range of the member
    structures), `rt_pred_source`, `rt_pred_error_sec`, `rt_pred_within_w95`,
    `p_detected`, `is_rt_standard` and `rt_esi_no_prediction_reason`.
  * **Step 1 Stage 4 MS2, by `feature_id`:** from
    `4-<mode>_<study>_MS2_Extraction/<mode>-<study>_MS2_Features.txt`. The
    columns are `ms2_status` (`none` when no MS2 scan matched), `has_ms2`,
    `ms2_n_peaks`, `ms2_n_files`, `ms2_best_purity` and `ms2_spectrum_method`.
  * Without the predictions or the MS2 file, these columns are NA.
    `run_info.txt` and the README record the files, with their md5.

# CLUES.xMSannotator 1.3.0

## Runscripts: output layout (no package code change)

* MultiDB runscript output is one step folder per mode with one subfolder per
  database: `<mode>/7-<mode>_<study>_xMSannotator/<File_name_out>/`. Before,
  each database had its own `<mode>/7-<mode>_<study>_<DB>_CLUES_Annotation/`
  folder (1.2.2). Each database folder holds:
  * the xlsx (unchanged content);
  * `run_info.txt`: database and METADATA files with md5, mapfile, inputs,
    package / R / runscript versions, every setting, row counts and run time;
  * `intermediate/`: the advanced_annotation() Stage files, gzipped after the
    xlsx is written. Each original is removed only after its decompressed copy
    is byte-identical.
* Every task writes `<mode>-<study>_xMSannotator_README.md` in the step folder,
  covering layout, files, databases, inputs, versions and settings. The content
  is the same from every task of a mode, and it is written to a temporary file
  and renamed.
* The skip-if-exists check looks for the xlsx in the new location. Outputs in
  the 1.2.2 layout are not detected or moved.

# CLUES.xMSannotator 1.2.3

## Bug fixes

* `get_data_and_score_for_chemical()` (Stage 3 chemical scoring): when the
  rows selected for a compound span more than `max_diff_rt` (rounded), the
  table was reordered with `cbind(m[, 2:11], m[, 1], m[, 12:14])`. That code is
  inherited from xMSannotator 1.3.2 and assumes 14 columns, but the table has
  12. Any compound reaching this branch stopped the whole run with "undefined
  columns selected". The columns are now selected by name, in the order the code
  already assigned. Found with the 2026-11-12 database bundle on test study A, C18pos
  (PharmMet and NormanNetwork). Runs that never reached this branch are
  not affected.
* MultiDB runscript, Section 8: the Stage 4b (or 5) file is read back after
  turning write.table's escaped quote (`\"`) into a doubled quote (`""`), which
  read.table accepts. Before, a compound name containing a double quote
  (NormanNetwork `Myricitrin 2"-O-gallate`) merged the following 12,174 rows into
  one field. The Excel export then failed on the 32,767-character cell limit. A
  shorter merged field would have exported without error and lost the rows.
  Files without such a quote read as before (13 outputs compared).

# CLUES.xMSannotator 1.2.2

## Runscripts (no package code change)

* `run_CLUES_xMSannotator.sh`:
  * Paths come from one `study_dir`, as in the HighResolutionExposomics_Workflow
    Step 1-3 job scripts: Step 1 output from `<study_dir>/2-Data_Extraction/<lc_mode>/`,
    sample mapfiles from `<study_dir>/1-mzML/<lc_mode>/`. `output_dir` and
    `mapfile_dir` remain as optional overrides. The script stops if either
    folder or `db_mapfile` is missing.
  * `module load R/4.5.2` (was R/4.4.0).
  * `r_script` points to the runscript in the cluster's shared xMSannotator folder
    (was the older shared scripts folder).
  * A failing `Rscript` now prints the "FAILED: Task ..." summary. Before, `set -e`
    ended the script before the summary.
* `xMSannotator_CLUES_MultiDB_Runscript.R`: the per-database output folder is
  `<mode>/7-<mode>_<study>_<DB>_CLUES_Annotation/` (was `4c-`), after the Step 1-3
  folders 4- (MS2 extraction), 5- (confirmed compounds) and 6- (MS2 matching).
  Folders written by earlier versions are not renamed or detected. The
  debug paths follow the study folder layout.

# CLUES.xMSannotator 1.2.1

## Bug fixes

* Adduct table corrected (`sample_adduct_table` in `R/sysdata.rda`, the
  default of `advanced_annotation()` and `get_default_adduct_table()`; the
  exported `adduct_table` dataset; `tests/testthat/test-data/adduct_table.parquet`).
  The values come from xMSannotator 1.3.2 unchanged. Every `mass` recomputed
  from the adduct formula (enviPat 2.6 monoisotopic masses, proton 1.007276;
  same values as HighResolutionExposomics_Workflow 7-Data_Annotation 0.3.0,
  `LC-HRMS/adduct_table.csv`):
  * `M+H-H2O` -17.0027 -> -17.003289 (the old value is the OH radical mass,
    without the electron left by the proton), `M+H-2H2O` -35.012676 -> -35.013853
    and `2M+3H2O+2H` 56.04448 -> 56.046246 (water taken as 17.0027 + proton =
    18.009976 instead of 18.010565), `M-H2O-H` -19.01839 -> -19.017841 (the
    hydrogen atom subtracted instead of the proton). Errors of 0.55-1.77 mDa, about
    3-5 ppm at m/z 150-200.
  * `charge` of `M+2K+H` 1 -> 3 and of `M+IsoProp+Na+H` 1 -> 2 (their masses
    were already those of the 3+ and 2+ ions).
  * 64 other masses change by <= 0.012 mDa (rounding).
* `docs/xMSannotator_Input_Formats.md`: the custom adduct-table examples gave
  `M-H2O+H` -17.026549 (the mass of NH3, not of water); now `M+H-H2O`
  -17.003289, the package's name, so `remove_water_adducts()` recognises it.
  `M-H2O-H` -19.01839 -> -19.017841.
* `test-data/simple_annotation_sample/expected.parquet` regenerated with the
  corrected table (729 -> 907 rows; the 705 rows of unchanged adducts are the
  same apart from `expected_mass` moving by <= 9e-6 Da).

## Effect on results

Results are not comparable with 1.2.0 runs that search a water-loss adduct.
Both CLUES runscripts search `M+H-H2O` (positive) and `M-H2O-H` (negative).
Measured with the MultiDB runscript on test study B (C18; confirmed library as
database, Step 1 Stage 3 groups, 1.5 ppm):

* Stage 1 water-loss matches 144 -> 693 (C18pos) and 59 -> 578 (C18neg); the
  old 0.55-0.59 mDa error exceeds 1.5 ppm below m/z ~390, so low-mass
  water-loss ions were not found before. Matches of the other adducts unchanged.
* The true compound ranks first at 164 / 208 (was 165) and 191 / 256 (was 198)
  confirmed features; precision of Confidence >= 2 annotations 0.553 (was 0.607)
  and 0.529 (was 0.537). Most of the change: the water-loss ion of a compound
  has the same formula as the [M+H]+ / [M-H]- of a compound with one H2O less
  (malic / fumaric acid, cis-aconitic / 2,5-furandicarboxylic acid), which mass
  cannot separate; the old error kept them about 3 ppm apart.

# CLUES.xMSannotator 1.2.0

## New features

* `advanced_annotation()` gains `feature_groups`: a data frame of `feature_id`
  and `group`, e.g. the feature groups written by Step 1 Stage 3
  (HighResolutionExposomics_Workflow v1.7.0, `*_Feature_Groups.txt`). When
  given, WGCNA peak modules and retention-time clusters are not computed: each
  group is one module and every peak has `rt_cluster` 1, so isotope candidates
  are limited by `time_tolerance` only. Needs `feature_id_column`; every peak
  must have a group. On test study B (about 10,000 features x 347 injections) a run
  took about 30 s instead of 11-17 min, and precision against the confirmed
  library differed by at most 0.01. `NULL` (default) leaves the output unchanged.

## MultiDB runscript (`inst/scripts/xMSannotator_CLUES_MultiDB_Runscript.R`)

Results are not comparable with runs made with the 1.1.0 runscript.

* Reads the Step 1 Stage 3 feature groups when the file exists
  (`3-<mode>_<study>_Feature_Grouping/<mode>-<study>_Feature_Groups.txt`); their
  feature IDs then define the feature set and the `fc_threshold` argument is not
  applied. Without the file, the fold-change filter and WGCNA run as before.
* New defaults: `filter_by` M+H / M-H (was `NULL`), weight 5 for M+H / M-H
  (was 1), `mass_tolerance` and `isotope_mass_tolerance` 1.5e-6 (were 5e-6 and
  7.5e-6), `time_tolerance` 2.5 s (was 10). Chosen on test study B (C18pos/C18neg)
  against the CLUES confirmed library; the evidence is in the Section 5 and 6
  comments.
* Selects the `*_Untargeted_RAW_Feature_Table_*.txt` file in the Unadjusted
  folder. Step 1 v1.3.2+ also writes the injection QC flags there, so the
  previous `.txt` pattern passed two files to `fread()`, which failed.
* Feature metadata columns in the exported table updated to Step 1 v1.6.0 names
  (earlier names still used when present); adds `rtmin`, `rtmax` and
  `feature_group`.

## Example runscript and SLURM wrapper

* `xMSannotator_CLUES_Runscript_Example.R`: new `feature_groups_path` (Step 1
  Stage 3 groups file; `NULL` falls back to the `fc_threshold` filter and
  WGCNA), and the MultiDB runscript's settings: `filter_by` M+H / M-H, weight 5,
  1.5 ppm mass and isotope tolerance, 2.5 s, Step 1 v1.6.0 metadata columns.
* `run_CLUES_xMSannotator.sh`: comments only (groups file, `fc_threshold` use,
  memory per task).
* Documentation: `feature_groups` in the Workflow reference, Input Formats,
  pre-processing guide and Stage 5 reference; readme links `NEWS.md`.

# CLUES.xMSannotator 1.1.0

## Results are not comparable with 1.0.0

Several changes alter Stage 4 output on the default settings. Confidence levels
produced by 1.1.0 should not be compared with those from 1.0.0; a difference
between versions will otherwise read as a change in data quality.

* `filter_by` now defaults to `NULL` (was `c("M-H", "M+H")`). Whether
  `filter_by` is set switches the confidence rules: with a primary ion named, a
  compound lacking it caps at Confidence 1 and isotope evidence promotes only to
  2; with `NULL`, isotope evidence can reach Confidence 3. On one test dataset
  this alone moved Level 3 from 40 to 136 compounds. Set
  `filter_by = c("M-H", "M+H")` to restore the previous behaviour.
* The coherence step keeps the best-supported module (Confidence, then row
  count, then a primary ion, then summed intensity) instead of the module with
  most rows. The old rule tied in most multi-module groups and then fell back to
  the alphabetical order of module labels, which systematically discarded the
  M+H row.
* Confidence is capped per group coherent in both module and retention time,
  not per compound, so one compound's rows no longer inherit a verdict from a
  peak elsewhere in the chromatogram.
* The isotope intensity window is centred on the theoretical abundance
  (symmetric `1 +/- intensity_deviation_tolerance`); it previously favoured
  isotopes reading stronger than theory.
* The 100x isotope boost applies only when the isotopes belong to the module
  that won the scoring.
* Retention-time clusters are bounded by the time tolerance from their anchor,
  so rows at the far end of a long chain of close peaks are no longer dropped
  unscored.
* `mass_defect_tolerance` is now in Da: how far the charge-corrected isotope
  spacing may sit from a whole isotope step. The previous comparison of binned
  indices discarded the M+1 peak for about a third of compounds. Values >= 0.5
  disable the check, and `compute_isotopes()` now warns when given one, since
  that is the likely result of a script written for the old units (the shipped
  runscripts used 5; they now use 0.02). The `compute_isotopes()` default
  changes from 0, which now rejects every isotope, to 0.1, matching
  `advanced_annotation()`.

## New features

* **Permanently charged compounds.** The compound table accepts an optional
  integer `charge` column. Compounds with a non-zero charge are matched only as
  their bare ion (`[M]+`, `[M]+2`, `[M]-`, ...) at `monoisotopic_mass / |z|`,
  and isotope detection uses the ion's charge. When `charge` is supplied,
  neutral compounds are no longer matched at their neutral mass ("M").
  **Tables without a `charge` column behave as before**: "M" matches are kept,
  because databases such as HMDB list permanently charged compounds (choline,
  for example) at their ion mass under a sign-less formula, and "M" is the only
  adduct that finds them. A message notes when this applies.
* `advanced_annotation(charge_type = "pos" | "neg")` drops compounds of the
  opposite charge sign; `filter_compounds_by_polarity()` applies the same rule.
* `multi_rt_clusters` (default `FALSE`): annotate every retention-time cluster
  a compound matches, each with its own confidence, instead of choosing one.
  Validated against authentic-standard confirmations on test study C: recall of the
  confirmed feature rose from 30 to 55 of 72. Output roughly doubles, almost
  entirely as Confidence 0. Untested in combination with
  `redundancy_filtering = TRUE`.
* `n_rt_clusters` is reported in Stage 4a/4b: how many candidate retention times
  each compound was chosen from. Confidence 3 rates rise with this count, so it
  indicates how much a given annotation can be trusted.
* `isotope_ratio_dev` (observed vs theoretical isotope intensity) is retained in
  Stage 2.
* `clustering_seed` (default 12345) pins the peak-module clustering seed rather
  than relying on a WGCNA default.

## Bug fixes

* `multilevelannotationstep4` no longer duplicates the "M" adduct row when the
  adduct table already contains it.
* `identify_isotopologues` handles charge-suffixed formulas, and uses the
  electron-corrected ion mass for bare ions.
* `boost_confidence_of_IDs()` matches on the base compound id when ids are
  qualified by retention-time cluster.
* The example runscript reads delimited-text databases and joins feature-table
  QC columns using `feature_id_column`.

## Known issues

* The end-to-end `advanced_annotation` tests, and several `get_chemscore` and
  integration-utility tests, error on this release as they did on 1.0.0 (13
  tests in total). They have not been fixed here.
