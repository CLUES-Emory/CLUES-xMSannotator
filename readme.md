![GitHub R package version (branch & subdirectory of monorepo)](https://img.shields.io/github/r-package/v/CLUES-Emory/CLUES-xMSannotator/main?filename=DESCRIPTION)

# CLUES.xMSannotator

An updated fork of [RECETOX/recetox-xMSannotator](https://github.com/RECETOX/recetox-xMSannotator) for automated annotation of untargeted mass spectrometry data, maintained by [CLUES-Emory](https://github.com/CLUES-Emory).

**Lineage:** [kuppal2/xMSannotator](https://github.com/kuppal2/xMSannotator) (original) &#8594; [RECETOX/recetox-xMSannotator](https://github.com/RECETOX/recetox-xMSannotator) (refactored) &#8594; **CLUES-Emory/CLUES-xMSannotator** (this repo)

## Documentation & Examples

### Guides

| Document | Description |
|----------|-------------|
| [Pipeline Workflow Reference](docs/xMSannotator_Workflow.md) | Complete 5-stage pipeline reference with scoring formulas, parameter guide, and troubleshooting |
| [Input File Formats](docs/xMSannotator_Input_Formats.md) | API-level specification for all input tables, parameters, and working examples |
| [Input Data Pre-Processing](docs/advanced_annotation_input_formatting.md) | XCMS feature table, sample mapfile, and compound database formats with pre-processing steps |
| [Stage 5 Output Reference](docs/Stage5_Output_Reference.md) | Column definitions for the primary output file |
| [Release notes](NEWS.md) | Changes by version (1.1.0 onward) |
| [Changelog](docs/CHANGELOG.md) | Dated changes, bug fixes, and new features |

### Example Scripts

| Script | Description |
|--------|-------------|
| [Example Runscript](inst/scripts/xMSannotator_CLUES_Runscript_Example.R) | Complete single-database annotation workflow; reads Step 1 Stage 3 feature groups when `feature_groups_path` is set |
| [Multi-DB Runscript](inst/scripts/xMSannotator_CLUES_MultiDB_Runscript.R) | SLURM array job script for multi-database annotation; reads Step 1 Stage 3 feature groups when the file exists, otherwise WGCNA. Adds RT / ionization predictions and MS2 status (1.4.0), an isomer score and rank (1.5.0; blank without the predictions, 1.9.0) and `schymanski_level` (1.6.0) to the xlsx; see [Output Column Reference](docs/Stage5_Output_Reference.md#columns-added-by-the-multidb-runscript-xlsx) |
| [SLURM Wrapper](inst/scripts/run_CLUES_xMSannotator.sh) | Bash/SLURM submission script for dual-polarity batch jobs |

### recetox-xMSannotator Developer & Legacy Docs

| Document | Description |
|----------|-------------|
| [Developer Documentation](docs/developer_documentation.md) | Setup, code style, and testing framework |
| [Testing](docs/testing.md) | testthat/patrick testing and code coverage |
| [Modifications](docs/modifications.md) | Changes vs. original xMSannotator |
| [Refactoring Patterns](docs/refactoring.md) | Design patterns used during refactoring |
| [Possible Issues](docs/possible_issues.md) | Known issues from the original codebase |
| [Research Reproducibility](docs/research_reproducibility.md) | Online data dependencies affecting reproducibility |

## Pipeline Overview

<p align="center">
  <img src="docs/xMSannotator_Workflow.png" alt="xMSannotator annotation workflow" width="600">
</p>

***Figure 1. Overview of the xMSannotator annotation workflow.** The pipeline takes a peak table, compound database, and adduct table as inputs and proceeds through six stages: (1) brute-force mass matching within ppm tolerance, (1.5) WGCNA co-abundance network analysis with RT sub-clustering (or precomputed feature groups via `feature_groups`), (2) theoretical isotope envelope matching via enviPat, (3) multi-evidence chemical scoring combining adduct count, correlation, isotope confirmation, and RT coherence, (3b) pathway enrichment using Fisher's exact test, (4) confidence assignment (0–3) via decision-tree classification with module and RT coherence filtering, and (5) redundancy filtering to resolve multi-compound matches per feature. User-verified compounds supplied via the boosted_compounds parameter receive Confidence 4. The final output is a curated annotation table with confidence levels, chemical scores, and match categories.*

The annotation pipeline runs through five stages via `advanced_annotation()`. See the [Pipeline Workflow Reference](docs/xMSannotator_Workflow.md) for full algorithmic details, scoring formulas, and parameter guidance.

1. **Stage 1 - Mass Matching**: Matches observed m/z values to compound databases across all specified adducts. Assigns peaks to correlation-based modules and RT clusters (WGCNA), or takes the modules from `feature_groups` (one module per group, RT cluster 1).
2. **Stage 2 - Isotope Detection**: Identifies isotopic peaks (M+1, M+2, etc.) based on mass differences, intensity ratios, and RT agreement.
3. **Stage 3 - Chemical Scoring**: Scores each compound annotation using adduct correlation evidence, module membership, and isotope support. Optionally integrates pathway enrichment (HMDB or custom).
4. **Stage 4 - Confidence Assignment**: Assigns confidence levels (0-4) based on adduct evidence, isotope detection, RT coherence, and module coherence. Enforces hard evidence requirements via a post-hoc cap (see [Confidence Levels](#confidence-levels)). Identifies isotopologues (e.g., 13C, 15N substitutions). Adds `Confidence_Level` text labels to output. Outputs Stage4a (all rows) and Stage4b (coherent rows only); Stage 5 uses Stage4b.
5. **Stage 5 - Redundancy Filtering (opt-in)**: When `redundancy_filtering = TRUE`, resolves features matched to multiple compounds to a single row per `(mz, time)`. Off by default — `Stage4b_confidence_levels.txt` is the canonical final output, since Stage 5's deletion of losing-compound rows can orphan the secondary adduct and isotope evidence that other compounds' confidence values were computed from.

All intermediate results are saved as tab-delimited text files (`Stage1_*.txt` through `Stage4b_*.txt`) for inspection. `Stage5_curated_results.txt` is produced only when `redundancy_filtering = TRUE`.

## Confidence Levels

<p align="center">
  <img src="docs/confidence_levels_v2.png" alt="Overview of confidence level requirements" width="600">
</p>

***Figure 2. Overview of confidence level requirements.** Annotations are first classified into Confidence 0–3 via an initial decision tree (A), optionally upgraded based on corroborating isotope and adduct evidence (B), then subject to a post-hoc evidence ceiling (C) that can raise or lower the final assignment. Note: Level 4 assignments correspond to Schymanski Level 1 confidence levels. Levels 3 and 2 can be considered Schymanski Level 4. Level 1 and lower are consistent with Schymanski Level 5.*


Each annotation receives a numeric `Confidence` level (0-4) and a human-readable `Confidence_Level` label in all output files. The final confidence is determined by hard evidence requirements enforced after all internal scoring steps.

| Level | Label | Evidence Required |
|-------|-------|-------------------|
| 4 | Confirmed | User-confirmed compound (via `boosted_compounds` parameter) |
| 3 | High | Isotope rows (M+1, M+2, etc.) + 1 or more base adducts + module/RT coherent |
| 2 | Medium | 2+ distinct base adducts + module/RT coherent (no isotopes required) |
| 1 | Low | Single primary adduct match (default: M+H or M-H) |
| 0 | None | Single non-primary adduct, incoherent multi-row evidence, or no match |

**Module coherence**: When a compound has annotations in multiple peak modules, only the rows from the most-represented module are used for evidence evaluation. This prevents stray matches in unrelated modules from inflating confidence.

**RT coherence**: All adduct and isotope rows for a compound must fall within `time_tolerance` of each other to qualify for Confidence 2 or 3.

**Primary adducts**: The `level1_primary_adducts` parameter (default: `c("M+H", "M-H")`) controls which adducts qualify for Confidence 1 as a single match. This is independent of `filter_by`, allowing `filter_by = NULL` for equal scoring while still requiring primary ion evidence for Level 1.

For the complete confidence decision tree with worked examples, see the [Pipeline Workflow Reference](docs/xMSannotator_Workflow.md#stage-4--confidence-assignment).

**Schymanski level (MultiDB runscript, 1.6.0)**: the xlsx written by the MultiDB runscript has a `schymanski_level` column after `Confidence`: Confidence 3 = `4a`, 2 = `4b`, 1 and 0 = `5`, 4 = `1` (Schymanski et al. 2014, doi:10.1021/es5002105). Level 4 (molecular formula) is split by the evidence used; 4a / 4b are this pipeline's split, not part of the 2014 scheme. `Confidence` is unchanged. Level 1 (authentic standards) and Level 2a (MS2 library matches) from the HighResolutionExposomics workflow are not joined into this column.

## Summary of CLUES-Emory Changes

Bug fixes, new features, and code cleanup were completed using [Claude Code](https://claude.ai/claude-code) with Claude Opus.

### New Features
- **Custom pathways**: unified pathway scoring supports both HMDB and user-provided pathway databases via `pathway_mode` parameter
- **Compound ID support**: string compound IDs (e.g., "HMDB0000001") flow through the entire pipeline and appear in all output files
- **Feature ID passthrough**: `feature_id_column` parameter preserves custom feature identifiers (e.g., "C0001") through all stages
- **External feature groups**: `feature_groups` parameter takes precomputed feature groups (e.g. Step 1 Stage 3 MCL groups) in place of WGCNA modules and RT clusters, so clustering runs once per study instead of once per database
- **Confirmed compounds**: `boosted_compounds` parameter boosts confidence of confirmed annotations to level 4 (Confirmed), with flexible mz/rt proximity matching
- **Isotope mass tolerance**: separate `isotope_mass_tolerance` parameter for ppm-based filtering of isotope matches
- **Isotopologue identification**: post-confidence step uses `enviPat` to identify which specific isotope substitution each isotope peak corresponds to (e.g., 13C:1 vs 15N:1 for M+1 peaks), adding `isotopologue` and `isotopologue_quality` columns to output
- **Evidence-based confidence**: hard evidence requirements enforced via post-hoc cap — Confidence 3 requires isotope evidence, Confidence 2 requires multiple adducts, Confidence 1 requires a primary ion match (see [Confidence Levels](#confidence-levels))
- **Confidence labels**: `Confidence_Level` text column (None/Low/Medium/High/Confirmed) added to all output files
- **Primary adduct parameter**: `level1_primary_adducts` controls which single-adduct matches qualify for Confidence 1 (default: M+H, M-H), independent of `filter_by`
- **Module coherence filtering**: compounds spanning multiple peak modules are filtered to the largest module group before confidence evaluation, preventing stray matches from inflating confidence. Stage 4 outputs split into Stage4a (all rows) and Stage4b (coherent only)
- **Stage 4b as default final output**: `redundancy_filtering` defaults to `FALSE`, making `Stage4b_confidence_levels.txt` the canonical user-facing output. Stage 5 (one row per `(mz, time)` via destructive deletion of losing-compound rows) is opt-in via `redundancy_filtering = TRUE` for users who specifically want a single-annotation-per-peak view
- **Stage outputs**: all intermediate results saved as tab-delimited text files (Stage1 through Stage4b, plus Stage5 when opted in) for inspection
- **Adduct/isotope summaries**: console output summarizing adduct detection and isotope detection after each step
- **Abundance checks**: configurable `multimer_abundance_check` and `MplusH_abundance_ratio_check` parameters

### Bug Fixes
- Replaced `rcdk` (Java/rJava dependency) with `enviPat` for isotope pattern calculations, eliminating the rJava dependency entirely (no JDK, `JAVA_HOME`, or `R CMD javareconf` required)
- Removed false Confidence 2 assignments for compounds without corroborating evidence (unconditional score boost and score-proxy isotope detection)
- Fixed confidence assignment bugs: dead code in non-filter adduct path (always-FALSE condition), score zeroing preventing confidence boosts, forward-iterating row deletion in `apply_multimer_rules()`, NULL adduct weights, unreachable guards, fragile column deletion by position, hardcoded column indices, `cbind()` type coercion, inconsistent early-return confidence types
- Fixed chemical scoring: hardcoded RT tolerance now uses parameter, NA rows from empty results, duplicate rows from per-row instead of per-compound processing, isotope rows incorrectly removed by `na.omit()`
- Fixed isotope handling: isotopes now preserved through chemical scoring with 100x score boost, Stage 2 output column headers and file creation
- Fixed crash on charged molecular formulas (e.g., `C12H14N2+2` for Paraquat) after rcdk to enviPat migration
- Fixed `feature_id_column` validation error with non-numeric IDs, duplicate feature_id columns in stage outputs, Stage 5 output creation, `rm()` warnings in `get_confidence_stage4()`

### Code Cleanup
- Consolidated helper functions from standalone files (`get_confidence_stage2.R`, `group_by_rt_histv2.R`) into `chemscore_helpers.R` and deleted the originals. Removed truly dead code files not used by `advanced_annotation()` workflow (`multilevelannotationstep2.R`, `get_chemscorev1.6.71.R`, `compute_confidence_levels.R`)
- Removed experimental permutation-based p-value testing (~650 lines, never production-ready)
- Removed all `setwd()` calls from pipeline functions, replaced with `file.path()` absolute paths
- Removed unused `ISgroup` column, redundant `time.y` column, redundant `forms_valid_adduct_pair` filter, and `remove_tmp_files()` auto-cleanup
- Added roxygen2 documentation to 13 exported functions that lacked man pages

## Installation (R 4.5.2)

The SLURM wrapper `run_CLUES_xMSannotator.sh` runs `module load R/4.5.2`. Install into that R from an interactive session
on the cluster:

```bash
srun -p clues -c 1 -n 1 --mem 32000 --pty bash
module load R/4.5.2
R
```

Without write access to the site library, `install.packages()` offers to create a personal library. The SLURM jobs must
see the same library, which they do when it is your account's default `R_LIBS_USER`.

```r
# 1. Installers
install.packages(c("BiocManager", "remotes"))

# 2. Dependencies. From Bioconductor: Rdisop (used by the package) and impute and preprocessCore (needed by WGCNA).
#    BiocManager uses Bioconductor 3.22 for R 4.5 and also installs WGCNA and its CRAN dependencies.
BiocManager::install(c("Rdisop", "impute", "preprocessCore", "WGCNA"), update = FALSE, ask = FALSE)

# 3. Packages the MultiDB runscript loads
install.packages(c("readxl", "writexl", "data.table", "dplyr", "tibble"))

# 4. CLUES.xMSannotator from main. The repo is public, so no token is needed.
#    Any remaining dependencies come from CRAN and Bioconductor.
remotes::install_github("CLUES-Emory/CLUES-xMSannotator", ref = "main",
                        repos = BiocManager::repositories(), upgrade = "never")
```

To update the package, run step 4 again; it reinstalls when `main` has moved.

**Compilers.** On Linux the packages are built from source. The package (`src/match_by_mass.cpp`, Rcpp) and Rdisop need
a C++ compiler. Check that one is on the PATH after `module load R/4.5.2` (for example `which g++`) before
installing.

Check the installation in the same R:

```r
p <- c("CLUES.xMSannotator", "WGCNA", "Rdisop", "impute", "preprocessCore", "enviPat", "Rcpp",
       "dplyr", "tibble", "readxl", "writexl", "data.table")
v <- vapply(p, function(x) tryCatch(as.character(packageVersion(x)), error = function(e) "MISSING"), "")
print(data.frame(package = p, version = v), row.names = FALSE)
library(CLUES.xMSannotator)   # loads without error
packageDescription("CLUES.xMSannotator")$RemoteSha   # the main commit that was installed
```

### Tested versions

R 4.5.2 on macOS:

| Package | Version |
|---|---|
| CLUES.xMSannotator | 1.9.0 |
| WGCNA | 1.73 |
| Rdisop | 1.70.0 |
| impute | 1.84.0 |
| preprocessCore | 1.72.0 |
| enviPat | 2.6 |
| Rcpp | 1.1.2 |
| dplyr | 1.1.4 |
| tibble | 3.3.0 |
| readxl | 1.4.5 |
| writexl | 1.5.4 |
| data.table | 1.17.8 |

- **WGCNA:** CRAN now has 1.74, which no longer imports GO.db or AnnotationDbi. It was not tested here.
- **Dependency resolution:** the package's dependencies resolve from CRAN plus Bioconductor 3.22 (78 hard dependencies,
  none missing).
- **Step 4:** checked on 2026-11-20 on macOS, installing into an empty library (the dependencies came from the
  existing system library, so steps 1-3 were not rerun from scratch). It installed 1.9.0 at commit d462dbf.

### Running on the cluster

- **Runscript.** The wrapper calls `r_script`, the path of `xMSannotator_CLUES_MultiDB_Runscript.R` in the cluster's shared
  scripts folder.
  Copy `inst/scripts/xMSannotator_CLUES_MultiDB_Runscript.R` there from the same commit as the installed package.
  `run_info.txt` records the package version and the runscript's md5.
- **Job script.** Copy `run_CLUES_xMSannotator.sh` for each study and edit its USER CONFIGURATION block.
- **RT and ionization-mode predictions.** These are data files, not R packages. Set `rt_esi_prediction_dir` to the copy
  of the reference library's `predictions/<release>/xmsannotator_<bundle>/` folder that matches the database bundle.
  - The predictions are C18 only. For HILIC, keep `rt_esi_prediction_dir=""`: the runscript stops if the folder is set
    and has no file for the mode.
  - Without predictions, the isomer rank and score columns are blank (1.9.0).
- **Not needed on the cluster:** Java and Python. They are only needed to build the predictions, which happens on a
  local machine.

See the [Example Runscript](inst/scripts/xMSannotator_CLUES_Runscript_Example.R) for a complete working example, and the [Input File Formats](docs/xMSannotator_Input_Formats.md) guide for all parameter details.

## Reference

When using this tool, please cite the original work:

Uppal, Karan, et al. "XMSannotator: An R Package for Network-Based Annotation of High-Resolution Metabolomics Data." Analytical Chemistry, vol. 89, no. 2, Jan. 2017, pp. 1063-67, doi:10.1021/acs.analchem.6b01214.
