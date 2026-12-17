# =============================================================================
# Helper functions restored from deleted files (needed by compute_chemical_score)
# =============================================================================

#' Extract module from Module_RTclust string
#' @param module_rt_clust Module_RTclust string
#' @return Module portion only
replace_with_module <- function(module_rt_clust) {
  gsub(as.character(module_rt_clust), pattern = "_[0-9]*", replacement = "")
}

#' Group data by retention time using histogram method
#' @param mchemicaldata Chemical data frame
#' @param time_step Time step for grouping
#' @param max_diff_rt Maximum RT difference
#' @param groupnum Group number prefix
#' @return Data frame with updated Module_RTclust
#' @noRd
group_by_rt_histv2 <- function(mchemicaldata, time_step = 1, max_diff_rt = 10, groupnum) {
  range1 <- range(mchemicaldata$time)
  diff1 <- abs(range1[1] - range1[2])

  if (nrow(mchemicaldata) > 1 && diff1 > 1) {
    d1 <- try(density(mchemicaldata$time, bw = "nrd", from = min(mchemicaldata$time), to = (max_diff_rt + max(mchemicaldata$time, na.rm = TRUE))), silent = TRUE)
    if (is(d1, "try-error")) {
      bw_i <- max_diff_rt
    } else {
      bw_i <- d1$bw
    }
  } else {
    bw_i <- max_diff_rt
  }

  if (bw_i > 6 * max_diff_rt) {
    hist_inc <- 1 * max_diff_rt
  } else {
    hist_inc <- min(bw_i, max_diff_rt)
  }

  h1 <- hist(mchemicaldata$time, breaks = seq(min(mchemicaldata$time) - max_diff_rt, to = (max_diff_rt + max(mchemicaldata$time)), by = hist_inc), plot = FALSE)

  t1 <- cbind(h1$mids, h1$density)
  t1 <- as.data.frame(t1)
  colnames(t1) <- c("mids", "density")

  clusternum <- 1
  clusterlabels <- {}
  t1prev <- min(mchemicaldata$time)
  for (i in 1:dim(t1)[1]) {
    if (t1[i, 2] == 0 && (t1[i, 1] - t1prev) > max_diff_rt) {
      clusternum <- clusternum + 1
    }

    if (t1[i, 2] > 0) {
      clusterlabels <- c(clusterlabels, clusternum)
    } else {
      clusterlabels <- c(clusterlabels, 0)
    }
  }
  t2 <- cbind(t1, clusterlabels)
  t2 <- as.data.frame(t2)
  if (length(which(t2[, 3] == 0)) > 0) {
    t2 <- t2[-which(t2[, 3] == 0), ]
  }
  t2[1, 1] <- min(mchemicaldata$time)
  clusterlabels3 <- lapply(1:length(mchemicaldata$time), function(k) {
    cl1 <- t2$clusterlabels[which(abs(t2$mids - mchemicaldata$time[k]) == min(abs(t2$mids - mchemicaldata$time[k])))[1]]
    return(cl1)
  })
  clusterlabels3 <- unlist(clusterlabels3)
  clusterlabels3 <- replace(clusterlabels3, which(is.na(clusterlabels3) == TRUE), 0)

  levelBnum <- paste(groupnum, clusterlabels3, sep = "_")
  # Replace Module_RTclust (dropped by name) with the RT sub-cluster label. Until 1.9.7 this dropped column 11, which
  # was Module_RTclust before 1.2.3 reordered the caller's columns (compute_chemical_score) and has since been
  # mean_int_vec: the rows lost their intensities (NA in Stage 3) and kept a second Module_RTclust column.
  diffmatB <- cbind(levelBnum, mchemicaldata[, setdiff(colnames(mchemicaldata), "Module_RTclust"), drop = FALSE])
  diffmatB <- as.data.frame(diffmatB)

  cnames <- colnames(diffmatB)
  cnames[1] <- "Module_RTclust"
  colnames(diffmatB) <- cnames

  return(diffmatB)
}

#' Get confidence level for stage 2
#' @param curdata Current data frame
#' @param adduct_weights Adduct weights
#' @param max_diff_rt Maximum RT difference
#' @return Confidence score level (0-3)
#' @noRd
get_confidence_stage2 <- function(curdata, adduct_weights = NA, max_diff_rt = 10, adduct_table) {
  curdata <- curdata[order(curdata$Adduct), ]
  cur_adducts_with_isotopes <- curdata$Adduct
  cur_adducts <- gsub(cur_adducts_with_isotopes, pattern = "(_\\[(\\+|\\-)[0-9]*\\])", replacement = "")

  if (anyNA(adduct_weights)) {
    adduct_weights1 <- matrix(nrow = 2, ncol = 2, 0)
    adduct_weights1[1, ] <- c("M+H", 1)
    adduct_weights1[2, ] <- c("M-H", 1)
    adduct_weights <- as.data.frame(adduct_weights1)
    colnames(adduct_weights) <- c("Adduct", "Weight")
  }
  adduct_table <- adduct_table[order(adduct_table$adduct), ]

  curdata <- cbind(curdata, cur_adducts)
  curdata <- merge(curdata, adduct_table, by.x = "cur_adducts", by.y = "adduct")
  curdata <- curdata[, -c(1)]

  formula_vec <- curdata$Formula
  table_modules <- table(curdata$Module_RTclust)
  module_names <- names(table_modules[which(table_modules > 0)])

  chemscoremat_conf_levels <- "High"

  if (length(which(adduct_table$adduct %in% cur_adducts)) < 1) {
    return("0")
  }

  curdata$time <- as.numeric(as.character(curdata$time))
  delta_rt <- max(curdata$time) - min(curdata$time)
  delta_rt <- round(delta_rt)

  if ((delta_rt > max_diff_rt) && length(module_names) < 2) {
    chemscoremat_conf_levels <- "Medium"
  } else {
    if ((delta_rt > max_diff_rt) && length(module_names) > 1) {
      chemscoremat_conf_levels <- "None"
    } else {
      if (length(module_names) > 1) {
        chemscoremat_conf_levels <- "Low"
      }
    }
  }

  if (nrow(curdata) < 2) {
    if (length(which(cur_adducts %in% adduct_weights[, 1])) < 1) {
      chemscoremat_conf_levels <- "None"
    } else {
      chemscoremat_conf_levels <- "Low"
    }
  } else {
    min_nummol <- min(curdata$factor)
    if (min_nummol > 1) {
      chemscoremat_conf_levels <- "Low"
    } else {
      check2 <- gregexpr(text = cur_adducts_with_isotopes, pattern = "(_\\[(\\+|\\-)[0-9]*\\])")
      if (length(check2) > 0) {
        for (a1 in 1:length(check2)) {
          strlength <- attr(check2[[a1]], "match.length")
          if (strlength[1] > (-1)) {
            count_abundant_form <- length(which(cur_adducts %in% cur_adducts[a1]))
            if (count_abundant_form < 2) {
              chemscoremat_conf_levels <- "None"
            }
          }
        }
      }
    }
  }

  curformula <- as.character(formula_vec[1])
  curformula <- gsub(curformula, pattern = "Ca", replacement = "")
  curformula <- gsub(curformula, pattern = "Cl", replacement = "")
  curformula <- gsub(curformula, pattern = "Cd", replacement = "")
  curformula <- gsub(curformula, pattern = "Cr", replacement = "")
  curformula <- gsub(curformula, pattern = "Se", replacement = "")

  numcarbons <- check_element(curformula, "C")
  if (numcarbons < 1) {
    chemscoremat_conf_levels <- "None"
  }

  if (nrow(curdata) < 2) {
    if (length(which(cur_adducts %in% adduct_weights[, 1])) < 1) {
      chemscoremat_conf_levels <- "None"
    } else {
      chemscoremat_conf_levels <- "Low"
    }
  }

  if (nrow(curdata) < 1) {
    score_level <- 0
  } else {
    score_level <- as.character(chemscoremat_conf_levels)
    score_level <- gsub(score_level, pattern = "High", replacement = "3")
    score_level <- gsub(score_level, pattern = "Medium", replacement = "2")
    score_level <- gsub(score_level, pattern = "Low", replacement = "1")
    score_level <- gsub(score_level, pattern = "None", replacement = "0")
  }

  return(score_level)
}

# =============================================================================
# Chemical scoring helper functions
# =============================================================================

compute_score <- function(adduct_weights, cur_adducts_with_isotopes) {
  score <- 1 * (10^max(as.numeric(as.character(adduct_weights[which(adduct_weights[, 1] %in% cur_adducts_with_isotopes), 2]))))
  return(score[1])
}

#' Remove water-loss adducts for compounds without oxygen
#'
#' Filters out water-loss adducts (M+H-H2O, M+H-2H2O, M-H2O-H) when the
#' molecular formula contains no oxygen atoms.
#'
#' @param curformula Character string of the molecular formula.
#' @param mchemicaldata Data frame with an Adduct column.
#' @return Filtered data frame with invalid water adducts removed.
#' @export
remove_water_adducts <- function(curformula, mchemicaldata) {
  numoxygen <- check_element(curformula, "O")
  water_adducts <- c("M+H-H2O", "M+H-2H2O", "M-H2O-H")
  water_adduct_ind <- which(mchemicaldata$Adduct %in% water_adducts)

  if (all(numoxygen < 1)) {
    if (length(water_adduct_ind) > 0) {
      return(mchemicaldata[-water_adduct_ind, ])
    }
  }

  return(mchemicaldata)
}

#' Add isotopic peaks to annotation data
#'
#' Identifies and appends isotopic peak annotations for each adduct in the
#' chemical data using molecular formula to compute expected isotope patterns.
#'
#' @param mchemicaldata Data frame of annotated chemical data.
#' @param adduct_weights Data frame with adduct names and their weights.
#' @param exp_isp Expected isotope indices.
#' @param level_module_isop_annot Data frame of module-level isotope annotations.
#' @param max_diff_rt Maximum retention time difference (seconds).
#' @param mass_defect_window Mass defect window for filtering.
#' @param mass_defect_mode Mass defect mode for filtering.
#' @param max_isp Maximum number of isotope peaks to consider.
#' @param abund_ratio_vec Abundance ratio vector.
#' @param outlocorig Output directory path, or NULL to skip writing.
#' @return Data frame with isotopic peak rows appended.
#' @export
#' @importFrom Rdisop getMolecule
add_isotopic_peaks <- function(mchemicaldata,
                               adduct_weights,
                               exp_isp,
                               level_module_isop_annot,
                               max_diff_rt,
                               mass_defect_window,
                               mass_defect_mode,
                               max_isp,
                               abund_ratio_vec,
                               outlocorig = NULL) {
  mchemicaldata$Module_RTclust <- replace_with_module(mchemicaldata$Module_RTclust)

  adduct_weights_strings <- as.character(adduct_weights[, 1])
  selected_adduct_weights <- which(mchemicaldata$Adduct %in% adduct_weights_strings)

  if (length(selected_adduct_weights) > 0) {
    rel_adduct_module <- mchemicaldata[selected_adduct_weights, "Module_RTclust"]
    mchemicaldata <- mchemicaldata[which(mchemicaldata$Module_RTclust %in% rel_adduct_module), ]
  }

  curformula <- as.character(mchemicaldata$Formula)

  formula_check <- Rdisop::getMolecule(as.character(curformula[1]))
  exp_isp <- which(formula_check$isotopes[[1]][2, ] >= 0.001)
  abund_ratio_vec <- formula_check$isotopes[[1]][2, exp_isp]

  mchemicaldata <- remove_water_adducts(curformula, mchemicaldata)

  # water check
  if (nrow(mchemicaldata) < 1) {
    chemical_score <- (-100)
    return(list("chemical_score" = chemical_score, "filtdata" = mchemicaldata))
  }
  mchemicaldata$Adduct <- as.character(mchemicaldata$Adduct)

  level_module_isop_annot$Module_RTclust <- replace_with_module(level_module_isop_annot$Module_RTclust)
  mchemicaldata_goodadducts_index <- which(mchemicaldata$Adduct %in% adduct_weights_strings)

  if (length(mchemicaldata_goodadducts_index) > 0) {
    final_isp_annot_res_isp <- lapply(
      1:length(mchemicaldata_goodadducts_index),
      do_something,
      mchemicaldata_goodadducts_index,
      mchemicaldata,
      level_module_isop_annot,
      max_diff_rt,
      mass_defect_window,
      mass_defect_mode,
      max_isp,
      abund_ratio_vec
    )

    final_isp_annot_res2 <- plyr::ldply(final_isp_annot_res_isp, rbind)[, -c(1)]
    mchemicaldata <- rbind(mchemicaldata, final_isp_annot_res2) # [,-c(12)]
  }

  # filter for na and sort in ascending mz
  mchemicaldata <- unique(mchemicaldata) %>%
    drop_na(mz) %>%
    arrange(mz)
  mod_names <- unique(mchemicaldata$Module_RTclust)

  diffmatB <- lapply(
    1:length(mod_names),
    do_something_2,
    mod_names,
    mchemicaldata,
    10
  )

  mchemicaldata <- unique(plyr::ldply(diffmatB, rbind))

  # Write Stage2: Isotope detection results
  if (!is.null(outlocorig)) {
    stage2_file <- file.path(outlocorig, "Stage2_isotope_detection.txt")
    append_mode <- file.exists(stage2_file)
    write.table(mchemicaldata, file = stage2_file, append = append_mode,
                sep = "\t", row.names = FALSE, col.names = !append_mode)
  }
  return(mchemicaldata)
}

compute_hub_mz_list <- function(check_cor, cur_adducts_with_isotopes, filter.by, check2, adduct_weights) {
  hub_mz_list <- which(check_cor > 0 & (cur_adducts_with_isotopes %in% filter.by == TRUE))

  if (length(hub_mz_list) < 1) {
    hub_mz_list <- which(check_cor > 0 & check2 < 0 & (cur_adducts_with_isotopes %in% adduct_weights[, 1] == TRUE))
  }

  if (length(hub_mz_list) < 1) {
    hub_mz_list <- which(check_cor > 0 & check2 < 0)
  }
  return(hub_mz_list)
}

compute_diff_rt_hubmz <- function(mchemicaldata, hub_mz) {
  diff_rt_hubmz <- apply(mchemicaldata, 1, function(k) {
    curtime <- as.numeric(as.character(k[3]))
    return(abs(mchemicaldata$time[hub_mz] - curtime))
  })
  return(diff_rt_hubmz)
}

compute_hub_mz <- function(hub_mz_list, mchemicaldata, max_diff_rt) {
  hub_mz <- hub_mz_list[which(mchemicaldata$mean_int_vec[hub_mz_list] == max(mchemicaldata$mean_int_vec[hub_mz_list]))[1]]

  max_time_neighbors <- 0

  for (h1 in hub_mz_list) {
    diff_rt_hubmz <- compute_diff_rt_hubmz(mchemicaldata, h1)
    num_time_neighbors <- length(which(diff_rt_hubmz <= max_diff_rt))

    if (num_time_neighbors > max_time_neighbors) {
      hub_mz <- h1
      max_time_neighbors <- num_time_neighbors
    }
  }
  return(hub_mz)
}

calc_base_score <- function(cur_adducts_with_isotopes, adduct_weights, topquant_cor) {
  cur_adducts <- gsub(cur_adducts_with_isotopes, pattern = "(_\\[(\\+|\\-)[1-2]*\\])", replacement = "")
  good_adducts_len <- length(which(cur_adducts_with_isotopes %in% adduct_weights[, 1]))
  chemical_score <- length(unique(cur_adducts)) * good_adducts_len * (1 * (topquant_cor))

  if (good_adducts_len > 0) {
    chemical_score <- sum(chemical_score * (10^max(as.numeric(as.character(adduct_weights[which(adduct_weights[, 1] %in% cur_adducts_with_isotopes), 2])))))
    chemical_score <- chemical_score[1]
  }

  check2 <- gregexpr(text = cur_adducts_with_isotopes, pattern = "(_\\[(\\+|\\-)[1-2]*\\])")

  if (length(which(check2 > 0)) > 0) {
    chemical_score <- 100 * chemical_score
  }
  return(chemical_score)
}

calc_base_score_v2 <- function(cur_adducts_with_isotopes, adduct_weights, topquant_cor) {
  cur_adducts <- gsub(cur_adducts_with_isotopes, pattern = "(_\\[(\\+|\\-)[0-9]*\\])", replacement = "")

  good_adducts_len <- length(which(cur_adducts_with_isotopes %in% adduct_weights[, 1]))
  chemical_score <- length(unique(cur_adducts)) * good_adducts_len * (1 * (topquant_cor))

  if (good_adducts_len > 0) {
    chemical_score <- sum(chemical_score * (as.numeric(adduct_weights[which(adduct_weights[, 1] %in% cur_adducts), 2])))
  }
  return(chemical_score)
}

compute_diff_rt <- function(time) {
  diff_rt <- abs(min(as.numeric(time)) - max(as.numeric(time)))
  return(diff_rt)
}

compute_temp_score_and_data <- function(group_sizes,
                                        good_temp,
                                        mchemicaldata,
                                        time_cor_groups,
                                        max_diff_rt,
                                        adduct_weights,
                                        topquant_cor,
                                        chemicalid) {
  temp_best_score <- (-100)
  temp_best_data <- {}

  for (g2 in 1:length(group_sizes)) {
    if (g2 %in% good_temp) {
      mchemicaldata <- {}
      mchemicaldata <- as.data.frame(rbind(mchemicaldata, time_cor_groups[[g2]]))

      if (length(mchemicaldata) < 1) {
        next
      }

      diff_rt <- round(compute_diff_rt(mchemicaldata$time))

      if (diff_rt <= max_diff_rt) {
        if (dim(mchemicaldata)[1] > 1) {
          chemical_score <- calc_base_score(mchemicaldata$Adduct, adduct_weights, topquant_cor)
        } else {
          chemical_score <- 0
        }
        names(chemical_score) <- chemicalid[1]
      } else {
        d1 <- density(mchemicaldata$time, bw = max_diff_rt, from = min(mchemicaldata$time) - 0.001, to = (0.01 + max(mchemicaldata$time)), na.rm = TRUE)
        s1 <- summary(d1$x)
        iqr1 <- s1[5] - s1[2]

        if (iqr1 > max_diff_rt / 2) {
          iqr1 <- max_diff_rt / 2
        }
        min_val <- s1[2]
        max_val <- s1[5]

        if (length(which(mchemicaldata$time >= min_val & mchemicaldata$time <= max_val)) > 1) {
          mchemicaldata <- mchemicaldata[which(mchemicaldata$time >= (min_val - 1) & mchemicaldata$time <= (max_val - 1)), ]
          if (dim(mchemicaldata)[1] > 1) {
            chemical_score <- calc_base_score(mchemicaldata$Adduct, adduct_weights, topquant_cor)
          }
        } else {
          chemical_score <- calc_base_score_v2(mchemicaldata$Adduct, adduct_weights, topquant_cor)
        }
        names(chemical_score) <- chemicalid[1]
      }

      if (chemical_score > temp_best_score) {
        temp_best_data <- mchemicaldata
        mchemicaldata <- temp_best_data
        temp_best_score <- chemical_score
      }
    }
  }
  return(list("data" = temp_best_data, "score" = temp_best_score))
}

compute_time_cor_groups <- function(mchemicaldata,
                                max_diff_rt,
                                min_val,
                                max_val,
                                iqr1) {
  diff_rt <- compute_diff_rt(mchemicaldata$time)
  breaks <- {}

  if (diff_rt > 2 * max_diff_rt) {
    breaks <- seq(min_val - max_diff_rt, max_val + max_diff_rt, iqr1)
  } else {
    max_val <- max(mchemicaldata$time)
    min_val <- min(mchemicaldata$time)

    if (min_val < max_diff_rt) {
      breaks <- c(0, max_val + 1)
    } else {
      if (diff_rt < max_diff_rt) {
        breaks <- c(min_val - diff_rt, max_val + diff_rt, diff_rt * 2)
      } else {
        breaks <- seq(min_val - diff_rt, max_val + diff_rt, 1 * max_diff_rt)
      }
    }
  }
  time_cor_groups <- sapply(
    list(myData1 = mchemicaldata),
    function(x) split(x, cut(mchemicaldata$time, breaks = breaks))
  )
  return(time_cor_groups)
}

compute_iqr1 <- function(s1) {
  return(min(abs(s1[3] - s1[2]), abs(s1[3] - s1[5])))
}

compute_min_max_iqr_basic <- function(mchemicaldata, max_diff_rt) {
  d1 <- density(mchemicaldata$time, bw = max_diff_rt, from = min(mchemicaldata$time) - 0.001, to = (0.01 + max(mchemicaldata$time)), na.rm = TRUE)
  s1 <- summary(d1$x)
  iqr1 <- IQR(d1$x)

  if (iqr1 > max_diff_rt / 2) {
    iqr1 <- max_diff_rt / 2
  }
  min_val <- s1[2]
  max_val <- s1[5]

  return(list("min_val" = min_val, "max_val" = max_val, "iqr1" = iqr1))
}

compute_min_max_iqr_advanced <- function(mchemicaldata, max_diff_rt) {
  s1 <- summary(mchemicaldata$time)
  iqr1 <- IQR(mchemicaldata$time)
  min_val <- s1[2] - (1.5 * iqr1)
  max_val <- s1[5] + (1.5 * iqr1)

  if (min_val < s1[1] && max_val > s1[6]) {
    iqr1 <- compute_iqr1(s1)
    min_val <- s1[2] - (1.5 * iqr1)
    max_val <- s1[5] + (1.5 * iqr1)
  }

  if (min_val < s1[1]) {
    min_val <- s1[1]
  }
  if (max_val > s1[6]) {
    max_val <- s1[6]
  }

  iqr1 <- compute_iqr1(s1)
  iqr1 <- max(iqr1, max_diff_rt)

  return(list("min_val" = min_val, "max_val" = max_val, "iqr1" = iqr1))
}

compute_topquant_cor <- function(cor_mz) {
  topquant_cor <- max(0, cor_mz[upper.tri(cor_mz)], na.rm = TRUE)
  return(topquant_cor)
}

subset_selected_mz <- function(check_cor,
                               filter.by,
                               check2,
                               adduct_weights,
                               mchemicaldata,
                               MplusH.abundance.ratio.check,
                               max_diff_rt,
                               cor_mz,
                               corthresh,
                               check_cor2) {
  hub_mz_list <- compute_hub_mz_list(check_cor, mchemicaldata$Adduct, filter.by, check2, adduct_weights)
  hub_mz <- compute_hub_mz(hub_mz_list, mchemicaldata, max_diff_rt)
  diff_rt_hubmz <- compute_diff_rt_hubmz(mchemicaldata, hub_mz)

  if (MplusH.abundance.ratio.check) {
    layer_one_associations <- which(cor_mz[hub_mz, ] >= corthresh & mchemicaldata$mean_int_vec < mchemicaldata$mean_int_vec[hub_mz] & diff_rt_hubmz <= max_diff_rt)
  } else {
    layer_one_associations <- which(cor_mz[hub_mz, ] >= corthresh & diff_rt_hubmz <= max_diff_rt)
  }

  if (length(which(check_cor2 >= 0.1)) > 0) {
    selected_mz <- unique(c(hub_mz, layer_one_associations))
    mchemicaldata <- mchemicaldata[selected_mz, ]
  } else {
    mchemicaldata <- mchemicaldata[which(cor_mz[hub_mz, ] >= corthresh), ]
  }
  return(mchemicaldata)
}

get_data_and_score_for_chemical <- function(cor_mz,
                                            corthresh,
                                            adduct_weights,
                                            filter.by,
                                            mchemicaldata,
                                            max_diff_rt,
                                            chemicalid,
                                            MplusH.abundance.ratio.check,
                                            chemical_score,
                                            mchemicaldata_module) {

  cur_adducts_with_isotopes <- mchemicaldata$Adduct
  check2 <- compute_check2(cur_adducts_with_isotopes)

  check_cor <- sapply(1:dim(cor_mz)[1], function(k) {
    count_mz <- length(which(cor_mz[k, ] >= corthresh)) - 1
    return(count_mz)
  })

  check_cor2 <- check_cor / length(check_cor)

  if (length((cur_adducts_with_isotopes %in% adduct_weights[, 1] == TRUE)) > 0) {
    check_cor[check2 > 0 | (cur_adducts_with_isotopes %in% adduct_weights[, 1] == FALSE)] <- 0
  }

  if (length(which(check_cor > 0) == TRUE) > 0) {
    mchemicaldata <- subset_selected_mz(
      check_cor,
      filter.by,
      check2,
      adduct_weights,
      mchemicaldata,
      MplusH.abundance.ratio.check,
      max_diff_rt,
      cor_mz,
      corthresh,
      check_cor2
    )

    mchemicaldata <- na.omit(mchemicaldata)
    if (nrow(mchemicaldata) < 2) {
      #next
      return(list("score" = chemical_score, "data" = mchemicaldata))
    }

    mchemicaldata <- as.data.frame(mchemicaldata)
    diff_rt <- compute_diff_rt(mchemicaldata$time)
    diff_rt <- round(diff_rt)
    topquant_cor <- compute_topquant_cor(cor_mz)

    if (diff_rt <= max_diff_rt) {
      if (dim(mchemicaldata)[1] > 1) {
        chemical_score <- calc_base_score(mchemicaldata$Adduct, adduct_weights, topquant_cor)
        names(chemical_score) <- chemicalid[1]
      }
    }
    else {
      mchemicaldata$Module_RTclust <- replace_with_module(mchemicaldata$Module_RTclust)
      # Select by name: the positional cbind(m[, 2:11], m[, 1], m[, 12:14]) inherited from xMSannotator 1.3.2
      # assumed 14 columns; the table here has these 12, so every compound reaching this branch (rows spanning
      # more than max_diff_rt) stopped the run with "undefined columns selected" (1.2.3).
      mchemicaldata <- mchemicaldata[, c("mz", "time", "MatchCategory", "theoretical.mz", "compound_id", "Name", "Formula", "MonoisotopicMass", "Adduct", "Module_RTclust", "mean_int_vec", "MD")]

      mchemicaldata <- as.data.frame(mchemicaldata)
      mchemicaldata$time <- as.numeric(as.character(mchemicaldata$time))

      mchemicaldata <- group_by_rt_histv2(
        mchemicaldata,
        time_step = 1,
        max_diff_rt = max_diff_rt,
        groupnum = unique(mchemicaldata$Module_RTclust)
      )

      top_mod_sub <- table(mchemicaldata$Module_RTclust)
      top_mod_sub_names <- names(top_mod_sub)
      max_top_mod <- which(top_mod_sub == max(top_mod_sub))[1]

      mchemicaldata <- mchemicaldata[which(mchemicaldata$Module_RTclust == top_mod_sub_names[max_top_mod]), ]
      mchemicaldata <- mchemicaldata[order(mchemicaldata$mz), ]

      ranges <- compute_min_max_iqr_advanced(mchemicaldata, max_diff_rt)

      if (nrow(mchemicaldata) < 1) {
        #next
        return(list("score" = chemical_score, "data" = mchemicaldata))
      }

      time_cor_groups <- compute_time_cor_groups(
        mchemicaldata,
        max_diff_rt,
        ranges$min_val,
        ranges$max_val,
        ranges$iqr1
      )

      group_sizes <- sapply(time_cor_groups, function(x) {
        dim(as.data.frame(x))[1]
      })

      group_ind_size <- max(group_sizes)[1]

      if (group_ind_size < 2) {
        mchemicaldata <- mchemicaldata_module[order(mchemicaldata_module$mz), ]
        chemical_score <- calc_base_score_v2(mchemicaldata$Adduct, adduct_weights, topquant_cor)
      }

      good_temp <- {}
      for (g1 in 1:length(group_sizes))
      {
        tempdata <- time_cor_groups[[g1]]
        check_reladd <- which(tempdata$Adduct %in% as.character(adduct_weights[, 1]))
        if (length(check_reladd) > 0) {
          good_temp <- c(good_temp, g1)
          group_ind_size <- min(group_ind_size, nrow(tempdata), na.rm = TRUE)
        }
      }

      if (length(which(group_sizes > 1)) > 0) {
        temp <- compute_temp_score_and_data(
          group_sizes,
          good_temp,
          mchemicaldata,
          time_cor_groups,
          max_diff_rt,
          adduct_weights,
          topquant_cor,
          chemicalid
        )
        mchemicaldata <- temp$data
        chemical_score <- temp$score
      }
      else {
        if (dim(mchemicaldata)[1] > 1) {
          basic <- compute_min_max_iqr_basic(mchemicaldata, max_diff_rt)
          min_val <- basic$min_val
          max_val <- basic$max_val

          if (length(which(mchemicaldata$time >= min_val & mchemicaldata$time <= max_val)) > 1) {
            mchemicaldata <- mchemicaldata[which(mchemicaldata$time >= min_val & mchemicaldata$time <= max_val), ]

            if (dim(mchemicaldata)[1] > 1) {
              mchemicaldata$time <- as.numeric(as.character(mchemicaldata$time))

              chemical_score <- 0
              if (length(mchemicaldata) > 0 & nrow(mchemicaldata) > 1) {
                chemical_score <- calc_base_score(mchemicaldata$Adduct, adduct_weights, topquant_cor)
              }
            }
          } else {
            chemical_score <- 0
            if (length(mchemicaldata) > 0 & nrow(mchemicaldata) > 1) {
              diff_rt <- compute_diff_rt(mchemicaldata$time)
              if (diff_rt > max_diff_rt) {
                chemical_score <- calc_base_score_v2(mchemicaldata$Adduct, adduct_weights, topquant_cor)
              }
            }
          }
        }
        names(chemical_score) <- chemicalid[1]
      }
      names(chemical_score) <- chemicalid[1]
      mchemicaldata <- na.omit(mchemicaldata)
    }
  }
  else {
    # no correlation between putative adducts
    good_adducts_len <- length(which(mchemicaldata$Adduct %in% adduct_weights[, 1]))
    if (good_adducts_len > 0) {
      max_adduct_weight <- max(as.numeric(as.character(adduct_weights[which(adduct_weights[, 1] %in% mchemicaldata$Adduct), 2])))[1]
      chemical_score <- 10^max_adduct_weight

      good_adduct_index <- which(adduct_weights[, 2] == max_adduct_weight)
      mchemicaldata <- mchemicaldata[which(mchemicaldata$Adduct %in% adduct_weights[good_adduct_index, 1]), ]
    } else {
      chemical_score <- 0
      mchemicaldata <- mchemicaldata_module
      mchemicaldata <- mchemicaldata[order(mchemicaldata$mz), ]
    }
  }
  return(list("score" = chemical_score, "data" = mchemicaldata))
}

compute_cor_mz <- function(mzid_cur, global_cor) {
  cor_mz <- round(global_cor[mzid_cur, mzid_cur], 1)

  if (length(cor_mz) > 1) {
    corrownamesA <- rownames(cor_mz)
    mat_rownames <- strsplit(as.character(corrownamesA), split = "_")

    m1 <- {}
    for (i in 1:length(mat_rownames)) {
      m1 <- rbind(m1, cbind(mat_rownames[[i]][1], mat_rownames[[i]][2]))
    }

    m1 <- as.data.frame(m1)
    colnames(m1) <- c("mz", "time")
    cor_mz2 <- cbind(m1, cor_mz)

    mz_order <- order(cor_mz2$mz)
    cor_mz2 <- cor_mz2[c(mz_order), ]

    cor_mz <- cor_mz2[, -c(1:2)]
    cor_mz <- cor_mz[, mz_order]
  }
  return(cor_mz)
}

get_conf_level <- function(mchemicaldata, adduct_weights, adduct_table) {
  conf_level <- 0
  if (length(mchemicaldata) > 0 && nrow(mchemicaldata) > 0) {
    conf_level <- get_confidence_stage2(curdata = mchemicaldata, adduct_weights = adduct_weights, adduct_table = adduct_table)
    conf_level <- as.numeric(as.character(conf_level))
  }
  return(conf_level)
}

get_min_chemscore <- function(corthresh, max_diff_rt) {
  return(100 * 2 * (1 * (corthresh)) * (1 / ((max_diff_rt * 0.1) + 1)^3))
}

apply_rt_scaling <- function(mchemicaldata, max_diff_rt, chemical_score) {
  if (length(mchemicaldata) > 0) {
    if (nrow(mchemicaldata) > 1) {
      diff_rt <- max(mchemicaldata$time) - min(mchemicaldata$time)

      k_power <- 1
      if (diff_rt > max_diff_rt) {
        k_power <- 10
      }
      chemical_score <- chemical_score * (1 / ((diff_rt * 0.1) + 1)^k_power)
    }
  } else {
    chemical_score <- 0
  }
  return(chemical_score)
}

compute_check2 <- function(cur_adducts_with_isotopes) {
  check2 <- gregexpr(text = cur_adducts_with_isotopes, pattern = "(_\\[(\\+|\\-)[0-9]*\\])")
  return(check2)
}

update_best_score_and_data <- function(chemical_score, best_chemical_score, mchemicaldata, best_data, conf_level = NA) {

  condition <- chemical_score > best_chemical_score
  if(!is.na(conf_level)) {
    condition <- condition & conf_level > 0
  }

  if (condition) {
    best_chemical_score <- chemical_score
    best_data <- mchemicaldata
  } else {
    if (chemical_score == best_chemical_score) {
      best_chemical_score <- chemical_score
      best_data <- rbind(best_data, mchemicaldata)
    }
  }
  return(list("score" = best_chemical_score, "data" = best_data))
}

compute_best_score <- function(table_mod,
                               mchemicaldata_orig,
                               adduct_weights,
                               global_cor,
                               corthresh,
                               max_diff_rt,
                               filter.by,
                               chemicalid,
                               MplusH.abundance.ratio.check,
                               adduct_table) {
  top_mod <- names(table_mod)

  best_chemical_score <- (-100)
  best_data <- mchemicaldata_orig

  for (i in 1:length(which(table_mod >= 1))) {
    chemical_score <- (-99999)
    conf_level <- 0
    mchemicaldata <- mchemicaldata_orig %>%
      filter(Module_RTclust == top_mod[i]) %>%
      arrange(mz)

    if (nrow(mchemicaldata) < 2) {
      good_adducts_len <- length(which(mchemicaldata$Adduct %in% adduct_weights[, 1]))
      if (good_adducts_len > 0) {
        chemical_score <- compute_score(adduct_weights, mchemicaldata$Adduct)
        best <- update_best_score_and_data(chemical_score, best_chemical_score, mchemicaldata, best_data)
        best_chemical_score <- best$score
        best_data <- best$data
      }
      # next;
    }

    mzid_cur <- paste(mchemicaldata$mz, mchemicaldata$time, sep = "_")
    cor_mz <- compute_cor_mz(mzid_cur, global_cor)

    if (length(cor_mz) > 1) {
      intermediate_result <- get_data_and_score_for_chemical(
        cor_mz,
        corthresh,
        adduct_weights,
        filter.by,
        mchemicaldata,
        max_diff_rt,
        chemicalid,
        MplusH.abundance.ratio.check,
        chemical_score,
        mchemicaldata_orig[which(mchemicaldata_orig$Module_RTclust == top_mod[i]), ]
      )

      mchemicaldata <- intermediate_result$data
      chemical_score <- intermediate_result$score
    }

    check2 <- compute_check2(mchemicaldata$Adduct)

    if (length(check2) > 0) {
      for (a1 in 1:length(check2)) {
        strlength <- attr(check2[[a1]], "match.length")
        if (strlength[1] > (-1)) {
          cur_adducts <- gsub(mchemicaldata$Adduct, pattern = "(_\\[(\\+|\\-)[0-9]*\\])", replacement = "")
          count_abundant_form <- length(which(cur_adducts %in% cur_adducts[a1]))
          if (count_abundant_form < 2) {
            mchemicaldata <- mchemicaldata[-a1, ]
          }
        }
      }
    }

    conf_level <- get_conf_level(mchemicaldata, adduct_weights, adduct_table)
    chemical_score <- apply_rt_scaling(mchemicaldata, max_diff_rt, chemical_score)
    min_chemical_score <- get_min_chemscore(corthresh, max_diff_rt)
    chemical_score <- if (chemical_score > min_chemical_score) chemical_score * (conf_level^conf_level) else 0

    best <- update_best_score_and_data(chemical_score, best_chemical_score, mchemicaldata, best_data, conf_level)
    best_chemical_score <- best$score
    best_data <- best$data
  }
  return(list("score" = best_chemical_score, "data" = best_data))
}

compute_table_mod <- function(data) {
  table_mod <- table(data)
  table_mod <- table_mod[table_mod > 0]
  table_mod <- table_mod[order(table_mod, decreasing = TRUE)]
  return(table_mod)
}

#' Compute chemical score for annotated peaks
#'
#' Evaluates annotation quality by analyzing RT module clustering, adduct
#' patterns, and correlation structure. Returns the best-scoring module data.
#'
#' @param mchemicaldata Data frame with Module_RTclust, Adduct, mz columns.
#' @param adduct_weights Data frame with adduct names and weights.
#' @param global_cor Global correlation matrix between peaks.
#' @param corthresh Correlation threshold for filtering.
#' @param filter.by Character vector of expected adducts.
#' @param max_diff_rt Maximum retention time difference (seconds).
#' @param chemicalid Chemical (compound) identifier.
#' @param MplusH.abundance.ratio.check Logical; check primary adduct abundance.
#' @param adduct_table Data frame of adduct definitions.
#' @return List with chemical_score (numeric) and filtdata (data frame).
#' @export
compute_chemical_score <- function(mchemicaldata,
                                   adduct_weights,
                                   global_cor,
                                   corthresh,
                                   filter.by,
                                   max_diff_rt,
                                   chemicalid,
                                   MplusH.abundance.ratio.check,
                                   adduct_table) {
  table_mod <- compute_table_mod(mchemicaldata$Module_RTclust)

  mchemicaldata_orig <- mchemicaldata

  if (length(which(table_mod >= 1)) > 0) {
    best <- compute_best_score(
      table_mod,
      mchemicaldata_orig,
      adduct_weights,
      global_cor,
      corthresh,
      max_diff_rt,
      filter.by,
      chemicalid,
      MplusH.abundance.ratio.check,
      adduct_table
    )

    ## for loop complete

    if (best$score > 0) {
      chemical_score <- best$score
      mchemicaldata <- best$data
      names(chemical_score) <- chemicalid[1]
    } else {
      chemical_score <- 0
    }
  }
  ####### add code for only correlation criteria here
  if (chemical_score <= 1) {
    mchemicaldata <- mchemicaldata_orig

    good_adducts_len <- length(which(mchemicaldata$Adduct %in% adduct_weights[, 1]))

    if (good_adducts_len > 0) {
      max_adduct_weight <- max(as.numeric(as.character(adduct_weights[which(adduct_weights[, 1] %in% mchemicaldata$Adduct), 2])))[1]
      chemical_score <- 10^max_adduct_weight - 1

      good_adduct_index <- which(adduct_weights[, 2] == max_adduct_weight)
      mchemicaldata <- mchemicaldata[which(mchemicaldata$Adduct %in% adduct_weights[good_adduct_index, 1]), ]
    }
  }

  if (nrow(mchemicaldata) > 0) {
    mchemicaldata <- unique(mchemicaldata)
  } else {
    chemical_score <- 0
  }

  result <- list("chemical_score" = chemical_score, "filtdata" = mchemicaldata)
  return(result)
}


#' @import tidyr
#' @import dplyr
#' @importFrom magrittr %>%
