#' Feature selection before feature-level data summarization
#'
#' @param input data.table
#' @param method "all" / "highQuality" / "highQuality-lsqr" / "topN".
#' "highQuality-lsqr" applies the same feature-quality/outlier flagging
#' algorithm as "highQuality", but fits the per-protein robust regression
#' with a matrix-free LSQR-based solver instead of \code{MASS::rlm}'s
#' QR-based one (see \code{.fitHuberLSQR}).
#' @param top_n number of features to use for "topN" method
#' @param min_feature_count number of quality features for "highQuality" /
#' "highQuality-lsqr" method
#' @param verbose if \code{TRUE}, \code{message()} diagnostics for the
#' "highQuality" / "highQuality-lsqr" methods: problem size and elapsed time
#' per label, plus (for "highQuality-lsqr") the number of LSQR iterations
#' taken by every least-squares solve. See \code{.fitRobustRunFeatureModel}.
#'
#' @return data.table
#'
#' @export
#'
#' @examples
#' raw = DDARawData
#' method = "TMP"
#' cens = "NA"
#' impute = TRUE
#' MSstatsConvert::MSstatsLogsSettings(FALSE)
#' input = MSstatsPrepareForDataProcess(raw, 2, NULL)
#' input = MSstatsNormalize(input, "EQUALIZEMEDIANS")
#' input = MSstatsMergeFractions(input)
#' input = MSstatsHandleMissing(input, "TMP", TRUE, "NA", 0.999)
#' input_all = MSstatsSelectFeatures(input, "all") # all features
#' input_5 = MSstatsSelectFeatures(data.table::copy(input), "topN", top_n = 5) # top 5 features
#' input_informative = MSstatsSelectFeatures(input, "highQuality") # feature selection
#'
#' head(input_all)
#' head(input_5)
#' head(input_informative)
#'
MSstatsSelectFeatures = function(input, method, top_n = 3, min_feature_count = 2,
                                 verbose = FALSE) {
    checkmate::assertChoice(method, c("all", "top3", "topN",
                                      "highQuality", "highQuality-lsqr"))
    if (method == "all") {
        msg = "** Use all features that the dataset originally has."
    } else if (method %in% c("highQuality", "highQuality-lsqr")) {
        msg = "** Flag uninformative feature and outliers by feature selection algorithm."
        features_quality = .selectHighQualityFeatures(input, min_feature_count,
                                                      method, verbose)
        input = merge(input, features_quality, all.x = TRUE,
                      by.x = c("LABEL", "PROTEIN", "FEATURE", "originalRUN"),
                      by.y = c("label", "protein", "feature", "run"))
        input$feature_quality = ifelse(is.na(input$feature_quality),
                                       "Informative", input$feature_quality)
        input$is_outlier = ifelse(is.na(input$is_outlier),
                                  FALSE, input$is_outlier)
    } else if (method %in% c("top3", "topN")) {
        msg = paste0("** Use top", top_n, " features that have highest average of log2(intensity) across runs.")
        input = .selectTopFeatures(input, top_n)
    }
    getOption("MSstatsLog")("INFO", msg)
    getOption("MSstatsMsg")("INFO", msg)
    input
}


#' Select features with highest average abundance
#' @param input data.table
#' @param top_n number of top features to select
#' @return data.table
#' @keywords internal
.selectTopFeatures = function(input, top_n) {
    ABUNDANCE = MeanAbundance = remove = FEATURE = feature_rank = NULL
    
    mean_by_feature = input[ABUNDANCE > 0, 
                            list(MeanAbundance = mean(ABUNDANCE, na.rm = TRUE)),
                            by = c("PROTEIN", "FEATURE")]
    mean_by_feature[, feature_rank := rank(-MeanAbundance), by = "PROTEIN"]
    mean_by_feature = mean_by_feature[feature_rank <= top_n, ]
    input[, remove := !(FEATURE %in% mean_by_feature$FEATURE)]
    input
}

#' Select features of high quality
#' @param input data.table
#' @param min_feature_count minimum number of quality features to consider
#' @param method "highQuality" (default, \code{MASS::rlm}/QR-based robust
#' fit) or "highQuality-lsqr" (matrix-free LSQR-based robust fit, see
#' \code{.fitHuberLSQR})
#' @param verbose if \code{TRUE}, \code{message()} fitting diagnostics, see
#' \code{MSstatsSelectFeatures}
#' @return data.table
#' @keywords internal
.selectHighQualityFeatures = function(input, min_feature_count, method = "highQuality",
                                      verbose = FALSE) {
    PROTEIN = PEPTIDE = FEATURE = originalRUN = ABUNDANCE = censored = NULL
    is_obs = log2inty = is_censored = LABEL = NULL

    has_censored = is.element("censored", colnames(input))
    input = input[, list(protein = as.character(PROTEIN),
                         peptide = as.character(PEPTIDE),
                         feature = as.character(FEATURE),
                         run = as.character(originalRUN),
                         label = as.character(LABEL),
                         log2inty = ABUNDANCE,
                         is_censored = if (has_censored) censored else FALSE)]
    # Censored or missing intensities are not observations.
    input[is_censored | is.na(log2inty), log2inty := NA]
    input[, is_obs := !is.na(log2inty)]
    input[, is_censored := NULL]

    features_quality = data.table::rbindlist(lapply(split(input, input$label),
                                                    .flagUninformativeSingleLabel,
                                                    min_feature_count = min_feature_count,
                                                    method = method,
                                                    verbose = verbose))
    features_quality
}


#' Flag uninformative features
#' @inheritParams .selectHighQualityFeatures
#' @return data.table
#' @keywords internal
.flagUninformativeSingleLabel = function(input, min_feature_count = 2, method = "highQuality",
                                          verbose = FALSE) {
    log2inty = is_obs = unrep = n_observed = NULL
    label = protein = feature = run = feature_quality = is_outlier = NULL

    if (nrow(input) == 0) {
        return(NULL)
    }
    if (unique(input$label) == "H") {
        input = input[log2inty > 0, ]
    }

    input[, n_observed := sum(is_obs), by = c("protein", "feature")]
    input[, unrep := n_observed <= 1, ]
    .addOutlierCutoff(input)
    .addNInformativeInfo(input, min_feature_count, "unrep")
    .addCoverageInfo(input)
    .addNInformativeInfo(input, min_feature_count, "is_lowcvr")
    .addModelInformation(input, method, verbose)
    input = .addModelVariances(input)
    input = .addNoisyFlag(input)
    
    input$feature_quality = ifelse(
        !input$unrep & !input$is_lowcvr & !input$is_noisy, 
        "Informative", "Uninformative"
    )
    input$is_outlier = ifelse(input$label == "H" & input$log2inty <= 0,
                              TRUE, input$is_outlier)
    input = unique(input[, list(label, protein, feature, run, feature_quality, is_outlier)])
    input
}

#' Add outlier cutoff
#' @param input data.table
#' @param quantile_order quantile used to label outliers
#' @return data.table
#' @keywords internal
.addOutlierCutoff = function(input, quantile_order = 0.01) {
    min_obs = NULL
    
    input[, 
          min_obs := .calculateOutlierCutoff(.SD, quantile_order), 
          by = "protein",
          .SDcols = c("run", "feature", "is_obs", "unrep")]
}


#' Calculate cutoff to label outliers
#' @inheritParams .addOutlierCutoff
#' @return numeric
#' @importFrom stats qbinom
#' @keywords internal
.calculateOutlierCutoff = function(input, quantile_order = 0.01) {
    unrep = is_obs = feature = run = NULL
    
    n_runs = data.table::uniqueN(input[!(unrep) & (is_obs), run])
    n_features = data.table::uniqueN(input[!(unrep) & (is_obs), feature])
    n = input[!(unrep) & (is_obs), sum(is_obs, na.rm = TRUE)]
    qbinom(quantile_order, n_runs,
           n / (n_features * n_runs))
}


#' Add coverage information to a data.table
#' @param input data.table
#' @return data.table
#' @keywords internal
.addCoverageInfo = function(input) {
    is_lowcvr = unrep = has_three_informative = NULL
    
    input[(has_three_informative), is_lowcvr := .flagLowCoverage(.SD), 
          by = c("protein", "feature"),
          .SDcols = c("is_obs", "min_obs")]
    input[, is_lowcvr := ifelse(unrep, TRUE, is_lowcvr)]
    input[, is_lowcvr := ifelse(is.na(is_lowcvr), FALSE, is_lowcvr)]
}


#' Flag for low coverage features
#' @param input data.table
#' @return logical
#' @keywords internal
.flagLowCoverage = function(input) {
    sum(input$is_obs, na.rm = TRUE) < unique(input$min_obs)
}


#' Add information about number of informative features
#' @inheritParams .selectHighQualityFeatures
#' @param column name of a column used for filtering
#' @return data.table
#' @keywords internal
.addNInformativeInfo = function(input, min_feature_count, column) {
    has_three_informative = n_informative = NULL
    
    input[, n_informative := .countInformative(.SD, column), by = "protein",
          .SDcols = c("feature", column)]
    if (is.element("has_three_informative", colnames(input))) {
        input[, has_three_informative := has_three_informative & n_informative > min_feature_count]
    } else {
        input[, has_three_informative := n_informative > min_feature_count]
    }
}

#' Count informative features
#' @param input data.table
#' @param column name of a column used for filtering
#' @return numeric
#' @keywords internal
#' @importFrom data.table uniqueN
.countInformative = function(input, column) {
    feature = NULL
    data.table::uniqueN(input[!input[[column]], feature])
}


#' Add model information
#' @param input data.table
#' @param method "highQuality" or "highQuality-lsqr", see
#' \code{.selectHighQualityFeatures}
#' @param verbose passed to \code{.calculateProteinVariance}
#' @return data.table
#' @keywords internal
.addModelInformation = function(input, method = "highQuality", verbose = FALSE) {
    has_three_informative = NULL

    input[(has_three_informative),
          c("model_residuals", "df_resid", "var_resid") := .calculateProteinVariance(.SD, method, verbose),
          by = "protein",
          .SDcols = c("protein", "log2inty", "run",
                      "feature", "is_lowcvr", "unrep")]

}


#' Calculate protein variances
#' @param input data.table
#' @param method "highQuality" (default, \code{MASS::rlm}/QR-based robust
#' fit via \code{.fitHuber}) or "highQuality-lsqr" (matrix-free LSQR-based
#' robust fit via \code{.fitHuberLSQR})
#' @param verbose if \code{TRUE}, \code{message()} the number of
#' observations, number of parameters and runtime of each protein's robust
#' fit (\code{.fitHuber} or \code{.fitHuberLSQR}); for "highQuality-lsqr"
#' LSQR iteration diagnostics are also logged, see
#' \code{.fitRobustRunFeatureModel}
#' @return list of residuals, degress of freedom and variances
#' @importFrom stats residuals
#' @keywords internal
.calculateProteinVariance = function(input, method = "highQuality", verbose = FALSE) {
    is_lowcvr = unrep = NULL

    fitting_data = input[!(is_lowcvr) & !(unrep), ]
    fitted_mask = !input$is_lowcvr & !is.na(input$log2inty) & !input$unrep

    if (verbose) {
        fit_start_time = Sys.time()
    }
    if (method == "highQuality-lsqr") {
        robust_model = try(.fitHuberLSQR(fitting_data, verbose), silent = TRUE)
    } else {
        robust_model = try(.fitHuber(fitting_data), silent = TRUE)
    }
    if (verbose) {
        fit_seconds = as.numeric(Sys.time() - fit_start_time, units = "secs")
        observed = !is.na(fitting_data$log2inty)
        # Parameters of "log2inty ~ run + feature" on the observed rows:
        # intercept + (runs - 1) + (features - 1).
        num_parameters = data.table::uniqueN(fitting_data$run[observed]) +
            data.table::uniqueN(fitting_data$feature[observed]) - 1
        fit_status = if (inherits(robust_model, "try-error")) {
            "error"
        } else if (robust_model$converged) {
            "converged"
        } else {
            "not converged"
        }
        message(sprintf(
            paste0("[HQ] protein %s (%s): %d observations, %d parameters, ",
                   "%.4f sec, %s"),
            as.character(input$protein[1]),
            if (method == "highQuality-lsqr") ".fitHuberLSQR" else ".fitHuber",
            sum(observed), as.integer(num_parameters), fit_seconds, fit_status))
    }

    if (method == "highQuality-lsqr") {
        if (inherits(robust_model, "try-error") || !robust_model$converged) {
            list(NA_real_, NA_real_, NA_real_)
        } else {
            model_residuals = rep(NA_real_, nrow(input))
            model_residuals[fitted_mask] = robust_model$residuals
            list(as.numeric(model_residuals),
                 rep(robust_model$df.residual, nrow(input)),
                 rep(robust_model$scale ^ 2, nrow(input)))
        }
    } else {
        if (inherits(robust_model, "try-error") || !robust_model$converged) {
            list(NA_real_, NA_real_, NA_real_)
        } else {
            model_residuals = rep(NA_real_, nrow(input))
            model_residuals[fitted_mask] = residuals(robust_model)
            list(as.numeric(model_residuals),
                 rep(summary(robust_model)$df[2], nrow(input)),
                 rep(summary(robust_model)$sigma ^ 2, nrow(input)))
        }
    }
}


#' Wrapper to fit robust linear model for one protein
#' @importFrom MASS rlm
#' @return rlm
#' @keywords internal
.fitHuber = function(input) {
    MASS::rlm(log2inty ~ run + feature, data = input, scale.est = "Huber")
}


#' Wrapper to fit robust linear model for one protein with a matrix-free
#' LSQR-based solver instead of \code{MASS::rlm}'s QR-based one
#' @param verbose passed to \code{.fitRobustRunFeatureModel}
#' @return list, see \code{.fitRobustRunFeatureModel}
#' @keywords internal
.fitHuberLSQR = function(input, verbose = FALSE) {
    valid = !is.na(input$log2inty)
    # Build levels from observed rows only, matching MASS::rlm (which drops
    # NA rows before building the design). Levels with no observations would
    # add all-zero columns, understating df.residual and inflating the
    # Huber scale estimate.
    # A disconnected run-feature design is rank deficient. MASS::rlm stops
    # with "'x' is singular" there, so stop too and let the caller return NA.
    if (.countRunFeatureComponents(input$run[valid], input$feature[valid]) > 1L) {
        stop("run-feature design is disconnected (rank deficient)")
    }
    .fitRobustRunFeatureModel(input$log2inty[valid], input$run[valid], input$feature[valid],
                              run_levels = sort(unique(input$run[valid])),
                              feature_levels = sort(unique(input$feature[valid])),
                              verbose = verbose)
}


#' Add model variances
#' @param input data.table
#' @keywords internal
#' @return data.table
#' @importFrom limma squeezeVar
.addModelVariances = function(input) {
    protein = df_resid = var_resid = s_resid_eb = NULL
    
    model_variances = unique(input[, list(protein, df_resid, var_resid)])
    model_variances = model_variances[!is.na(df_resid), ]
    
    if (nrow(model_variances) > 0) {
        eb_fit = limma::squeezeVar(model_variances$var_resid, model_variances$df_resid, 
                                   robust = TRUE)
        model_variances$var_resid_eb = eb_fit$var.post
        model_variances$s_resid_eb = sqrt(eb_fit$var.post)
        model_variances = model_variances[, list(protein, s_resid_eb)]
        input = merge(input, model_variances, by = "protein", all.x = TRUE)
    } else {
        input$s_resid_eb = NA_real_
    }
    input
}


#' Add flag for noisy features
#' @param input data.table
#' @return data.table
#' @keywords internal
.addNoisyFlag = function(input) {
    svar_feature = is_outlier = is_noisy = NULL
    
    feature_vars = .getFeatureVariances(input)
    if (nrow(feature_vars) > 0) {
        input = merge(input, feature_vars, 
                      by = c("protein", "feature"), 
                      all.x = TRUE)
        if (unique(input$label) == "H") {
            input[, is_outlier := FALSE]
        } else {
            input[, is_outlier := .addOutlierInformation(.SD), by = "feature"]
        }
        input[, is_noisy := svar_feature > .getQuantileCutoff(.SD),
              .SDcols = c("feature", "svar_ref")]
        input[, is_noisy := ifelse(is.na(is_noisy), FALSE, is_noisy)]
        input
    } else {
        input[, is_outlier := NA]
        input[, is_noisy := NA]
        input
    }
}


#' @importFrom stats quantile
#' @keywords internal
.getQuantileCutoff = function(input) {
    feature = svar_ref = NULL
    
    quantile(unique(input[, list(feature, svar_ref)])[, svar_ref], 
             0.05, na.rm = TRUE)
}


#' Calculate variances of features
#' @param input data.table
#' @param tolerance cutoff for outliers
#' @return numeric
#' @keywords internal
.getFeatureVariances = function(input, tolerance = 3) {
    s_resid_eb = num_filter = model_residuals = unrep = is_lowcvr = NULL
    log2inty = n_runs = resid_null = NULL
    
    remove_outliers = unique(input$label) == "L"
    if (remove_outliers) {
        input[, num_filter := abs(model_residuals / s_resid_eb) > tolerance]
    } else {
        input[, num_filter := rep(FALSE, .N)]
    }
    input = input[!(num_filter) & !is.na(model_residuals) & !unrep & !is_lowcvr]
    input[, resid_null := log2inty - mean(log2inty, na.rm = TRUE), by = "protein"]
    input[, n_runs := .N, by = "feature"]
    
    sums_of_squares = input[, list(
        svar_feature = sum(model_residuals ^ 2, na.rm = TRUE) / (n_runs - 1) / unique(s_resid_eb ^ 2),
        svar_ref = sum(resid_null ^ 2, na.rm = TRUE) / (n_runs - 1) / unique(s_resid_eb) ^ 2),
        by = c("protein", "feature")]
    unique(sums_of_squares)
}


#' Add flag for outlier
#' @param input data.table
#' @param tol cutoff for outliers
#' @param keep_run if TRUE, completely missing runs will be kept
#' @return logical
#' @keywords internal
.addOutlierInformation = function(input, tol = 3, keep_run = FALSE) {
    result = all_missing = NULL
    
    input$result = abs(input$model_residuals / input$s_resid_eb) > tol
    if (keep_run) {
        input[, all_missing := all(result | is.na(result)), by = "run"]
        input[, result := ifelse(all_missing, FALSE, result)]
    }
    if (is.na(unique(input$s_resid_eb))) {
        input$result = rep(FALSE, nrow(input))
    }
    input$result
}
