# Setup ----------------------------------------------------------------------
# .buildRunFeatureDesign/.fitRobustRunFeatureModel model a "1 + run + feature"
# design, the same formula .fitHuber fits via MASS::rlm(log2inty ~ run +
# feature). Ground truth for the design itself is an explicit
# stats::model.matrix() build of that same design.
set.seed(20260815)
n = 40
run = sample(paste0("run", 1:5), n, replace = TRUE)
feature = sample(paste0("feat", 1:4), n, replace = TRUE)
design_df = data.frame(run = run, feature = feature)
X = stats::model.matrix(~ run + feature, design_df)

# Test 1: .buildRunFeatureDesign matches an explicit model.matrix build ------
design = MSstats:::.buildRunFeatureDesign(run, feature)
expect_equal(design$num_coefficients, ncol(X))

set.seed(1)
v = rnorm(design$num_coefficients)
u = rnorm(n)
expect_equal(design$multiply(v), as.vector(X %*% v))
expect_equal(design$multiply_transposed(u), as.vector(crossprod(X, u)))

# Test 2: single-level run/feature collapses to intercept-only design -------
design_single = MSstats:::.buildRunFeatureDesign(rep("onlyrun", 10), rep("onlyfeat", 10))
expect_equal(design_single$num_coefficients, 1L)
expect_equal(design_single$multiply(3), rep(3, 10))

# Test 3: .solveLeastSquares matches direct solvers on a well-conditioned system
set.seed(2)
A = matrix(rnorm(30 * 5), 30, 5)
b = rnorm(30)
multiply = function(v) as.vector(A %*% v)
multiply_transposed = function(u) as.vector(crossprod(A, u))
lsqr_fit = MSstats:::.solveLeastSquares(multiply, multiply_transposed, b, ncol(A))
direct_fit = qr.solve(A, b)
expect_equal(lsqr_fit$solution, direct_fit, tolerance = 1e-6)
expect_true(lsqr_fit$stop_reason %in% c("exact solution found",
                                        "least squares solution found"))

# Test 4: .solveLeastSquares degrades gracefully (minimum-norm solution, no
# error) on a rank-deficient system, unlike MASS::rlm's explicit singularity
# check -----------------------------------------------------------------------
A_deficient = cbind(A, A[, 1] + A[, 2])
multiply_d = function(v) as.vector(A_deficient %*% v)
multiply_transposed_d = function(u) as.vector(crossprod(A_deficient, u))
lsqr_deficient = MSstats:::.solveLeastSquares(multiply_d, multiply_transposed_d,
                                              b, ncol(A_deficient))
fitted_lsqr = as.vector(A_deficient %*% lsqr_deficient$solution)
fitted_lm = fitted(lm.fit(A_deficient, b))
expect_equal(fitted_lsqr, fitted_lm, tolerance = 1e-6)

# Test 5: .fitRobustRunFeatureModel agrees with MASS::rlm(scale.est = "Huber")
set.seed(3)
run2 = sample(paste0("run", 1:6), 60, replace = TRUE)
feature2 = sample(paste0("feat", 1:5), 60, replace = TRUE)
run_effect = c(0, 0.5, -0.3, 0.8, -0.6, 0.2)[as.integer(factor(run2))]
feature_effect = c(0, 0.4, -0.2, 0.3, -0.5)[as.integer(factor(feature2))]
y2 = 10 + run_effect + feature_effect + rnorm(60, sd = 0.2)
y2[1:3] = y2[1:3] + 5 # a few outliers, exercising the Huber downweighting

fit_mass = MASS::rlm(y2 ~ run2 + feature2, scale.est = "Huber")
fit_lsqr = MSstats:::.fitRobustRunFeatureModel(y2, run2, feature2)

expect_true(fit_lsqr$converged)
expect_equal(unname(coef(fit_mass)), unname(fit_lsqr$coefficients), tolerance = 1e-4)
expect_equal(fit_mass$s, fit_lsqr$scale, tolerance = 1e-4)
expect_equal(unname(residuals(fit_mass)), unname(fit_lsqr$residuals), tolerance = 1e-4)
expect_equal(fit_lsqr$df.residual, nrow(model.matrix(fit_mass)) - ncol(model.matrix(fit_mass)))

# Test 6: only a run is missing, with explicit levels. The caller passes
# run_levels that still include run6, but every run6 observation is NA and
# dropped, so run6 becomes an all-zero design column. .fitRobustRunFeatureModel
# still handles it (no error, minimum-norm solution) and keeps that column in
# rank. .fitHuberLSQR never passes empty levels; see Test 7.
# ------------------------------------------------------------------------------
all_run_levels = sort(unique(run2)) # includes run6
all_feature_levels = sort(unique(feature2))
y3 = y2
y3[run2 == "run6"] = NA
keep = !is.na(y3)
expect_false("run6" %in% run2[keep])
fit_edge = MSstats:::.fitRobustRunFeatureModel(y3[keep], run2[keep], feature2[keep],
                                               run_levels = all_run_levels,
                                               feature_levels = all_feature_levels)
expect_true(fit_edge$converged)
expect_false(anyNA(fit_edge$coefficients))
full_design_df = data.frame(run2 = run2, feature2 = feature2)
expect_equal(fit_edge$rank, ncol(model.matrix(~ run2 + feature2, full_design_df)))

# Test 6b: only a feature is missing, with explicit levels. Same as Test 6,
# but feat5 is the level with no observed rows.
# ------------------------------------------------------------------------------
y4 = y2
y4[feature2 == "feat5"] = NA
keep_feature = !is.na(y4)
expect_false("feat5" %in% feature2[keep_feature])
fit_edge_feature = MSstats:::.fitRobustRunFeatureModel(
    y4[keep_feature], run2[keep_feature], feature2[keep_feature],
    run_levels = all_run_levels, feature_levels = all_feature_levels)
expect_true(fit_edge_feature$converged)
expect_false(anyNA(fit_edge_feature$coefficients))
expect_equal(fit_edge_feature$rank,
             ncol(model.matrix(~ run2 + feature2, full_design_df)))

# Test 7: .fitHuberLSQR matches MASS::rlm when a run and a feature are
# entirely missing for a protein.
set.seed(7)
protein_data = data.table::CJ(run = paste0("run", 1:6), feature = paste0("feat", 1:5))
protein_data[, log2inty := 20 + rnorm(.N, sd = 0.3)]
protein_data[1, log2inty := log2inty + 3] # an outlier
protein_data[run == "run3", log2inty := NA]
protein_data[feature == "feat4", log2inty := NA]
fit_mass_na = MASS::rlm(log2inty ~ run + feature, data = protein_data,
                        scale.est = "Huber")
fit_lsqr_na = MSstats:::.fitHuberLSQR(protein_data)
expect_true(fit_lsqr_na$converged)
expect_equal(fit_lsqr_na$df.residual, summary(fit_mass_na)$df[2])
expect_equal(fit_lsqr_na$scale, summary(fit_mass_na)$sigma, tolerance = 1e-4)
expect_equal(unname(fit_lsqr_na$residuals), unname(residuals(fit_mass_na)),
             tolerance = 1e-4)

# Test 8: .isRunFeatureDesignConnected -------------------------------------
expect_true(MSstats:::.isRunFeatureDesignConnected(run, feature))
expect_true(MSstats:::.isRunFeatureDesignConnected(character(0), character(0)))
expect_true(MSstats:::.isRunFeatureDesignConnected(rep("r1", 3), c("f1", "f2", "f3")))
# Two blocks: runs 1-2 x features 1-2 and runs 3-4 x features 3-4.
blocks = rbind(data.table::CJ(run = c("run1", "run2"), feature = c("feat1", "feat2")),
               data.table::CJ(run = c("run3", "run4"), feature = c("feat3", "feat4")))
expect_false(MSstats:::.isRunFeatureDesignConnected(blocks$run, blocks$feature))
# One shared observation (run3 x feat1) joins the blocks.
joined = rbind(blocks, data.table::data.table(run = "run3", feature = "feat1"))
expect_true(MSstats:::.isRunFeatureDesignConnected(joined$run, joined$feature))
# A chain that needs several propagation passes: r1-f1-r2-f2-r3-f3-r4.
chain_run = c("r4", "r3", "r3", "r2", "r2", "r1")
chain_feature = c("f3", "f3", "f2", "f2", "f1", "f1")
expect_true(MSstats:::.isRunFeatureDesignConnected(chain_run, chain_feature))
expect_false(MSstats:::.isRunFeatureDesignConnected(c("r1", "r2", "r3"),
                                                     c("f1", "f2", "f3")))

# Test 9: a disconnected design fails under both methods --------------------
# e.g. a DIA protein where runs 1-2 measure features 1-2 and runs 3-4
# measure features 3-4. MASS::rlm stops ("'x' is singular"); .fitHuberLSQR
# must stop too, so .calculateProteinVariance returns NA for both methods.
set.seed(9)
disconnected = data.table::copy(blocks)
disconnected[, log2inty := 20 + rnorm(.N, sd = 0.3)]
expect_error(MASS::rlm(log2inty ~ run + feature, data = disconnected,
                       scale.est = "Huber"))
expect_error(MSstats:::.fitHuberLSQR(disconnected), "disconnected")
# NA rows must not count as connections: run3 x feat1 is present but NA.
disconnected_na = rbind(disconnected,
                        data.table::data.table(run = "run3", feature = "feat1",
                                               log2inty = NA_real_))
expect_error(MSstats:::.fitHuberLSQR(disconnected_na), "disconnected")
variance_input = data.table::copy(disconnected)
variance_input[, `:=`(protein = "prot1", is_lowcvr = FALSE, unrep = FALSE)]
for (method in c("highQuality", "highQuality-lsqr")) {
    variance = MSstats:::.calculateProteinVariance(variance_input, method)
    expect_true(all(is.na(unlist(variance))), info = method)
}

# Test 10: an LSQR solve that stops without a solution makes the fit
# non-converged ----------------------------------------------------------------
fit_capped = MSstats:::.fitRobustRunFeatureModel(y2, run2, feature2,
                                                 lsqr_max_iterations = 1)
expect_false(fit_capped$converged)
expect_true(MSstats:::.isLeastSquaresFailure("reached max iterations"))
expect_true(MSstats:::.isLeastSquaresFailure("matrix too ill-conditioned"))
expect_false(MSstats:::.isLeastSquaresFailure("least squares solution found"))
expect_false(MSstats:::.isLeastSquaresFailure("exact solution found"))

# Test 11: a failed weighted solve leaves a consistent fit, and an LSQR
# iteration limit below 1 is rejected ------------------------------------------
# Every cell of this 2x2 design sums to zero, so the initial fit is exact
# (t(A) %*% y is zero) but the first weighted solve hits the 1-iteration cap.
capped_data = data.table::CJ(run = c("r1", "r2"), feature = c("f1", "f2"), rep = 1:5)
capped_data[, log2inty := rep(c(1, 1, 2, 4, -8), 4)]
fit_weighted_fail = MSstats:::.fitRobustRunFeatureModel(
    capped_data$log2inty, capped_data$run, capped_data$feature,
    lsqr_max_iterations = 1)
capped_design = MSstats:::.buildRunFeatureDesign(capped_data$run, capped_data$feature)
expect_false(fit_weighted_fail$converged)
expect_equal(fit_weighted_fail$fitted.values,
             capped_design$multiply(fit_weighted_fail$coefficients))
expect_equal(fit_weighted_fail$residuals,
             capped_data$log2inty - fit_weighted_fail$fitted.values)
expect_error(MSstats:::.solveLeastSquares(multiply, multiply_transposed, b,
                                          ncol(A), max_iterations = 0),
             "at least 1")
expect_error(MSstats:::.fitRobustRunFeatureModel(y2, run2, feature2,
                                                 lsqr_max_iterations = 0),
             "at least 1")
