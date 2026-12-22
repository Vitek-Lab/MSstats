# Synthetic label-free summaries, with one measured feature per injection.
compare = function(subject, group, abundance, variance = NULL, contrasts = "pairwise") {
    runs = seq_along(subject)
    pld = data.frame(
        RUN = runs, originalRUN = runs, Protein = "P1",
        GROUP = factor(group), SUBJECT = factor(subject),
        LogIntensities = abundance, more50missing = FALSE,
        NumMeasuredFeature = 1, TotalGroupMeasurements = ave(runs, group, FUN = length)
    )
    pld$Variance = variance
    data = list(ProteinLevelData = pld, FeatureLevelData = data.frame(Label = "L"))
    groupComparison(contrasts, data, use_log_file = FALSE)
}

# Eight subjects in two arms. Treating subjects as fixed effects gives
# 16 residual df with triplicates, but only 1 with a single reinjection.
subject = rep(1:8, each = 3)
group = rep(c("A", "B"), each = 12)
y = rep(c(10, 11, 9, 12, 14, 12, 11, 13), each = 3) + c(-0.2, 0, 0.2)
balanced = compare(subject, group, y)
expect_equal(balanced$ComparisonResult$DF, 6, tolerance = 1e-4)
expect_true(balanced$ComparisonResult$pvalue > 0.05)

keep = c(1, 2, seq(4, 24, 3))
partial = compare(subject[keep], group[keep], y[keep])
fit = partial$FittedModel[[1]]
result = partial$ComparisonResult
expect_identical(class(fit)[1], "lmerMod")
expect_true(result$DF > 5 && result$DF < 6)
expect_identical(result$log2FC, -unname(lme4::fixef(fit)[2]))
expect_identical(result$SE, sqrt(as.matrix(vcov(fit))[2, 2]))
expect_identical(result$Tvalue, result$log2FC / result$SE)
expect_equal(result$pvalue, 2 * pt(abs(result$Tvalue), result$DF, lower.tail = FALSE))

# Without reinjections, the ordinary linear model keeps its residual df.
one = seq(1, 24, 3)
linear = compare(subject[one], group[one], y[one])
expect_equal(linear$ComparisonResult$DF, 6)

# Repeated measures with duplicate injections and unequal MSstats+ weights.
# Fit the reference directly with weights stored in the model data.
s = rep(1:6, 3)
g = rep(c("A", "B", "C"), each = 6)
mu = 10 + rep(c(-1, 1, 0, 2, 3, -2), 3) + rep(0:2, each = 6) +
    rep(c(0.2, -0.1, 0.1, -0.3, 0.1, 0.2, -0.1), length.out = 18)
v = rep(c(0.0001, 0.04, 0.012, 0.07, 0.1, 0.03, 0.05), length.out = 36)
weighted = compare(rep(s, each = 2), rep(g, each = 2),
                   rep(mu, each = 2) + c(-0.05, 0.05), v)
d = weighted$ModelQC
d$w = 1 / pmax(v, 0.001)
reference = lmerTest::lmer(ABUNDANCE ~ GROUP + (1|SUBJECT) + (1|GROUP:SUBJECT),
                           data = d, weights = w)
L = rbind(c(0, -1, 0), c(0, 0, -1), c(0, 1, -1))
expected = apply(L, 1, function(x) lmerTest::contest1D(reference, x)$df)
expect_equal(weighted$ComparisonResult$DF, expected, tolerance = 1e-5)
expect_true(diff(range(weighted$ComparisonResult$DF)) > 0.1)

# A zero contrast leaves inference for the other paired comparison intact.
cm = rbind(valid = c(1, -1, 0), zero = c(0, 0, 0))
colnames(cm) = c("A", "B", "C")
paired = compare(s, g, mu, contrasts = cm)$ComparisonResult
expect_equal(paired$DF[1], 10, tolerance = 1e-4)
expect_true(is.na(paired$DF[2]) && is.na(paired$pvalue[2]))

# A boundary estimate of zero subject variance can still give a valid df.
boundary = compare(subject, group, rep(c(10, 13), each = 12) + c(-0.2, 0, 0.2))
expect_true(lme4::isSingular(boundary$FittedModel[[1]]))
expect_equal(boundary$ComparisonResult$DF, 22, tolerance = 1e-4)

# Native contrast arithmetic must retain fractional df and small upper tails.
params = list(cf = matrix(-50), vcv = matrix(1), df = 30.5)
extreme = MSstats:::get_estimable_fixed_random(params, 1)
expect_identical(extreme$DF, 30.5)
expect_true(extreme$pvalue > 0)
expect_equal(log(extreme$pvalue), log(2) + pt(-50, 30.5, log.p = TRUE))
params$df = NA_real_
unavailable = MSstats:::get_estimable_fixed_random(params, 1)
expect_true(is.na(unavailable$pvalue))
expect_identical(unavailable$Tvalue, -50)

# Unavailable Satterthwaite df for a finite contrast emits one summary warning.
missing_df_in = list(list(
    data.frame(Protein = "P1", GROUP = factor("A"), SUBJECT = factor("1"), ABUNDANCE = 1),
    data.table::data.table(
        Protein = "P1", Label = "A-B", logFC = 1.5, SE = 0.5, Tvalue = 3,
        DF = NA_real_, pvalue = NA_real_, issue = NA_character_,
        MissingPercentage = 0
    ),
    NULL
))
summarized_stub = list(ProteinLevelData = data.frame(Protein = "P1"))
expect_warning(
    warned_out <- MSstatsGroupComparisonOutput(missing_df_in, summarized_stub),
    pattern = "Satterthwaite degrees of freedom"
)
expect_true(is.na(warned_out$ComparisonResult$DF) &&
            is.na(warned_out$ComparisonResult$pvalue) &&
            is.na(warned_out$ComparisonResult$adj.pvalue))
expect_identical(warned_out$ComparisonResult$Tvalue, 3)
