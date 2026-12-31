# =============================================================================
# Sample size calculator: amino acid feeding experiments in muscle cell culture
# Edit the values below, then run the whole script.
# =============================================================================

design      <- "one-way"  # "one-way" (groups vs control) or "two-way" (two-way ANOVA)
cv          <- 0.16       # within-study CV (Table 1 or Table 5, or your own pilot)
power       <- 0.80       # desired power

# ---- Used only when design is "one-way" -------------------------------------
fold_change <- 1.35       # smallest fold change vs control worth detecting
groups      <- 4          # number of groups, including the control
correction  <- "dunnett"  # "none", "bonferroni", "dunnett" or "tukey"

# ---- Used only when design is "two-way" -------------------------------------
factor_A <- "Amino acids"   # name of the factor in the rows of the table
factor_B <- "Inhibitor"     # name of the factor in the columns of the table
# Expected fold change of every group vs the control group (control = 1.00).
# Add rows or columns for more levels, e.g. three doses = one more row.
expected <- rbind(
  #  no inhibitor, inhibitor
  c(1.00,          1.00),   # no amino acids
  c(1.35,          1.00)    # amino acids
)
effect   <- "interaction"   # effect to power for: "interaction", "A" or "B"

# =============================================================================
# Nothing below needs editing. 
# =============================================================================
#install packages
install.packages(c("mvtnorm","pwr"))
library(mvtnorm)
library(pwr)

# Smallest whole n per group (2 or more) that reaches the target power
find_n <- function(power_fn, target) {
  hi <- 2
  while (power_fn(hi) < target) {
    hi <- hi * 2
    if (hi > 1e6) stop("more than a million per group needed: the effect is too small to power for")
  }
  lo <- max(2, hi / 2)
  while (lo < hi) {
    mid <- floor((lo + hi) / 2)
    if (power_fn(mid) >= target) hi <- mid else lo <- mid + 1
  }
  hi
}

if (design == "one-way") {

  # Cohen's d, assuming control SD = CV and treatment SD = CV * fold change
  d <- (fold_change - 1) / sqrt((cv^2 + (cv * fold_change)^2) / 2)

  # Per-comparison alpha that keeps the family-wise alpha at 0.05
  comparisons <- groups - 1
  df_approx   <- 40  # error df used for the Dunnett and Tukey critical values
  alpha <- switch(correction,
    none       = 0.05,
    bonferroni = 0.05 / comparisons,
    dunnett    = {
      if (comparisons == 1) 0.05 else {
        set.seed(1)
        R <- matrix(0.5, comparisons, comparisons); diag(R) <- 1
        crit <- mvtnorm::qmvt(0.95, tail = "both.tails", df = df_approx, corr = R)$quantile
        2 * pt(-crit, df_approx)
      }
    },
    tukey      = 2 * pt(-qtukey(0.95, groups, df_approx) / sqrt(2), df_approx),
    stop("correction must be 'none', 'bonferroni', 'dunnett' or 'tukey'")
  )

  label <- switch(correction, none = "no correction", bonferroni = "Bonferroni",
                  dunnett = "Dunnett", tukey = "Tukey")
  n_comp <- if (correction == "tukey") groups * (groups - 1) / 2 else comparisons
  comp_text <- if (correction == "tukey") "pairwise comparisons" else "comparisons with control"

  # Two-sided, two-sample t-test (the same calculation as G*Power)
  power_at <- function(n_per_group) {
    sapply(n_per_group, function(k)
      pwr.t.test(n = k, d = d, sig.level = alpha,
                 type = "two.sample", alternative = "two.sided")$power)
  }
  n <- find_n(power_at, power)

  result_text <- sprintf(paste0(
    "\nEffect size d = %.2f\nPer-comparison alpha = %.4f (%s, %d %s)\n",
    "Sample size = %d independent experiments per group (%d in total)\n\n",
    "Methods sentence: To detect a %.2f-fold change vs control with a within-study CV of %.2f ",
    "(d = %.2f), %.0f%% power and a two-sided alpha of %.4f (%s, %d %s), ",
    "%d independent experiments per group were required.\n"),
    d, alpha, label, n_comp, comp_text, n, n * groups,
    fold_change, cv, d, power * 100, alpha, label, n_comp, comp_text, n)

  plot_title <- sprintf("Power to detect a %.2f-fold change (CV = %.2f, d = %.2f)\n%s, %d %s",
                        fold_change, cv, d, label, n_comp, comp_text)

} else if (design == "two-way") {

  # Balanced, between-group two-way ANOVA; each effect is tested at alpha = 0.05
  alpha <- 0.05
  if (!is.matrix(expected) || nrow(expected) < 2 || ncol(expected) < 2 ||
      anyNA(expected) || any(expected <= 0))
    stop("expected must be a table of fold changes above 0, with at least 2 rows and 2 columns")
  if (!effect %in% c("interaction", "A", "B"))
    stop("effect must be 'interaction', 'A' or 'B'")
  levels_A <- nrow(expected)
  levels_B <- ncol(expected)
  groups   <- levels_A * levels_B

  # Common SD: each group's SD = CV * its mean, pooled across groups
  sd_pooled <- cv * sqrt(mean(expected^2))

  # Split the expected means into main effects and interaction
  grand <- mean(expected)
  dev_A <- rowMeans(expected) - grand
  dev_B <- colMeans(expected) - grand
  dev_AB <- expected - grand - outer(dev_A, dev_B, "+")

  # Cohen's f and numerator df for each effect
  f_all <- c(A = sqrt(mean(dev_A^2)), B = sqrt(mean(dev_B^2)),
             interaction = sqrt(mean(dev_AB^2))) / sd_pooled
  f_all[f_all < 1e-8] <- 0
  df_all <- c(A = levels_A - 1, B = levels_B - 1,
              interaction = (levels_A - 1) * (levels_B - 1))
  names_all <- c(A = paste(factor_A, "main effect"), B = paste(factor_B, "main effect"),
                 interaction = paste(factor_A, "x", factor_B, "interaction"))

  # F-test power (the same calculation as G*Power, "fixed effects, special, main
  # effects and interactions")
  anova_power <- function(n_per_group, which_effect) {
    df_error <- groups * (n_per_group - 1)
    f_crit   <- qf(1 - alpha, df_all[[which_effect]], df_error)
    pf(f_crit, df_all[[which_effect]], df_error,
       ncp = f_all[[which_effect]]^2 * groups * n_per_group, lower.tail = FALSE)
  }
  if (f_all[[effect]] == 0)
    stop("the expected table contains no ", names_all[[effect]], ", so there is nothing to detect")
  power_at <- function(n_per_group) anova_power(n_per_group, effect)
  n <- find_n(power_at, power)

  # Required n for all three effects, then the same wording as the one-way design
  n_text <- sapply(names(f_all), function(e)
    if (f_all[[e]] == 0) "none (no effect in table)" else
      as.character(find_n(function(k) anova_power(k, e), power)))
  effects_text <- paste0(sprintf("%-45s f = %.2f   n per group = %s%s\n",
                                 names_all, f_all, n_text,
                                 ifelse(names(f_all) == effect, "   <- used", "")),
                         collapse = "")
  fold_text <- paste(sprintf("%.2f", t(expected)), collapse = ", ")
  result_text <- paste0("\n", effects_text, sprintf(paste0(
    "\nEffect size f = %.2f\nAlpha = %.4f (%d x %d two-way ANOVA, %s)\n",
    "Sample size = %d independent experiments per group (%d in total)\n\n",
    "Methods sentence: To detect the %s (expected fold changes vs control: %s) ",
    "with a within-study CV of %.2f (f = %.2f), %.0f%% power and an alpha of %.4f ",
    "(%d x %d two-way ANOVA), %d independent experiments per group were required.\n"),
    f_all[[effect]], alpha, levels_A, levels_B, names_all[[effect]], n, n * groups,
    names_all[[effect]], fold_text, cv, f_all[[effect]], power * 100, alpha,
    levels_A, levels_B, n))

  plot_title <- sprintf("Power to detect the %s\n%d x %d ANOVA (CV = %.2f, f = %.2f)",
                        names_all[[effect]], levels_A, levels_B, cv, f_all[[effect]])

} else {
  stop("design must be 'one-way' or 'two-way'")
}

# =============================================================================
# Plot: power by sample size, using the same settings as above
# =============================================================================
# Run the x-axis from n = 2 to the n that gives 99% power (or a little past n)
n_99   <- find_n(power_at, max(0.99, power))
n_max  <- max(n_99, n + 3)
n_seq  <- 2:n_max
curve_power <- 100 * power_at(n_seq)
n_power     <- 100 * power_at(n)    # power actually achieved at the chosen n

old_par <- par(mar = c(4.5, 4.5, 3.5, 1), las = 1, bty = "l")
plot(n_seq, curve_power, type = "l", lwd = 2, col = "grey35",
     xlim = c(2, n_max), ylim = c(0, 104), yaxs = "i", yaxt = "n",
     xlab = "Independent experiments per group (n)", ylab = "Power (%)")
axis(2, at = seq(0, 100, 20))
title(main = plot_title, adj = 0, font.main = 1, cex.main = 1)
abline(h = power * 100, lty = 2, col = "grey55")
if (n_max <= 40) points(n_seq, curve_power, pch = 21, bg = "white", col = "grey35")
points(n, n_power, pch = 19, cex = 1.6, col = "#0072B2")
legend("bottomright", bty = "n", inset = 0.02,
       legend = c(sprintf("Required n = %d (%.0f%% power)", n, n_power),
                  sprintf("Target power (%.0f%%)", power * 100)),
       pch = c(19, NA), lty = c(NA, 2), pt.cex = c(1.6, NA),
       col = c("#0072B2", "grey55"))
par(old_par)

# To save the plot, uncomment the next line (run it with the plot showing)
# dev.copy(png, "power_by_sample_size.png", width = 6, height = 4.5, units = "in", res = 300); dev.off()

# =============================================================================
# Results in words (printed last so they are easy to find in the console)
# =============================================================================
cat(result_text)
