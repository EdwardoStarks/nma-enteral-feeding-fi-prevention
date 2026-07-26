#!/usr/bin/env Rscript
# Frequentist NMA: enteral feeding strategies for preventing FI
# netmeta package

library(netmeta)
library(meta)

# ---- Load data ----
setwd("/Users/edwardstark/Desktop/cc_project/NMA-EN-FI/analysis")
nma <- read.csv("nma_data.csv", stringsAsFactors = FALSE)
cat(sprintf("Loaded %d studies\n", nrow(nma)))

# ---- Build pairwise format for netmeta ----
# For 2-arm studies: direct
# For 3-arm studies: netmeta needs long format with all pairwise comparisons
# netmeta() accepts: TE, seTE, treat1, treat2, studlab, data

# Calculate log(OR) and SE for each study (pairwise format)
studies <- data.frame(
  studlab = character(),
  treat1 = character(),
  treat2 = character(),
  TE = numeric(),
  seTE = numeric(),
  event1 = integer(),
  n1 = integer(),
  event2 = integer(),
  n2 = integer(),
  stringsAsFactors = FALSE
)

for (i in 1:nrow(nma)) {
  s <- nma[i, ]

  # Arm 1 vs Arm 2
  if (!is.na(s$treat1) && !is.na(s$treat2) && s$n1 > 0 && s$n2 > 0) {
    # Event count may exceed n (composite FI sums multiple symptoms) — cap at n
    e1 <- min(s$event1, s$n1)
    e2 <- min(s$event2, s$n2)

    # Add 0.5 continuity correction for zero events
    if (e1 == 0 || e1 == s$n1 || e2 == 0 || e2 == s$n1) {
      e1 <- e1 + 0.5
      e2 <- e2 + 0.5
      n1 <- s$n1 + 1
      n2 <- s$n2 + 1
    } else {
      n1 <- s$n1
      n2 <- s$n2
    }

    # log OR
    or <- (e1 / (n1 - e1)) / (e2 / (n2 - e2))
    te <- log(or)
    se <- sqrt(1/e1 + 1/(n1-e1) + 1/e2 + 1/(n2-e2))

    studies <- rbind(studies, data.frame(
      studlab = s$studlab,
      treat1 = s$treat1,
      treat2 = s$treat2,
      TE = te,
      seTE = se,
      event1 = as.integer(e1),
      n1 = as.integer(n1),
      event2 = as.integer(e2),
      n2 = as.integer(n2),
      stringsAsFactors = FALSE
    ))
  }

  # Arm 1 vs Arm 3 (3-arm studies)
  if (!is.na(s$treat3) && s$treat3 != "" && !is.na(s$n3) && s$n3 > 0 &&
      !is.na(s$n1) && s$n1 > 0) {
    e1 <- min(s$event1, s$n1)
    e3 <- min(s$event3, s$n3)

    if (e1 == 0 || e1 == s$n1 || e3 == 0 || e3 == s$n3) {
      e1 <- e1 + 0.5; e3 <- e3 + 0.5
      n1 <- s$n1 + 1; n3 <- s$n3 + 1
    } else { n1 <- s$n1; n3 <- s$n3 }

    or <- (e1 / (n1 - e1)) / (e3 / (n3 - e3))
    te <- log(or)
    se <- sqrt(1/e1 + 1/(n1-e1) + 1/e3 + 1/(n3-e3))

    studies <- rbind(studies, data.frame(
      studlab = s$studlab,
      treat1 = s$treat1,
      treat2 = s$treat3,
      TE = te,
      seTE = se,
      event1 = as.integer(e1),
      n1 = as.integer(n1),
      event2 = as.integer(e3),
      n2 = as.integer(n3),
      stringsAsFactors = FALSE
    ))
  }

  # Arm 2 vs Arm 3 (3-arm studies)
  if (!is.na(s$treat2) && s$treat2 != "" && !is.na(s$treat3) && s$treat3 != "" &&
      !is.na(s$n2) && s$n2 > 0 && !is.na(s$n3) && s$n3 > 0) {
    e2 <- min(s$event2, s$n2)
    e3 <- min(s$event3, s$n3)

    if (e2 == 0 || e2 == s$n2 || e3 == 0 || e3 == s$n3) {
      e2 <- e2 + 0.5; e3 <- e3 + 0.5
      n2 <- s$n2 + 1; n3 <- s$n3 + 1
    } else { n2 <- s$n2; n3 <- s$n3 }

    or <- (e2 / (n2 - e2)) / (e3 / (n3 - e3))
    te <- log(or)
    se <- sqrt(1/e2 + 1/(n2-e2) + 1/e3 + 1/(n3-e3))

    studies <- rbind(studies, data.frame(
      studlab = s$studlab,
      treat1 = s$treat2,
      treat2 = s$treat3,
      TE = te,
      seTE = se,
      event1 = as.integer(e2),
      n1 = as.integer(n2),
      event2 = as.integer(e3),
      n2 = as.integer(n3),
      stringsAsFactors = FALSE
    ))
  }
}

cat(sprintf("Pairwise comparisons: %d\n", nrow(studies)))

# ---- Run netmeta ----
# Set reference to gastric_continuous (most common comparator)
treatments <- c("gastric_continuous", "gastric_intermittent", "gastric_bolus",
                "postpyloric_continuous", "postpyloric_intermittent")

nm <- netmeta(
  TE = TE,
  seTE = seTE,
  treat1 = treat1,
  treat2 = treat2,
  studlab = studlab,
  data = studies,
  sm = "OR",
  reference.group = "gastric_continuous",
  common = FALSE,   # no common-effect model
  random = TRUE,    # random-effects
  method.tau = "DL", # DerSimonian-Laird (standard)
  tol.multiarm = 0.001,
  details.chkmultiarm = TRUE
)

cat("\n========================================\n")
cat("NETWORK META-ANALYSIS RESULTS\n")
cat("========================================\n\n")

# Summary
print(summary(nm))

# ---- Outputs ----
dir.create("nma_output", showWarnings = FALSE)

# Network plot
pdf("nma_output/network_plot.pdf", width = 8, height = 7)
netgraph(nm,
  seq = treatments,
  points = TRUE, cex.points = 3,
  thickness = "number.of.studies",
  number.of.studies = TRUE,
  plastic = FALSE,
  main = "Network of Enteral Feeding Strategies for Preventing FI"
)
dev.off()
cat("Saved: nma_output/network_plot.pdf\n")

# Forest plot (all treatments vs gastric_continuous)
pdf("nma_output/forest_plot.pdf", width = 10, height = 5)
forest(nm,
  reference.group = "gastric_continuous",
  leftcols = c("studlab"),
  rightcols = c("effect", "ci"),
  xlab = "Odds Ratio (vs gastric_continuous)",
  smlab = "OR"
)
dev.off()
cat("Saved: nma_output/forest_plot.pdf\n")

# League table (random effects)
league <- netleague(nm, digits = 2, bracket = "(",
  common = FALSE, random = TRUE,
  seq = treatments)
cat("\n--- League Table (OR, 95% CI) ---\n")
print(league)
write.csv(league$random, "nma_output/league_table.csv")
cat("Saved: nma_output/league_table.csv\n")

# P-scores
cat("\n--- P-Scores (Treatment Rankings) ---\n")
pscores <- netrank(nm, small.values = "desirable")
print(pscores)
write.csv(pscores$ranking.random, "nma_output/pscores.csv")
cat("Saved: nma_output/pscores.csv\n")

# Net heat plot (inconsistency)
pdf("nma_output/netheat.pdf", width = 10, height = 8)
netheat(nm)
dev.off()
cat("Saved: nma_output/netheat.pdf\n")

# Funnel plot
pdf("nma_output/funnel_plot.pdf", width = 8, height = 7)
funnel(nm, order = "gastric_continuous",
  pch = 19, col = "#2c7bb6",
  main = "Comparison-Adjusted Funnel Plot")
dev.off()
cat("Saved: nma_output/funnel_plot.pdf\n")

# Decomposition of inconsistency (node-splitting)
cat("\n--- Netsplit (Node-Splitting) ---\n")
ns <- netsplit(nm)
print(ns)
write.csv(ns$random, "nma_output/netsplit.csv")
cat("Saved: nma_output/netsplit.csv\n")

# Heterogeneity
cat(sprintf("\nTau² = %.4f, I² = %.1f%%\n", nm$tau2, nm$I2))

cat("\nDone.\n")
