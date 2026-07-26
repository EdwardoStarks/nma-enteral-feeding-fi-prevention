#!/usr/bin/env Rscript
# Bayesian NMA: enteral feeding strategies for preventing FI
# gemtc + JAGS

library(gemtc)
library(coda)

setwd("/Users/edwardstark/Desktop/cc_project/NMA-EN-FI/analysis")

# ---- Load data ----
nma <- read.csv("nma_data.csv", stringsAsFactors = FALSE)
cat(sprintf("Loaded %d studies\n", nrow(nma)))

# ---- Build long format for gemtc ----
# gemtc needs: study, treatment, responders, sampleSize
arms_data <- data.frame(
  study = character(),
  treatment = character(),
  responders = integer(),
  sampleSize = integer(),
  stringsAsFactors = FALSE
)

for (i in 1:nrow(nma)) {
  s <- nma[i, ]

  for (j in 1:3) {
    treat_col <- paste0("treat", j)
    event_col <- paste0("event", j)
    n_col <- paste0("n", j)

    if (!is.na(s[[treat_col]]) && s[[treat_col]] != "" &&
        !is.na(s[[n_col]]) && s[[n_col]] > 0) {

      events <- min(s[[event_col]], s[[n_col]])  # cap at n

      arms_data <- rbind(arms_data, data.frame(
        study = s$studlab,
        treatment = s[[treat_col]],
        responders = as.integer(events),
        sampleSize = as.integer(s[[n_col]]),
        stringsAsFactors = FALSE
      ))
    }
  }
}

cat(sprintf("Arms: %d\n", nrow(arms_data)))

# ---- Create gemtc network ----
network <- mtc.network(
  data.ab = arms_data,
  description = "Enteral Feeding Strategies for Preventing FI"
)

cat(sprintf("Treatments: %s\n", paste(network$treatments, collapse = ", ")))

# ---- Set up model ----
# Random effects, binary outcome, vague priors
model <- mtc.model(
  network,
  type = "consistency",    # consistency model (standard)
  linearModel = "random",  # random effects
  likelihood = "binom",
  link = "logit",
  n.chain = 3,             # 3 chains for convergence assessment
  om.scale = 1
)

cat("Model setup complete\n")

# ---- Run MCMC ----
# 50k burn-in + 50k samples (standard for NMA)
cat("Running MCMC (50k burn-in + 50k samples, 3 chains)...\n")
results <- mtc.run(model,
  n.adapt = 10000,    # adaptation iterations
  n.iter = 100000,    # total iterations per chain
  thin = 10           # thinning interval
)

cat("MCMC complete\n")

# ---- Convergence diagnostics ----
gelman <- gelman.diag(results)
cat(sprintf("\nGelman-Rubin diagnostic:\n"))
print(gelman)

# ---- Summary results ----
summ <- summary(results)
cat("\n--- Relative Effects (OR vs gastric_continuous) ---\n")
print(round(exp(summ$summaries$statistics), 3))

cat("\n--- DIC ---\n")
cat(sprintf("DIC = %.1f\n", results$deviance$DIC))

# ---- Rank probabilities ----
ranks <- rank.probability(results, preferredDirection = -1)  # -1 = lower OR is better (less FI)
cat("\n--- Rank Probabilities ---\n")
print(round(ranks, 3))

# Save rank probabilities
write.csv(ranks, "nma_output/gemtc_ranks.csv")
cat("Saved: nma_output/gemtc_ranks.csv\n")

# ---- Forest plot (relative effects) ----
pdf("nma_output/gemtc_forest.pdf", width = 10, height = 6)
forest(relative.effect(results, "gastric_continuous"),
  use.description = TRUE)
dev.off()
cat("Saved: nma_output/gemtc_forest.pdf\n")

# ---- Save full results ----
saveRDS(results, "nma_output/gemtc_results.rds")
cat("Saved: nma_output/gemtc_results.rds\n")

# ---- Compare with netmeta ----
cat("\n========================================\n")
cat("COMPARISON: netmeta (frequentist) vs gemtc (Bayesian)\n")
cat("========================================\n")
netmeta_OR <- c(
  gastric_bolus = 6.00,
  gastric_continuous = 1.00,
  gastric_intermittent = 0.75,
  postpyloric_continuous = 0.15,
  postpyloric_intermittent = 0.09
)
gemtc_OR <- exp(summ$summaries$statistics[,"Mean"])
names(gemtc_OR) <- rownames(summ$summaries$statistics)

cat("\nTreatment          netmeta(OR)  gemtc(OR)\n")
cat("-----------------------------------------\n")
for (nm in names(netmeta_OR)) {
  if (nm %in% names(gemtc_OR)) {
    cat(sprintf("%-25s %7.2f     %7.2f\n", nm, netmeta_OR[nm], gemtc_OR[nm]))
  }
}

cat("\nDone.\n")
