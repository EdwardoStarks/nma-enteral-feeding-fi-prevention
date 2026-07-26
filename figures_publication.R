#!/usr/bin/env Rscript
# Publication-quality figures for NMA manuscript
# Output: 600 DPI TIFF files in manuscript/figures/

library(netmeta)

setwd("/Users/edwardstark/Desktop/cc_project/NMA-EN-FI/analysis")

# ---- Load data and rerun model ----
nma <- read.csv("nma_data.csv", stringsAsFactors = FALSE)

studies <- data.frame(studlab=character(), treat1=character(), treat2=character(),
  TE=numeric(), seTE=numeric(), stringsAsFactors=FALSE)

for (i in 1:nrow(nma)) {
  s <- nma[i,]
  for (pair in list(c(1,2), c(1,3), c(2,3))) {
    t1 <- pair[1]; t2 <- pair[2]
    if (!is.na(s[[paste0("treat",t2)]]) && s[[paste0("treat",t2)]] != "" &&
        !is.na(s[[paste0("n",t2)]]) && s[[paste0("n",t2)]] > 0 &&
        !is.na(s[[paste0("n",t1)]]) && s[[paste0("n",t1)]] > 0) {
      e1 <- min(s[[paste0("event",t1)]], s[[paste0("n",t1)]])
      e2 <- min(s[[paste0("event",t2)]], s[[paste0("n",t2)]])
      if (e1==0||e1==s[[paste0("n",t1)]]||e2==0||e2==s[[paste0("n",t2)]]) {
        e1<-e1+0.5;e2<-e2+0.5;n1<-s[[paste0("n",t1)]]+1;n2<-s[[paste0("n",t2)]]+1
      } else { n1<-s[[paste0("n",t1)]]; n2<-s[[paste0("n",t2)]] }
      or <- (e1/(n1-e1))/(e2/(n2-e2))
      te <- log(or); se <- sqrt(1/e1+1/(n1-e1)+1/e2+1/(n2-e2))
      studies <- rbind(studies, data.frame(studlab=s$studlab,
        treat1=s[[paste0("treat",t1)]], treat2=s[[paste0("treat",t2)]],
        TE=te, seTE=se))
    }
  }
}

treatments <- c("gastric_continuous", "gastric_intermittent", "gastric_bolus",
                "postpyloric_continuous", "postpyloric_intermittent")

nm <- netmeta(TE=TE, seTE=seTE, treat1=treat1, treat2=treat2, studlab=studlab,
  data=studies, sm="OR", reference.group="gastric_continuous",
  common=FALSE, random=TRUE, method.tau="DL", tol.multiarm=0.001)

# ---- Output directory ----
dir.create("../manuscript/figures", showWarnings = FALSE, recursive = TRUE)
out <- "../manuscript/figures"

# ---- Color palette (color-blind friendly: Wong 2011) ----
# Vermillion, bluish green, sky blue, orange, reddish purple
cbPalette <- c("#D55E00", "#E69F00", "#009E73", "#0072B2", "#CC79A7")
names(cbPalette) <- treatments

# ---- 1. Network Plot ----
cat("Generating Figure 1: Network plot...\n")
tiff(file.path(out, "Fig1_network.tiff"), width=8, height=7, units="in", res=600,
     compression="lzw")

# Short labels for plot
short_labs <- c("Gastric\nContinuous", "Gastric\nIntermittent",
                "Gastric\nBolus", "Post-pyloric\nContinuous",
                "Post-pyloric\nIntermittent")

netgraph(nm,
  seq = treatments,
  labels = short_labs,
  points = TRUE,
  cex.points = 4,
  col.points = cbPalette,
  cex = 1.2,
  thickness = "number.of.studies",
  number.of.studies = TRUE,
  plastic = FALSE,
  offset = 0.03,
  main = ""
)
title(main = "Network of Enteral Feeding Strategies for Preventing\nFeeding Intolerance in Critically Ill Adults",
      cex.main = 1.4, line = 1)

# Legend
legend("bottomright",
  legend = c("Node size: total patients", "Edge width: number of studies",
             "Numbers on edges: study count"),
  bty = "n", cex = 0.8, text.col = "gray40")

dev.off()
cat("  Saved: Fig1_network.tiff\n")

# ---- 2. Forest Plot ----
cat("Generating Figure 2: Forest plot...\n")
tiff(file.path(out, "Fig2_forest.tiff"), width=12, height=8, units="in", res=600,
     compression="lzw")

forest(nm,
  reference.group = "gastric_continuous",
  sortvar = NULL,
  leftcols = c("studlab"),
  leftlabs = c("Treatment"),
  rightcols = c("effect", "ci"),
  rightlabs = c("OR", "95% CI"),
  xlab = "Odds Ratio (vs Gastric Continuous)",
  smlab = "",
  label.left = "Favors named strategy",
  label.right = "Favors gastric continuous",
  col.by = "#333333",
  col.square = "#0072B2",
  col.diamond = "#D55E00",
  col.diamond.lines = "#D55E00",
  hetstat = TRUE,
  print.tau2 = TRUE,
  print.I2 = TRUE,
  print.pval.Q = TRUE,
  digits = 2
)

dev.off()
cat("  Saved: Fig2_forest.tiff\n")

# ---- 3. Net Heat Plot ----
cat("Generating Figure 3: Net heat plot...\n")
tiff(file.path(out, "Fig3_netheat.tiff"), width=10, height=8, units="in", res=600,
     compression="lzw")

netheat(nm,
  main = "",
  cex.main = 1.2
)
title(main = "Net Heat Plot: Assessment of Inconsistency\nAcross Treatment Comparisons",
      cex.main = 1.4)

dev.off()
cat("  Saved: Fig3_netheat.tiff\n")

# ---- 4. Funnel Plot ----
cat("Generating Figure 4: Funnel plot...\n")
tiff(file.path(out, "Fig4_funnel.tiff"), width=8, height=7, units="in", res=600,
     compression="lzw")

funnel(nm,
  order = "gastric_continuous",
  pch = 19,
  col = adjustcolor("#0072B2", alpha.f = 0.6),
  cex = 1.2,
  main = "",
  cex.main = 1.4,
  studlab = FALSE
)
title(main = "Comparison-Adjusted Funnel Plot\n(Publication Bias Assessment)",
      cex.main = 1.4)

dev.off()
cat("  Saved: Fig4_funnel.tiff\n")

# ---- 5. P-score Ranking Bar Plot ----
cat("Generating Figure 5: P-score rankings...\n")

pscores_obj <- netrank(nm, small.values = "desirable")
pscores_vals <- pscores_obj$Pscore.random

# Sort by p-score descending
pscores_vals <- sort(pscores_vals, decreasing = TRUE)

tiff(file.path(out, "Fig5_pscores.tiff"), width=8, height=5, units="in", res=600,
     compression="lzw")

par(mar = c(5, 10, 4, 2))
bp <- barplot(pscores_vals * 100,
  horiz = TRUE,
  names.arg = c("Post-pyloric\nIntermittent",
                "Post-pyloric\nContinuous",
                "Gastric\nContinuous",
                "Gastric\nIntermittent",
                "Gastric\nBolus"),
  col = cbPalette[names(pscores_vals)],
  border = NA,
  xlab = "P-score (%)",
  xlim = c(0, 100),
  main = "",
  las = 1,
  cex.names = 1.0,
  cex.axis = 1.0
)
title(main = "Treatment Rankings by P-Score\n(Higher = Better for Preventing FI)",
      cex.main = 1.4)

# Add value labels
for (i in 1:length(bp)) {
  text(pscores_vals[i] * 100 + 3, bp[i],
       sprintf("%.1f%%", pscores_vals[i] * 100),
       pos = 4, cex = 0.9)
}

dev.off()
cat("  Saved: Fig5_pscores.tiff\n")

# ---- Summary ----
cat("\nAll figures saved to manuscript/figures/\n")
cat("Format: TIFF, 600 DPI, LZW compression\n")
cat("Ready for journal submission.\n")
