# Optimal Enteral Feeding Strategy for Preventing Feeding Intolerance in Critically Ill Adults

## Network Meta-Analysis Code Repository

**PROSPERO**: CRD420261445726

This repository contains the analysis code and data for a systematic review and network meta-analysis comparing five enteral feeding strategies for preventing feeding intolerance (FI) in critically ill adults.

### Feeding Strategies (5 Treatment Nodes)

| Abbreviation | Strategy |
|---|---|
| GC | Gastric continuous (reference) |
| GI | Gastric intermittent |
| GB | Gastric bolus |
| PPC | Post-pyloric continuous |
| PPI | Post-pyloric intermittent |

### Repository Structure

```
.
├── nma_prep.py              # Data preparation and harmonization
├── nma_netmeta.R            # Frequentist NMA (netmeta v3.6-1)
├── nma_gemtc.R              # Bayesian NMA sensitivity analysis (gemtc v1.0-2)
├── figures_publication.R    # Publication-quality figures (600 DPI)
├── nma_data.csv             # Primary analysis dataset (105 studies, 8647 patients)
├── nma_data_grv.csv         # High gastric residual volume outcome data (53 studies)
├── nma_data_diarrhea.csv    # Diarrhea outcome data (80 studies)
├── nma_output/              # All model outputs
│   ├── league_table.csv     # League table (all pairwise ORs)
│   ├── pscores.csv          # P-score treatment rankings
│   ├── netsplit.csv         # Node-splitting inconsistency results
│   ├── gemtc_results.rds    # Bayesian posterior samples
│   ├── gemtc_ranks.csv      # Bayesian rank probabilities
│   ├── network_plot.pdf     # Network geometry plot
│   ├── forest_plot.pdf      # Forest plot vs reference
│   ├── funnel_plot.pdf      # Comparison-adjusted funnel plot
│   ├── netheat.pdf          # Net heat plot (inconsistency)
│   └── gemtc_forest.pdf     # Bayesian forest plot
└── README.md
```

### Key Results (Primary Harmonized FI Endpoint)

| Strategy vs GC | OR | 95% CI |
|---|---|---|
| Gastric intermittent | 1.05 | 0.73–1.51 |
| Gastric bolus | 3.36 | 2.12–5.33 |
| Post-pyloric continuous | 0.38 | 0.29–0.49 |
| Post-pyloric intermittent | 0.25 | 0.07–0.86 |

- **Heterogeneity**: τ² = 0.44, I² = 47.9%
- **Inconsistency**: Q = 8.84, df = 4, p = 0.065
- **Bayesian DIC**: 374.7
- **P-scores**: PPI (0.929) > PPC (0.814) > GC (0.403) > GI (0.354) > GB (<0.001)

### Software

- R 4.4.2
- netmeta 3.6-1
- gemtc 1.0-2
- JAGS 4.3.2

### Data Availability

The analysis dataset (`nma_data.csv`) contains aggregated arm-level data from 105 published RCTs. Individual participant data are not included. For access to the full extracted dataset, contact the corresponding author.

### License

MIT
