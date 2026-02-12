# reticle

**Reticle** — **Retic**ulation detection in sequence a**l**ignm**e**nts

An R package for detecting and classifying reticulation processes in genetic sequence alignments using quartet geometry statistics and machine learning.

## Overview

Phylogenomic analyses routinely encounter topological conflict among gene trees. This conflict can arise from several distinct processes:

- **Reticulation** (hybridisation / introgression)
- **Incomplete lineage sorting** (ILS)
- **Substitution saturation**
- **Among-lineage rate variation**
- Combinations of the above

Reticle uses quartet-level distance statistics — the Holland et al. delta statistic and the Q-residual — together with a random forest classifier trained on simulated data to attribute phylogenetic conflict to its likely source process, on a per-taxon-pair basis.

## Installation

```r
# Install from GitHub
devtools::install_github("duchene/reticle")
```

## Quick start

```r
library(reticle)
library(ape)
library(phangorn)

# Load the pre-trained classifier
rf_model <- load_rf_model()

# Read an alignment and compute a distance matrix
aln <- read.FASTA("my_alignment.fasta")
D   <- as.matrix(dist.logDet(as.phyDat(aln)))

# Classify quartets
qdf <- classify_quartets(D, rf_model)

# Build pairwise conflict and process matrices
mats <- build_pairwise_matrices(qdf, conflict_stat = "r")

# Visualise
plot_reticle(mats)
```

## Pipeline

The analysis has three stages:

1. **Quartet classification** — `classify_quartets()` samples quartets of taxa (pair-covering design), computes geometry statistics (delta, Q, g, r, mean depth), and classifies each quartet into one of seven process categories using a pre-trained random forest.

2. **Pairwise aggregation** — `build_pairwise_matrices()` aggregates quartet-level predictions into taxon-pair summaries: a conflict matrix, per-process probability matrices, and a dominant-process label matrix.

3. **Visualisation** — `plot_reticle()` produces a 6-panel diagnostic figure: conflict heatmap, dominant-process heatmap, uncertainty heatmap, per-taxon certainty, per-taxon process composition, and total conflict barplot.

## Simulation framework

Reticle includes functions to simulate DNA alignments under seven evolutionary scenarios at three noise levels (low, medium, high):

| Scenario | Function |
|---|---|
| Pure reticulation | `simulate_reticulation()` |
| Deep ILS | `simulate_deep_ILS()` |
| Substitution saturation | `simulate_saturation()` |
| Rate variation | `simulate_ratevar()` |
| ILS + reticulation | `simulate_ILS_reticulation()` |
| Reticulation + rate variation | `simulate_reticulation_ratevar()` |
| Reticulation + saturation | `simulate_reticulation_saturation()` |

These are used to train the random forest classifier and can be used to evaluate performance under custom conditions.

## Citation

If you use reticle in your research, please cite:

> Duchene, D.A. (2026). Detecting evolutionary reticulation processes using quartet geometry statistics. *In preparation*.

## License

GPL (>= 3)
