# reticle

**Reticle** — **Retic**ulation detection in sequence a**l**ignm**e**nts

An R package for detecting and classifying evolutionary reticulation processes in phylogenomic sequence alignments. Reticle attributes phylogenetic conflict to its likely source on a per-taxon-pair basis, using quartet geometry statistics and a trained random forest classifier.

---

## What it does

Topological conflict in multi-locus alignments can arise from several distinct processes:

| Process | Description |
|---|---|
| **Reticulation** | Hybridisation, introgression, or horizontal gene transfer producing genealogical conflict. |
| **Deep ILS** | Incomplete lineage sorting from ancestral population structure. |
| **Substitution saturation** | Multiple substitutions at the same site degrading the tree-like distance signal. |
| **Among-lineage rate variation** | Fast-evolving lineages distorting pairwise distances. |
| **Mixed scenarios** | ILS + reticulation, reticulation + rate variation, reticulation + saturation. |

Reticle identifies which process dominates each taxon pair by examining the shape of the quartet distance matrix — how non-tree-like it is, how asymmetric the conflict is, how deep the lineages are, and whether distances show signs of saturation.

---

## Installation

```r
devtools::install_github("duchene/reticle")
```

Dependencies: `ape`, `phangorn`, `randomForest`.

---

## Quick start

```r
library(reticle)

result <- reticle("my_alignment.fasta")
plot_reticle(result$pairwise)
```

`reticle()` is the main function. It takes an alignment, runs the full pipeline, and returns a list containing per-quartet predictions, pairwise taxon summaries, and the distance matrix. With `n_boot`, it also returns bootstrap uncertainty estimates:

```r
result <- reticle("my_alignment.fasta", n_boot = 100)
plot_reticle(result$pairwise, bootstrap_sd = result$bootstrap$sd_conflict)
```

Accepted input formats: FASTA file path, `phyDat`, `DNAbin`, `AAbin`, or character matrix. DNA, amino acid, and binary (0/1) data are all supported.

---

## Pipeline

```
Alignment (FASTA / phyDat / DNAbin / AAbin / binary)
      │
      ▼  reticle()
 ┌─────────────────────────────────────────────────────────────┐
 │  1. Detect data type (DNA / AA / binary)                    │
 │  2. Compute PRIMARY distance matrix (D)   <- logDet        │
 │  3. Compute HAMMING distance matrix (Dh)  <- p-distance    │
 │  4. n_sites = total alignment columns                       │
 └─────────────────────────────────────────────────────────────┘
      │   D, Dh, n_sites
      ▼  classify_quartets()
 For each quartet (A, B, C, D):
 ┌─────────────────────────────────────────────────────────────┐
 │  Extract 4x4 submatrix of D                                 │
 │    -> delta, Q-residual, g, r, mean_pairwise_raw            │
 │  Extract 4x4 submatrix of Dh                                │
 │    -> hamming_logdet_ratio = mean(Dh) / mean(D)             │
 │  log10_total_sites = log10(n_sites)                         │
 │                                                             │
 │  8 features -> two-tier random forest:                      │
 │                                                             │
 │  Tier 1 (binary): reticulate vs. non-reticulate?            │
 │     YES -> Tier 2a (4-class): which reticulate sub-process? │
 │     NO  -> Tier 2b (3-class): which non-reticulate process? │
 └─────────────────────────────────────────────────────────────┘
      │   per-quartet predictions + probabilities
      ▼  build_pairwise_matrices()
 Aggregate per-quartet predictions into taxon x taxon matrices
      │
      ▼  plot_reticle()
 6-panel diagnostic figure
```

The two-tier routing is fully automatic — the bundled model loaded by `load_rf_model()` is a list with `$tier1`, `$tier2a`, and `$tier2b`, and `reticle()` handles the routing internally. The output `$quartets` data frame includes a `tier1_prediction` column recording which branch each quartet took, and `tier1_prob_reticulate` giving the tier-1 confidence.

### Why two distance matrices?

The primary matrix (logDet by default) provides the quartet geometry features. The Hamming matrix is used alongside it solely to compute `hamming_logdet_ratio` — a saturation detector. Under low divergence the two measures agree (ratio ≈ 1); under saturation, Hamming plateaus while logDet continues to grow (ratio drops well below 1). `reticle()` computes the Hamming matrix automatically; users supplying their own distance matrix to `classify_quartets()` directly can pass `D_hamming` as a second argument.

---

## Classifier features

Eight features are extracted from each quartet's 4×4 distance matrix:

| Feature | Importance | What it captures |
|---|---|---|
| `r` (range) | ★★★★★ | Asymmetry of conflict across all three topologies. Reticulation: high (one topology strongly preferred). Deep ILS: low (symmetric conflict). |
| `log10_total_sites` | ★★★★ | Alignment length. Short alignments inflate delta/Q through noise; the model adjusts for this. |
| `delta` | ★★★ | Overall non-tree-likeness (Holland et al. delta statistic). |
| `hamming_logdet_ratio` | ★★★ | Saturation detector. Ratio < 1 indicates multiple substitutions at the same site. |
| `mean_pairwise_raw` | ★★★ | Average divergence depth. Saturation has very high depth; ILS has moderate depth. |
| `log10(delta/Q)` | ★★★ | Conflict structure — concentrated (reticulation) vs. diffuse (ILS). |
| `g` (gap) | ★★ | How much the best topology dominates the second-best. |
| `log10_Q` | ★★ | Conflict magnitude (Q-residual on log scale). |

Variable importance ranking (MeanDecreaseAccuracy, single 7-class RF): r (148.5) > log10_total_sites (104.5) > delta (79.5) > hamming_logdet_ratio (67.8) > mean_pairwise_raw (61.8) > log10(delta/Q) (59.0) > g (55.3) > log10_Q (54.7).

---

## Two-tier classifier

The bundled model uses a two-tier random forest architecture:

```
                     Tier 1 (83.7% accuracy)
                     ┌─────────────────────┐
                     │ reticulate vs.      │
                     │ non-reticulate?     │
                     └────────┬────────────┘
                              │
              ┌───────────────┴──────────────┐
              YES (reticulate)               NO (non-reticulate)
              │                              │
              ▼  Tier 2a (55.6%)             ▼  Tier 2b (92.9%)
        ┌──────────────┐              ┌──────────────┐
        │ reticulation │              │  deep_ILS    │
        │ ILS_retic    │              │  saturation  │
        │ retic+rate   │              │  rate_var    │
        │ retic+sat    │              └──────────────┘
        └──────────────┘
```

The key question — "is reticulation present?" — is answered at 83.7% accuracy by tier 1. The non-reticulate sub-classes (tier 2b) are separated at 92.9%. The reticulate sub-classes (tier 2a) are harder (55.6%) because they overlap in feature space, especially at short alignment lengths.

Quartets with near-perfect tree-like geometry (Q < 10⁻⁴, g < 0.01, r < 0.02) are labelled **tree_like** without passing through either classifier.

---

## Distance methods

The `distance_method` argument to `reticle()` controls the primary distance matrix:

| Method | When to use |
|---|---|
| `"logDet"` (default) | Robust to composition bias and rate heterogeneity. Works for DNA, AA, and binary data. |
| `"model_test"` | BIC-based substitution model selection (DNA: JC69/K80/F81/F84/TN93; AA: JTT/WAG/LG). More accurate for heterogeneous datasets. |
| `"hamming"` | Uncorrected p-distance. Use for very large AA alignments where logDet is prohibitively slow (>1M sites). Note: this makes the `hamming_logdet_ratio` feature uninformative. |

---

## Output

`reticle()` returns a named list:

| Element | Description |
|---|---|
| `$quartets` | Data frame, one row per quartet. Contains quartet composition, all 8 geometry features, `predicted_scenario` (one of 7 processes or `tree_like`), per-scenario probability columns (`prob_*`), `tier1_prediction`, and `tier1_prob_reticulate`. |
| `$pairwise` | Taxon×taxon summaries: `conflict_matrix`, `process_prob_matrices` (one per process), `process_label_matrix`, `total_conflict`. |
| `$distance_matrix` | The computed primary pairwise distance matrix. |
| `$data_type` | `"DNA"`, `"AA"`, or `"USER"` (binary). |
| `$distance_method` | Distance method used. |
| `$model_selected` | Substitution model name when `distance_method = "model_test"`. |
| `$bootstrap` | When `n_boot > 0`: SD and CI matrices for conflict values and process probabilities. |

### Diagnostic figure

`plot_reticle(result$pairwise)` produces a 6-panel figure:

| Panel | What it shows |
|---|---|
| **(a)** Pairwise conflict | Red heatmap of mean conflict (r, Q, or delta) per taxon pair. |
| **(b)** Dominant process | Colour-coded heatmap of the dominant process for each pair. |
| **(c)** Uncertainty | Bootstrap SD (if available) or model uncertainty (1 − max P(scenario)). |
| **(d)** Per-taxon certainty | Mean max P(scenario) per taxon — how confident is the model? |
| **(e)** Process composition | Stacked bar chart of process fractions per taxon. |
| **(f)** Total conflict | Summed conflict per taxon — which taxa drive the most discord? |

---

## Lower-level interface

For users supplying their own distance matrices (e.g. from IQ-TREE or a custom pipeline):

```r
model    <- load_rf_model()   # loads the bundled two-tier RF
qdf      <- classify_quartets(D, model, n_sites = n_sites, D_hamming = D_ham)
mats     <- build_pairwise_matrices(qdf, conflict_stat = "r")
boot     <- bootstrap_pairwise(qdf, conflict_stat = "r", n_boot = 100)
plot_reticle(mats, bootstrap_sd = boot$sd_conflict, conflict_stat = "r")
```

`classify_quartets()` takes a symmetric distance matrix `D` with row/column names (taxon labels). Supply `D_hamming` (same taxa, uncorrected p-distances) to enable the saturation-detection feature; supply `n_sites` to enable alignment-length calibration. Both are computed automatically by `reticle()`.

---

## Simulation framework

Reticle includes functions to simulate DNA alignments under each scenario, used to train the classifier and evaluate performance:

```r
# Simulate one alignment
aln <- simulate_reticulation(n_genes = 50, L = 500, noise = "medium")

# Simulate a batch and extract all features
stats <- simulate_scenario_stats(simulate_reticulation,
                                  noise = "medium", n_reps = 100,
                                  n_genes = 50, L = 500,
                                  scenario_name = "reticulation")
```

| Function | Scenario |
|---|---|
| `simulate_reticulation()` | Reticulation (gene flow / hybridisation) |
| `simulate_deep_ILS()` | Deep ILS (short internal branches) |
| `simulate_saturation()` | Substitution saturation (long branches) |
| `simulate_ratevar()` | Among-lineage rate variation |
| `simulate_ILS_reticulation()` | ILS + reticulation |
| `simulate_reticulation_ratevar()` | Reticulation + rate variation |
| `simulate_reticulation_saturation()` | Reticulation + saturation |

---

## Detection difficulty

| Scenario | Sensitivity | AUC | Notes |
|---|---|---|---|
| Saturation | 92.2% | 0.989 | Easy — distinctive high depth + ratio < 1 |
| Rate variation | 75.1% | 0.957 | Moderate — confused with saturation at high rates |
| Deep ILS | 61.4% | 0.925 | Moderate — distinctive symmetric conflict (low r, low g) |
| Reticulation | 62.5% | 0.918 | Moderate — confused with rate_var at moderate depths |
| ILS + reticulation | 42.8% | 0.841 | Hard — intermediate between ILS and reticulation |
| Retic. + saturation | 38.1% | 0.826 | Hard — saturation masks the reticulation signal |
| Retic. + rate variation | 30.0% | 0.810 | Hard — overlaps several other scenarios |

The tier-1 binary call (reticulate vs. non-reticulate) is the most reliable output. Fine-grained 7-class calls for mixed scenarios should be interpreted as "the dominant process" rather than a definitive diagnosis. Per-scenario probability columns allow users to assess model confidence.

---

## Citation

> Duchene, D.A. (2026). Detecting evolutionary reticulation processes using quartet geometry statistics. *In preparation*.

## License

GPL (>= 3)
