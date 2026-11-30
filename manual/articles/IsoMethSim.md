# Simulating count data with IsoMethSim

## Overview

IsoMethSim simulates count matrices, not reads, for benchmarking
differential analyses. It has three parts:

- **Semi-simulation** adds known signal to a real count matrix, or
  splits a single population into two groups to build a null dataset.
- **Parametric simulators** generate isoform and 3’ end usage in bulk
  experiments, single cells nested in donors, and read-level DNA
  methylation, in two-group, paired, time-course and block designs.
- **Fitting** estimates the simulator parameters from a real dataset, so
  that a simulation resembles it.

Every function returns a `SummarizedExperiment`. The truth is stored in
`rowData`, the design in `colData`, and the seed and parameters in
`metadata`.

``` r
library(IsoMethSim)
library(SummarizedExperiment)
#> Loading required package: MatrixGenerics
#> Loading required package: matrixStats
#> 
#> Attaching package: 'MatrixGenerics'
#> The following objects are masked from 'package:matrixStats':
#> 
#>     colAlls, colAnyNAs, colAnys, colAvgsPerRowSet, colCollapse,
#>     colCounts, colCummaxs, colCummins, colCumprods, colCumsums,
#>     colDiffs, colIQRDiffs, colIQRs, colLogSumExps, colMadDiffs,
#>     colMads, colMaxs, colMeans2, colMedians, colMins, colOrderStats,
#>     colProds, colQuantiles, colRanges, colRanks, colSdDiffs, colSds,
#>     colSums2, colTabulates, colVarDiffs, colVars, colWeightedMads,
#>     colWeightedMeans, colWeightedMedians, colWeightedSds,
#>     colWeightedVars, rowAlls, rowAnyNAs, rowAnys, rowAvgsPerColSet,
#>     rowCollapse, rowCounts, rowCummaxs, rowCummins, rowCumprods,
#>     rowCumsums, rowDiffs, rowIQRDiffs, rowIQRs, rowLogSumExps,
#>     rowMadDiffs, rowMads, rowMaxs, rowMeans2, rowMedians, rowMins,
#>     rowOrderStats, rowProds, rowQuantiles, rowRanges, rowRanks,
#>     rowSdDiffs, rowSds, rowSums2, rowTabulates, rowVarDiffs, rowVars,
#>     rowWeightedMads, rowWeightedMeans, rowWeightedMedians,
#>     rowWeightedSds, rowWeightedVars
#> Loading required package: GenomicRanges
#> Loading required package: stats4
#> Loading required package: BiocGenerics
#> Loading required package: generics
#> 
#> Attaching package: 'generics'
#> The following objects are masked from 'package:base':
#> 
#>     as.difftime, as.factor, as.ordered, intersect, is.element, setdiff,
#>     setequal, union
#> 
#> Attaching package: 'BiocGenerics'
#> The following objects are masked from 'package:stats':
#> 
#>     IQR, mad, sd, var, xtabs
#> The following objects are masked from 'package:base':
#> 
#>     anyDuplicated, aperm, append, as.data.frame, basename, cbind,
#>     colnames, dirname, do.call, duplicated, eval, evalq, Filter, Find,
#>     get, grep, grepl, is.unsorted, lapply, Map, mapply, match, mget,
#>     order, paste, pmax, pmax.int, pmin, pmin.int, Position, rank,
#>     rbind, Reduce, rownames, sapply, saveRDS, table, tapply, unique,
#>     unsplit, which.max, which.min
#> Loading required package: S4Vectors
#> 
#> Attaching package: 'S4Vectors'
#> The following object is masked from 'package:utils':
#> 
#>     findMatches
#> The following objects are masked from 'package:base':
#> 
#>     expand.grid, I, unname
#> Loading required package: IRanges
#> Loading required package: Seqinfo
#> Loading required package: Biobase
#> Welcome to Bioconductor
#> 
#>     Vignettes contain introductory material; view with
#>     'browseVignettes()'. To cite Bioconductor, see
#>     'citation("Biobase")', and for packages 'citation("pkgname")'.
#> 
#> Attaching package: 'Biobase'
#> The following object is masked from 'package:MatrixGenerics':
#> 
#>     rowMedians
#> The following objects are masked from 'package:matrixStats':
#> 
#>     anyMissing, rowMedians
```

## Semi-simulation

[`semisim_swap()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/semisim_swap.md)
follows the procedure of satuRn (Gilis et al. 2021). It draws `2N`
samples of one population and filters lowly expressed transcripts. Then,
in 15 % of the genes, it permutes the counts of some transcripts in the
samples of group `b`. Gene totals do not change, so library sizes and
gene expression stay those of the real data. With the same seed, the
dataset is identical to satuRn’s.

``` r
set.seed(1)
counts <- matrix(rnbinom(900 * 16, mu = 40, size = 8), nrow = 900,
                 dimnames = list(sprintf("t%d", 1:900),
                                 sprintf("s%d", 1:16)))
tx2gene <- data.frame(isoform_id = rownames(counts),
                      gene_id = sprintf("g%d", rep(1:300, each = 3)))
swapped <- semisim_swap(counts, tx2gene, n_per_group = 5, seed = 1)
table(rowData(swapped)$gene_modified)
#> 
#> FALSE  TRUE 
#>   765   135
```

`frac_genes = 0` gives a null dataset with the same filter. Two other
semi-simulations cover other data types:

- [`semisim_shift()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/semisim_shift.md)
  converts reads to shift the methylation level of binary units, so
  coverage does not change.
- [`semisim_thin()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/semisim_thin.md)
  thins counts binomially to create differential expression (Gerard
  2020).

## Parametric simulators

The simulators follow the simulator interface of MOSim. A
`CountSimulation` holds the design and the seed, and
[`run_simulation()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/run_simulation.md)
calls the three steps in turn:
[`initializeData()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/initializeData.md)
draws the truth,
[`simulateCounts()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/simulateCounts.md)
draws the counts, and
[`postSimulation()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/postSimulation.md)
filters and builds the dataset.

### Isoform usage

[`sim_iso_usage()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_iso_usage.md)
copies the genes of the tappAS tutorial. It gives 15 % of them
differential transcript usage, either by swapping the two main isoforms
or by shifting the odds of one isoform. It then draws gamma-Poisson
counts. Options add unequal libraries, a usage variance that does not
grow with depth, individual usage changes in null genes, and
quantification ambiguity. The functional features of the tutorial are
grouped into equivalence classes for feature-level tests.

``` r
tx <- read.delim(system.file("extdata", "tutorial_tx.tsv.gz",
                             package = "IsoMethSim"))
names(tx)[1] <- "tx"
tx <- tx[tx$gene %in% unique(tx$gene)[1:300], ]
usage <- run_simulation(sim_iso_usage(tx, replicas = 1, ambiguity = TRUE),
                        two_group_experiment(3, seed = 2))
genes <- metadata(usage)$genes
table(genes$dtu_type, genes$dtu)
#>        
#>         FALSE TRUE
#>   none    253    0
#>   shift     1   14
#>   swap      0   30
```

### 3’ end usage

[`sim_end_usage()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_end_usage.md)
adds polyadenylation site (PAS) clusters to the isoform usage
simulation: the isoforms of every gene are spread over up to four
clusters, and a gene has true alternative polyadenylation (APA) when the
summed usage of one of its clusters changes. A share of the genes also
gets an internal-priming artefact end upstream of the proximal cluster.
Its rate can be twice as high in group B (`artefacts = "shifted"`), as
when RNA integrity differs between conditions. Every end gets the filter
metrics of a real SQANTI3 row: true ends from full-splice matches and
artefacts from monoexonic genic intron models.
[`sqanti_end_pools()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sqanti_end_pools.md)
builds these pools from any SQANTI3 classification; the package ships a
small sample.

``` r
pools <- sqanti_end_pools(system.file(
  "extdata", "sqanti3_classification_sample.txt.gz", package = "IsoMethSim"
))
ends <- run_simulation(sim_end_usage(tx, pools = pools, replicas = 1,
                                     artefacts = "shifted"),
                       two_group_experiment(3, seed = 5))
table(apa = metadata(ends)$genes$apa, dtu = metadata(ends)$genes$dtu)
#>        dtu
#> apa     FALSE TRUE
#>   FALSE   261   19
#>   TRUE      0   20
table(artefact = rowData(ends)$is_artefact,
      a_rich = rowData(ends)$perc_a >= 60)
#>         a_rich
#> artefact FALSE TRUE
#>    FALSE   765   26
#>    TRUE     48   42
```

### Single cells nested in donors

[`sim_pseudobulk()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_pseudobulk.md)
gives every donor its own isoform proportions around those of its group,
and every cell its own proportions around those of its donor.
[`pseudobulk()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/pseudobulk.md)
then sums the cells by donor.

``` r
cells <- run_simulation(sim_pseudobulk(tx, mean_cells = 40),
                        two_group_experiment(3, seed = 3))
donors <- pseudobulk(assay(cells), cells$donor,
                     cell_data = data.frame(group = cells$group))
colData(donors)
#> DataFrame with 6 rows and 2 columns
#>       n_cells       group
#>     <integer> <character>
#> A_1        32           A
#> A_2        41           A
#> A_3        50           A
#> B_1        43           B
#> B_2        41           B
#> B_3        43           B
```

### Read-level methylation

[`sim_methyl_counts()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/sim_methyl_counts.md)
draws methylated reads over coverage for every CpG. The variance comes
from one of four regimes: `bb` and `bbconst` are beta-binomial, `flat`
has PCR duplicates without biological variation, and `mix` combines
both. Coverage follows an RRBS-like, WGBS-like or long-read profile, and
the CpGs can follow spatial layouts with clustered DMRs.

``` r
methylation <- run_simulation(
  sim_methyl_counts(regime = "mix", profile = "lr", spatial = "region",
                    n_units = 5000),
  two_group_experiment(4, seed = 4)
)
c(cpgs = nrow(methylation), dmc = sum(rowData(methylation)$dmc))
#> cpgs  dmc 
#> 4245  431
```

### Paired, time-course and block designs

Besides
[`two_group_experiment()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/two_group_experiment.md),
the isoform usage and methylation simulators take three designs. The
design effects act on the logit of every unit (for isoforms, on the log
proportions, renormalised within the gene), and their sizes are stored
in the `CountSimulation`:

- [`paired_experiment()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/paired_experiment.md)
  measures every donor in T \>= 2 conditions and adds a normal donor
  effect (standard deviation 0.5 by default) shared by the conditions of
  a donor.
- [`time_course_experiment()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/time_course_experiment.md)
  scales the times to -1 to 1; the units that change follow a linear and
  quadratic trend, with \|b1\| between 0.5 and 1.5 and \|b2\| between 0
  and 1 by default, stored in `rowData` as `slope` and `curve`.
- [`block_experiment()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/block_experiment.md)
  crosses two groups with blocks, adds a normal block effect (standard
  deviation 0.3 by default) and, optionally, a log-normal depth factor
  per block.

``` r
course <- run_simulation(sim_methyl_counts(n_units = 3000),
                         time_course_experiment(c(0, 2, 6, 12), 3,
                                                seed = 6))
changed <- rowData(course)$dmc
head(rowData(course)[changed, c("mu_a", "mu_b", "slope", "curve")])
#> DataFrame with 6 rows and 4 columns
#>                mu_a       mu_b     slope      curve
#>           <numeric>  <numeric> <numeric>  <numeric>
#> cpg000002 0.9642784 0.68533121 -1.258621 -0.0533104
#> cpg000005 0.0185561 0.27169585  1.491097 -0.7062060
#> cpg000015 0.9699249 0.90061991 -0.634694 -0.5453282
#> cpg000028 0.9698625 0.91006576 -0.578473 -0.0340231
#> cpg000033 0.0027834 0.00947096  0.615643 -0.3891099
#> cpg000060 0.9800834 0.89132506 -0.895867 -0.0254575
blocks <- run_simulation(sim_iso_usage(tx, replicas = 1),
                         block_experiment(2, 3, seed = 6,
                                          depth_log_sd = 0.3))
metadata(blocks)$design$depth
#>    A_b1_1    A_b1_2    A_b2_1    A_b2_2    A_b3_1    A_b3_2    B_b1_1    B_b1_2 
#> 0.6326122 0.6326122 0.8246780 0.8246780 0.9338385 0.9338385 0.6326122 0.6326122 
#>    B_b2_1    B_b2_2    B_b3_1    B_b3_2 
#> 0.8246780 0.8246780 0.9338385 0.9338385
```

The two-group design keeps its random streams: with the same seed it
gives the same dataset as before these designs existed, and the designs
share the truth of the units (which genes change and how) with it.

## Fitting a simulator to real data

[`fit_methyl_reference()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/fit_methyl_reference.md)
estimates the coverage profile and the distribution of rho of a real
dataset.
[`fit_usage_reference()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/fit_usage_reference.md)
estimates the transcript means, library sizes and gene dispersions. Both
fit the log-normal spread by simulated moments, so the noise of per-unit
estimates does not inflate it.

``` r
fit <- fit_methyl_reference(assay(methylation, "methylated"),
                            assay(methylation, "coverage"))
unlist(fit[c("log_rho_mean", "log_rho_sd")])
#> log_rho_mean   log_rho_sd 
#>         -2.5          0.3
like_it <- do.call(sim_methyl_counts, c(fit, list(n_units = 2000)))
```

## Export

[`write_benchmark()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/write_benchmark.md),
[`write_usage_dataset()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/write_usage_dataset.md)
and
[`write_methylation_dataset()`](https://dongazpachowr.github.io/IsoMethSim/manual/reference/write_methylation_dataset.md)
write the plain tables read by the tappAS 2 benchmark scripts.

``` r
sessionInfo()
#> R version 4.5.2 (2025-10-31)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.1 
#> LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.12.1;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C              
#>  [3] LC_TIME=es_ES.UTF-8        LC_COLLATE=en_US.UTF-8    
#>  [5] LC_MONETARY=es_ES.UTF-8    LC_MESSAGES=en_US.UTF-8   
#>  [7] LC_PAPER=es_ES.UTF-8       LC_NAME=C                 
#>  [9] LC_ADDRESS=C               LC_TELEPHONE=C            
#> [11] LC_MEASUREMENT=es_ES.UTF-8 LC_IDENTIFICATION=C       
#> 
#> time zone: Europe/Madrid
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats4    stats     graphics  grDevices utils     datasets  methods  
#> [8] base     
#> 
#> other attached packages:
#>  [1] SummarizedExperiment_1.40.0 Biobase_2.70.0             
#>  [3] GenomicRanges_1.62.1        Seqinfo_1.0.0              
#>  [5] IRanges_2.44.0              S4Vectors_0.48.1           
#>  [7] BiocGenerics_0.56.0         generics_0.1.4             
#>  [9] MatrixGenerics_1.22.0       matrixStats_1.5.0          
#> [11] IsoMethSim_0.99.1          
#> 
#> loaded via a namespace (and not attached):
#>  [1] Matrix_1.7-5        limma_3.66.0        jsonlite_2.0.0     
#>  [4] compiler_4.5.2      jquerylib_0.1.4     systemfonts_1.3.2  
#>  [7] textshaping_1.0.5   statmod_1.5.1       yaml_2.3.12        
#> [10] fastmap_1.2.0       lattice_0.22-9      XVector_0.50.0     
#> [13] R6_2.6.1            S4Arrays_1.10.1     knitr_1.51         
#> [16] htmlwidgets_1.6.4   DelayedArray_0.36.1 desc_1.4.3         
#> [19] bslib_0.10.0        rlang_1.2.0         cachem_1.1.0       
#> [22] xfun_0.62           fs_1.6.6            sass_0.4.10        
#> [25] otel_0.2.0          SparseArray_1.10.10 cli_3.6.6          
#> [28] pkgdown_2.2.0       locfit_1.5-9.12     digest_0.6.39      
#> [31] grid_4.5.2          edgeR_4.8.2         lifecycle_1.0.5    
#> [34] evaluate_1.0.5      ragg_1.5.2          abind_1.4-8        
#> [37] rmarkdown_2.31      tools_4.5.2         htmltools_0.5.9
```
