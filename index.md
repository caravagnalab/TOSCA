# TOSCA

The `TOSCA` package (Timing Of Somatic Events in Cancer) implements a
Bayesian Poisson process model to infer, from longitudinal whole-genome
sequencing data, the timing of clonal and subclonal somatic copy-number
alterations that drive drug resistance. Mutation accumulation is
modelled along the phylogenetic branch connecting the Early Common
Ancestor (ECA) to the Most Recent Common Ancestor (MRCA), where
resistance emerges, and inferred event timings are mapped onto the
patient’s clinical history so they can be interpreted in real time
rather than solely in pseudotime.

#### Citation

A preprint describing `TOSCA` will be released soon. In the meantime, if
you use `TOSCA`, please cite the manuscript in preparation (working
title):

- *Timing the origin of genetic therapy resistance in human cancers*
  (title subject to change) Riccardo Bergamin, Alice Antonello, Giulio
  Caravagna.

#### Help and support

[![](https://img.shields.io/badge/GitHub%20Pages-https://caravagnalab.github.io/TOSCA/-yellow.svg)](https://caravagnalab.github.io/TOSCA)

## Installation

You can install the released version of from
[GitHub](https://github.com) with:

``` r

devtools::install_github("caravagnalab/TOSCA")
```

**Note:** TOSCA requires [cmdstanr](https://mc-stan.org/cmdstanr/) to
fit models. Please follow the [installation
instructions](https://mc-stan.org/cmdstanr/articles/cmdstanr.html)
before use.

------------------------------------------------------------------------

#### Copyright and contacts

Cancer Data Science (CDS) Laboratory. University of Trieste, Italy.

[![](https://img.shields.io/badge/CDS%20Lab%20Github-caravagnalab-seagreen.svg)](https://github.com/caravagnalab)
[![](https://img.shields.io/badge/CDS%20Lab%20webpage-https://www.caravagnalab.org/-red.svg)](https://www.caravagnalab.org/)
