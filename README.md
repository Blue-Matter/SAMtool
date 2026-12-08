
<!-- README.md is generated from README.Rmd. Please edit that file -->

# SAMtool <img src='man/figures/logo.png' align="right" height="139" />

<!-- badges: start -->

[![CRAN
status](https://www.r-pkg.org/badges/version/SAMtool)](https://CRAN.R-project.org/package=SAMtool)
[![R-CMD-check](https://github.com/Blue-Matter/SAMtool/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Blue-Matter/SAMtool/actions/workflows/R-CMD-check.yaml)
[![devel
version](https://img.shields.io/github/r-package/v/Blue-Matter/SAMtool/master?label=devel%20version&color=blue)](https://github.com/Blue-Matter/SAMtool)
[![part of openMSE](man/figures/openMSE-badge.svg)](https://openMSE.com)
<!-- badges: end -->

The Stock Assessment Methods toolkit (`SAMtool`) provides assessment
models, model-based management procedures (MPs), and operating model
conditioning tools for data-moderate and data-rich fisheries. It is part
of the [openMSE](https://openMSE.com) collection of R packages.

## Key Features

- **Rapid Conditioning Model (RCM)**: condition operating models on
  fishery data (catches, indices, age and length compositions) from
  data-limited to data-rich applications. `RCM2()` fits one or more
  `MSEtool` `stock` objects to a `data` object and returns a complete
  `om` object
- **Assessment models of varying complexity**: surplus production
  (`SP`), delay-difference (`DD_TMB`, `cDD`), statistical catch-at-age
  (`SCA`), virtual population analysis (`VPA`), and simple stock
  synthesis (`SSS`) models, fitted with TMB and reported in a
  standardized `Assessment` object
- **Model-based management procedures**: pair any assessment model with
  a harvest control rule using `make_MP()`, or use the suite of pre-made
  MPs (e.g., `SCA_4010`, `SP_MSY`, `DDSS_75MSY`)
- **Harvest control rules**: ramped, 40-10, fixed-F, escapement, and
  segmented HCRs that convert assessment output into catch advice
- **Assessment diagnostics**: retrospective analysis, likelihood
  profiles, and diagnostics for evaluating how assessment models perform
  inside closed-loop simulation
- **Data indicators**: calculate the statistical power of data
  indicators generated in closed-loop simulation to detect differences
  between operating models ([Carruthers and Hordyk
  2018](https://doi.org/10.1139/cjfas-2018-0223))

## Installation

You can install the released version of SAMtool from
[CRAN](https://CRAN.R-project.org) with:

``` r
install.packages("SAMtool")
```

`SAMtool` is also installed with the other core
[openMSE](https://openMSE.com) packages:

``` r
install.packages("openMSE")
```

And the development version from [GitHub](https://github.com/) with:

``` r
# install.packages("pak")
pak::pak("Blue-Matter/SAMtool")
```

## Documentation

- **[openMSE.com](https://openMSE.com)**: general information about the
  openMSE framework
- **[docs.openMSE.com](https://docs.openMSE.com)**: technical manual
  with worked examples covering operating model construction,
  simulation, and MSE analysis
- **[samtool.openmse.com](https://samtool.openmse.com)**: full function
  reference for `SAMtool`
- **[msetool.openmse.com](https://msetool.openmse.com)**: function
  reference for `MSEtool`, the core package providing the `om`/`data`
  simulation engine

## About

<a href="https://bluematterscience.com"><img src="man/figures/bluematter.png" align="right" height="70" alt="Blue Matter Science" /></a>
`SAMtool` is developed and maintained by [Blue Matter
Science](https://bluematterscience.com), a consultancy that provides
quantitative fisheries science, stock assessment and management strategy
evaluation (MSE) services. Blue Matter also develops the other
[openMSE](https://openMSE.com) packages and
[Slick](https://slick.bluematterscience.com/).
