

#' @import MSEtool
#' @import methods
#' @importFrom TMB MakeADFun sdreport
#' @importFrom parallel makeCluster stopCluster clusterExport parLapply
#' @importFrom graphics arrows abline points lines legend text title mtext axTicks axis box contour hist 
#'     layout matlines matplot par polygon segments
#' @importFrom stats acf coef cov cov2cor dbeta density dlnorm dnorm formula integrate lm median nlminb nls 
#'     optimHess optimize plogis pnorm predict qlogis qnorm quantile rbeta rnorm sd setNames uniroot weighted.mean
#' @importFrom utils browseURL globalVariables packageVersion
setOldClass("sdreport")
setClassUnion("sdreportAssess", members = c("character", "sdreport"))
setClassUnion("optAssess", members = c("list", "character"))
setClassUnion("vectormatrix", members = c("vector", "matrix"))



#' Class-`Assessment`
#'
#' An S4 class that contains assessment output. Created from a function of class `Assess`.
#'
#' @name Assessment-class
#' @docType class
#'
#' @slot Model Name of the assessment model.
#' @slot Name Name of Data object.
#' @slot conv Logical. Whether the assessment model converged (defined by whether TMB returned a
#' positive-definite covariance matrix for the model).
#' @slot UMSY Estimate of exploitation at maximum sustainable yield.
#' @slot FMSY Estimate of instantaneous fishing mortality rate at maximum sustainable yield.
#' @slot MSY Estimate of maximum sustainable yield.
#' @slot BMSY Biomass at maximum sustainable yield.
#' @slot SSBMSY Spawning stock biomass at maximum sustainable yield.
#' @slot VBMSY Vulnerable biomass at maximum sustainable yield.
#' @slot B0 Biomass at unfished equilibrium.
#' @slot R0 Recruitment at unfished equilibrium.
#' @slot N0 Abundance at unfished equilibrium.
#' @slot SSB0 Spawning stock biomass at unfished equilibrium.
#' @slot VB0 Vulnerable biomass at unfished equilibrium.
#' @slot h Steepness.
#' @slot U Time series of exploitation.
#' @slot U_UMSY Time series of relative exploitation.
#' @slot FMort Time series of instantaneous fishing mortality.
#' @slot F_FMSY Time series of fishing mortality relative to MSY.
#' @slot B Time series of biomass.
#' @slot B_BMSY Time series of biomass relative to MSY.
#' @slot B_B0 Time series of depletion.
#' @slot SSB Time series of spawning stock biomass.
#' @slot SSB_SSBMSY Time series of spawning stock biomass relative to MSY.
#' @slot SSB_SSB0 Time series of spawning stock depletion.
#' @slot VB Time series of vulnerable biomass.
#' @slot VB_VBMSY Time series of vulnerable biomass relative to MSY.
#' @slot VB_VB0 Time series of vulnerable biomass depletion.
#' @slot R Time series of recruitment.
#' @slot N Time series of population abundance.
#' @slot N_at_age Time series of numbers-at-age matrix.
#' @slot Selectivity Selectivity-at-age matrix.
#' @slot Obs_Catch Observed catch.
#' @slot Obs_Index Observed index.
#' @slot Obs_C_at_age Observed catch-at-age matrix.
#' @slot Catch Predicted catch.
#' @slot Index Predicted index.
#' @slot C_at_age Predicted catch-at-age matrix.
#' @slot Dev A vector of estimated deviation parameters.
#' @slot Dev_type A description of the deviation parameters, e.g. "log recruitment deviations".
#' @slot NLL Negative log-likelihood. A vector for the total likelihood, integrated across random effects if applicable, components,
#' and penalty term (applied when `U > 0.975` in any year).
#' @slot SE_UMSY Standard error of UMSY estimate.
#' @slot SE_FMSY Standard error of FMSY estimate.
#' @slot SE_MSY Standard error of MSY estimate.
#' @slot SE_U_UMSY Standard error of U/UMSY.
#' @slot SE_F_FMSY Standard error of F/FMSY.
#' @slot SE_B_BMSY Standard error of B/BMSY.
#' @slot SE_B_B0 Standard error of B/B0.
#' @slot SE_SSB_SSBMSY Standard error of SSB/SSBMSY.
#' @slot SE_SSB_SSB0 Standard error of SSB/SSB0.
#' @slot SE_VB_VBMSY Standard error of VB/VBMSY.
#' @slot SE_VB_VB0 Standard error of VB/VB0.
#' @slot SE_Dev A vector of standard errors of the deviation parameters.
#' @slot info A list containing the data and starting values of estimated parameters
#' for the assessment.
#' @slot forecast A list containing components for forecasting:
#' \itemize{
#' \item `per_recruit` A data frame of SPR (spawning potential ratio) and YPR (yield-per-recruit), calculated for
#' a range of exploitation rate of 0 - 0.99 or instantaneous F from 0 - 2.5 FMSY. 
#' \item `catch_eq` A function that calculates the catch for the next year (after the model terminal year) when an
#' apical F is provided. 
#' }
#' @slot obj A list with components returned from [TMB::MakeADFun()].
#' @slot opt A list with components from calling [stats::nlminb()] to `obj`.
#' @slot SD A list (class sdreport) with parameter estimates and their standard errors, obtained from
#' [TMB::sdreport()].
#' @slot TMB_report A list of model output reported from the TMB executable, i.e. `obj$report()`, and derived quantities (e.g. MSY).
#' @slot dependencies A character string of data types required for the assessment.
#' @examples
#' \donttest{
#' output <- DD_TMB(Data = MSEtool::SimulatedData)
#' class(output)
#' }
#' @seealso [plot.Assessment] [summary.Assessment] [retrospective] [profile] [make_MP]
#' @author Q. Huynh
#' @export Assessment
#' @exportClass Assessment
Assessment <- setClass("Assessment",
                       slots = c(Model = "character", Name = "character", conv = "logical", UMSY = "numeric", FMSY = "numeric",
                                 MSY = "numeric", BMSY = "numeric", SSBMSY = "numeric", VBMSY = "numeric",
                                 B0 = "numeric", R0 = "numeric", N0 = "numeric", SSB0 = "numeric", VB0 = "numeric",
                                 h = "numeric", U = "numeric", U_UMSY = "numeric", FMort = "numeric", F_FMSY  = "numeric",
                                 B = "numeric", B_BMSY = "numeric", B_B0 = "numeric",
                                 SSB = "numeric", SSB_SSBMSY = "numeric", SSB_SSB0 = "numeric", VB = "numeric",
                                 VB_VBMSY = "numeric", VB_VB0 = "numeric",
                                 R = "numeric", N = "numeric", N_at_age = "matrix",
                                 Selectivity = "matrix", Obs_Catch = "numeric", Obs_Index = "vectormatrix",
                                 Obs_C_at_age = "matrix", Catch = "numeric", Index = "vectormatrix",
                                 C_at_age = "matrix", Dev = "numeric", Dev_type = "character",
                                 NLL = "numeric", SE_UMSY = "numeric", SE_FMSY = "numeric", SE_MSY = "numeric",
                                 SE_U_UMSY = "numeric", SE_F_FMSY = "numeric",
                                 SE_B_BMSY = "numeric", SE_B_B0 = "numeric",
                                 SE_SSB_SSBMSY = "numeric", SE_SSB_SSB0 = "numeric",
                                 SE_VB_VBMSY = "numeric", SE_VB_VB0 = "numeric",
                                 SE_Dev = "numeric", info = "ANY", forecast = "list",
                                 obj = "list", opt = "optAssess", SD = "sdreportAssess",
                                 TMB_report = "list", dependencies = "character"))

default_initialize <- function(.Object, ...) {
  dots <- list(...)
  if (length(dots)) {
    for (i in names(dots)) if (any(i == slotNames(.Object))) slot(.Object, i) <- dots[[i]]
  }
  attr(.Object, "version") <- paste("SAMtool", packageVersion("SAMtool"), "with MSEtool", packageVersion("MSEtool"))
  attr(.Object, "date") <- date()
  attr(.Object, "R.version") <- getRversion()
  return(.Object)
}

setMethod("initialize", "Assessment", function(.Object, ...) default_initialize(.Object, ...))


#' @name summary.Assessment
#' @title Summary of Assessment object
#' @aliases summary,Assessment-method
#' @description Returns a summary of parameter estimates and output from an [Assessment-class] object.
#' @param object An object of class [Assessment-class]
#' @return A list of parameters.
#' @examples
#' output <- DD_TMB(Data = MSEtool::SimulatedData)
#' summary(output)
#' @exportMethod summary
setMethod("summary", signature(object = "Assessment"), function(object) {
  if (is.character(object@opt) || is.character(object@SD)) .MsgAlert("Did model converge?", type = "warning")
  func <- paste0("summary_", object@Model)
  do.call2(func, list(object))
})


#setMethod("show", signature(object = "Assessment"), function(object) print(summary(object)))

#' @name plot.Assessment
#' @aliases plot,Assessment,missing-method
#' @title Plot Assessment object
#' @description Produces HTML file (via markdown) figures of parameter estimates and output from an [Assessment-class] object.
#'
#' @param x An object of class [Assessment-class].
#' @param y An object of class [retro-class].
#' @param filename Character string for the name of the markdown and HTML files.
#' @param dir The directory in which the markdown and HTML files will be saved.
#' @param ret_yr If greater than zero, then a retrospective analysis will be performed and results will be reported. The integer here corresponds
#' to the number of peels (the maximum number of terminal years for which the data are removed).
#' @param open_file Logical, whether the HTML document is opened after it is rendered.
#' @param quiet Logical, whether to silence the markdown rendering function.
#' @param render_args Arguments to pass to [render][rmarkdown::render].
#' @param ... Other arguments.
#' @return Returns invisibly the output from [render][rmarkdown::render].
#' @examples
#' output <- DD_TMB(Data = Simulation_1)
#' 
#' \donttest{
#' plot(output)
#' }
#' @seealso [retrospective]
#' @exportMethod plot
setMethod("plot", signature(x = "Assessment", y = "missing"),
          function(x, filename = paste0("report_", x@Model), dir = tempdir(), ret_yr = 0L,
                   open_file = TRUE, quiet = TRUE, render_args = list(), ...) {
            # Generating retrospective
            if (is.numeric(ret_yr) && ret_yr > 0) {
              ret_yr <- as.integer(ret_yr)
              .MsgAlert("Running retrospective...", type = "info")
              ret <- retrospective(x, nyr = ret_yr, figure = FALSE)
            } else ret <- NULL
            report(x, ret, filename = filename, dir = dir, open_file = open_file, quiet = quiet, render_args = render_args, ...)
          })

if (getRversion() >= "2.15.1") {
  # Define global variables for Assessment objects
  utils::globalVariables(slotNames("Assessment"))
}





#' Class-`RCMdata`
#'
#' An S4 class for the data inputs into [RCM].
#'
#' @name RCMdata-class
#' @docType class
#' 
#' @slot Chist Either a vector of historical catch, should be of length `nyears`, or if there are multiple fleets,
#' a matrix of `nyears` rows and `nfleet` columns.
#' Ideally, the first year of the catch series represents unfished conditions (see also slot `C_eq`).
#' @slot C_sd Same dimension as `Chist`. Lognormal distribution standard deviations (by year and fleet) for the catches in `Chist`.
#' If not provided, the default is 0.01. Not used if `RCM(condition = "catch2")`.
#' @slot Ehist A vector of historical effort, should be of length `nyears`, or if there are multiple fleets: 
#' a matrix of `nyears` rows and `nfleet` columns. See also slot `E_eq`).
#' @slot C_wt Optional weight at age for the catch `Chist`. Array with dimension `[nyears, nage, nfleet]`.
#' @slot CAA Fishery age composition matrix with `nyears` rows and `nage` columns, or if multiple fleets: 
#' an array with dimension: `nyears, nage, nfleet`. Enter `NA` for years without any data. 
#' Raw numbers will be converted to annual proportions (see slot `CAA_ESS` for sample sizes).
#' @slot CAA_ESS Annual sample size (for the multinomial distribution) of the fishery age comps. 
#' A vector of length `nyears`, or if there are multiple fleets: a matrix of `nyears` rows and `nfleet` columns.
#' Enter zero for years without observations.
#' An annual cap to the ESS, e.g., 50, can be calculated with something like: `pmin(apply(CAA, c(1, 3), sum, na.rm = TRUE), 50)`.
#' By default, 
#' @slot CAL Fishery length composition matrix with `nyears` rows and `n_bin` columns (indexing the length bin), or
#' if multiple fleets: an array with dimension: `nyears, n_bin, nfleets`. Enter `NA` for years without any data.
#' Raw numbers will be converted to annual proportions (see slot `CAL_ESS` for sample sizes).
#' @slot CAL_ESS Annual sample size (for the multinomial distribution) of the fishery length comps. 
#' Same dimension as `CAA_ESS`.
#' @slot length_bin - A vector (length `n_bin`) for the midpoints of the length bins for `CAL` and `IAL`, as well as the population model, if all bin widths are equal in size. 
#' If length bins are unequal in width, then provide a vector of the boundaries of the length bins (vector of length `n_bin + 1`). 
#' @slot MS Mean mean size (either mean length or mean weight) observations from the fishery. Same dimension as `Chist`.
#' Generally, mean lengths should not be used alongside `CAL`, unless mean length and length comps are independently sampled.
#' @slot MS_type A character (either `"length"` (default) or `"weight"`) to denote the type of mean size data.
#' @slot MS_cv The coefficient of variation of the observed mean size. If there are multiple fleets, a vector of length `nfleet`.
#' Default is 0.2.
#' @slot Index Index of abundance. Enter `NA` for missing values. A vector length `nyears`, or if there are multiple surveys: 
#' a matrix of `nyears` rows and `nsurvey` columns.
#' @slot I_sd A vector or matrix of standard deviations (lognormal distribution) for the indices corresponding to the entries in `Index`.
#' Same dimension as `Index`. If not provided, this function will use values from `OM@@Iobs`.
#' @slot I_wt Optional weight at age for the index `Index`. Array with dimension `[nyears, nage, nsurvey]`.
#' @slot IAA Index age composition data, an array of dimension `nyears, nage, nsurvey`.
#' Raw numbers will be converted to annual proportions (see `IAA_ESS` for sample sizes).
#' @slot IAA_ESS Annual sample size (for the multinomial distribution) of the index age comps. 
#' A vector of length `nyears`. If there are multiple indices: a matrix of `nyears` rows and `nsurvey` columns.
#' @slot IAL Index length composition data, an array of dimension `nyears, n_bin, nsurvey`. 
#' Raw numbers will be converted to annual proportions (see slot `IAL_ESS` to enter sample sizes).
#' @slot IAL_ESS Annual sample size (for the multinomial distribution) of the index length comps. 
#' Same dimension as `IAA_ESS`.
#' @slot C_eq Vector of length `nfleet` for the equilibrium catch for each fleet in `Chist` prior to the first year of the operating model.
#' Zero (default) implies unfished conditions in year one. Otherwise, this is used to estimate depletion in the first year of the data. Alternatively,
#' if one has a full CAA matrix, one could instead estimate "artificial" rec devs to generate the initial numbers-at-age (and hence initial depletion) 
#' in the first year of the model (see additional arguments in [RCM]).
#' @slot C_eq_sd - A vector of standard deviations (lognormal distribution) for the equilibrium catches in `C_eq`.
#' Same dimension as `C_eq`. If not provided, the default is 0.01. Only used if `RCM(condition = "catch")`.
#' @slot E_eq The equilibrium effort for each fleet in `Ehist` prior to the first year of the operating model.
#' Zero (default) implies unfished conditions in year one. Otherwise, this is used to estimate depletion in the first year of the data.
#' @slot abs_I An integer vector length `nsurvey` to indicate which indices are in absolute magnitude. Use `1` to set `q = 1`, 
#' otherwise use 0 (default) to estimate q.
#' @slot I_units An integer vector of length `nsurvey` to indicate whether indices are biomass based (1) or abundance-based (0). By default, all are biomass-based.
#' @slot I_delta A vector of length `nsurvey` to indicate the timing of the indices within each time step (0-1, for example 0.5 is the midpoint of the year). By default, zero is used.
#' Can also be a matrix by `nyears, nsurvey`. Use -1 if the survey operates continuously, the availability would be `N * (1 - exp(-Z))/Z`.
#' @slot age_error A square matrix of `nage` rows and columns to specify ageing error. The `aa`-th column assigns a proportion of animals of 
#' true age `aa` to observed age `a` in the `a`-th row. Thus, all rows should sum to 1. Default is an identity matrix (no ageing error).
#' @slot sel_block For time-varying fleet selectivity (in time blocks), a integer matrix of `nyears` rows and `nfleet` columns to assign a selectivity 
#' function to a fleet for certain years. By default, constant selectivity for each individual fleet.
#' See the [selectivity](https://openmse.com/tutorial-rcm-select/) article for more details.
#' @slot Misc A list of miscellaneous inputs. Used internally.
#'
#' @seealso [RCM]
#' @author Q. Huynh
#' @export RCMdata
#' @exportClass RCMdata
RCMdata <- setClass(
  "RCMdata", 
  slots = c(
    Chist = "vectormatrix", C_sd = "vectormatrix", C_wt = "array", Ehist = "vectormatrix", 
    CAA = "array", CAA_ESS = "vectormatrix", 
    CAL = "array", CAL_ESS = "vectormatrix", length_bin = "vector", 
    MS = "vectormatrix", MS_type = "character", MS_cv = "vectormatrix",
    Index = "vectormatrix", I_sd = "vectormatrix", I_wt = "array",
    IAA = "array", IAA_ESS = "vectormatrix", IAL = "array", IAL_ESS = "vectormatrix",
    C_eq = "vector", C_eq_sd = "vector", E_eq = "vector",
    abs_I = "vector", I_units = "vectormatrix", I_delta = "vector", age_error = "matrix", sel_block = "matrix",
    Misc = "list"
  )
)

setMethod("initialize", "RCMdata", function(.Object, ...) default_initialize(.Object, ...))

#' Class-`RCMcontrol`
#'
#' S4 class for the model structure and fitting options of [FitRCM]. Many slots pertaining to model structure
#' are obtained from the operating model (unless RCM is fitted independently). Slots pertaining to model estimation,
#' e.g., selectivity function, likelihood weights, are to be specified by the user.
#'
#' `RCMcontrol` slots are updated in three different ways:
#' - User-specified if calling [FitRCM()] directly
#' - Internally specified through function arguments (operating model and user) when called by [RCM()]
#' - Partially specified through function arguments, e.g., [MSEtool::data-class] object, or user specification when called by [Condition()], all of which have defaults.
#' @name RCMcontrol-class
#' @docType class
#'
#' @slot nyears **Automatically updated by [Condition()]** Numeric. Number of years in the model.
#' @slot CurrentYr **Automatically updated by [Condition()]** Numeric. Calendar year of the last year in the model, used for label. Default is `nyears`.
#' @slot nfleet **Automatically updated by [Condition()]** Integer. Number of fishing fleets.
#' @slot nsurvey **Automatically updated by [Condition()]** Integer. Number of indices of abundance. Use `0` if there are no indices.
#' @slot minage **Automatically updated by [Condition()]** Integer. Minimum age in the model (>= 0).
#' @slot maxage **Automatically updated by [Condition()]** Integer. Maximum age in the model.
#' @slot nage **Automatically updated by [Condition()]** Integer. Number of age classes, i.e., `maxage - minage + 1`.
#' @slot plusgroup **Automatically updated by [Condition()]** Logical. Whether the maximum age is a plus group. Default is `TRUE`.
#' @slot nlbin **Automatically updated by [Condition()]** Integer. Number of length bins for the length compositions and the length-based selectivity.
#' Use `0` for an age-only model.
#' @slot lbin **Automatically updated by [Condition()]** Numeric vector, length `nlbin + 1`. Boundaries of the length bins. Length 0 when `nlbin = 0`.
#' @slot lbinmid **Automatically updated by [Condition()]** Numeric vector, length `nlbin`. Midpoints of the length bins. Length 0 when `nlbin = 0`.
#' @slot condition Character vector, length `nfleet`. What the model is conditioned on for each fleet:
#' `"catch"` (F estimated as parameters, with a likelihood for the catch), `"catch2"` (F solved internally to match the observed catch),
#' or `"effort"` (F proportional to effort). Default is `rep("catch", nfleet)`.
#' @slot sel_block Integer matrix, `nyears` rows and `nfleet` columns. Assigns a selectivity block (an index within slot `selectivity`) to each
#' fleet and year, for time-varying fleet selectivity. Values must be consecutive integers from 1 to `nsel_block`.
#' Default: one constant block per fleet: `matrix(1:nfleet, nyears, nfleet, byrow = TRUE)`.
#' @slot selectivity Character vector, length `nsel_block = length(unique(sel_block))`. Selectivity function for each block in `sel_block`:
#' `"logistic_age"`, `"dome_age"`, `"logistic_length"`, `"dome_length"`, or `"free"` (individual parameters at age).
#' Default: `rep("logistic_age", RCMcontrol@nfleet)`.
#' @slot s_selectivity Character vector, length `nsurvey`. Selectivity for each index: one of the options in slot `selectivity`,
#' `"B"` (total biomass), `"SB"` (spawning biomass), or a fleet number (e.g., `"2"`) to mirror that fleet's selectivity.
#' Default: `rep("B", RCMcontrol@nsurvey)`.
#' @slot SR_type **Automatically updated by [Condition()]** Numeric. Stock-recruit relationship: `1` = Beverton-Holt, `2` = Ricker, `3` = Mesnil-Rochet.
#' The character names `"BH"`, `"Ricker"`, and `"Mesnil-Rochet"` are also accepted. Default is `"BH"`.
#' @slot comp_like Character. Likelihood for the age and length compositions: `"multinomial"`, `"lognormal"`,
#' `"mvlogistic"`, `"dirmult1"`, or `"dirmult2"`. Default: `"multinomial"`.
#' @slot LWT List of likelihood weights, each a numeric vector. Names `Chist`, `C_eq`, `CAA`, `CAL`, and `MS` are vectors of length `nfleet`.
#' Names `Index`, `IAA`, and `IAL` are vectors of length `nsurvey`. A single value is used for all fleets (or indices).
#' Default: Missing entries are set to 1.
#' @slot start Optional list of starting values for parameters. Possible entries:
#' - `vul_par` Numeric matrix of fleet selectivity parameters, `nsel_block` columns, with 3 rows for parametric selectivity
#' (length or age of full selectivity, length or age of 5% selectivity, and selectivity at `Linf` or `maxage` for dome functions)
#' or `nage` rows for `"free"` selectivity (values between 0 and 1). Required if any `selectivity` is `"free"`.
#' - `ivul_par` Numeric matrix of index selectivity parameters, `nsurvey` columns, same row structure as `vul_par`.
#' - `log_early_rec_dev` Numeric vector, length `nage - 1`. Deviations for the abundance at age in the first year.
#' - `log_rec_dev` Numeric vector, length `nyears`. Recruitment deviations.
#' - `MR_SRR` Numeric vector, length 2. Mesnil-Rochet parameters (hinge spawning output as a fraction of unfished, and smoothing parameter gamma).
#' - `q` Numeric vector, length `nsurvey`. Index catchability.
#'
#' Missing entries are set to default values; the selectivity defaults come from slots `LFS`, `L5`, and `Vmaxlen` of [RCMbio-class].
#' @slot vul_transform Logical, length 1. If `TRUE`, the starting values in `start$vul_par` and `start$ivul_par` are in the natural scale
#' and are transformed to the estimation scale (logit or log space). If `FALSE`, the parameters are already in the estimation scale. Default is `TRUE`.
#' @slot map Optional list of TMB map entries to fix or share parameters, with the same names and dimensions as slot `start`.
#' Use `NA` to fix a parameter and a shared integer to estimate parameters as a single value.
#' `map$vul_par` and `map$ivul_par` are required if any selectivity is `"free"`. By default, `log_early_rec_dev` is fixed,
#' `log_rec_dev` is estimated, and `q` is solved analytically.
#' @slot prior Optional list of priors. Possible entries:
#' - `R0` Numeric vector, length 3: distribution (1 = lognormal, 2 = uniform on log(R0), 3 = uniform on R0) followed by its two parameters
#' (mean and SD for lognormal, or the lower and upper bounds for uniform).
#' - `h` Numeric vector, length 2. Mean and SD of steepness. Steepness is estimated only if this prior is provided.
#' - `M` Numeric vector, length 2. Mean and SD (lognormal) of constant natural mortality. M is estimated only if this prior is provided.
#' - `q` Numeric matrix, `nsurvey` rows and 2 columns. Mean and SD (lognormal) of index catchability. Use `NA` for indices without a prior.
#' @slot max_F Numeric. Maximum fishing mortality. Default: `3`. Can also be a matrix, `nyears` rows and `nfleet` columns.
#' @slot nlminb_control Optional list of control options passed to [stats::nlminb()]. Default increases `iter.max = 2e5` and `eval.max = 4e5`.
#' @slot random Character vector of parameter names to treat as random effects (integrated out with the Laplace approximation),
#' e.g., `c("log_early_rec_dev", "log_rec_dev")`, or `NULL` (default) for none.
#' @slot scale Numeric. Multiplier for R0 to improve numerical stability, the model estimates `log(R0 * scale)`.
#' Uses uses `1/mean(RCMdata@@Chist)` when catches are available. Default: 1.
#' @slot n_itF Numeric. Number of Newton-Raphson iterations to solve for F for fleets with `condition = "catch2"`. Default is 3.
#' @slot pbc_rec_dev Numeric vector, length `nyears`. Proportion of the lognormal bias correction to apply to each recruitment deviation
#' that is estimated. Between 0-1. Default is 1.
#' @slot pbc_early_rec_dev Numeric vector, length `nage - 1`. Proportion of the lognormal bias correction to apply to each deviation in the
#' abundance at age in the first year. Between 0-1. Only used if the deviation is estimated. Default: 1.
#' @slot f_name Character vector, length `nfleet` for fleet names. Default is `paste("Fleet", 1:nfleet)`
#' @slot s_name Character vector, length `nsurvey` for index names. Default is `paste("Index", seq_len(nsurvey))`
#' @slot AMAK_minage **For selectivity = "AMAK"** Integer vector, length `nsel_block`, minimum age to estimate log-selectivity. Default is `rep(minage + 1, nsel_block)`.
#' @slot AMAK_maxage **For selectivity = "AMAK"** Integer vector, length `nsel_block`, maximum age to estimate log-selectivity. Default is `rep(maxage - 1, nsel_block)`.
#' @slot AMAK_curv_pen **For selectivity = "AMAK"** Numeric, length `nsel_block`, 2-order difference curvature Gaussian penalty for log-selectivity at age (from age `a` to `a+1`). Default is `rep(1, nsel_block)`.
#' @slot AMAK_seldec_pen **For selectivity = "AMAK"** Numeric, length `nsel_block`, Gaussian penalty for declining log-selectivity for ages > `0.5 * nage`. Default is `rep(1, nsel_block)`.
#' @slot AMAK_sel_sigma **For selectivity = "AMAK"** Numeric, length `nsel_block`, Gaussian penalty for change in log selectivity at age from year `y` to `y+1`. Default is `rep(0.5, nsel_block)`.
#' @seealso [FitRCM] [RCMbio-class] [RCMdata-class] [Condition]
#' @author Q. Huynh
#' @export RCMcontrol
#' @exportClass RCMcontrol
RCMcontrol <- setClass(
  "RCMcontrol", 
  slots = c(
    nyears = "numeric",
    CurrentYr = "numeric",
    nfleet = "numeric",
    nsurvey = "numeric",
    minage = "numeric",
    maxage = "numeric",
    nage = "numeric",
    plusgroup = "logical",
    nlbin = "numeric",
    lbin = "numeric",
    lbinmid = "numeric",
    condition = "character",
    sel_block = "matrix",
    selectivity = "ANY",
    s_selectivity = "ANY",
    SR_type = "numeric",
    comp_like = "character",
    LWT = "list",
    start = "list",
    vul_transform = "logical",
    map = "list",
    prior = "list",
    max_F = "vectormatrix", # Can be a matrix year x fleet
    nlminb_control = "list",
    random = "ANY",
    scale = "numeric",
    n_itF = "numeric",
    pbc_rec_dev = "numeric",
    pbc_early_rec_dev = "numeric",
    f_name = "character",
    s_name = "character",
    AMAK_minage = "numeric",
    AMAK_maxage = "numeric",
    AMAK_curv_pen = "numeric",
    AMAK_seldec_pen = "numeric",
    AMAK_sel_sigma = "numeric"
  )
)

setMethod("initialize", "RCMcontrol", function(.Object, check = FALSE, silent = FALSE, ...) {
  .Object <- default_initialize(.Object, ...)
  if (check) .Object <- CheckRCMcontrol(.Object, silent)
  return(.Object)
})

#' Class-`RCMbio`
#'
#' S4 class for the biological parameters and starting values of [FitRCM].
#' Matrices are by `nyears` (rows) and `nage` (columns), found in the
#' corresponding slots in [RCMcontrol-class]. Ages run from `minage` to `maxage`.
#' 
#' `RCMbio` slots are updated in two different ways:
#' - User-specified if calling [FitRCM()] directly
#' - Internally specified through function arguments when called by [RCM()] or [Condition()]
#'
#' @name RCMbio-class
#' @docType class
#'
#' @slot h Numeric. Steepness of the stock-recruit relationship (SRR). Fixed unless `RCMcontrol@@prior$h` is provided,
#' in which case this is the starting value. Not used for the Mesnil-Rochet SRR.
#' @slot R0 Numeric. Starting value for unfished recruitment. Use 1 for a model without absolute scale.
#' @slot sigmaR Numeric. Standard deviation of the log-recruitment deviations (fixed).
#' @slot SpawnTimeFrac Numeric. Fraction of the year (0-1) when spawning occurs, used to calculate spawning output.
#' Use 0 for spawning at the start of the year. Default is `0`.
#' @slot M Numeric matrix, `nyears` rows and `nage` columns. Natural mortality at age. If `RCMcontrol@@prior$M` is provided,
#' a constant M is estimated instead and the last row is used for its starting value.
#' @slot WtAge Numeric matrix `[nyears, nage]`. Stock weight at age. Also the default weight at age for
#' the catch and the indices if `RCMdata@@C_wt` or `RCMdata@@I_wt` are not provided.
#' @slot MatAge Numeric matrix `[nyears, nage]`. Proportion mature at age (0-1). Used for index selectivity that
#' mirrors spawning biomass (`s_selectivity = "SB"`).
#' @slot FecAge Numeric matrix `[nyears, nage]`. Spawning output (fecundity) at age, as the product of maturity and egg production, 
#' e.g., `WtAge * MatAge`.
#' @slot LenAge Numeric matrix `[nyears, nage]`. Mean length at age.
#' @slot LatASD Numeric matrix `[nyears, nage]`. Standard deviation of length at age.
#' Used with `LenAge` to convert between age and length.
#' @slot AgeMaturity Integer. Age of 50 percent maturity. Unfished spawning output per recruit for converting steepness and R0
#' of the stock recruit relationship to alpha and beta, is averaged over the first `AgeMaturity + 1` years of the model. Default is `1`.
#' @slot Linf Numeric. Asymptotic length. Used as the upper bound for the length of full selectivity in the length-based
#' selectivity functions. Default is `max(RCMbio@LenAge)` if length bins are specified otherwise `1` (un-used).
#' @slot LFS **Intended for legacy applications** Numeric. Starting value for the length of full selectivity, used for the length-based selectivity
#' functions when `RCMcontrol@@start$vul_par` or `RCMcontrol@@start$ivul_par` is not provided. Default is `0.5 * RCMbio@Linf`.
#' @slot L5 **Intended for legacy applications** Numeric. Starting value for the length of 5% selectivity. Same use as `LFS`. Must be less than `LFS`. Default is `0.5 * RCMbio@LFS`.
#' @slot Vmaxlen **Intended for legacy applications** Numeric. Starting value for selectivity at `Linf` (or `maxage`) for the dome selectivity functions (0-1). Default is `0.5`.
#'
#' @seealso [FitRCM] [RCMcontrol-class] [RCMdata-class]
#' @author Q. Huynh
#' @export RCMbio
#' @exportClass RCMbio
RCMbio <- setClass(
  "RCMbio",
  slots = c(
    h = "numeric",
    R0 = "numeric",
    sigmaR = "numeric",
    SpawnTimeFrac = "numeric",
    M = "matrix",
    WtAge = "matrix",
    MatAge = "matrix",
    FecAge = "matrix",
    LenAge = "matrix",
    LatASD = "matrix",
    AgeMaturity = "numeric",
    Linf = "numeric",
    LFS = "numeric",
    L5 = "numeric",
    Vmaxlen = "numeric"
  )
)

setMethod("initialize", "RCMbio", function(.Object, check = FALSE, ...) {
  .Object <- default_initialize(.Object, ...)
  if (check) {
    dots <- list(...)
    check_args <- names(formals(CheckRCMbio))[-1]
    if (all(check_args %in% names(dots))) {
      args <- list(RCMbio = .Object)
      args <- c(args, dots[names(dots) %in% check_args])
      .Object <- do.call(CheckRCMbio, args)
    }
  }
  return(.Object)
})

#' Class-`RCMfit`
#'
#' An S4 class for the output from [FitRCM] containing TMB objects, optimization output, and estimated state variables.
#'
#' @name RCMfit-class
#' @docType class
#' 
#' @slot obj TMB object returned by [TMB::MakeADFun()]
#' @slot opt Output of [stats::nlminb()]
#' @slot SD Output of [TMB::sdreport()] with parameter estimates and standard errors
#' @slot report A list of model output from `obj$report()` evaluated at the best parameter values and post-hoc update.
#' @slot RCMdata [RCMdata-class] object
#' @slot RCMcontrol [RCMcontrol-class] object
#' @slot RCMbio [RCMbio-class] object
#' @seealso [FitRCM] [RCM]
#' @author Q. Huynh
#' @export RCMfit
#' @exportClass RCMfit
RCMfit <- setClass(
  "RCMfit", 
  slots = c(obj = "list", opt = "optAssess", SD = "sdreportAssess", report = "list", RCMdata = "RCMdata",
            RCMcontrol = "RCMcontrol", RCMbio = "RCMbio")
)

setMethod("initialize", "RCMfit", function(.Object, ...) default_initialize(.Object, ...))

#' @name plot.RCMfit
#' @aliases plot,RCMfit,missing-method
#' @title Plot output from [FitRCM()]
#' @description `plot` generates an HTML report of the model fit. The `plot_RCMfit_*` functions generate the individual
#' figures of the report.
#' @param x An object of class [RCMfit-class] (output from [FitRCM()]).
#' @returns `plot` returns invisibly the output from [rmarkdown::render] after generating an HTML report.
#' The `plot_RCMfit_*` functions return `NULL` invisibly after plotting to the current graphics device.
#' @inheritParams plot.RCModel
#' @export
setMethod("plot", signature(x = "RCMfit", y = "missing"),
          function(x, filename = "RCMfit", dir = tempdir(), Year = NULL, Age = NULL,
                   f_name = NULL, s_name = NULL, bubble_adj = 1.5, title = NULL,
                   open_file = TRUE, quiet = TRUE, render_args = list()) {
            
            RCModel <- new("RCModel", OM = new("OM"), mean_fit = x, data = x@RCMdata, config = list(RCMcontrol = x@RCMcontrol))
            plot(
              RCModel, filename = filename, dir = dir, Year = Year, Age = Age,
              f_name = f_name, s_name = s_name, bubble_adj = bubble_adj, title = title,
              open_file = open_file, quiet = quiet, render_args = render_args
            )
          }
)
            
            

#' Class-`RCMconvert`
#'
#' An S4 class for processing [RCM] output and conversion to a legacy operating model.
#'
#' @name RCMconvert-class
#' @docType class
#' 
#' @slot max_F Numeric, maximum fishing mortality to pass to operating model
#' @slot nsim Integer, number of simulations
#' @slot proyears Integer, number of projection years
#' @slot drop_nonconv Logical, whether to drop non-converged fits of the RCM, including fits where F = NA.
#' @slot drop_highF Logical, whether to drop fits of the RCM where F = max_F.
#' @slot resample Logical. If TRUE, RCM fits the model and samples parameters from the covariance matrix to create the operating model simulations.
#' @seealso [RCM]
#' @author Q. Huynh
#' @export RCMconvert
#' @exportClass RCMconvert
RCMconvert <- setClass(
  "RCMconvert", 
  slots = c(
    max_F = "numeric",
    nsim = "numeric",
    proyears = "numeric",
    drop_nonconv = "logical",
    drop_highF = "logical",
    resample = "logical"
  )
)
