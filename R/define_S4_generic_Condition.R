
#' Condition MSEtool operating model from data. If only a [MSEtool::data-class] object is provided, then one fit is generated.
#' Stochastic, Monte Carlo fits can be generated if a [MSEtool::stock-class] object is provided with stochastic biological parameters. 
#' @returns [conditioned-class] object
#' @param ... Other arguments
#' @export
setGeneric("Condition", function(x, ...) standardGeneric("Condition"))

#' @rdname Condition
#' @param x An S4 [MSEtool::data-class] object
#' @param Stock An optional S4 [MSEtool::stock-class] object
#' @param nSim Integer, the number of simulations to generate stochastic fits. If `NULL`, will use `nSim(Stock)`, otherwise 1.
#' @param RCMcontrol An S4 [RCMcontrol-class] object
#' @param cores Integer, number of CPU cores for parallel processing
#' @param silent Logical, whether to silence messages to console
#' @param return_fits Logical, whether to return TMB objects from individual fits in slot `Fits` of the [conditioned-class]
#' @seealso [FitRCM] [CheckRCMdata] [plot.RCMfit]
#' @examples
#' myOM <- MSEtool::SingleStockOM
#' 
#' # Simulate life history parameters in Data object without error
#' myOM@Obs$`Example Albacore Stock`$AsympExFleet@LifeHistory <- MSEtool::LifeHistoryObs(
#'   Length = list(CV = 0),
#'   Weight = list(CV = 0),
#'   NaturalMortality = list(CV = 0),
#'   Maturity = list(CV = 0),
#'   Fecundity = list(CV = 0),
#'   SRR = list(CV = 0)
#' )
#' Hist <- MSEtool::Simulate(myOM, nSim = 3)
#' data <- Hist@Data[[1]]$`Example Albacore Stock`
#' 
#' # Fit with only one iteration 
#' fit <- Condition(data, silent = TRUE)
#' 
#' \donttest{
#' # Plot individual fit 
#' plot(fit@Fits[[1]])
#' 
#' # Fit with a Data and stochastic Stock object (nSim = 3) and import to an operating model
#' Stock <- Stock(myOM)[[1]]
#' nYear(Stock) <- nYear(myOM)
#' pYear(Stock) <- pYear(myOM)
#' CurrentYear(Stock) <- CurrentYear(myOM)
#' fits <- Condition(data, Stock, nSim = 3)
#' 
#' ConditionedOM <- ImportAssess(fits@Output, KeepAssessment = TRUE)
#' CompareImport(ConditionedOM)
#' }
#' @export
setMethod(
  "Condition",
  signature(x = "data"), 
  function(x, Stock = NULL, nSim = NULL, RCMcontrol = new("RCMcontrol"), cores = 1L, silent = FALSE, return_fits = TRUE) {
    .RCMInternal(x, Stock, nSim, RCMcontrol, cores, silent, return_fits)
  }
)

