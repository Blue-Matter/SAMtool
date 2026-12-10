
#' Condition MSEtool operating model from data.
#' @returns [RCMfit-class] object
#' @param ... Other arguments
#' @export
setGeneric("Condition", function(x, ...) standardGeneric("Condition"))

#' @rdname Condition
#' @param x An S4 [MSEtool::data-class] object
#' @param RCMcontrol An S4 [RCMcontrol-class] object
#' @param silent Logical, whether to silence messages to console
#' @seealso [FitRCM] [CheckRCMdata] [plot.RCMfit]
#' @examples
#' 
#' myOM <- MSEtool::SingleStockOM
#' 
#' # Generate life history parameters without error
#' myOM@Obs$`Example Albacore Stock`$AsympExFleet@LifeHistory <- MSEtool::LifeHistoryObs(
#'   Length = list(CV = 0),
#'   Weight = list(CV = 0),
#'   NaturalMortality = list(CV = 0),
#'   Maturity = list(CV = 0),
#'   Fecundity = list(CV = 0),
#'   SRR = list(CV = 0)
#' )
#' Hist <- MSEtool::Simulate(myOM, nSim = 1)
#' data <- Hist@Data[[1]]$`Example Albacore Stock`
#' 
#' fit <- Condition(data, silent = TRUE)
#' plot(fit)
#' 
#' @export
setMethod(
  "Condition",
  signature(x = "data"), 
  function(x, RCMcontrol = new("RCMcontrol"), silent = FALSE) {
    .RCMInternal(x, RCMcontrol, silent)
  }
)

