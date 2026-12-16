
#' Class-`conditioned`
#'
#' An S4 class that contains output from [Condition()].
#'
#' @name conditioned-class
#' @docType class
#' @aliases conditioned
#'
#' @slot Output A curated list of state variables for converting to an operating model with [MSEtool::ImportAssess()]
#' @slot Fits A list of individual model fits by simulation
#' @seealso [Condition]
#' @author Q. Huynh
#' @export conditioned
#' @exportClass conditioned
conditioned <- setClass("conditioned", slots = c(Output = "list", Fits = "list"))

setMethod("initialize", "conditioned", function(.Object, ...) {
  default_initialize(.Object, ...)
})