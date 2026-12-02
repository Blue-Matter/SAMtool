
#' Class-`RCModel`
#'
#' An S4 class for the output from [RCM].
#'
#' @name RCModel-class
#' @docType class
#'
#' @slot OM An updated operating model, class [MSEtool::OM-class].
#' @slot SSB A matrix of estimated spawning biomass with `OM@@nsim` rows and `OM@@nyears+1` columns.
#' @slot NAA An array for the predicted numbers at age with dimension `OM@@nsim`, `OM@@nyears+1`, and `OM@@maxage+1`.
#' @slot CAA An array for the predicted catch at age with dimension `OM@@nsim`, `OM@@nyears`, `OM@@maxage`, and nfleet.
#' @slot CAL An array for the predicted catch at length with dimension `OM@@nsim`, `OM@@nyears`, length bins, and nfleet.
#' @slot conv A logical vector of length `OM@@nsim` indicating convergence of the RCM in the i-th simulation.
#' @slot report A list of length `OM@@nsim` with more output from the fitted RCM. Within each simulation, a named list containing items of interest include:
#'
#' \itemize{
#' \item B - total biomass - vector of length nyears+1
#' \item EPR0 - annual unfished spawners per recruit - vector of length nyears
#' \item ageM - age of 50% maturity - integer
#' \item EPR0_SR - unfished spawners per recruit for the stock-recruit relationship (mean EPR0 over the first `ageM` years) - numeric
#' \item R0 - unfished recruitment for the stock-recruit relationship - numeric
#' \item h - steepness for the stock-recruit relationship - numeric
#' \item Arec - stock-recruit alpha parameter - numeric
#' \item Brec - stock-recruit beta parameter - numeric
#' \item E0_SR - unfished spawning biomass for the stock-recruit relationship (product of EPR0_SR and R0) - numeric
#' \item CR_SR - compensation ratio, the product of Arec and EPR0_SR - numeric
#' \item E0 - annual unfished spawning biomass (intersection of stock-recruit relationship and unfished spawners per recruit) - vector of length nyears
#' \item R0_annual - annual unfished recruitment (annual ratio of E0 and EPR0) - vector of length nyears
#' \item h_annual - annual steepness (calculated from EPR0 and Arec) - vector of length nyears
#' \item CR - annual compensation ratio, the product of alpha and annual unfished spawners per recruit (EPR0) - vector of length nyears
#' \item R - recruitment - vector of length nyears+1
#' \item R_early - recruitment for the cohorts in first year of the model - vector n_age-1 (where n_age = maxage + 1)
#' \item VB - vulnerable biomass - matrix of nyears x nfleet
#' \item N - abundance at age - matrix of nyears+1 x n_age
#' \item F - apical fishing mortality - matrix of nyears x nfleet
#' \item F_at_age - fishing mortality at age - matrix of nyears x n_age
#' \item F_equilibrium - equilibrium fishing mortality prior to first year - vector of length nfleet
#' \item M - natural mortality - matrix of nyears x n_age
#' \item Z - total mortality - matrix of nyears x n_age
#' \item q - index catchability - vector of length nsurvey
#' \item ivul - index selectivity at age - array of dim nyears+1, n_age, nsurvey
#' \item ivul_len - corresponding index selectivity at length - matrix of nbins x nsurvey
#' \item Ipred - predicted index values - matrix of nyears x nsurvey
#' \item IAApred - predicted index catch at age - array of dim nyears, n_age, nsurvey
#' \item vul - fleet selectivity at age - array of dim nyears+1, n_age, nfleet (or nsel_block)
#' \item vul_len - corresponding fleet selectivity at length - matrix of nbins x nfleet (or nsel_block)
#' \item IALpred - predicted index catch at length - array of dim nyears, nbins, nsurvey
#' \item MLpred - predicted mean length - matrix of nyears x nfleet
#' \item MWpred - predicted mean weight - matrix of nyears x nfleet
#' \item CAApred - predicted catch at age - array of nyears, n_age, nfleet
#' \item CALpred - predicted catch at length - array of nyears, nbins, nfleet
#' \item Cpred - predicted catch in weight - matrix of nyears x nfleet
#' \item CN - predicted catch in numbers - matrix of nyears x nfleet
#' \item dynamic_SSB0 - the dynamic unfished spawning biomass calcaluated by projecting the historical model with zero catches - vector of length nyears+1
#' \item SPR_eq - equilibrium spawning potential ratio calculated from annual F-at-age - vector of length nyears
#' \item SPR_dyn - dynamic (transitional) spawning potential ratio calculated from cumulative survival of cohorts - vector of length nyears
#' \item nll - total objective function of the model - numeric
#' \item nll_fleet - objective function values for each annual data point(s) from fleets - array of nyears x nfleet x 5 (for Catch, equilibrium catch, CAA, CAL, and mean size)
#' \item nll_index - objective function values for each annual data point(s) in the index - array of nyears x nsurvey x 3 (for Index, IAA, and IAL)
#' \item prior - penalty value added to the objective function from priors - numeric
#' \item penalty - additional penalty values added to the objective function due to high F - numeric
#' \item conv - whether the model converged (whether a positive-definite Hessian was obtained) - logical
#' }
#'
#' @slot mean_fit A list of output from fit to mean values of life history parameters in the operating model. The named list consists of:
#'
#' \itemize{
#' \item obj - a list with components returned from [TMB::MakeADFun()].
#' \item opt - a list with components from calling [stats::nlminb()] to `obj`.
#' \item SD - a list (class sdreport) with parameter estimates and their standard errors, obtained from
#' [TMB::sdreport()].
#' \item report - a list of model output reported from the TMB executable, i.e. `obj$report()`. See Misc.
#' }
#' @slot data A [RCMdata-class] object containing data inputs for the RCM.
#' @slot config A list describing configuration of the RCM:
#' \itemize{
#' \item drop_sim - a vector of simulations that were dropped for the output
#' }
#' @slot Misc Slot for miscellaneous information for the user. Currently unused.
#'
#' @seealso [plot.RCModel] [RCM]
#' @author Q. Huynh
#' @export RCModel
#' @exportClass RCModel
RCModel <- setClass(
  "RCModel", 
  slots = c(OM = "ANY", SSB = "matrix", NAA = "array",
            CAA = "array", CAL = "array", conv = "logical", report = "list", mean_fit = "list",
            data = "ANY", config = "ANY", Misc = "ANY")
)

setMethod("initialize", "RCModel", function(.Object, ...) {
  dots <- list(...)
  if (length(dots)) {
    for(i in names(dots)) slot(.Object, i) <- dots[[i]]
  }
  attr(.Object, "version") <- paste("SAMtool", packageVersion("SAMtool"), "with MSEtool", packageVersion("MSEtool"))
  attr(.Object, "date") <- date()
  attr(.Object, "R.version") <- getRversion()
  
  return(.Object)
})

#' @name plot.RCModel
#' @aliases plot,RCModel,missing-method
#' @title Plot RCM scope output
#' @description Produces HTML file (via markdown) figures of parameter estimates and output from an [Assessment-class] object.
#' Plots histograms of operating model parameters that are updated by the RCM scoping function, as well as diagnostic plots
#' for the fits to the RCM for each simulation. `compare_RCM` plots a short report that compares output from multiple RCM objects,
#' assuming the same model structure, i.e., identical matrix and array dimensions among models, but different data weightings, data omissions, etc.
#'
#' @param x An object of class [RCModel-class] (output from [RCM]).
#' @param compare Logical, if TRUE, the function will run `runMSE` to compare the historical period of the operating model
#' and the RCM output.
#' @param filename Character string for the name of the markdown and HTML files.
#' @param dir The directory in which the markdown and HTML files will be saved.
#' @param sims A logical vector of length `x@@OM@@nsim` or a numeric vector indicating which simulations to keep.
#' @param Year Optional, a vector of years for the historical period for plotting. Useful if seasonal time steps are used.
#' @param Age Optional, a vector of ages for plotting. Useful if seasonal time steps are used.
#' @param f_name Character vector for fleet names.
#' @param s_name Character vector for survey names.
#' @param MSY_ref A numeric vector for reference horizontal lines for B/BMSY plots.
#' @param bubble_adj A number to adjust the size of bubble plots (for residuals of age and length comps).
#' @param scenario Optional, a named list to label each simulation in the RCM for plotting, e.g.:
#' `list(names = c("low M", "high M"), col = c("blue", "red"))`.
#' @param title Optional character string for an alternative title for the markdown report.
#' @param open_file Logical, whether the HTML document is opened after it is rendered.
#' @param quiet Logical, whether to silence the markdown rendering function.
#' @param render_args A list of other arguments to pass to [render][rmarkdown::render].
#' @param ... For `compare_RCM`, multiple RCM objects for comparison.
#' @return Returns invisibly the output from [render][rmarkdown::render].
#' @importFrom rmarkdown render
#' @seealso [RCModel-class] [RCM]
#' @exportMethod plot
setMethod("plot", signature(x = "RCModel", y = "missing"),
          function(x, compare = FALSE, filename = "RCM", dir = tempdir(), sims = 1:x@OM@nsim, Year = NULL, Age = NULL,
                   f_name = NULL, s_name = NULL, MSY_ref = c(0.5, 1), bubble_adj = 1.5, scenario = list(), title = NULL,
                   open_file = TRUE, quiet = TRUE, render_args = list(), ...) {

            # Run retrospective (dots$retrospective = TRUE with dots$nyr)
            # Or directly provide a retrospective object (dots$retro)
            dots <- list(...)
            #if (!is.null(dots$retrospective) && dots$retrospective) {
            #  message_info("Running retrospective on mean fit object...")
            #  if (is.null(dots$nyr)) {
            #    retro <- retrospective(x)
            #  } else retro <- retrospective(x, dots$nyr)
            #} else if (!is.null(dots$retro)) {
            #  retro <- dots$retro
            #}

            ####### Function arguments for rmarkdown::render
            rmd <- readLines(system.file("include", "rmd", "RCM.rmd", package = "SAMtool")) %>%
              as.list()
            
            filename_rmd <- file.path(dir, paste0(filename, ".Rmd"))
            render_args$input <- filename_rmd
            if (is.null(render_args$output_format)) render_args$output_format <- "html_document"
            if (is.null(render_args$output_options)) {
              if (render_args$output_format == "html_document") {
                render_args$output_options <- list(df_print = "paged")
              } else {
                render_args$output_options <- list(toc = TRUE, df_print = "kable")
              }
            }
            if (is.null(render_args$quiet)) render_args$quiet <- quiet

            ####### Assign variables
            OM_exists <- inherits(x@OM, "OM") && length(x@OM@cpars) > 0
            
            if (OM_exists) {
              x@OM <- MSEtool::SubCpars(x@OM, sims)
              x@report <- x@report[sims]
              
              # Update scenario
              #if (is.null(scenario$col)) {
              #  
              #  if (any(!x@conv)) {
              #    scenario$names <- c("Converged", "Not converged")
              #    scenario$col_legend <- c("black", "red")       # Colours by factor
              #    scenario$col <- sapply(1:length(report_list_all), function(xx) {
              #      ifelse(xx %in% sims & x@conv[xx], "black", "red") # Vector of colours by simulation
              #    })
              #  } else {
              #    scenario$col <- "red"
              #    scenario$col_legend <- "black"
              #  }
              #  
              #} else {
              #  scenario$col_legend <- scenario$col
              #}
              #
              #if (is.null(scenario$lwd)) scenario$lwd <- 1
              #if (is.null(scenario$lty)) scenario$lty <- 1
              if (is.null(Year)) Year <- seq(x@OM@CurrentYr - x@OM@nyears + 1, x@OM@CurrentYr)
            } else {
              if (is.null(Year)) Year <- seq_len(x@data@Misc$nyears)
            }
            
            if (is.null(Age)) Age <- seq(0, x@data@Misc$maxage)
            Yearplusone <- c(Year, max(Year) + 1)
            
            nfleet <- x@data@Misc$nfleet
            nsurvey <- x@data@Misc$nsurvey
            if (is.null(f_name)) f_name <- paste("Fleet", seq_len(nfleet))
            if (is.null(s_name)) {
              if (nsurvey > 0) s_name <- if (nsurvey > 0) paste("Index", seq_len(nsurvey)) else "Index"
            }

            ####### Document header
            if (is.null(title)) {
              title <- paste("Operating model (OM) conditioning report for", ifelse(nchar(x@OM@Name), x@OM@Name, substitute(x)))
            }

            ####### Updated OM
            if (OM_exists) {
              #if (compare) {
              #  message_info("Getting Hist object from runMSE...")
              #  Hist <- runMSE(OM, Hist = TRUE, silent = TRUE)
              #  compare_rmd <- rmd_RCM_Hist_compare()
              #} else {
              #  compare_rmd <- c("### RCM-OM comparison\n",
              #                   "Re-run `plot()` function with argument `compare = TRUE`.\n\n")
              #}
              #OM_update <- c(OM_update, compare_rmd)
              
              ####### Output from all simulations {.tabset}
              fleet_output <- lapply(seq_len(nfleet), rmd_RCM_fleet_output, f_name = f_name)
              rmd[[grep("<!-- FLEET OUTPUT -->", rmd)]] <- do.call(c, fleet_output)
              
              if (length(x@data@Index) && any(x@data@Index > 0, na.rm = TRUE)) {
                index_output <- lapply(seq_len(nsurvey), rmd_RCM_index_output, s_name = s_name)
                rmd[[grep("<!-- INDEX OUTPUT -->", rmd)]] <- do.call(c, index_output)
              }
            }

            ####### Fit to mean inputs from operating model
            # Generate summary table (parameter estimates)
            if (length(x@mean_fit)) {
              fsel_block <- lapply(seq_len(nfleet), rmd_RCM_individual_fsel_block, f_name = f_name)
              rmd[[grep("<!-- INDIVIDUAL FLEET SEL BLOCKS -->", rmd)]] <- do.call(c, fsel_block)

              if (any(x@data@CAA > 0, na.rm = TRUE)) {
                CAA_plots <- lapply(seq_len(nfleet), rmd_RCM_individual_CAA, f_name = f_name)
                rmd[[grep("<!-- INDIVIDUAL FLEET AGE COMP -->", rmd)]] <- do.call(c, CAA_plots)
              } else {
                rmd[[grep("<!-- INDIVIDUAL FLEET AGE COMP -->", rmd)]] <- "No fishery catch at age found."
              }
              
              if (any(x@data@CAL > 0, na.rm = TRUE)) {
                CAL_plots <- lapply(seq_len(nfleet), rmd_RCM_individual_CAL, f_name = f_name)
                rmd[[grep("<!-- INDIVIDUAL FLEET LENGTH COMP -->", rmd)]] <- do.call(c, CAL_plots)
              } else {
                rmd[[grep("<!-- INDIVIDUAL FLEET LENGTH COMP -->", rmd)]] <- "No fishery catch at length found."
              } 
              
              if (any(x@data@MS > 0, na.rm = TRUE)) {
                MS_plots <- lapply(seq_len(nfleet), rmd_RCM_individual_MS, f_name = f_name)
                rmd[[grep("<!-- INDIVIDUAL FLEET MEAN SIZE -->", rmd)]] <- do.call(c, MS_plots)
              }
              
              if (any(x@data@Index > 0, na.rm = TRUE)) {
                I_fits <- lapply(seq_len(nsurvey), rmd_RCM_individual_index, s_name = s_name, resid = FALSE)
                I_resids <- lapply(seq_len(nsurvey), rmd_RCM_individual_index, s_name = s_name, resid = TRUE)
                rmd[[grep("<!-- INDIVIDUAL INDEX FIT -->", rmd)]] <- c(do.call(c, I_fits), do.call(c, I_resids))
              } else {
                rmd[[grep("<!-- INDIVIDUAL INDEX FIT -->", rmd)]] <- "No indices of abundance found."
              }

              if (any(x@data@IAA > 0, na.rm = TRUE)) {
                IAA_plots <- lapply(seq_len(nsurvey), rmd_RCM_individual_IAA, s_name = s_name)
                rmd[[grep("<!-- INDIVIDUAL INDEX AGE COMP -->", rmd)]] <- do.call(c, IAA_plots)
              } else {
                rmd[[grep("<!-- INDIVIDUAL INDEX AGE COMP -->", rmd)]] <- "No index age composition found."
              }
              
              if (any(x@data@IAL > 0, na.rm = TRUE)) {
                IAL_plots <- lapply(seq_len(nsurvey), rmd_RCM_individual_IAL, s_name = s_name)
                rmd[[grep("<!-- INDIVIDUAL INDEX LENGTH COMP -->", rmd)]] <- do.call(c, IAL_plots)
              } else {
                rmd[[grep("<!-- INDIVIDUAL INDEX LENGTH COMP -->", rmd)]] <- "No index length composition found."
              }
            }

            #if (exists("retro", inherits = FALSE)) {
            #  ret <- rmd_RCM_retrospective(render_args)
            #} else ret <- NULL

            # Generate markdown report
            if (!dir.exists(dir)) {
              .MsgAlert("Creating directory: {dir}", type = "info")
              dir.create(dir)
            }
            write(do.call(c, rmd), file = filename_rmd)

            # Rendering markdown file
            .MsgAlert("Rendering markdown file: {filename_rmd}", type = "info")
            .MsgAlert("See help(plot.RCModel) to adjust report and file directory.", type = "info")
            output_filename <- do.call(rmarkdown::render, render_args)
            .MsgAlert("Rendered file: {output_filename}", type = "success")

            if (open_file) browseURL(output_filename)
            invisible(output_filename)
          })

#' @rdname plot.RCModel
#' @param cores Number of cores for parallel processing. Only used if `compare = TRUE`
#' @export
compare_RCM <- function(..., compare = FALSE, filename = "compare_RCM", dir = tempdir(), Year = NULL, Age = NULL,
                        f_name = NULL, s_name = NULL, MSY_ref = c(0.5, 1), bubble_adj = 1.5, scenario = list(), title = NULL,
                        open_file = TRUE, quiet = TRUE, render_args, cores = 1) {

  dots <- list(...)
  test <- vapply(dots, inherits, logical(1), what = "RCModel") %>% all()
  if (!test) cli::cli_abort("Objects provided are not of class RCModel.")
  
  # Update scenario
  if (is.null(scenario$names)) {
    sc_names <- as.character(substitute(list(...)))[-1]
    sc_nchar <- sapply(sc_names, nchar) %>% as.numeric()
    if (all(sc_nchar > 100)) sc_names <- paste("Model", seq_along(dots))
    scenario$names <- sc_names
  }
  if (is.null(scenario$col)) scenario$col <- gplots::rich.colors(length(dots))
  scenario$col_legend <- scenario$col
  
  if (is.null(scenario$lwd)) scenario$lwd <- 1
  if (is.null(scenario$lty)) scenario$lty <- 1

  ####### Function arguments for rmarkdown::render
  filename_rmd <- paste0(filename, ".Rmd")

  if (missing(render_args)) render_args <- list()
  render_args$input <- file.path(dir, filename_rmd)
  if (is.null(render_args$output_format)) {
    render_args$output_format <- "html_document"
  }
  if (is.null(render_args$output_options)) {
    if (render_args$output_format == "html_document") {
      render_args$output_options <- list(df_print = "paged")
    } else {
      render_args$output_options <- list(toc = TRUE, df_print = "kable")
    }
  }
  if (is.null(render_args$quiet)) render_args$quiet <- quiet

  ####### Assign variables
  x <- dots[[1]] # Dummy variable
  report_list <- lapply(dots, function(xx) if (length(xx@mean_fit)) return(xx@mean_fit$report) else cli::cli_abort("Error in RCM objects."))

  nsim <- length(report_list)
  RCMdata <- dots[[1]]@data
  
  if (is.null(Age)) {
    max_age <- dots[[1]]@OM@maxage
    if (!length(max_age)) cli::cli_abort("OM@maxage not found. Specify age classes in 'Age' argument.")
    Age <- 0:max_age
  }
  if (is.null(Year)) {
    nyears <- dots[[1]]@OM@nyears
    CurrentYr <- dots[[1]]@OM@CurrentYr 
    if (!length(nyears) || !length(CurrentYr)) {
      cli::cli_abort("OM@nyears and OM@CurrentYr not found. Specify year vector in 'Year' argument.")
    }
    Year <- seq(CurrentYr - nyears + 1, CurrentYr)
  }
  Yearplusone <- c(Year, max(Year) + 1)
  nyears <- length(Year)

  nfleet <- vapply(dots, function(xx) xx@data@Misc$nfleet, numeric(1)) %>% unique()
  nsurvey <- vapply(dots, function(xx) xx@data@Misc$nsurvey, numeric(1)) %>% unique()
  length_bin <- RCMdata@Misc$lbinmid

  if (is.null(f_name)) f_name <- paste("Fleet", seq_len(nfleet))
  if (is.null(s_name)) s_name <- paste("Index", seq_len(nsurvey))

  ####### Document header
  if (is.null(title)) title <- "Comparisons of OM conditioning"
  header <- c("---",
              paste0("title: \"", title, "\""),
              "subtitle: Output from Rapid Conditioning Model (RCM)",
              "date: \"`r Sys.Date()`\"",
              "---",
              "<style type=\"text/css\">",
              "h1 { /* Header 1 */",
              "  font-size: 24px;",
              "}",
              "</style>",
              "",
              "```{r setup, include = FALSE, echo = FALSE}",
              "  knitr::opts_chunk$set(collapse = TRUE, echo = FALSE, message = FALSE,",
              paste0("  fig.width = 6, fig.height = 4.5, ", ifelse(render_args$output_format == "html_document", "", "dpi = 400, "),
                     "out.width = \"650px\", comment = \"#>\")"),
              "```\n")


  ####### Output from all simulations {.tabset}
  fleet_output <- lapply(seq_len(nfleet), rmd_RCM_fleet_output, f_name = f_name)

  if (any(RCMdata@Index > 0, na.rm = TRUE)) {
    survey_output <- lapply(seq_len(nsurvey), rmd_RCM_index_output, s_name = s_name)
  } else survey_output <- NULL

  #### MSY comparisons
  if (compare) {
    .MsgAlert("Running runMSE() to get MSY reference points...", type = "info")
    
    if (cores > 1) {
      .cl <- parallel::makeCluster(cores)
      on.exit(parallel::stopCluster(.cl))
    }
    
    Hist <- pbapply::pblapply(
      dots, function(xx) runMSE(xx@OM, Hist = TRUE, silent = TRUE),
      cl = if (cores > 1) .cl else NULL
    )

    SSB_MSY <- c("```{r, fig.cap = \"Spawning biomass (SSB) relative to MSY from the operating model.\"}",
                 "SSB <- do.call(rbind, lapply(report_list, function(x) x$E[1:nyears]))",
                 "SSBMSY <- vapply(Hist, function(x) mean(x@Ref$ReferencePoints$SSBMSY), numeric(1))",
                 "SSB_SSBMSY <- t(SSB/SSBMSY)",
                 "matplot(Year, SSB_SSBMSY, type = \"n\", xlab = \"Year\", ylab = expression(SSB/SSB[MSY]), ylim = c(0, 1.1 * max(SSB_SSBMSY)))",
                 "matlines(Year, SSB_SSBMSY, col = scenario$col)",
                 "abline(h = c(0, MSY_ref), col = \"grey\")",
                 "if (!is.null(scenario$names)) legend(\"topleft\", scenario$names, col = scenario$col_legend, lty = scenario$lty)",
                 "```\n")

    ref_pt_fn <- function(xx) c(mean(xx@Ref$ReferencePoints$FMSY), mean(xx@Ref$ReferencePoints$MSY), mean(xx@Ref$ReferencePoints$SSBMSY_SSB0))
    ref_pt <- do.call(cbind, lapply(Hist, ref_pt_fn)) %>%
      structure(dimnames = list(c("FMSY", "MSY", "Spawning depletion at MSY"), scenario$names)) %>% as.data.frame()

    if (render_args$output_format == "html_document") {
      rmd_ref_pt <- paste0("## Reference points \n",
                           "`r ref_pt`\n\n")
    } else {
      rmd_ref_pt <- paste0("## Reference points \n",
                           "`r ref_pt %>% knitr::kable(format = \"markdown\")`\n\n")
    }

  } else {
    SSB_MSY <- rmd_ref_pt <- ""
  }

  all_sims_output <- c("# Summary {.tabset}\n\n", "## RCM output {.tabset}\n\n", 
                       fleet_output, survey_output, "### Model predictions\n",
                       rmd_RCM_initD(), rmd_RCM_R_output(), rmd_RCM_SSB_output(), SSB_MSY, rmd_log_rec_dev())

  #### Likelihoods
  nll <- Map(RCM_get_likelihoods, x = report_list, LWT = lapply(dots, function(xx) xx@data@Misc$LWT),
             MoreArgs = list(f_name = f_name, s_name = s_name))

  summary_nll <- vapply(nll, function(xx) xx[[1]] %>% as.matrix(), numeric(6)) %>%
    structure(dimnames = list(rownames(nll[[1]][[1]]), scenario$names)) %>% as.data.frame()

  if (render_args$output_format == "html_document") {

    nll_table_fn <- function(i, ii) {
      c(paste0("#### ", scenario$names[i]),
        paste0("`r nll[[", i, "]][[", ii, "]]`\n\n"))
    }

    nll_table <- c("## Likelihood components\n",
                   "### Summary\n",
                   "`r summary_nll`\n\n",
                   "### Fleet likelihoods {.tabset}\n",
                   do.call(c, lapply(seq_along(dots), nll_table_fn, ii = 2)),
                   "### Fleet weights {.tabset}\n",
                   do.call(c, lapply(seq_along(dots), nll_table_fn, ii = 3)),
                   "### Survey likelihoods {.tabset}\n",
                   do.call(c, lapply(seq_along(dots), nll_table_fn, ii = 4)),
                   "### Survey weights {.tabset}\n",
                   do.call(c, lapply(seq_along(dots), nll_table_fn, ii = 5)))
  } else {

    nll_table_fn <- function(i, ii) {
      c(paste0("#### ", scenario$names[i]),
        paste0("`r nll[[", i, "]][[", ii, "]] %>% knitr::kable(format = \"markdown\")`\n\n"))
    }
    nll_table <- c("## Likelihood components\n",
                   "### Summary\n",
                   "`r summary_nll %>% knitr::kable(format = \"markdown\")`\n\n",
                   "### Fleet likelihoods\n",
                   do.call(c, lapply(seq_along(dots), nll_table_fn, ii = 2)),
                   "### Fleet weights\n",
                   do.call(c, lapply(seq_along(dots), nll_table_fn, ii = 3)),
                   "### Survey likelihoods\n",
                   do.call(c, lapply(seq_along(dots), nll_table_fn, ii = 4)),
                   "### Survey weights\n",
                   do.call(c, lapply(seq_along(dots), nll_table_fn, ii = 5)))
  }

  rmd <- c(header, all_sims_output, nll_table, rmd_ref_pt, rmd_footer())
  if (is.list(rmd)) rmd <- do.call(c, rmd)

  # Generate markdown report
  if (!dir.exists(dir)) {
    .MsgAlert("Creating directory: {dir}", type = "info")
    dir.create(dir)
  }
  write(rmd, file = file.path(dir, filename_rmd))

  # Rendering markdown file
  .MsgAlert("Rendering markdown file: {file.path(dir, filename_rmd)}", type = "info")
  output_filename <- do.call(rmarkdown::render, render_args)
  .MsgAlert("Rendered file: {output_filename}", type = "success")

  if (open_file) browseURL(output_filename)
  invisible(output_filename)
}



